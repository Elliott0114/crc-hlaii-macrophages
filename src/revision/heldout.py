"""Refit held-out studies and their training-matched gene controls on the frozen Atlas population."""

import numpy as np
import pandas as pd
from scipy import stats
from src.rna.conditional_and_holdout import BASE, KNOWN, PROGRAMS, ENDPOINTS
from .scoring import gates


def patient_ranks(frame, features):
    ranks = frame.groupby(["study_id", "donor_id"])[features].rank(method="average")
    sizes = frame.groupby(["study_id", "donor_id"]).atlas_row.transform("size")
    return ranks.sub(0.5).div(sizes, axis=0).sub(0.5).to_numpy()


def sufficient(x, y, groups):
    return (
        np.array([x[ix].T @ x[ix] / len(ix) for ix in groups]),
        np.array([x[ix].T @ y[ix] / len(ix) for ix in groups]),
        np.array([(y[ix] * y[ix]).mean(axis=0) for ix in groups]),
    )


def fit_r2(gram, cross, sst, weights, columns, test):
    columns = np.asarray(columns)
    g = np.tensordot(weights, gram, axes=1)[np.ix_(columns, columns)]
    c = np.tensordot(weights, cross, axes=1)[columns]
    beta = np.linalg.lstsq(g, c, rcond=None)[0]
    sse = sst[test] - 2 * np.einsum("pje,je->pe", cross[test][:, columns, :], beta)
    sse += np.einsum("je,pjk,ke->pe", beta, gram[test][:, columns][:, :, columns], beta)
    return 1 - sse / sst[test]


def summarize_bootstrap(observed, boot, models):
    rows = []
    pairs = {
        "reference_minus_base": ("M1", "M0"),
        "FOLR2_programme_added": ("M1_F", "M1"),
        "inflammatory_programme_added": ("M1_I", "M1"),
        "both_programmes_added": ("M2", "M1"),
        "FOLR2_unique_given_inflammatory": ("M2", "M1_I"),
        "inflammatory_unique_given_FOLR2": ("M2", "M1_F"),
        "FOLR2_gene_added": ("M1_F_gene", "M1"),
    }
    for i, name in enumerate(models):
        for e, endpoint in enumerate(ENDPOINTS):
            lo, hi = np.quantile(boot[:, i, e], [0.025, 0.975])
            rows.append(
                dict(
                    endpoint=endpoint,
                    quantity=name,
                    estimate=observed[i, e],
                    ci_low=lo,
                    ci_high=hi,
                    metric="held_out_R2",
                )
            )
    for name, (a, b) in pairs.items():
        i, j = list(models).index(a), list(models).index(b)
        for e, endpoint in enumerate(ENDPOINTS):
            lo, hi = np.quantile(boot[:, i, e] - boot[:, j, e], [0.025, 0.975])
            rows.append(
                dict(
                    endpoint=endpoint,
                    quantity=name,
                    estimate=observed[i, e] - observed[j, e],
                    ci_low=lo,
                    ci_high=hi,
                    metric="paired_delta_R2",
                )
            )
    return pd.DataFrame(rows)


def run(frame, canonical_counts, gene_info, genes, out):
    feature_names = BASE + KNOWN + PROGRAMS + ["FOLR2"]
    ranked = patient_ranks(frame, feature_names + ENDPOINTS)
    x = np.column_stack([np.ones(len(frame)), ranked[:, : len(feature_names)]])
    y = ranked[:, len(feature_names) :]
    patient_items = list(frame.groupby(["study_id", "donor_id"], sort=True).groups.items())
    groups = [np.array(ix) for _, ix in patient_items]
    patients = pd.DataFrame(
        [dict(study_id=s, donor_id=p, n_cells=len(ix)) for (s, p), ix in patient_items]
    )
    studies = sorted(patients.study_id.unique())
    n_studies = len(studies)
    positions = [np.flatnonzero(patients.study_id.eq(s)) for s in studies]
    n_patients = len(patients)
    reference = list(range(7))
    models = {
        "M0": list(range(4)),
        "M1": reference,
        "M1_F": reference + [7],
        "M1_I": reference + [8],
        "M2": reference + [7, 8],
        "M1_F_gene": reference + [9],
    }
    gram, cross, sst = sufficient(x, y, groups)
    predictions = np.empty((len(models), n_patients, 2))
    fold_records = []
    for study, held in zip(studies, positions):
        weights = np.zeros(n_patients)
        for other in positions:
            if not np.array_equal(other, held):
                weights[other] = 1 / (n_studies - 1) / len(other)
        assert np.all(weights[held] == 0) and np.isclose(weights.sum(), 1)
        for m, (model, columns) in enumerate(models.items()):
            predictions[m, held] = fit_r2(gram, cross, sst, weights, columns, held)
            for p, values in zip(held, predictions[m, held]):
                for e, endpoint in enumerate(ENDPOINTS):
                    fold_records.append(
                        dict(
                            **patients.iloc[p].to_dict(),
                            held_out_study=study,
                            model=model,
                            endpoint=endpoint,
                            r2=values[e],
                        )
                    )
    observed = np.mean([predictions[:, p, :].mean(axis=1) for p in positions], axis=0)
    pd.DataFrame(fold_records).to_csv(out / "programme_cv_patients.csv", index=False)
    rng = np.random.default_rng(42)
    draws = 1000
    bootstrap = np.empty((draws, len(models), 2))
    weight_records = np.empty((draws, n_patients))
    for b in range(draws):
        sampled = rng.integers(n_studies, size=n_studies)
        weights = np.zeros(n_patients)
        for j in sampled:
            group = positions[j]
            counts = rng.multinomial(len(group), np.full(len(group), 1 / len(group)))
            weights[group] += counts / len(group) / n_studies
        assert len(np.unique(sampled)) >= 2
        weight_records[b] = weights
        bootstrap[b] = 0
        for held in positions:
            if weights[held].sum() == 0:
                continue
            train = weights.copy()
            train[held] = 0
            train /= train.sum()
            for m, columns in enumerate(models.values()):
                scores = fit_r2(gram, cross, sst, train, columns, held)
                bootstrap[b, m] += np.sum(scores * weights[held, None], axis=0)
        if (b + 1) % 250 == 0:
            print("Refitted study/patient bootstrap", b + 1, "/", draws, flush=True)
    summarize_bootstrap(observed, bootstrap, models).to_csv(
        out / "programme_cv_summary.csv", index=False
    )
    np.savez_compressed(
        out / "cv_bootstrap_replicates.npz",
        r2=bootstrap,
        patient_weights=weight_records,
        models=np.array(list(models)),
        endpoints=np.array(ENDPOINTS),
    )

    raw = canonical_counts.tocsr()
    raw.eliminate_zeros()
    symbols = gene_info.gene_symbol.to_numpy(str)
    mapping = {g: i for i, g in enumerate(symbols)}
    total = frame.total_umi.to_numpy()
    norm = raw.astype(np.float64).multiply(10000 / total[:, None]).tocsr()
    norm.data = np.log1p(norm.data)
    means = np.array([np.asarray(norm[ix].mean(axis=0)).ravel() for ix in groups])
    detection = np.array([raw[ix].getnnz(axis=0) / len(ix) for ix in groups])
    excluded = (
        set(genes["depth_exclusion_genes"])
        | set(sum(gates().values(), []))
        | set(genes["controls"]["monocyte_associated"])
    )
    allowed = np.array(
        [g not in excluded and not g.startswith(("HLA-", "MT-", "RPL", "RPS", "IG")) for g in symbols]
    )
    targets = genes["programs"]["resident_associated"] + genes["programs"]["inflammatory"]
    target_index = [mapping[g] for g in targets]
    null_models = {
        "M1": reference,
        "observed_F": reference + [7],
        "observed_I": reference + [8],
        "observed_both": reference + [7, 8],
        "control_F": reference + [9],
        "control_I": reference + [10],
        "control_both": reference + [9, 10],
    }
    match_records = []
    control_records = []
    replicates = 100
    for fold, (study, held) in enumerate(zip(studies, positions)):
        weights = np.zeros(n_patients)
        for other in positions:
            if not np.array_equal(other, held):
                weights[other] = 1 / (n_studies - 1) / len(other)
        train_mean = weights @ means
        train_det = weights @ detection
        pool = np.flatnonzero(allowed & (train_det >= 0.005) & (train_mean > 0))
        features = np.column_stack([train_mean, train_det])
        scale = features[pool].std(axis=0)
        assert (scale > 0).all()
        candidates = []
        for target in target_index:
            distance = np.sum(((features[pool] - features[target]) / scale) ** 2, axis=1)
            candidates.append(pool[np.argsort(distance, kind="stable")[:50]])
        rng = np.random.default_rng(42 + 10000 * (fold + 1))
        for repetition in range(replicates):
            chosen = []
            for t, candidate in enumerate(candidates):
                options = np.array([v for v in candidate if v not in chosen])
                index = int(rng.choice(options))
                chosen.append(index)
                match_records.append(
                    dict(
                        held_out_study=study,
                        repetition=repetition,
                        target_gene=targets[t],
                        control_gene=symbols[index],
                        training_target_mean=train_mean[target_index[t]],
                        training_control_mean=train_mean[index],
                        training_target_detection=train_det[target_index[t]],
                        training_control_detection=train_det[index],
                        standardized_matching_distance=float(
                            np.linalg.norm((features[index] - features[target_index[t]]) / scale)
                        ),
                    )
                )
            control_raw = raw[:, chosen].toarray()
            control_norm = np.log1p(control_raw / total[:, None] * 10000)
            depth = frame.background_umi.to_numpy() - control_raw.sum(axis=1)
            assert depth.min() >= 0
            variables = np.column_stack(
                [depth, control_norm[:, :3].mean(axis=1), control_norm[:, 3:].mean(axis=1)]
            )
            new_ranks = np.empty_like(variables, dtype=float)
            for ix in groups:
                new_ranks[ix] = (stats.rankdata(variables[ix], axis=0) - 0.5) / len(ix) - 0.5
            null_x = np.column_stack([x[:, :9], new_ranks[:, 1:]])
            null_x[:, 3] = new_ranks[:, 0]
            ng, nc, ny = sufficient(null_x, y, groups)
            for model, cols in null_models.items():
                scores = fit_r2(ng, nc, ny, weights, cols, held)
                for p, values in zip(held, scores):
                    for e, endpoint in enumerate(ENDPOINTS):
                        control_records.append(
                            dict(
                                repetition=repetition,
                                study_id=study,
                                donor_id=patients.iloc[p].donor_id,
                                model=model,
                                endpoint=endpoint,
                                r2=values[e],
                            )
                        )
        print(
            "Training-only matched controls completed for study", fold + 1, "/", n_studies, flush=True
        )
    matches = pd.DataFrame(match_records)
    controls = pd.DataFrame(control_records)
    matches.to_csv(out / "matched_control_gene_sets.csv", index=False)
    controls.to_csv(out / "matched_control_cv_patients.csv", index=False)
    pooled = (
        controls.groupby(["repetition", "study_id", "endpoint", "model"])
        .r2.mean()
        .groupby(["repetition", "endpoint", "model"])
        .mean()
        .unstack()
        .reset_index()
    )
    for suffix in ["F", "I", "both"]:
        for prefix in ["observed", "control"]:
            pooled[f"{prefix}_{suffix}_increment"] = pooled[f"{prefix}_{suffix}"] - pooled.M1
    pooled.to_csv(out / "matched_control_cv_repetitions.csv", index=False)
    comparison = []
    for endpoint, group in pooled.groupby("endpoint"):
        for suffix in ["F", "I", "both"]:
            actual = group[f"observed_{suffix}_increment"]
            null = group[f"control_{suffix}_increment"]
            comparison.append(
                dict(
                    endpoint=endpoint,
                    programme=suffix,
                    repetitions=len(group),
                    observed_mean_increment=actual.mean(),
                    observed_min=actual.min(),
                    observed_max=actual.max(),
                    control_median_increment=null.median(),
                    control_q025=null.quantile(0.025),
                    control_q975=null.quantile(0.975),
                    fraction_controls_at_least_observed=float((null >= actual).mean()),
                    range_type="matched-gene Monte Carlo distribution, not a confidence interval or P value",
                )
            )
    pd.DataFrame(comparison).to_csv(out / "matched_control_comparison.csv", index=False)
