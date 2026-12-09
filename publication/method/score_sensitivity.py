"""Refit the paired score, outcome, weighting and fixed-model checks (Tables S5–S6).

Inputs are cell-level outputs of the source workflows, not the seven replay tables.
Use Python without -O. All descriptive intervals are pointwise.
"""

from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy import sparse, stats

cols = ["study_id", "donor_id"]
refvars = [
    "SPP1",
    "CXCL9",
    "background_umi",
    "C1Q",
    "monocyte_associated",
    "IFNG_response",
]
cov = refvars + ["resident_associated"]


def read_d(f):
    return pd.read_csv(f, low_memory=False, float_precision="round_trip")


def corr(g, t, h):
    adjust = refvars + ["inflammatory"] if t == "resident_associated" else cov
    v = g[[t, h] + adjust].to_numpy(float)
    if len(g) < 20 or not np.isfinite(v).all() or np.any(np.ptp(v[:, :2], axis=0) == 0):
        return np.nan
    r = stats.rankdata(v, axis=0)
    c = r[:, 2:]
    c = np.c_[np.ones(len(r)), c[:, np.ptp(c, axis=0) > 0]]
    if len(c) - np.linalg.matrix_rank(c) - 1 < 10:
        return np.nan
    res = r[:, :2] - c @ np.linalg.lstsq(c, r[:, :2], rcond=None)[0]
    if res.std(axis=0).min() <= 1e-9:
        return np.nan
    return np.corrcoef(res.T)[0, 1]


def calc(frame):
    out = []
    for (study, donor), g in frame.groupby(cols, sort=True):
        d = dict(
            study_id=study,
            donor_id=donor,
            n_cells=len(g),
            three=corr(g, "inflammatory", "HLAII"),
            two=corr(g, "two", "HLAII"),
            folr2=corr(g, "resident_associated", "HLAII"),
        )
        if "four" in frame:
            d["four"] = corr(g, "inflammatory", "four")
        out.append(d)
    return pd.DataFrame(out)


def est(g, keys, eqp=False, seed=42):
    mat = [
        np.arctanh(np.clip(block[keys].to_numpy(), -0.99999, 0.99999))
        for st, block in g.groupby("study_id", sort=True)
    ]
    assert all(np.isfinite(b).all() for b in mat)
    k = len(mat)
    wt = np.array([len(b) if eqp else 1 for b in mat])
    rng = np.random.default_rng(seed)
    sel = rng.integers(k, size=(20000, k))
    tot = wt[sel].sum(1)[:, None]
    d = np.zeros((len(sel), len(keys)))
    for i, v in enumerate(mat):
        j = np.where(sel == i)[0]
        bt = v[rng.integers(len(v), size=(len(j), len(v)))].mean(1)
        np.add.at(d, j, bt * wt[i])
    vals = np.tanh(np.average([v.mean(0) for v in mat], weights=wt, axis=0))
    boot = np.tanh(d / tot)
    return vals, boot


def summarise(name, b, keys, equal=False):
    values, draws = est(b, keys, equal, seed=42)
    row = dict(
        population=name,
        patients=len(b),
        studies=b.study_id.nunique(),
        cells=b.n_cells.sum(),
    )
    for j, key in enumerate(keys):
        # Match the published primary fit; use shared draws (42) for paired differences.
        sim = draws[:, j]
        if name == "original" and key in ("three", "folr2"):
            sim = est(b, [key], seed=20260920)[1][:, 0]
        row[key] = values[j]
        row[key + "_lo"], row[key + "_hi"] = np.tanh(
            np.quantile(np.arctanh(sim), [0.025, 0.975])
        )
        if key in ("two", "four"):
            dk = key + "_minus_three"
            row[dk] = values[j] - values[0]
            row[dk + "_lo"], row[dk + "_hi"] = np.quantile(
                draws[:, j] - draws[:, 0], [0.025, 0.975]
            )
    return row


def ranked(frame):
    for ids, block in frame.groupby(cols, sort=True):
        v = block[refvars + ["resident_associated", "inflammatory", "HLAII"]].to_numpy(
            float
        )
        assert np.isfinite(v).all() and len(v) >= 20
        r = (stats.rankdata(v, axis=0) - 0.5) / len(v) - 0.5
        yield ids, np.c_[np.ones(len(r)), r[:, :-1]], r[:, -1]


def transfer(frames, tbl, older):
    """Equal training weight by study, patient within study and cell within patient."""
    sets = {
        "M1": list(range(7)),
        "M1_I": list(range(7)) + [8],
        "M1_F": list(range(8)),
        "M2": list(range(9)),
    }
    atlas = list(ranked(frames["original"]))

    def fit(held=None):
        groups = [(ids, x, y) for ids, x, y in atlas if ids[0] != held]
        sizes = pd.Series([ids[0] for ids, x, y in groups]).value_counts()
        weights = np.concatenate(
            [
                np.full(len(y), 1 / np.sqrt(len(sizes) * sizes[ids[0]] * len(y)))
                for ids, x, y in groups
            ]
        )
        x = np.vstack([x for _, x, _ in groups]) * weights[:, None]
        y = np.concatenate([y for _, _, y in groups]) * weights
        return {
            m: np.linalg.lstsq(x[:, ix], y, rcond=None)[0] for m, ix in sets.items()
        }

    def evaluate(ids, x, y, coef):
        sst = y @ y
        assert sst > 0
        return dict(
            study_id=ids[0],
            donor_id=ids[1],
            cells=len(y),
            **{
                m: 1 - ((y - x[:, sets[m]] @ v) ** 2).sum() / sst
                for m, v in coef.items()
            },
        )

    test = []
    for st in sorted({u[0] for u, x, y in atlas}):
        coef = fit(st)
        test.extend([evaluate(u, x, y, coef) for u, x, y in atlas if u[0] == st])
    prev = read_d(older / "programme_cv_patients.csv")
    prev = prev[(prev.endpoint == "HLAII") & prev.model.isin(sets)]
    table = prev.pivot(index=cols, columns="model", values="r2")
    got = pd.DataFrame(test).set_index(cols)
    assert len(got) == len(table) == 51 and np.allclose(
        got.loc[table.index, table.columns], table, rtol=0, atol=1e-9
    )
    coef = fit()
    records = []
    summary = []
    for label in ("GSE294300", "GSE302903"):
        eligible = tbl[label][cols]
        frame = frames[label].merge(eligible, on=cols, validate="many_to_one")
        scores = pd.DataFrame([evaluate(u, x, y, coef) for u, x, y in ranked(frame)])
        scores = eligible.merge(scores, on=cols, validate="one_to_one")
        assert (
            len(scores) == len(eligible)
            and scores.cells.sum() == tbl[label].n_cells.sum()
        )
        records.append(scores)
        base = scores.M1.to_numpy()
        idx = np.random.default_rng(42).integers(len(scores), size=(20000, len(scores)))
        for m in sets:
            v = scores[m].to_numpy()
            lo, hi = np.quantile((v - base)[idx].mean(1), [0.025, 0.975])
            summary.append(
                dict(
                    cohort=label,
                    patients=len(scores),
                    model=m,
                    mean_r2=v.mean(),
                    delta=v.mean() - base.mean(),
                    lo=lo,
                    hi=hi,
                )
            )
    return pd.concat(records), pd.DataFrame(summary)


def profiles(a, cnt, mapp, states):
    """Observed marker detection in the frozen three-state tumour assignments."""
    labels = read_d(states / "cell_states.csv.gz")
    labels = labels[labels.source == "Atlas"]
    a = a.copy()
    a["cell_id"] = "atlas:" + a.atlas_row.astype(str)
    markers = ["C1QA", "FOLR2", "SPP1", "FCN1", "S100A8", "S100A9", "IL1B", "HLA-DRA"]
    ix = pd.Index(mapp.gene_symbol).get_indexer(markers)
    assert min(ix) >= 0
    a[markers] = (cnt[:, ix].toarray() > 0).astype(float) * 100
    a = a.merge(
        labels[cols + ["cell_id", "state"]],
        on=cols + ["cell_id"],
        validate="one_to_one",
    )
    assert len(a) == len(labels) == 26110
    ans = a.groupby(["study_id", "state"]).agg(
        dict(donor_id="nunique", cell_id="size", **{k: "mean" for k in markers})
    )
    assert len(ans) == 27
    return ans.reset_index().rename(
        columns={"donor_id": "patients", "cell_id": "cells"}
    )


def main(older, t1, states, out):
    a = read_d(older / "main_cells.csv.gz")
    x = read_d(t1 / "GSE294300_cells.csv.gz")
    y = read_d(t1 / "external_rna_cells.csv.gz")
    orig = read_d(older / "identity_patients.csv")
    mapp = read_d(older / "canonical_features.csv")
    cnt = sparse.load_npz(older / "main_canonical_counts.npz").tocsr()
    defs = ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA"]
    ix = pd.Index(mapp.gene_symbol).get_indexer(defs)
    assert min(ix) >= 0 and cnt.shape == (len(a), len(mapp)) and a.atlas_row.is_unique
    exp = np.log1p(cnt[:, ix].toarray() / a.total_umi.to_numpy()[:, None] * 1e4)
    assert (
        np.max(np.abs(exp.mean(1) - a.HLAII)) < 1e-12
        and np.max(np.abs(exp[:, :2].mean(1) - a.DR)) < 1e-12
    )
    a["four"] = exp[:, :4].mean(1)
    for b in [a, x, y]:
        assert (
            np.max(
                np.abs(b[["IL1B", "S100A8", "S100A9"]].mean(axis=1) - b.inflammatory)
            )
            < 1e-12
        )
        b["two"] = b[["S100A8", "S100A9"]].mean(axis=1)
    assert (
        x.strict_macrophage.all()
        and (y.strict_monocyte_marker_low == ~y.identity_monocyte).all()
    )
    frames = {
        "original": a,
        "strict": a[a.strict_macrophage & ~a.identity_monocyte],
        "GSE294300": x[~x.identity_monocyte],
        "GSE302903": y[y.strict_monocyte_marker_low],
    }
    tbl = {}
    for name, g in frames.items():
        b = calc(g)
        assert (b.three.isna() == b.two.isna()).all(), name
        if "four" in b:
            assert (b.four.isna() == b.three.isna()).all()
        b = b.dropna(subset=["three"])
        tbl[name] = b
        refname = {"original": "all", "strict": "strict_monocyte_marker_low"}.get(
            name, "strict_monocyte_marker_low"
        )
        ref = (
            orig
            if name in ("original", "strict")
            else read_d(
                t1
                / (
                    "GSE294300_patient_results.csv"
                    if name == "GSE294300"
                    else "external_rna_patient_results.csv"
                )
            )
        )
        ref = ref[
            (ref.target == "inflammatory")
            & (ref.endpoint == "HLAII")
            & (ref.model == "expanded")
            & (ref.population == refname)
            & ref.rho.notna()
        ]
        c = b.merge(ref[cols + ["rho", "n_cells"]], on=cols, validate="one_to_one")
        assert (
            len(c) == len(b) == len(ref)
            and np.max(abs(c.rho - c.three)) < 1e-10
            and np.array_equal(c.n_cells_x, c.n_cells_y)
        )
        b = ref[cols].merge(b, on=cols, sort=False, validate="one_to_one")
        tbl[name] = b
        assert b.folr2.notna().all()
    b = tbl["strict"]
    sg = b.groupby("study_id").size()
    singles = sg[sg == 1].index
    assert len(singles) == 3
    oldsg = tbl["original"].groupby("study_id").size()
    oldsing = oldsg[oldsg == 1].index
    assert set(oldsing) == {"MUI_Innsbruck", "Uhlitz_2021_EMBO_Mol_Med"}
    assert set(singles) - set(oldsing) == {"Liu_2024_Cancer_Res"}

    rows = []
    patients = []
    for name, pop in tbl.items():
        ks = ["three", "folr2", "two"] + (["four"] if "four" in pop else [])
        rows.append(summarise(name, pop, ks))
        patients.append(pop.assign(population=name))
        if name in ("strict", "original"):
            for label, f, pat in [
                ("equal_patient", pop, True),
                ("exclude_two", pop.loc[~pop.study_id.isin(oldsing)], False),
                ("min40", pop[pop.n_cells >= 40], False),
            ]:
                rows.append(summarise(name + "_" + label, f, ["three", "folr2"], pat))
    rows.append(
        summarise(
            "strict_exclude_three", b[~b.study_id.isin(singles)], ["three", "folr2"]
        )
    )
    for st in sg.index:
        rows.append(
            summarise("strict_omit_" + st, b[b.study_id != st], ["three", "folr2"])
        )
    for v in (
        read_d(older / "tumor_only_summary.csv")
        .query("model=='expanded' and endpoint=='HLAII'")
        .groupby("population")
    ):
        label, part = v
        rec = dict(
            population=label,
            patients=part.n_patients.iloc[0],
            studies=part.n_studies.iloc[0],
        )
        for k, t in [("three", "inflammatory"), ("folr2", "resident_associated")]:
            rr = part[part.target == t].iloc[0]
            rec[k], rec[k + "_lo"], rec[k + "_hi"] = rr.estimate, rr.ci_low, rr.ci_high
        rows.append(rec)
    scores, summaries = transfer(frames, tbl, older)
    markers = profiles(a, cnt, mapp, states)
    out.mkdir(parents=True, exist_ok=False)
    for k, v in {
        "sensitivity": pd.DataFrame(rows),
        "correlations": pd.concat(patients),
        "fixed_model": summaries,
        "external_r2": scores,
        "markers": markers,
    }.items():
        v.to_csv(out / (k + ".csv"), index=False, float_format="%.15g")
    print(
        "Nine folds verified. Wrote sensitivity and transfer results and 27 state profiles."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O.")
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("atlas", "external", "states", "out"):
        p.add_argument("--" + k, required=True, type=Path)
    args = p.parse_args()
    main(args.atlas, args.external, args.states, args.out)
