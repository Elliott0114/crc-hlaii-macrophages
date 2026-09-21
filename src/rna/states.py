"""Patient-level target-excluded state decomposition and measured CXCL9 comparisons."""
import itertools
import json
import re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse, special, stats
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_mutual_info_score
from statsmodels.stats.multitest import multipletests
import anndata as ad
import scanpy as sc
from src.data.atlas_metadata import OUT

SEED = 20260909
APC = ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA"]
EXCLUDED = set(APC + ["SPP1", "MMP9", "LGALS3", "TREM2", "APOE", "RFX5", "RFXANK", "RFXAP",
    "CTSS", "IFI30", "CD40", "CD80", "CD86", "CXCL9", "CXCL10", "CXCL11", "CEBPG", "CEBPB", "USF2", "EGR1", "IRF1", "STAT1"])
TARGETS = ["SPP1", "HLAII", "CXCL9"]


def rarefied(total, count, depth=1500):
    assert np.all(total >= depth) and np.all((count >= 0) & (count <= total))
    possible = total - count >= depth
    out = np.ones(len(total), dtype=float)
    n, x = total[possible], count[possible]
    logzero = special.gammaln(n - x + 1) - special.gammaln(n - x - depth + 1) - special.gammaln(n + 1) + special.gammaln(n - depth + 1)
    out[possible] = -np.expm1(np.minimum(logzero, 0))
    out[count == 0] = 0
    return np.clip(out, 0, 1)


def multilevel_summary(frame, col, seed=SEED):
    groups = [g[col].dropna().to_numpy() for _, g in frame.groupby("study_id", sort=True)]
    groups = [g for g in groups if len(g)]
    means = np.array([g.mean() for g in groups])
    k = len(groups)
    if not k:
        return {}
    rng = np.random.default_rng(seed)
    b = 20000
    selected = rng.integers(0, k, size=(b, k))
    boot = np.zeros(b)
    for j, g in enumerate(groups):
        a, _ = np.where(selected == j)
        if len(a):
            val = g[rng.integers(0, len(g), size=(len(a), len(g)))].mean(axis=1)
            np.add.at(boot, a, val / k)
    signs = np.array(list(itertools.product([-1, 1], repeat=k)))
    p = float(np.mean(np.abs(signs @ means / k) >= abs(means.mean()) - 1e-12))
    lo, hi = np.quantile(boot, [0.025, 0.975])
    return dict(n_patients=sum(map(len, groups)), n_studies=k, estimate=means.mean(), ci_low=lo, ci_high=hi,
                study_signflip_p=p, positive_studies=int(sum(means > 0)), negative_studies=int(sum(means < 0)),
                study_min=means.min(), study_max=means.max())


def partial_rho(a, b, covariates):
    if np.ptp(a) == 0 or np.ptp(b) == 0:
        return np.nan
    a, b = stats.rankdata(a), stats.rankdata(b)
    z = np.column_stack([np.ones(len(a)), covariates])
    ra = a - z @ np.linalg.lstsq(z, a, rcond=None)[0]
    rb = b - z @ np.linalg.lstsq(z, b, rcond=None)[0]
    return float(np.corrcoef(ra, rb)[0, 1]) if ra.std() > 1e-9 and rb.std() > 1e-9 else np.nan


def main():
    raw = sparse.load_npz(OUT / "atlas_macrophage_counts.npz")
    obs = pd.read_csv(OUT / "atlas_macrophage_cells.tsv.gz", sep="\t", low_memory=False)
    var = pd.read_csv(OUT / "atlas_macrophage_features.tsv", sep="\t")
    var = var.sort_values(["atlas_n_cells", "gene_index"], ascending=[False, True]).drop_duplicates("gene_symbol").sort_values("gene_index")
    mapping = var.set_index("gene_symbol").gene_index
    idx = np.flatnonzero(obs.available_feature_umi.ge(1500))
    obs = obs.iloc[idx].copy()
    x = raw[idx]
    n = obs.groupby(["study_id", "donor_id", "sample_type"]).size().unstack(fill_value=0)
    keep = n[(n.normal >= 20) & (n.tumor >= 20)].index
    mask = pd.MultiIndex.from_frame(obs[["study_id", "donor_id"]]).isin(keep)
    obs, x = obs.loc[mask].reset_index(drop=True), x[mask]
    obs["patient_key"] = obs.study_id + "|" + obs.donor_id
    total = obs.available_feature_umi.to_numpy()
    genes = ["SPP1", "CXCL9"] + APC
    counts = x[:, mapping.loc[genes].to_numpy()].toarray()
    rare = np.column_stack([rarefied(total, counts[:, j]) for j in range(len(genes))])
    norm = np.log1p(counts / total[:, None] * 1e4)
    for target, cols in [("SPP1", [0]), ("CXCL9", [1]), ("HLAII", list(range(2, 8)))]:
        obs[target] = rare[:, cols].mean(axis=1)
        obs[f"{target}_detected"] = (counts[:, cols] > 0).mean(axis=1)
        obs[f"{target}_lognorm"] = norm[:, cols].mean(axis=1)
    obs["background_umi"] = total - counts.sum(axis=1)
    obs["spp1_count"] = counts[:, 0]
    obs["cxcl9_count"] = counts[:, 1]
    allowed = var[~var.gene_symbol.isin(EXCLUDED) & ~var.gene_symbol.str.match(r"^(HLA-|MT-|RPS\d|RPL\d|IG[HKL])")]
    features, markers, diagnostics = [], [], []
    rng = np.random.default_rng(SEED)
    for study, sub in obs.groupby("study_id", sort=True):
        rows = sub.index.to_numpy()
        local = x[rows][:, allowed.gene_index.to_numpy()].astype(np.float64)
        local = sparse.diags(1e4 / total[rows]) @ local
        local.data = np.log1p(local.data)
        local = local.tocsr()
        train_global = np.concatenate([rng.choice(g.index.to_numpy(), size=min(100, len(g)), replace=False)
            for _, g in sub.groupby(["donor_id", "sample_type"], sort=True)])
        train = np.searchsorted(rows, train_global)
        measurable = np.asarray((local[train] > 0).sum(axis=0)).ravel() >= min(10, max(2, len(train) // 20))
        a = ad.AnnData(local[train][:, measurable].copy())
        sc.pp.highly_variable_genes(a, flavor="seurat", n_top_genes=min(1500, a.n_vars))
        selected = np.flatnonzero(measurable)[a.var.highly_variable.to_numpy()]
        mat = local[:, selected].toarray()
        center, sd = mat[train].mean(axis=0), mat[train].std(axis=0)
        sd[sd < 1e-8] = 1
        scaled = np.clip((mat - center) / sd, -10, 10)
        pca = PCA(n_components=min(20, len(train) - 1, mat.shape[1] - 1), svd_solver="randomized", random_state=SEED)
        pca.fit(scaled[train])
        pc = pca.transform(scaled)
        for k in [3, 4, 6]:
            model = KMeans(n_clusters=k, n_init=30, random_state=SEED, algorithm="lloyd").fit(pc[train])
            labels = model.predict(pc)
            obs.loc[rows, f"state_k{k}"] = labels
            diagnostics.append(dict(study_id=study, k=k, cells=len(rows), patients=sub.donor_id.nunique(),
                training_cells=len(train), features=len(selected), pc_variance=pca.explained_variance_ratio_.sum(),
                ami_donor=adjusted_mutual_info_score(sub.donor_id, labels),
                ami_tissue=adjusted_mutual_info_score(sub.sample_type, labels)))
            if k == 4:
                obs.loc[rows, "PC1"] = pc[:, 0]
                obs.loc[rows, "PC2"] = pc[:, 1]
                for state in range(k):
                    group = labels == state
                    difference = mat[group].mean(axis=0) - mat[~group].mean(axis=0)
                    for j in np.argsort(-difference)[:12]:
                        markers.append(dict(study_id=study, state=state, gene=allowed.iloc[selected[j]].gene_symbol,
                            log_expression_difference=difference[j], cells=int(group.sum()),
                            donors=sub.loc[group, "donor_id"].nunique()))
        for v in allowed.iloc[selected].itertuples():
            features.append(dict(study_id=study, gene=v.gene_symbol, gene_index=v.gene_index))
        print(f"Fitted local states: {study}, {len(rows):,} cells", flush=True)
    pd.DataFrame(features).to_csv(OUT / "state_features.tsv", sep="\t", index=False)
    pd.DataFrame(markers).to_csv(OUT / "state_markers.tsv", sep="\t", index=False)
    pd.DataFrame(diagnostics).to_csv(OUT / "state_model_diagnostics.tsv", sep="\t", index=False)
    obs.to_csv(OUT / "state_cell_metrics.tsv.gz", sep="\t", index=False)
    deltas, support = [], []
    endpoints = TARGETS + [f"{t}_{s}" for t in TARGETS for s in ["detected", "lognorm"]]
    for k, mincell in [(4, 5), (3, 5), (6, 5), (4, 10)]:
        for (study, donor), g in obs.groupby(["study_id", "donor_id"], sort=True):
            celln = g.groupby([f"state_k{k}", "sample_type"]).size().unstack(fill_value=0)
            common = celln.index[(celln.normal >= mincell) & (celln.tumor >= mincell)]
            share = g[g[f"state_k{k}"].isin(common)].groupby("sample_type").size() / g.groupby("sample_type").size()
            qualifies = len(common) > 0 and len(share) == 2 and share.min() >= 0.7
            support.append(dict(study_id=study, donor_id=donor, k=k, mincell=mincell, common_states=len(common),
                normal_coverage=share.get("normal", 0), tumor_coverage=share.get("tumor", 0), eligible=qualifies))
            if not qualifies:
                continue
            s = g[g[f"state_k{k}"].isin(common)]
            w = celln.loc[common].div(celln.loc[common].sum(axis=0), axis=1)
            full = g.groupby("sample_type")[endpoints].mean()
            for endpoint in endpoints:
                rate = s.groupby([f"state_k{k}", "sample_type"])[endpoint].mean().unstack().loc[common]
                within = ((w.tumor + w.normal) / 2 * (rate.tumor - rate.normal)).sum()
                composition = ((rate.tumor + rate.normal) / 2 * (w.tumor - w.normal)).sum()
                difference = (w.tumor * rate.tumor - w.normal * rate.normal).sum()
                assert np.isclose(difference, within + composition, atol=1e-10)
                deltas.append(dict(study_id=study, donor_id=donor, k=k, mincell=mincell, endpoint=endpoint,
                    within=within, composition=composition, total=difference,
                    full_difference=full.loc["tumor", endpoint] - full.loc["normal", endpoint]))
    delta = pd.DataFrame(deltas)
    delta.to_csv(OUT / "state_patient_decomposition.tsv", sep="\t", index=False)
    pd.DataFrame(support).to_csv(OUT / "state_common_support.tsv", sep="\t", index=False)
    results = []
    for keys, g in delta.groupby(["k", "mincell", "endpoint"], sort=True):
        for component in ["within", "composition", "total", "full_difference"]:
            results.append(dict(k=keys[0], mincell=keys[1], endpoint=keys[2], component=component,
                                **multilevel_summary(g, component)))
    result = pd.DataFrame(results)
    primary = (result.k == 4) & (result.mincell == 5) & result.endpoint.isin(TARGETS) & (result.component == "within")
    result.loc[primary, "primary_holm_p"] = multipletests(result.loc[primary, "study_signflip_p"], method="holm")[1]
    result.to_csv(OUT / "state_decomposition_summary.tsv", sep="\t", index=False)
    delta.groupby(["k", "mincell", "endpoint", "study_id"])[["within", "composition", "total", "full_difference"]].mean().to_csv(
        OUT / "state_study_decomposition.tsv", sep="\t")
    relationships = []
    for (study, donor), g in obs[obs.sample_type == "tumor"].groupby(["study_id", "donor_id"], sort=True):
        for adjust_states in [False, True]:
            cov = stats.rankdata(np.log1p(g.background_umi))[:, None]
            if adjust_states:
                cov = np.column_stack([cov, pd.get_dummies(g.state_k4, drop_first=True, dtype=float)])
            s = partial_rho(g.SPP1_lognorm.to_numpy(), g.HLAII_lognorm.to_numpy(), cov)
            c = partial_rho(g.CXCL9_lognorm.to_numpy(), g.HLAII_lognorm.to_numpy(), cov)
            if not (np.isfinite(s) and np.isfinite(c)):
                continue
            zs, zc = np.arctanh(np.clip([s, c], -0.99999, 0.99999))
            relationships.append(dict(study_id=study, donor_id=donor, cells=len(g), adjust_states=adjust_states,
                spp1_rho=s, cxcl9_rho=c, spp1_z=zs, cxcl9_z=zc, z_difference=zc - zs,
                spp1_detected_cells=int(g.spp1_count.gt(0).sum()), cxcl9_detected_cells=int(g.cxcl9_count.gt(0).sum())))
    rel = pd.DataFrame(relationships)
    rel.to_csv(OUT / "cxcl9_spp1_hlaii_patient_relationships.tsv", sep="\t", index=False)
    rows = []
    for adjust, g in rel.groupby("adjust_states"):
        for endpoint in ["spp1_z", "cxcl9_z", "z_difference"]:
            r = dict(adjust_states=adjust, endpoint=endpoint, **multilevel_summary(g, endpoint))
            if endpoint != "z_difference":
                r.update(rho=np.tanh(r["estimate"]), rho_ci_low=np.tanh(r["ci_low"]), rho_ci_high=np.tanh(r["ci_high"]))
            rows.append(r)
    pd.DataFrame(rows).to_csv(OUT / "cxcl9_spp1_hlaii_relationship_summary.tsv", sep="\t", index=False)
    print(result[primary].to_string(index=False), flush=True)
    print(pd.DataFrame(rows).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
