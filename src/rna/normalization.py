"""Check whether same-cell relationships arise from sharing a normalization denominator."""
import numpy as np
import pandas as pd
from scipy import sparse, stats
from src.rna.states import APC, OUT, multilevel_summary, partial_rho


def main():
    old = pd.read_csv(OUT / "atlas_macrophage_cells.tsv.gz", sep="\t", low_memory=False)
    obs = pd.read_csv(OUT / "state_cell_metrics.tsv.gz", sep="\t", low_memory=False)
    positions = pd.Index(old.atlas_row).get_indexer(obs.atlas_row)
    assert (positions >= 0).all()
    x = sparse.load_npz(OUT / "atlas_macrophage_counts.npz")[positions]
    var = pd.read_csv(OUT / "atlas_macrophage_features.tsv", sep="\t")
    mapping = var.sort_values(["atlas_n_cells", "gene_index"], ascending=[False, True]).drop_duplicates("gene_symbol").set_index("gene_symbol").gene_index
    counts = x[:, mapping.loc[["SPP1", "CXCL9"] + APC]].toarray()
    total = obs.available_feature_umi.to_numpy()
    background = total - counts.sum(axis=1)
    assert np.all(background > 0)
    summaries, patients = [], []
    for scale, denom in [("total_umi", total), ("target_excluded_umi", background), ("raw_counts", np.full(len(obs), 1e4))]:
        expr = np.log1p(counts / denom[:, None] * 1e4)
        for adjust in [False, True]:
            for (study, donor), g in obs[obs.sample_type == "tumor"].groupby(["study_id", "donor_id"], sort=True):
                idx = g.index.to_numpy()
                cov = stats.rankdata(np.log1p(background[idx]))[:, None]
                if adjust:
                    cov = np.column_stack([cov, pd.get_dummies(g.state_k4, drop_first=True, dtype=float)])
                s = partial_rho(expr[idx, 0], expr[idx, 2:].mean(axis=1), cov)
                c = partial_rho(expr[idx, 1], expr[idx, 2:].mean(axis=1), cov)
                if not (np.isfinite(s) and np.isfinite(c)):
                    continue
                zs, zc = np.arctanh(np.clip([s, c], -0.99999, 0.99999))
                patients.append(dict(study_id=study, donor_id=donor, cells=len(idx), scale=scale, adjust_states=adjust,
                    spp1_rho=s, cxcl9_rho=c, spp1_z=zs, cxcl9_z=zc, z_difference=zc - zs,
                    both_detected_min5=bool(np.all((counts[idx, :2] > 0).sum(axis=0) >= 5))))
    patients = pd.DataFrame(patients)
    for (scale, adjust), g in patients.groupby(["scale", "adjust_states"], sort=True):
        for minimum in [False, True]:
            frame = g[g.both_detected_min5] if minimum else g
            for endpoint in ["spp1_z", "cxcl9_z", "z_difference"]:
                r = dict(scale=scale, adjust_states=adjust, min5=minimum, endpoint=endpoint,
                    **multilevel_summary(frame, endpoint))
                if endpoint != "z_difference":
                    r.update(rho=np.tanh(r["estimate"]), rho_ci_low=np.tanh(r["ci_low"]), rho_ci_high=np.tanh(r["ci_high"]))
                summaries.append(r)
    patients.to_csv(OUT / "normalization_relationship_patients.tsv", sep="\t", index=False)
    result = pd.DataFrame(summaries)
    result.to_csv(OUT / "normalization_relationship_summary.tsv", sep="\t", index=False)
    print(result[(result.adjust_states == False) & (result.min5 == False)].to_string(index=False))


if __name__ == "__main__":
    main()
