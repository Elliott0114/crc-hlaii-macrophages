"""Stage-2 high/low-quartile contrasts on the original and the common anatomical support."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

def primary_contrasts(cells):
    rows = []
    for (patient, region), block in cells.groupby(["patient_id", "region"]):
        xy = block[["x", "y"]].to_numpy()
        selected = block.patient_crossfit.to_numpy(bool)
        hla = block.HLADR.to_numpy()
        if selected.sum() < 50:
            continue
        low, high = np.quantile(hla[selected], [.25, .75])
        upper = (hla >= high) & (hla > low) & selected
        lower = (hla <= low) & (hla < high) & selected
        if min(upper.sum(), lower.sum()) < 10:
            continue
        t = block.totalT.to_numpy()
        rows.append((patient, region, "original", int(upper.sum()+lower.sum()), 100*(t[upper].mean()-t[lower].mean())))
        epithelium = block.author_cell_type.isin(["Epi", "CA9_Epi"]).to_numpy()
        if not epithelium.any():
            continue
        distance = cKDTree(xy[epithelium]).query(xy)[0]
        bins = np.searchsorted(np.quantile(distance[selected], [1/3, 2/3]), distance, side="right")
        spans = np.ptp(xy,axis=0)
        grid = np.minimum(3,np.floor(4*(xy-xy.min(axis=0))/np.where(spans,spans,1)).astype(int))
        strata = (grid[:,0]*4+grid[:,1])*3+bins
        support = np.zeros(len(block),dtype=bool)
        contrasts, weights = [], []
        for value in np.unique(strata[upper | lower]):
            a, b = upper & (strata == value), lower & (strata == value)
            na, nb = int(a.sum()), int(b.sum())
            if min(na, nb) < 3:
                continue
            support |= a | b
            contrasts.append(100*(t[a].mean()-t[b].mean()))
            weights.append(2*na*nb/(na+nb))
        if weights:
            raw = 100*(t[support & upper].mean()-t[support & lower].mean())
            conditioned = np.average(contrasts,weights=weights)
            for name, estimate in [("supported_unadjusted", raw), ("supported_conditioned", conditioned),
                                   ("conditioned_minus_unadjusted", conditioned-raw)]:
                rows.append((patient, region, name, int(support.sum()), estimate))
    regions = pd.DataFrame(rows,columns=["patient","region","contrast","quartile_cells","estimate_pp"])
    summary = []
    for name, data in regions.groupby("contrast",sort=False):
        per_patient = data.groupby("patient").estimate_pp.mean().to_numpy()
        n = len(per_patient)
        bootstrap = per_patient[np.random.default_rng(42).integers(n,size=(20000,n))].mean(axis=1)
        summary.append((name, n, data.region.nunique(), data.quartile_cells.sum(), per_patient.mean(),
                        *np.quantile(bootstrap,[.025,.975])))
    return pd.DataFrame(summary,columns=["contrast","patients","regions","quartile_cells","estimate_pp","ci_low","ci_high"])
