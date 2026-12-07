"""Expression and cell identity definitions for the external tumour series."""

import json

import numpy as np
import pandas as pd

from src.common.refined import partial, fisher
from src.rna.conditional_and_holdout import BASE, KNOWN, ENDPOINTS
from workflow_paths import CODE_ROOT

IDENTITY = json.loads((CODE_ROOT / "config/revision_identity.json").read_text(encoding="utf-8"))
TARGETS = ["resident_associated", "inflammatory", "IL1B", "S100A8", "S100A9"]


def gates():
    return IDENTITY["gates"]


def identity_masks(raw, monocyte_genes):
    threshold = IDENTITY["positive_count_threshold"]
    positive = pd.DataFrame(
        {name: raw[members].gt(0).sum(axis=1).ge(threshold) for name, members in gates().items()}
    )
    exclusions = [
        "T",
        "B",
        "epithelial",
        "fibroblast",
        "endothelial",
        "mast",
        "granulocyte",
        "dendritic",
    ]
    macrophage = positive.myeloid & positive.macrophage & ~positive[exclusions].any(axis=1)
    low = raw[monocyte_genes].gt(0).sum(axis=1).lt(threshold)
    return macrophage, macrophage & low


def score_cells(raw, total, genes):
    sets = {**genes["programs"], **genes["endpoints"], **genes["controls"]}
    with np.errstate(divide="ignore", invalid="ignore"):
        log = np.log1p(raw.div(np.where(total > 0, total, np.nan), axis=0) * 10000)
    frame = log[["SPP1", "CXCL9", "IL1B", "S100A8", "S100A9"]].copy()
    for name, members in sets.items():
        present = [g for g in members if g in raw]
        minimum = 0.8 if name == "IFNG_response" else 1
        if len(present) < minimum * len(members):
            raise ValueError(f"Insufficient gene coverage for {name}: {len(present)} of {len(members)}")
        frame[name] = log[present].mean(axis=1)
    background = total - raw.loc[:, raw.columns.isin(genes["depth_exclusion_genes"])].sum(axis=1)
    frame["background_umi"] = background
    macrophage, low = identity_masks(raw, genes["controls"]["monocyte_associated"])
    depth = (total >= 1500) & background.gt(0)
    return frame, {"strict_macrophage": macrophage & depth, "strict_monocyte_marker_low": low & depth}


def patient_models(frame, populations, patient, targets=TARGETS):
    rows = []
    for population, keep in populations.items():
        group = frame.loc[keep]
        for target in targets:
            other = "inflammatory" if target == "resident_associated" else "resident_associated"
            models = {"base": BASE, "C1Q_adjusted": BASE + ["C1Q"], "expanded": BASE + KNOWN + [other]}
            for endpoint in ENDPOINTS:
                for model, covariates in models.items():
                    rows.append(
                        dict(
                            population=population,
                            donor_id=patient,
                            target=target,
                            endpoint=endpoint,
                            model=model,
                            **partial(group, target, endpoint, covariates),
                        )
                    )
    return rows


def cohort_summary(patients, clinical_table_subset=False):
    group_keys = ["population", "target", "endpoint", "model"]
    common = patients.groupby(["population", "donor_id", "target", "endpoint"]).rho.transform(
        lambda x: x.notna().all()
    )
    rows = []
    for key, g in patients.loc[common].groupby(group_keys):
        z = fisher(g.rho.to_numpy())
        draws = np.random.default_rng(42)
        draws.integers(1, size=(20000, 1))
        boot = z[draws.integers(len(z), size=(20000, len(z)))].mean(axis=1)
        # The nested sensitivity interpolated percentiles on the correlation scale.
        lo, hi = (
            np.quantile(np.tanh(boot), [0.025, 0.975])
            if clinical_table_subset
            else np.tanh(np.quantile(boot, [0.025, 0.975]))
        )
        rows.append(
            dict(
                zip(group_keys, key),
                n_patients=len(z),
                n_studies=1,
                estimate=np.tanh(z.mean()),
                ci_low=lo,
                ci_high=hi,
            )
        )
    return pd.DataFrame(rows)


def study_correlations(frame, columns, draw_intervals=True):
    """Average on the Fisher scale and resample studies, then patients within study."""
    groups = [fisher(group[columns].to_numpy()) for _, group in frame.groupby("study_id")]
    point = np.tanh(np.mean([g.mean(axis=0) for g in groups], axis=0))
    if not draw_intervals:
        return point, None
    rng = np.random.default_rng(42)
    k = len(groups)
    slots = rng.integers(k, size=(20_000, k))
    boot = np.zeros((len(slots), len(columns)))
    for i, group in enumerate(groups):
        rows = np.where(slots == i)[0]
        draw = rng.integers(len(group), size=(len(rows), len(group)))
        np.add.at(boot, rows, group[draw].mean(axis=1) / k)
    return point, np.tanh(boot)
