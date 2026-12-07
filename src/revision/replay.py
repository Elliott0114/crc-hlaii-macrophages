"""Recalculate estimates from analysis-unit measurements in the local revision supplement."""

import hashlib
import io
import json
import random
from zipfile import ZipFile

import numpy as np
import pandas as pd

from src.clinical.longitudinal import rank_effect
from src.common.refined import fisher
from src.protein.definitions import exact_signflip_mean
from .cli import CONFIG
from .scoring import study_correlations


def state_estimates(frame, reconciliation, out):
    listed = set(reconciliation.loc[reconciliation.in_source_clinical_table, "donor_id"])
    stages, differences = [], []
    keys = ["source", "population", "target", "endpoint"]
    for key, cohort in frame.groupby(keys):
        source, _, target, endpoint = key
        sets = (
            {"all": cohort}
            if source != "GSE302903"
            else {"GEO_all": cohort, "clinical_table_listed": cohort[cohort.donor_id.isin(listed)]}
        )
        for name, subset in sets.items():
            common = subset.dropna(subset=["A", "B", "C"])
            supports = {"all_supported": common}
            if (target, endpoint) == ("inflammatory", "HLAII"):
                supports["multiple_supported"] = common[common.n_states >= 2]
            for support, shared in supports.items():
                details = dict(zip(keys, key), analysis_set=name, support=support)
                for stage, patients, cols in [
                    ("all_eligible", subset.dropna(subset=["A"]), ["A"]),
                    ("common", shared, ["A", "B", "C"]),
                ]:
                    draw_intervals = not (
                        stage == "common" and support == "multiple_supported" and len(patients) < 10
                    )
                    points, draws = study_correlations(patients, cols, draw_intervals)
                    counts = dict(patients=len(patients), studies=patients.study_id.nunique())
                    for j, col in enumerate(cols):
                        low, high = (
                            np.quantile(draws[:, j], [0.025, 0.975])
                            if draw_intervals
                            else [np.nan, np.nan]
                        )
                        cells = patients.n_cells_A if col == "A" else patients.n_cells_BC
                        stages.append(
                            dict(
                                **details,
                                **counts,
                                cells=cells.sum(),
                                stage=f"{stage}_{col}",
                                estimate=points[j],
                                lo=low,
                                hi=high,
                            )
                        )
                    if stage == "common":
                        low, high = (
                            np.quantile(draws[:, 2] - draws[:, 1], [0.025, 0.975])
                            if draw_intervals
                            else [np.nan, np.nan]
                        )
                        differences.append(
                            dict(
                                **details,
                                **counts,
                                cells=patients.n_cells_BC.sum(),
                                C_minus_B=points[2] - points[1],
                                lo=low,
                                hi=high,
                            )
                        )
    pd.DataFrame(stages).to_csv(out / "state_four_stages.csv", index=False)
    pd.DataFrame(differences).to_csv(out / "state_paired_differences.csv", index=False)


def clinical_estimates(frame, out):
    rows, influence = [], []
    for name, sample in (("all20", frame), ("common10", frame[frame.adequate_both])):
        n = len(sample)
        x = sample[["whole", "lineage"]].to_numpy()
        y = sample.regression.to_numpy()
        rng = random.Random(42)
        indices = np.array([[rng.randrange(n) for _ in range(n)] for _ in range(20_000)])
        point = rank_effect(x, y)
        draws = rank_effect(x[indices], y[indices])
        for quantity, estimate, boots, confidence in (
            ("whole", point[0], draws[:, 0], 0.95),
            ("lineage", point[1], draws[:, 1], 0.95),
            ("whole_minus_lineage", point[0] - point[1], draws[:, 0] - draws[:, 1], 0.975),
        ):
            tail = (1 - confidence) / 2
            low, high = np.nanquantile(boots, [tail, 1 - tail])
            rows.append((name, n, "heterodimer", quantity, estimate, confidence, low, high))
        pair = []
        for i in range(n):
            keep = np.arange(n) != i
            whole, lineage = rank_effect(x[keep], y[keep])
            pair.append(whole - lineage)
        influence.append((name, n, sum(d > 0 for d in pair), min(pair), max(pair)))
    pd.DataFrame(
        rows,
        columns=[
            "population",
            "patients",
            "endpoint",
            "quantity",
            "estimate",
            "confidence",
            "lo",
            "hi",
        ],
    ).to_csv(out / "clinical_correlations.csv", index=False)
    pd.DataFrame(
        influence,
        columns=["population", "omissions", "whole_higher", "min_difference", "max_difference"],
    ).to_csv(out / "clinical_influence.csv", index=False)


def run(supplement, out):
    expected = json.loads(CONFIG.read_text(encoding="utf-8"))["supplement_members"]
    with ZipFile(supplement) as archive:
        tables = {}
        for name, digest in expected.items():
            data = archive.read(name)
            if hashlib.sha256(data).hexdigest() != digest:
                raise ValueError(f"Supplementary measurement file differs from the revision: {name}")
            tables[name] = pd.read_csv(io.BytesIO(data))
    atlas = tables["analysis_units/atlas_rna.csv"].assign(z=lambda x: fisher(x.rho))
    groups = atlas.groupby(["target", "model"])
    estimates = np.tanh(
        atlas.groupby(["target", "model", "study"]).z.mean().groupby(["target", "model"]).mean()
    )
    pd.DataFrame(
        dict(patients=groups.size(), studies=groups.study.nunique(), estimate=estimates)
    ).to_csv(out / "atlas_rna.csv")
    folds = (
        tables["analysis_units/heldout.csv"]
        .groupby(["study", "model"])
        .r2.mean()
        .groupby("model")
        .mean()
    )
    rows = [(model, "held_out_R2", value) for model, value in folds.items()]
    for model, quantity in (
        ("M1_F", "FOLR2_programme_added"),
        ("M1_I", "inflammatory_programme_added"),
        ("M2", "both_programmes_added"),
    ):
        rows.append((quantity, "paired_delta_R2", folds[model] - folds["M1"]))
    pd.DataFrame(rows, columns=["quantity", "metric", "estimate"]).to_csv(
        out / "heldout_HLAII.csv", index=False
    )
    spatial = tables["analysis_units/spatial.csv"]
    contrasts = []
    for name, group in spatial.groupby("analysis"):
        values = group.groupby("person").pp.mean().to_numpy()
        draws = np.random.default_rng(42).integers(len(values), size=(20_000, len(values)))
        low, high = np.quantile(values[draws].mean(axis=1), [0.025, 0.975])
        p = exact_signflip_mean(values) if name == "overlap_after" else np.nan
        contrasts.append((name, len(values), len(group), values.mean(), low, high, p))
    pd.DataFrame(
        contrasts,
        columns=[
            "analysis",
            "patients",
            "regions_or_cores",
            "estimate_pp",
            "lo",
            "hi",
            "patient_signflip_p",
        ],
    ).to_csv(out / "frozen_neighbourhood.csv", index=False)
    state_estimates(
        tables["results/independent_state_patients.csv"],
        tables["sources/GSE302903_metadata_reconciliation.csv"],
        out,
    )
    clinical_estimates(tables["analysis_units/treatment.csv"], out)
