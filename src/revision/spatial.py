"""Patient-held-out macrophage classification and spatial neighbourhood contrasts."""

from tempfile import TemporaryDirectory
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from src.protein.definitions import (
    EPI_ANCHORS,
    SEED_CLASSIFIER,
    TARGETS,
    anchor_class,
    balanced_training_indices,
    normalize_region,
    stable_seed,
    target_excluded_robust_scale,
)

T_LABELS = ("CD4T", "CD8T", "Treg")
SIGNALS = ("T", "CD3", "CD3_labelled_T_contribution", "CD3_other_contribution")


def reconstruct(directory):
    import anndata as ad
    data = ad.read_h5ad(directory / "CODEX_AnnData_combined_expression_and_metadata.h5ad")
    colon = data.obs["sample"].astype(str).eq("Colon").to_numpy()
    obs = data.obs.loc[colon].reset_index(drop=True)
    expression = np.asarray(data.X[colon], dtype=np.float64)
    markers = list(data.var_names)
    meta = pd.read_csv(directory / "tissue_region_meta_data_CODEX_spatial_MAC_Map.csv")
    meta = meta[meta.tissue.str.lower().eq("colon")].copy()
    meta.index = meta.reg.map(normalize_region)
    obs["region"] = obs.region_num.map(normalize_region).astype(str)
    obs["patient_id"] = obs.region.map(meta.patient_number.astype("Int64").astype(str))
    if obs.patient_id.isna().any():
        raise ValueError("A colon region lacks a patient mapping")
    tumour = obs.region.map(meta["type"]).str.upper().isin(["CT", "IF"])
    regions = obs.region.to_numpy(str)
    background = [m for m in markers if m not in TARGETS]
    scaled, _ = target_excluded_robust_scale(
        expression[:, [markers.index(m) for m in background]], regions, background
    )
    anchors = obs.cell_type.astype(str).map(anchor_class)
    labels = anchors.fillna("").to_numpy(str)
    training = balanced_training_indices(
        regions,
        labels,
        anchors.notna().to_numpy(),
        stable_seed("full_target_excluded", SEED_CLASSIFIER),
    )
    selected = np.zeros(len(obs), dtype=bool)
    for patient in sorted(obs.patient_id.unique()):
        held = obs.patient_id.eq(patient).to_numpy()
        train = training[~held[training]]
        model = make_pipeline(
            StandardScaler(),
            LogisticRegression(
                C=1.0,
                solver="lbfgs",
                max_iter=1000,
                class_weight="balanced",
                random_state=SEED_CLASSIFIER,
            ),
        )
        model.fit(scaled[train], labels[train])
        probabilities = model.predict_proba(scaled[held])
        selected[held] = (model.classes_[probabilities.argmax(axis=1)] == "Macrophage") & (
            probabilities.max(axis=1) >= 0.70
        )
    obs["patient_crossfit"] = selected
    for marker in ("HLADR", "CD3"):
        obs[marker] = expression[:, markers.index(marker)]
    return obs.loc[
        tumour, ["patient_id", "region", "x", "y", "cell_type", "patient_crossfit", "HLADR", "CD3"]
    ]


def nearest(tree, xy, query_size, count):
    indices = tree.query(xy, k=query_size)[1]
    return np.stack([row[row != i][:count] for i, row in enumerate(indices)])


def grid_strata(xy, angle, distance_bins):
    theta = np.deg2rad(angle)
    rotated = xy @ np.array([[np.cos(theta), -np.sin(theta)], [np.sin(theta), np.cos(theta)]])
    spans = np.ptp(rotated, axis=0)
    scaled = (rotated - rotated.min(axis=0)) / np.where(spans, spans, 1.0)
    grid = np.minimum(3, (scaled * 4).astype(int))
    return (grid[:, 0] * 4 + grid[:, 1]) * 3 + distance_bins


def disjoint(candidates, neighbours, seed):
    used = np.zeros(len(neighbours), dtype=bool)
    keep = []
    for center in np.random.default_rng(seed).permutation(candidates):
        adjacent = neighbours[center]
        if used[center] or used[adjacent].any():
            continue
        used[center] = True
        used[adjacent] = True
        keep.append(center)
    return np.asarray(keep, dtype=int)


def condition(selected, strata, upper, signals, minimum):
    weights, differences, support = [], [], []
    for label in np.unique(strata[selected]):
        group = selected[strata[selected] == label]
        high, low = group[upper[group]], group[~upper[group]]
        if min(len(high), len(low)) < minimum:
            continue
        weights.append(2 * len(high) * len(low) / (len(high) + len(low)))
        differences.append(signals[high].mean(axis=0) - signals[low].mean(axis=0))
        support.append(group)
    if support:
        return np.average(differences, weights=weights, axis=0), np.concatenate(support)
    return None, None


def patient_interval(frame, column, scale=1.0):
    values = frame.groupby("patient")[column].mean().to_numpy() * scale
    draw = np.random.default_rng(42).integers(len(values), size=(20_000, len(values)))
    lo, hi = np.quantile(values[draw].mean(axis=1), [0.025, 0.975])
    return len(values), frame.region.nunique(), values.mean(), lo, hi


def contrast_rows(cells):
    primary, geometry = [], []
    for (patient, region), block in cells.groupby(["patient_id", "region"]):
        xy = block[["x", "y"]].to_numpy()
        selected = block.patient_crossfit.to_numpy(bool)
        if selected.sum() < 50:
            continue
        hla = block.HLADR.to_numpy()
        low, high = np.quantile(hla[selected], [0.25, 0.75])
        upper = selected & (hla >= high) & (hla > low)
        lower = selected & (hla <= low) & (hla < high)
        if min(upper.sum(), lower.sum()) < 10:
            continue
        candidates = np.flatnonzero(upper | lower)
        tree = cKDTree(xy)
        # Use the original query sizes to break equal distances consistently.
        nearest20 = nearest(tree, xy, 32, 20)
        nearest40 = nearest(tree, xy, 64, 40)
        t_cells = block.cell_type.isin(T_LABELS).to_numpy()
        t_fraction = t_cells[nearest20].mean(axis=1)
        original = 100 * (t_fraction[upper].mean() - t_fraction[lower].mean())
        primary.append((patient, region, "original", len(candidates), original))
        epithelium = block.cell_type.isin(EPI_ANCHORS).to_numpy()
        if not epithelium.any():
            continue
        distance = cKDTree(xy[epithelium]).query(xy)[0]
        bins = np.searchsorted(np.quantile(distance[selected], [1 / 3, 2 / 3]), distance, side="right")
        cd3 = rankdata(block.CD3.to_numpy()) / (len(block) + 1)
        for k, neighbours in [(10, nearest20[:, :10]), (20, nearest20), (40, nearest40)]:
            t, cd3_rank = t_cells[neighbours], cd3[neighbours]
            signals = np.column_stack(
                [t.mean(1), cd3_rank.mean(1), (cd3_rank * t).mean(1), (cd3_rank * ~t).mean(1)]
            )
            for angle in (0, 30, 60):
                strata = grid_strata(xy, angle, bins)
                seeds = range(-1, 32) if (k, angle) == (20, 0) else [-1]
                for seed in seeds:
                    keep = candidates if seed == -1 else disjoint(candidates, neighbours, seed)
                    effect, support = condition(keep, strata, upper, signals, 3 if seed == -1 else 1)
                    if effect is None:
                        continue
                    geometry.append((patient, region, k, angle, seed, len(keep), *effect))
                    if (k, angle, seed) == (20, 0, -1):
                        raw = 100 * (
                            t_fraction[support[upper[support]]].mean()
                            - t_fraction[support[lower[support]]].mean()
                        )
                        adjusted = 100 * effect[0]
                        for name, value in (
                            ("supported_unadjusted", raw),
                            ("supported_conditioned", adjusted),
                            ("conditioned_minus_unadjusted", adjusted - raw),
                        ):
                            primary.append((patient, region, name, len(support), value))
    return (
        pd.DataFrame(primary, columns=["patient", "region", "contrast", "cells", "pp"]),
        pd.DataFrame(
            geometry, columns=["patient", "region", "k", "angle", "rep", "candidate_cells", *SIGNALS]
        ),
    )


def run(inputs, out):
    # The released analyses loaded centroids from a text table before resolving distance ties.
    with TemporaryDirectory(dir=out) as tmp:
        path = Path(tmp) / "colon_cells.tsv"
        reconstruct(inputs).to_csv(path, sep="\t", index=False)
        cells = pd.read_csv(path, sep="\t")
    primary, geometry = contrast_rows(cells)
    main = []
    for name, frame in primary.groupby("contrast", sort=False):
        n, regions, mean, lo, hi = patient_interval(frame, "pp")
        main.append((name, n, regions, frame.cells.sum(), mean, lo, hi))
    pd.DataFrame(
        main,
        columns=[
            "contrast",
            "patients",
            "regions",
            "quartile_cells",
            "estimate_pp",
            "ci_low",
            "ci_high",
        ],
    ).to_csv(out / "primary_neighbourhood_contrasts.csv", index=False)
    geometry.to_csv(out / "spatial_scale_region.csv", index=False)
    rows = []
    for key, frame in geometry.groupby(["k", "angle", "rep"]):
        for signal in SIGNALS:
            rows.append((*key, signal, *patient_interval(frame, signal, 100)))
    pd.DataFrame(
        rows, columns=["k", "angle", "rep", "metric", "patients", "regions", "estimate", "lo", "hi"]
    ).to_csv(out / "spatial_scale_summary.csv", index=False)
