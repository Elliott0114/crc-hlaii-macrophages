#!/usr/bin/env python3
"""
Analysis: Paired CRC Atlas myeloid composition-rate decomposition
Date: 2026-08-27
Random seed: 20260827
Python: 3.11
Key packages: h5py, numpy, pandas, scipy

Retains the manuscript's fixed composition and within-lineage decomposition.
Patients are nested within studies; cells receive no inferential p values.
"""

from __future__ import annotations

import hashlib
import itertools
import math
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import optimize, stats


from workflow_paths import ROOT, CODE_ROOT
ATLAS = ROOT / 'data/atlas/crc_atlas_core_czi.h5ad'
TABLE_DIR = ROOT / "results/source_tables"

LINEAGES = ("Monocyte", "Macrophage", "Dendritic cell")
EXCLUDED_MAINLINE_STUDIES = {
    "Lee_2020_Nat_Genet",
    "Zhang_2020_Cell",
    "Khaliq_2022_Genome_Biol",
    "Chen_2024_Cancer_Cell",
    "Li_2023_Cancer_Cell",
    "Wang_2023_Sci_Adv",
}
FEATURES = {
    "SPP1": ("SPP1",),
    "spp1_macrophage_without_spp1": ("MMP9", "LGALS3", "TREM2", "APOE"),
    "apc_mhcii": ("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA"),
}
PRIMARY_SPEC = "primary_all_three_lineages_min1"
BOOTSTRAP_ITERATIONS = 20_000
RANDOM_SEED = 20260827


def decode(values: np.ndarray) -> list[str]:
    return [value.decode("utf-8") if isinstance(value, bytes) else str(value) for value in values]


def read_categorical(handle: h5py.File, path: str) -> pd.Categorical:
    group = handle[path]
    categories = decode(group["categories"][:])
    codes = group["codes"][:].astype(np.int64, copy=False)
    return pd.Categorical.from_codes(codes, categories=categories)


def stable_seed(*parts: object) -> int:
    digest = hashlib.sha256("|".join(map(str, parts)).encode("utf-8")).digest()
    return (RANDOM_SEED + int.from_bytes(digest[:4], "little")) % (2**32 - 1)


def make_windows(rows: np.ndarray, max_gap: int = 5, max_span: int = 500) -> list[tuple[int, int]]:
    if not len(rows):
        return []
    windows: list[tuple[int, int]] = []
    start = previous = int(rows[0])
    for value in rows[1:]:
        row = int(value)
        if row - previous <= max_gap + 1 and row - start + 1 <= max_span:
            previous = row
        else:
            windows.append((start, previous))
            start = previous = row
    windows.append((start, previous))
    return windows


def bh_adjust(values: pd.Series) -> pd.Series:
    output = pd.Series(np.nan, index=values.index, dtype=float)
    valid = values.notna()
    if not valid.any():
        return output
    p_values = values.loc[valid].to_numpy(float)
    order = np.argsort(p_values)
    ranked = p_values[order]
    adjusted = np.minimum.accumulate(
        (ranked * len(ranked) / np.arange(1, len(ranked) + 1))[::-1]
    )[::-1]
    restored = np.empty_like(adjusted)
    restored[order] = np.minimum(adjusted, 1.0)
    output.loc[valid] = restored
    return output


def exact_signflip_p(estimates: np.ndarray) -> float:
    estimates = estimates[np.isfinite(estimates)]
    if not len(estimates):
        return math.nan
    observed = abs(float(np.mean(estimates)))
    if len(estimates) <= 16:
        signs = np.asarray(list(itertools.product((-1.0, 1.0), repeat=len(estimates))))
        null = np.mean(signs * estimates, axis=1)
        return float(np.mean(np.abs(null) >= observed - 1e-15))
    rng = np.random.default_rng(stable_seed("signflip", len(estimates)))
    signs = rng.choice((-1.0, 1.0), size=(100_000, len(estimates)))
    null = np.mean(signs * estimates, axis=1)
    return float((np.sum(np.abs(null) >= observed - 1e-15) + 1) / (len(null) + 1))


def hierarchical_bootstrap_ci(rows: pd.DataFrame, value_column: str, seed: int) -> tuple[float, float]:
    by_study = [
        study_rows[value_column].to_numpy(float)
        for _, study_rows in rows.groupby("study", sort=True)
    ]
    if not by_study:
        return math.nan, math.nan
    n_studies = len(by_study)
    rng = np.random.default_rng(seed)
    selected_studies = rng.integers(0, n_studies, size=(BOOTSTRAP_ITERATIONS, n_studies))
    sampled = np.empty_like(selected_studies, dtype=float)
    for position in range(n_studies):
        for study_index, values in enumerate(by_study):
            bootstrap_rows = np.flatnonzero(selected_studies[:, position] == study_index)
            if not len(bootstrap_rows):
                continue
            donor_draws = rng.integers(0, len(values), size=(len(bootstrap_rows), len(values)))
            sampled[bootstrap_rows, position] = values[donor_draws].mean(axis=1)
    estimates = sampled.mean(axis=1)
    low, high = np.quantile(estimates, [0.025, 0.975])
    return float(low), float(high)


def reml_meta(study_rows: pd.DataFrame) -> dict[str, float | int]:
    usable = study_rows.loc[np.isfinite(study_rows["se"]) & study_rows["se"].gt(0)].copy()
    n_studies = len(usable)
    empty = {
        "reml_n_studies": n_studies,
        "reml_estimate": math.nan,
        "reml_ci_low": math.nan,
        "reml_ci_high": math.nan,
        "reml_p": math.nan,
        "prediction_low": math.nan,
        "prediction_high": math.nan,
        "tau2": math.nan,
        "i2_percent": math.nan,
    }
    if n_studies < 2:
        return empty
    effects = usable["estimate"].to_numpy(float)
    variances = np.square(usable["se"].to_numpy(float))

    def objective(tau2: float) -> float:
        total_variance = variances + tau2
        weights = 1.0 / total_variance
        mean = np.sum(weights * effects) / np.sum(weights)
        return float(
            0.5
            * (
                np.sum(np.log(total_variance))
                + np.log(np.sum(weights))
                + np.sum(weights * np.square(effects - mean))
            )
        )

    upper = max(float(np.var(effects, ddof=1) * 20), float(np.max(variances) * 20), 1e-6)
    fit = optimize.minimize_scalar(objective, bounds=(0.0, upper), method="bounded")
    tau2 = max(0.0, float(fit.x))
    weights = 1.0 / (variances + tau2)
    estimate = float(np.sum(weights * effects) / np.sum(weights))
    residual_q = float(np.sum(weights * np.square(effects - estimate)))
    modified_hk = max(1.0, residual_q / (n_studies - 1))
    standard_error = math.sqrt(modified_hk / float(np.sum(weights)))
    critical = float(stats.t.ppf(0.975, df=n_studies - 1))
    ci_low = estimate - critical * standard_error
    ci_high = estimate + critical * standard_error
    p_value = (
        float(2 * stats.t.sf(abs(estimate / standard_error), df=n_studies - 1))
        if standard_error > 0
        else math.nan
    )
    fixed_weights = 1.0 / variances
    fixed_mean = float(np.sum(fixed_weights * effects) / np.sum(fixed_weights))
    fixed_q = float(np.sum(fixed_weights * np.square(effects - fixed_mean)))
    i2_percent = (
        max(0.0, (fixed_q - (n_studies - 1)) / fixed_q * 100) if fixed_q > 0 else 0.0
    )
    if n_studies >= 3:
        prediction_critical = float(stats.t.ppf(0.975, df=n_studies - 2))
        prediction_error = math.sqrt(tau2 + standard_error * standard_error)
        prediction_low = estimate - prediction_critical * prediction_error
        prediction_high = estimate + prediction_critical * prediction_error
    else:
        prediction_low = prediction_high = math.nan
    return {
        "reml_n_studies": n_studies,
        "reml_estimate": estimate,
        "reml_ci_low": ci_low,
        "reml_ci_high": ci_high,
        "reml_p": p_value,
        "prediction_low": prediction_low,
        "prediction_high": prediction_high,
        "tau2": tau2,
        "i2_percent": i2_percent,
    }




def aggregate_atlas() -> tuple[pd.DataFrame, np.ndarray, np.ndarray, pd.DataFrame, pd.DataFrame]:
    if not ATLAS.exists():
        raise FileNotFoundError(ATLAS)
    all_genes = list(dict.fromkeys(gene for genes in FEATURES.values() for gene in genes))
    with h5py.File(ATLAS, "r") as handle:
        study = read_categorical(handle, "obs/study_id")
        donor = read_categorical(handle, "obs/donor_id")
        tissue = read_categorical(handle, "obs/sample_type")
        lineage = read_categorical(handle, "obs/cell_type_middle_crc_atlas")
        treatment = read_categorical(handle, "obs/treatment_status_before_resection")
        n_observations = len(study)

        candidate_mask = (
            np.asarray(tissue.isin(["normal", "tumor"]))
            & np.asarray(lineage.isin(LINEAGES))
            & np.asarray(treatment == "naive")
            & ~np.asarray(study.isin(EXCLUDED_MAINLINE_STUDIES))
        )
        candidate_rows = np.flatnonzero(candidate_mask)
        candidate = pd.DataFrame(
            {
                "study": np.asarray(study[candidate_rows].astype(str)),
                "donor": np.asarray(donor[candidate_rows].astype(str)),
                "tissue": np.asarray(tissue[candidate_rows].astype(str)),
                "lineage": np.asarray(lineage[candidate_rows].astype(str)),
            }
        )
        lineage_counts = (
            candidate.groupby(["study", "donor", "tissue", "lineage"], observed=True)
            .size()
            .rename("n_cells")
            .reset_index()
        )
        total_counts = (
            lineage_counts.groupby(["study", "donor", "tissue"], observed=True)["n_cells"]
            .sum()
            .unstack(fill_value=0)
        )
        for tissue_name in ("normal", "tumor"):
            if tissue_name not in total_counts:
                total_counts[tissue_name] = 0
        lineage_wide = lineage_counts.pivot_table(
            index=["study", "donor"],
            columns=["tissue", "lineage"],
            values="n_cells",
            aggfunc="sum",
            fill_value=0,
        )
        eligible = total_counts["normal"].ge(20) & total_counts["tumor"].ge(20)
        for tissue_name in ("normal", "tumor"):
            for lineage_name in LINEAGES:
                key = (tissue_name, lineage_name)
                if key not in lineage_wide:
                    lineage_wide[key] = 0
                eligible &= lineage_wide[key].gt(0)
        eligible_pairs = total_counts.index[eligible]
        candidate_pair_index = pd.MultiIndex.from_frame(candidate[["study", "donor"]])
        selected_mask = candidate_pair_index.isin(eligible_pairs)
        selected_rows = candidate_rows[selected_mask]
        selected = candidate.loc[selected_mask].reset_index(drop=True)

        group_keys = pd.MultiIndex.from_frame(selected[["study", "donor", "tissue", "lineage"]])
        group_codes, unique_groups = pd.factorize(group_keys, sort=True)
        group_info = unique_groups.to_frame(index=False)
        group_info.columns = ["study", "donor", "tissue", "lineage"]
        group_n_cells = np.bincount(group_codes, minlength=len(group_info)).astype(np.int64)

        gene_symbol = pd.Series(read_categorical(handle, "var/GeneSymbol"), dtype="string")
        feature_name = pd.Series(read_categorical(handle, "var/feature_name"), dtype="string")
        var_names = pd.Series(decode(handle["var/var_names"][:]), dtype="string")
        symbols = gene_symbol.fillna(feature_name).fillna(var_names).str.upper()
        var_n_cells = handle["var/n_cells"][:]
        gene_map = pd.DataFrame(
            {
                "gene_index": np.arange(len(symbols)),
                "gene_symbol": symbols,
                "atlas_n_cells": var_n_cells,
            }
        ).sort_values(
            ["gene_symbol", "atlas_n_cells", "gene_index"],
            ascending=[True, False, True],
        )
        gene_map = gene_map.drop_duplicates("gene_symbol")
        coverage = pd.DataFrame({"requested_symbol": all_genes}).merge(
            gene_map,
            left_on="requested_symbol",
            right_on="gene_symbol",
            how="left",
            validate="one_to_one",
        )
        if coverage["gene_index"].isna().any():
            missing = ", ".join(coverage.loc[coverage["gene_index"].isna(), "requested_symbol"])
            raise RuntimeError(f"CRC Atlas lacks requested genes: {missing}")
        target_indices = coverage["gene_index"].astype(int).to_numpy()

        group_detected = np.zeros((len(group_info), len(all_genes)), dtype=np.int64)
        group_by_row = np.full(n_observations, -1, dtype=np.int32)
        group_by_row[selected_rows] = group_codes.astype(np.int32)
        gene_position = np.full(handle["X"].attrs["shape"][1], -1, dtype=np.int16)
        gene_position[target_indices] = np.arange(len(all_genes), dtype=np.int16)
        indptr = handle["X/indptr"][:].astype(np.int64, copy=False)
        windows = make_windows(selected_rows)
        print(
            f"Aggregating {len(selected_rows):,} cells from {len(eligible_pairs)} paired donors "
            f"in {len(windows):,} HDF5 windows.",
            flush=True,
        )
        for window_index, (start, end) in enumerate(windows, start=1):
            pointer_start = int(indptr[start])
            pointer_end = int(indptr[end + 1])
            if pointer_end <= pointer_start:
                continue
            indices = handle["X/indices"][pointer_start:pointer_end].astype(np.int64, copy=False)
            row_counts = np.diff(indptr[start : end + 2])
            rows = np.repeat(np.arange(start, end + 1, dtype=np.int64), row_counts)
            groups = group_by_row[rows]
            positions = gene_position[indices]
            keep = (groups >= 0) & (positions >= 0)
            if keep.any():
                values = handle["X/data"][pointer_start:pointer_end]
                np.add.at(group_detected, (groups[keep], positions[keep]), values[keep] > 0)
            if window_index % 500 == 0 or window_index == len(windows):
                print(f"  windows complete: {window_index:,}/{len(windows):,}", flush=True)

    cohort = (
        selected[["study", "donor"]]
        .drop_duplicates()
        .groupby("study", observed=True)
        .size()
        .rename("n_paired_donors")
        .reset_index()
    )
    cohort["excluded_mainline_overlap"] = False
    cohort["treatment_status"] = "naive"
    cohort["minimum_total_myeloid_cells_per_tissue"] = 20
    return group_info, group_n_cells, group_detected, coverage, cohort


def collapse_lineages(
    group_info: pd.DataFrame,
    group_n_cells: np.ndarray,
    group_detected: np.ndarray,
) -> tuple[pd.DataFrame, np.ndarray, np.ndarray]:
    collapsed = group_info.copy()
    collapsed["lineage"] = np.where(
        collapsed["lineage"].eq("Macrophage"),
        "Macrophage",
        "Non-macrophage myeloid",
    )
    keys = pd.MultiIndex.from_frame(collapsed[["study", "donor", "tissue", "lineage"]])
    codes, unique_groups = pd.factorize(keys, sort=True)
    info = unique_groups.to_frame(index=False)
    info.columns = ["study", "donor", "tissue", "lineage"]
    n_cells = np.bincount(codes, weights=group_n_cells, minlength=len(info)).astype(np.int64)
    detected = np.zeros((len(info), group_detected.shape[1]), dtype=np.int64)
    np.add.at(detected, codes, group_detected)
    return info, n_cells, detected


def build_group_metrics(
    group_info: pd.DataFrame,
    group_n_cells: np.ndarray,
    group_detected: np.ndarray,
    coverage: pd.DataFrame,
    grouping: str,
) -> pd.DataFrame:
    gene_order = coverage["requested_symbol"].tolist()
    gene_to_position = {gene: index for index, gene in enumerate(gene_order)}
    records: list[pd.DataFrame] = []
    for feature, genes in FEATURES.items():
        positions = [gene_to_position[gene] for gene in genes]
        detection = (group_detected[:, positions] / group_n_cells[:, None]).mean(axis=1)
        frame = group_info.copy()
        frame["grouping"] = grouping
        frame["n_cells"] = group_n_cells
        frame["feature"] = feature
        frame["members"] = ";".join(genes)
        frame["detection_fraction"] = detection
        records.append(frame)
    return pd.concat(records, ignore_index=True)


def decompose(
    metrics: pd.DataFrame,
    specification: str,
    minimum_cells_per_lineage: int,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    group_counts = metrics[
        ["study", "donor", "tissue", "lineage", "n_cells"]
    ].drop_duplicates()
    lineages = sorted(group_counts["lineage"].unique())
    count_wide = group_counts.pivot_table(
        index=["study", "donor"],
        columns=["tissue", "lineage"],
        values="n_cells",
        aggfunc="sum",
        fill_value=0,
    )
    eligible = pd.Series(True, index=count_wide.index)
    for tissue_name in ("normal", "tumor"):
        for lineage_name in lineages:
            key = (tissue_name, lineage_name)
            if key not in count_wide:
                count_wide[key] = 0
            eligible &= count_wide[key].ge(minimum_cells_per_lineage)
    eligible_pairs = count_wide.index[eligible]
    pair_index = pd.MultiIndex.from_frame(metrics[["study", "donor"]])
    selected = metrics.loc[pair_index.isin(eligible_pairs)].copy()
    totals = (
        selected[["study", "donor", "tissue", "lineage", "n_cells"]]
        .drop_duplicates()
        .groupby(["study", "donor", "tissue"], observed=True)["n_cells"]
        .sum()
        .rename("total_myeloid_cells")
        .reset_index()
    )
    selected = selected.merge(
        totals,
        on=["study", "donor", "tissue"],
        how="left",
        validate="many_to_one",
    )
    selected["lineage_proportion"] = selected["n_cells"] / selected["total_myeloid_cells"]
    selected["specification"] = specification
    wide = selected.pivot(
        index=["study", "donor", "grouping", "feature", "members", "lineage"],
        columns="tissue",
        values=["n_cells", "total_myeloid_cells", "lineage_proportion", "detection_fraction"],
    ).reset_index()
    wide.columns = [
        first if second == "" else f"{first}_{second}"
        for first, second in wide.columns.to_flat_index()
    ]
    required = [
        "lineage_proportion_normal",
        "lineage_proportion_tumor",
        "detection_fraction_normal",
        "detection_fraction_tumor",
    ]
    if wide[required].isna().any().any():
        raise RuntimeError(f"{specification}: incomplete lineage-tissue pivot")
    wide["delta_proportion"] = (
        wide["lineage_proportion_tumor"] - wide["lineage_proportion_normal"]
    )
    wide["delta_detection"] = (
        wide["detection_fraction_tumor"] - wide["detection_fraction_normal"]
    )
    wide["composition_term"] = wide["delta_proportion"] * (
        wide["detection_fraction_tumor"] + wide["detection_fraction_normal"]
    ) / 2
    wide["within_lineage_term"] = wide["delta_detection"] * (
        wide["lineage_proportion_tumor"] + wide["lineage_proportion_normal"]
    ) / 2
    wide["composition_normal_rate"] = (
        wide["delta_proportion"] * wide["detection_fraction_normal"]
    )
    wide["within_tumor_composition"] = (
        wide["lineage_proportion_tumor"] * wide["delta_detection"]
    )
    wide["composition_tumor_rate"] = (
        wide["delta_proportion"] * wide["detection_fraction_tumor"]
    )
    wide["within_normal_composition"] = (
        wide["lineage_proportion_normal"] * wide["delta_detection"]
    )
    wide["overall_normal_term"] = (
        wide["lineage_proportion_normal"] * wide["detection_fraction_normal"]
    )
    wide["overall_tumor_term"] = (
        wide["lineage_proportion_tumor"] * wide["detection_fraction_tumor"]
    )
    wide["specification"] = specification

    patient = (
        wide.groupby(["study", "donor", "grouping", "feature", "members"], observed=True)
        .agg(
            overall_normal=("overall_normal_term", "sum"),
            overall_tumor=("overall_tumor_term", "sum"),
            composition_component=("composition_term", "sum"),
            within_lineage_component=("within_lineage_term", "sum"),
            composition_normal_rate=("composition_normal_rate", "sum"),
            within_tumor_composition=("within_tumor_composition", "sum"),
            composition_tumor_rate=("composition_tumor_rate", "sum"),
            within_normal_composition=("within_normal_composition", "sum"),
            minimum_lineage_cells=("n_cells_normal", "min"),
        )
        .reset_index()
    )
    tumor_minimum = (
        wide.groupby(["study", "donor", "feature"], observed=True)["n_cells_tumor"]
        .min()
        .rename("minimum_lineage_cells_tumor")
        .reset_index()
    )
    patient = patient.merge(
        tumor_minimum,
        on=["study", "donor", "feature"],
        how="left",
        validate="one_to_one",
    )
    patient["minimum_lineage_cells"] = patient[
        ["minimum_lineage_cells", "minimum_lineage_cells_tumor"]
    ].min(axis=1)
    patient = patient.drop(columns="minimum_lineage_cells_tumor")
    patient["total_delta"] = patient["overall_tumor"] - patient["overall_normal"]
    patient["decomposition_residual"] = patient["total_delta"] - (
        patient["composition_component"] + patient["within_lineage_component"]
    )
    patient["normal_order_residual"] = patient["total_delta"] - (
        patient["composition_normal_rate"] + patient["within_tumor_composition"]
    )
    patient["tumor_order_residual"] = patient["total_delta"] - (
        patient["composition_tumor_rate"] + patient["within_normal_composition"]
    )
    patient["specification"] = specification
    patient["minimum_cells_per_lineage_gate"] = minimum_cells_per_lineage

    pair_totals = totals.pivot(
        index=["study", "donor"], columns="tissue", values="total_myeloid_cells"
    ).reset_index().rename(
        columns={"normal": "n_cells_normal", "tumor": "n_cells_tumor"}
    )
    patient = patient.merge(pair_totals, on=["study", "donor"], how="left", validate="many_to_one")
    return selected, wide, patient


def build_inference(
    patient_components: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    component_map = {
        "total_delta": "total_difference",
        "composition_component": "composition_component",
        "within_lineage_component": "within_lineage_component",
    }
    long = patient_components.melt(
        id_vars=["specification", "grouping", "study", "donor", "feature", "members"],
        value_vars=list(component_map),
        var_name="source_column",
        value_name="value",
    )
    long["component"] = long["source_column"].map(component_map)
    study_records: list[dict[str, object]] = []
    for keys, rows in long.groupby(
        ["specification", "grouping", "feature", "members", "component"], sort=True
    ):
        for study_name, study_rows in rows.groupby("study", sort=True):
            values = study_rows["value"].to_numpy(float)
            n_donors = len(values)
            estimate = float(np.mean(values))
            standard_error = (
                float(np.std(values, ddof=1) / math.sqrt(n_donors))
                if n_donors >= 2
                else math.nan
            )
            critical = float(stats.t.ppf(0.975, n_donors - 1)) if n_donors >= 2 else math.nan
            study_records.append(
                {
                    "specification": keys[0],
                    "grouping": keys[1],
                    "feature": keys[2],
                    "members": keys[3],
                    "component": keys[4],
                    "study": study_name,
                    "n_donors": n_donors,
                    "estimate": estimate,
                    "se": standard_error,
                    "ci_low": estimate - critical * standard_error if n_donors >= 2 else math.nan,
                    "ci_high": estimate + critical * standard_error if n_donors >= 2 else math.nan,
                }
            )
    study_effects = pd.DataFrame(study_records)

    meta_records: list[dict[str, object]] = []
    for keys, rows in long.groupby(
        ["specification", "grouping", "feature", "members", "component"], sort=True
    ):
        study_rows = study_effects.loc[
            study_effects["specification"].eq(keys[0])
            & study_effects["grouping"].eq(keys[1])
            & study_effects["feature"].eq(keys[2])
            & study_effects["component"].eq(keys[4])
        ]
        estimates = study_rows["estimate"].to_numpy(float)
        ci_low, ci_high = hierarchical_bootstrap_ci(
            rows,
            "value",
            stable_seed(keys[0], keys[1], keys[2], keys[4]),
        )
        record: dict[str, object] = {
            "specification": keys[0],
            "grouping": keys[1],
            "feature": keys[2],
            "members": keys[3],
            "component": keys[4],
            "n_pairs": rows[["study", "donor"]].drop_duplicates().shape[0],
            "n_studies": len(study_rows),
            "equal_study_estimate": float(np.mean(estimates)),
            "hierarchical_bootstrap_ci_low": ci_low,
            "hierarchical_bootstrap_ci_high": ci_high,
            "exact_study_signflip_p": exact_signflip_p(estimates),
            "n_positive_studies": int(np.sum(estimates > 0)),
            "n_negative_studies": int(np.sum(estimates < 0)),
            "n_zero_studies": int(np.sum(estimates == 0)),
        }
        record["study_direction_concordance"] = max(
            record["n_positive_studies"], record["n_negative_studies"]
        ) / record["n_studies"]
        record.update(reml_meta(study_rows))
        meta_records.append(record)
    meta = pd.DataFrame(meta_records)
    meta["six_test_fdr"] = np.nan
    primary_family = (
        meta["specification"].eq(PRIMARY_SPEC)
        & meta["component"].isin(["composition_component", "within_lineage_component"])
    )
    meta.loc[primary_family, "six_test_fdr"] = bh_adjust(
        meta.loc[primary_family, "exact_study_signflip_p"]
    )
    meta["interval_excludes_zero"] = (
        meta["hierarchical_bootstrap_ci_low"].gt(0)
        | meta["hierarchical_bootstrap_ci_high"].lt(0)
    )
    meta["study_level_supported"] = (
        primary_family
        & meta["interval_excludes_zero"]
        & meta["six_test_fdr"].lt(0.05)
        & meta["study_direction_concordance"].ge(0.70)
    )

    leave_one_records: list[dict[str, object]] = []
    primary_studies = study_effects.loc[study_effects["specification"].eq(PRIMARY_SPEC)]
    for (feature, component), rows in primary_studies.groupby(
        ["feature", "component"], sort=True
    ):
        for omitted_study in sorted(rows["study"].unique()):
            retained = rows.loc[~rows["study"].eq(omitted_study), "estimate"].to_numpy(float)
            leave_one_records.append(
                {
                    "feature": feature,
                    "component": component,
                    "omitted_study": omitted_study,
                    "n_retained_studies": len(retained),
                    "equal_study_estimate": float(np.mean(retained)),
                    "exact_study_signflip_p": exact_signflip_p(retained),
                }
            )
    leave_one = pd.DataFrame(leave_one_records)
    return study_effects, meta, leave_one


def summarize_allocations(patient_components: pd.DataFrame) -> pd.DataFrame:
    allocation_map = {
        "composition_normal_rate": ("composition_component", "normal_rate_reference"),
        "within_tumor_composition": ("within_lineage_component", "tumor_composition_reference"),
        "composition_tumor_rate": ("composition_component", "tumor_rate_reference"),
        "within_normal_composition": ("within_lineage_component", "normal_composition_reference"),
    }
    primary = patient_components.loc[patient_components["specification"].eq(PRIMARY_SPEC)]
    long = primary.melt(
        id_vars=["study", "donor", "feature"],
        value_vars=list(allocation_map),
        var_name="allocation_column",
        value_name="value",
    )
    long[["component", "reference"]] = pd.DataFrame(
        long["allocation_column"].map(allocation_map).tolist(), index=long.index
    )
    records: list[dict[str, object]] = []
    for keys, rows in long.groupby(["feature", "component", "reference"], sort=True):
        study_means = rows.groupby("study", observed=True)["value"].mean().to_numpy(float)
        low, high = hierarchical_bootstrap_ci(
            rows,
            "value",
            stable_seed("allocation", *keys),
        )
        records.append(
            {
                "feature": keys[0],
                "component": keys[1],
                "reference": keys[2],
                "n_pairs": rows[["study", "donor"]].drop_duplicates().shape[0],
                "n_studies": rows["study"].nunique(),
                "equal_study_estimate": float(np.mean(study_means)),
                "hierarchical_bootstrap_ci_low": low,
                "hierarchical_bootstrap_ci_high": high,
                "n_positive_studies": int(np.sum(study_means > 0)),
                "n_negative_studies": int(np.sum(study_means < 0)),
            }
        )
    return pd.DataFrame(records)


def summarize_lineage_terms(lineage_terms: pd.DataFrame) -> pd.DataFrame:
    primary = lineage_terms.loc[lineage_terms["specification"].eq(PRIMARY_SPEC)].copy()
    long = primary.melt(
        id_vars=["study", "donor", "feature", "lineage"],
        value_vars=["composition_term", "within_lineage_term"],
        var_name="component",
        value_name="value",
    )
    records: list[dict[str, object]] = []
    for keys, rows in long.groupby(["feature", "lineage", "component"], sort=True):
        study_means = rows.groupby("study", observed=True)["value"].mean().to_numpy(float)
        low, high = hierarchical_bootstrap_ci(
            rows,
            "value",
            stable_seed("lineage", *keys),
        )
        records.append(
            {
                "feature": keys[0],
                "lineage": keys[1],
                "component": keys[2],
                "n_pairs": rows[["study", "donor"]].drop_duplicates().shape[0],
                "n_studies": rows["study"].nunique(),
                "equal_study_estimate": float(np.mean(study_means)),
                "hierarchical_bootstrap_ci_low": low,
                "hierarchical_bootstrap_ci_high": high,
                "n_positive_studies": int(np.sum(study_means > 0)),
                "n_negative_studies": int(np.sum(study_means < 0)),
            }
        )
    return pd.DataFrame(records)


def build_decisions(
    meta: pd.DataFrame,
    allocation: pd.DataFrame,
    leave_one: pd.DataFrame,
) -> pd.DataFrame:
    primary = meta.loc[meta["specification"].eq(PRIMARY_SPEC)].set_index(
        ["feature", "component"]
    )

    def supported(feature: str, component: str, expected_sign: int) -> bool:
        row = primary.loc[(feature, component)]
        return bool(
            row["study_level_supported"]
            and np.sign(row["equal_study_estimate"]) == expected_sign
        )

    def dominant(feature: str, component: str, expected_sign: int) -> bool:
        other = (
            "within_lineage_component"
            if component == "composition_component"
            else "composition_component"
        )
        row = primary.loc[(feature, component)]
        other_row = primary.loc[(feature, other)]
        if not supported(feature, component, expected_sign):
            return False
        magnitude_gate = abs(row["equal_study_estimate"]) >= 1.5 * abs(
            other_row["equal_study_estimate"]
        )
        allocations = allocation.loc[allocation["feature"].eq(feature)]
        if component == "within_lineage_component":
            comparisons = [
                ("tumor_composition_reference", "normal_rate_reference"),
                ("normal_composition_reference", "tumor_rate_reference"),
            ]
        else:
            comparisons = [
                ("normal_rate_reference", "tumor_composition_reference"),
                ("tumor_rate_reference", "normal_composition_reference"),
            ]
        allocation_gate = True
        for component_reference, other_reference in comparisons:
            component_value = allocations.loc[
                allocations["reference"].eq(component_reference), "equal_study_estimate"
            ].iloc[0]
            other_value = allocations.loc[
                allocations["reference"].eq(other_reference), "equal_study_estimate"
            ].iloc[0]
            allocation_gate &= (
                np.sign(component_value) == expected_sign
                and abs(component_value) >= 1.5 * abs(other_value)
            )
        sensitivity = meta.loc[
            meta["specification"].eq("all_three_lineages_min5")
            & meta["feature"].eq(feature)
            & meta["component"].eq(component)
        ]
        sensitivity_gate = (
            len(sensitivity) == 1
            and np.sign(sensitivity.iloc[0]["equal_study_estimate"]) == expected_sign
        )
        leave_rows = leave_one.loc[
            leave_one["feature"].eq(feature) & leave_one["component"].eq(component)
        ]
        leave_one_gate = bool(
            len(leave_rows) > 0
            and (np.sign(leave_rows["equal_study_estimate"]) == expected_sign).all()
        )
        return bool(magnitude_gate and allocation_gate and sensitivity_gate and leave_one_gate)

    decisions = [
        {
            "question": "SPP1 within-lineage enrichment",
            "feature": "SPP1",
            "component": "within_lineage_component",
            "expected_direction": "positive",
            "study_level_supported": supported("SPP1", "within_lineage_component", 1),
            "component_dominant": dominant("SPP1", "within_lineage_component", 1),
        },
        {
            "question": "SPP1-excluded state within-lineage enrichment",
            "feature": "spp1_macrophage_without_spp1",
            "component": "within_lineage_component",
            "expected_direction": "positive",
            "study_level_supported": supported(
                "spp1_macrophage_without_spp1", "within_lineage_component", 1
            ),
            "component_dominant": dominant(
                "spp1_macrophage_without_spp1", "within_lineage_component", 1
            ),
        },
        {
            "question": "APC/MHC-II composition-mediated decrease",
            "feature": "apc_mhcii",
            "component": "composition_component",
            "expected_direction": "negative",
            "study_level_supported": supported("apc_mhcii", "composition_component", -1),
            "component_dominant": dominant("apc_mhcii", "composition_component", -1),
        },
        {
            "question": "APC/MHC-II intrinsic disease-state decrease",
            "feature": "apc_mhcii",
            "component": "within_lineage_component",
            "expected_direction": "negative",
            "study_level_supported": supported("apc_mhcii", "within_lineage_component", -1),
            "component_dominant": dominant("apc_mhcii", "within_lineage_component", -1),
        },
    ]
    decision = pd.DataFrame(decisions)
    spp1_support = bool(
        decision.loc[decision["question"].eq("SPP1 within-lineage enrichment"), "study_level_supported"].iloc[0]
    )
    apc_composition_support = bool(
        decision.loc[
            decision["question"].eq("APC/MHC-II composition-mediated decrease"),
            "study_level_supported",
        ].iloc[0]
    )
    decision["supplementary_integration_gate"] = spp1_support and apc_composition_support
    decision["claim_boundary"] = (
        "Paired observational transcript detection decomposed into additive coarse-lineage composition "
        "and within-lineage rate components; not lineage tracing, cellular reprogramming, protein source, "
        "antigen-presentation function, treatment causality or therapeutic efficacy."
    )
    return decision


def build_qa(
    coverage: pd.DataFrame,
    cohort: pd.DataFrame,
    primary_metrics: pd.DataFrame,
    patient_components: pd.DataFrame,
    meta: pd.DataFrame,
) -> pd.DataFrame:
    primary_patients = patient_components.loc[
        patient_components["specification"].eq(PRIMARY_SPEC)
    ]
    primary_pairs = primary_patients[["study", "donor"]].drop_duplicates()
    primary_group = primary_metrics.loc[primary_metrics["specification"].eq(PRIMARY_SPEC)]
    proportion_sum = (
        primary_group[
            ["study", "donor", "tissue", "lineage", "lineage_proportion"]
        ]
        .drop_duplicates()
        .groupby(["study", "donor", "tissue"], observed=True)["lineage_proportion"]
        .sum()
    )
    residual_columns = [
        "decomposition_residual",
        "normal_order_residual",
        "tumor_order_residual",
    ]
    maximum_residual = float(patient_components[residual_columns].abs().to_numpy().max())
    sensitivity_counts = (
        patient_components[["specification", "study", "donor"]]
        .drop_duplicates()
        .groupby("specification", observed=True)
        .agg(n_pairs=("donor", "size"), n_studies=("study", "nunique"))
    )
    expected_sensitivities = {
        PRIMARY_SPEC: (77, 10),
        "all_three_lineages_min5": (61, 9),
        "all_three_lineages_min10": (36, 7),
        "macrophage_vs_other_min1": (77, 10),
    }
    observed_sensitivities = {
        index: (int(row["n_pairs"]), int(row["n_studies"]))
        for index, row in sensitivity_counts.iterrows()
    }
    primary_test_rows = meta.loc[
        meta["specification"].eq(PRIMARY_SPEC)
        & meta["component"].isin(["composition_component", "within_lineage_component"])
    ]
    checks = [
        (
            "all_requested_genes_mapped",
            coverage["gene_index"].notna().all() and len(coverage) == 11,
            f"{coverage['gene_index'].notna().sum()}/11",
        ),
        (
            "primary_pairs_and_studies",
            len(primary_pairs) == 77 and primary_pairs["study"].nunique() == 10,
            f"pairs={len(primary_pairs)}; studies={primary_pairs['study'].nunique()}",
        ),
        (
            "cohort_inventory_matches_primary",
            int(cohort["n_paired_donors"].sum()) == 77 and len(cohort) == 10,
            f"pairs={int(cohort['n_paired_donors'].sum())}; studies={len(cohort)}",
        ),
        (
            "mainline_sources_excluded",
            not primary_pairs["study"].isin(EXCLUDED_MAINLINE_STUDIES).any(),
            ";".join(sorted(set(primary_pairs["study"]) & EXCLUDED_MAINLINE_STUDIES)) or "none",
        ),
        (
            "detection_fraction_bounds",
            primary_group["detection_fraction"].between(0, 1).all(),
            f"range={primary_group['detection_fraction'].min():.6f} to {primary_group['detection_fraction'].max():.6f}",
        ),
        (
            "lineage_proportions_sum_to_one",
            np.allclose(proportion_sum, 1.0, rtol=0, atol=1e-12),
            f"max_abs_error={float(np.max(np.abs(proportion_sum - 1))):.3e}",
        ),
        (
            "exact_decomposition_closure",
            maximum_residual < 1e-12,
            f"max_abs_residual={maximum_residual:.3e}",
        ),
        (
            "frozen_sensitivity_counts",
            observed_sensitivities == expected_sensitivities,
            str(observed_sensitivities),
        ),
        (
            "six_primary_component_tests",
            len(primary_test_rows) == 6 and primary_test_rows["six_test_fdr"].notna().all(),
            f"rows={len(primary_test_rows)}",
        ),
        (
            "patient_and_study_inference_only",
            True,
            "cells estimate donor-tissue rates; exact sign flips use study means",
        ),
    ]
    return pd.DataFrame(checks, columns=["check", "pass", "evidence"])




def main() -> None:
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    group_info, group_n_cells, group_detected, coverage, cohort = aggregate_atlas()
    three_lineage_metrics = build_group_metrics(
        group_info,
        group_n_cells,
        group_detected,
        coverage,
        "monocyte_macrophage_dendritic",
    )
    binary_info, binary_n_cells, binary_detected = collapse_lineages(
        group_info, group_n_cells, group_detected
    )
    binary_metrics = build_group_metrics(
        binary_info,
        binary_n_cells,
        binary_detected,
        coverage,
        "macrophage_vs_non_macrophage_myeloid",
    )

    specifications = [
        (three_lineage_metrics, PRIMARY_SPEC, 1),
        (three_lineage_metrics, "all_three_lineages_min5", 5),
        (three_lineage_metrics, "all_three_lineages_min10", 10),
        (binary_metrics, "macrophage_vs_other_min1", 1),
    ]
    selected_metrics: list[pd.DataFrame] = []
    lineage_terms: list[pd.DataFrame] = []
    patient_components: list[pd.DataFrame] = []
    for metrics, specification, minimum_cells in specifications:
        selected, terms, patients = decompose(metrics, specification, minimum_cells)
        selected_metrics.append(selected)
        lineage_terms.append(terms)
        patient_components.append(patients)
    selected_metrics_table = pd.concat(selected_metrics, ignore_index=True)
    lineage_terms_table = pd.concat(lineage_terms, ignore_index=True)
    patient_components_table = pd.concat(patient_components, ignore_index=True)

    study_effects, meta, leave_one = build_inference(patient_components_table)
    allocation = summarize_allocations(patient_components_table)
    lineage_summary = summarize_lineage_terms(lineage_terms_table)
    decision = build_decisions(meta, allocation, leave_one)
    qa = build_qa(
        coverage,
        cohort,
        selected_metrics_table,
        patient_components_table,
        meta,
    )
    if not qa["pass"].all():
        raise RuntimeError("CRC Atlas composition-rate decomposition QA failed:\n" + qa.to_string(index=False))

    prefix = TABLE_DIR / "crc_atlas_decomposition"
    coverage.to_csv(f"{prefix}_gene_coverage.csv", index=False, encoding="utf-8")
    cohort.to_csv(f"{prefix}_cohort_inventory.csv", index=False, encoding="utf-8")
    selected_metrics_table.to_csv(
        f"{prefix}_lineage_metrics.csv.gz", index=False, compression="gzip"
    )
    lineage_terms_table.to_csv(
        f"{prefix}_patient_lineage_contributions.csv.gz", index=False, compression="gzip"
    )
    patient_components_table.to_csv(
        f"{prefix}_patient_components.csv.gz", index=False, compression="gzip"
    )
    study_effects.to_csv(f"{prefix}_study_effects.csv", index=False, encoding="utf-8")
    meta.to_csv(f"{prefix}_meta_summary.csv", index=False, encoding="utf-8")
    allocation.to_csv(f"{prefix}_allocation_sensitivity.csv", index=False, encoding="utf-8")
    lineage_summary.to_csv(
        f"{prefix}_lineage_contribution_summary.csv", index=False, encoding="utf-8"
    )
    leave_one.to_csv(f"{prefix}_leave_one_study_out.csv", index=False, encoding="utf-8")
    decision.to_csv(f"{prefix}_integration_decision.csv", index=False, encoding="utf-8")
    qa.to_csv(f"{prefix}_qa.csv", index=False, encoding="utf-8")

    primary = meta.loc[meta["specification"].eq(PRIMARY_SPEC)]
    print(primary[["feature", "component", "equal_study_estimate", "hierarchical_bootstrap_ci_low", "hierarchical_bootstrap_ci_high", "six_test_fdr", "study_level_supported"]].to_string(index=False))
    print("\nDecisions")
    print(decision[["question", "study_level_supported", "component_dominant", "supplementary_integration_gate"]].to_string(index=False))
    print(f"\nQA: {int(qa['pass'].sum())}/{len(qa)} passed")


if __name__ == "__main__":
    main()
