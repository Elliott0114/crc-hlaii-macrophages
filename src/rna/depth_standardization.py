#!/usr/bin/env python3
"""
Analysis: Fixed-depth sensitivity for the external CRC Atlas SPP1 detection estimand
Date: 2026-08-31
Random seed: 42
Python: recorded at runtime
Key packages: h5py, matplotlib, numpy, pandas, scipy

This post-review sensitivity is intentionally narrower than the earlier
extensive/intensive decomposition. It tests whether the source-deduplicated,
all-myeloid SPP1 detection contrast retains its direction after exact
hypergeometric standardization to 1,500 raw available-feature UMIs per cell.
"""

from __future__ import annotations

import itertools
import math
import os
import platform
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy
from scipy import optimize, special, stats


np.random.seed(42)

from workflow_paths import ROOT, CODE_ROOT
ATLAS = ROOT / 'data/atlas/crc_atlas_core_czi.h5ad'
OUT_DIR = ROOT / "results/depth"
PRIMARY_META = ROOT / "results/source_tables" / "crc_atlas_external_paired_meta_summary.csv"
OUT_DIR.mkdir(parents=True, exist_ok=True)

MYELOID_TYPES = ["Monocyte", "Macrophage", "Dendritic cell"]
EXCLUDED_MAINLINE_STUDIES = {
    "Lee_2020_Nat_Genet": ("GSE132465", "paired tumour-normal discovery"),
    "Zhang_2020_Cell": ("GSE146771", "paired tumour-normal discovery"),
    "Khaliq_2022_Genome_Biol": ("GSE200997", "paired tumour-normal discovery"),
    "Chen_2024_Cancer_Cell": ("GSE236581", "anti-PD-1 response mainline"),
    "Li_2023_Cancer_Cell": ("GSE205506", "pathological-response direction test"),
    "Wang_2023_Sci_Adv": ("GSE225857", "spatial mainline"),
}
RAREFACTION_TARGET = 1500
MIN_CELLS_PER_TISSUE = 20
BOOTSTRAP_ITERATIONS = 10_000
RANDOM_SEED = 42

CELL_FILE = OUT_DIR / "depth_standardized_spp1_cell_metrics.csv.gz"
GROUP_FILE = OUT_DIR / "depth_standardized_spp1_donor_tissue_metrics.csv"
DONOR_FILE = OUT_DIR / "depth_standardized_spp1_donor_deltas.csv"
STUDY_FILE = OUT_DIR / "depth_standardized_spp1_study_effects.csv"
META_FILE = OUT_DIR / "depth_standardized_spp1_meta_summary.csv"
BOOT_FILE = OUT_DIR / "depth_standardized_spp1_bootstrap_replicates.csv.gz"
FLOW_FILE = OUT_DIR / "depth_standardized_spp1_cohort_flow.csv"
MAPPING_FILE = OUT_DIR / "depth_standardized_spp1_feature_mapping.csv"
GATE_FILE = OUT_DIR / "depth_standardized_spp1_gate_ledger.csv"
QA_FILE = OUT_DIR / "depth_standardized_spp1_qa.csv"


def decode(values: np.ndarray) -> list[str]:
    return [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in values]


def read_categorical(handle: h5py.File, path: str) -> pd.Categorical:
    group = handle[path]
    categories = decode(group["categories"][:])
    codes = group["codes"][:].astype(np.int64, copy=False)
    return pd.Categorical.from_codes(codes, categories=categories)


def make_windows(
    rows: np.ndarray, max_gap: int = 5, max_span: int = 500
) -> list[tuple[int, int]]:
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


def expected_rarefied_detection(
    total_counts: np.ndarray, target_counts: np.ndarray, draws: int
) -> np.ndarray:
    total = total_counts.astype(np.int64, copy=False)
    target = target_counts.astype(np.int64, copy=False)
    if np.any(total < draws):
        raise ValueError("All cells must meet the rarefaction depth")
    if np.any(target < 0) or np.any(target > total):
        raise ValueError("SPP1 counts must lie between zero and total counts")
    probability_zero = np.zeros(len(total), dtype=float)
    possible = total - target >= draws
    if possible.any():
        n = total[possible]
        x = target[possible]
        log_probability_zero = (
            special.gammaln(n - x + 1)
            - special.gammaln(n - x - draws + 1)
            - special.gammaln(n + 1)
            + special.gammaln(n - draws + 1)
        )
        probability_zero[possible] = np.exp(log_probability_zero)
    detection = 1.0 - probability_zero
    detection[target == 0] = 0.0
    return np.clip(detection, 0.0, 1.0)


def paired_keys(frame: pd.DataFrame, minimum: int) -> pd.MultiIndex:
    counts = frame.groupby(["study", "donor", "tissue"], observed=True).size().unstack(
        fill_value=0
    )
    for tissue in ("normal", "tumor"):
        if tissue not in counts:
            counts[tissue] = 0
    return counts.loc[counts["normal"].ge(minimum) & counts["tumor"].ge(minimum)].index


def pair_counts_by_study(frame: pd.DataFrame, minimum: int) -> pd.Series:
    keys = paired_keys(frame, minimum)
    if not len(keys):
        return pd.Series(dtype=int)
    return pd.Series(keys.get_level_values("study")).value_counts().sort_index()


def exact_study_signflip_p(estimates: np.ndarray) -> float:
    estimates = estimates[np.isfinite(estimates)]
    if not len(estimates):
        return math.nan
    observed = abs(float(np.mean(estimates)))
    signs = np.asarray(list(itertools.product((-1.0, 1.0), repeat=len(estimates))))
    null = np.mean(signs * estimates, axis=1)
    return float(np.mean(np.abs(null) >= observed - 1e-15))


def reml_meta(study_rows: pd.DataFrame) -> dict[str, float | int]:
    usable = study_rows.loc[np.isfinite(study_rows["se"]) & (study_rows["se"] > 0)].copy()
    k = len(usable)
    empty = {
        "reml_n_studies": k,
        "reml_estimate": math.nan,
        "reml_ci_low": math.nan,
        "reml_ci_high": math.nan,
        "reml_p": math.nan,
        "prediction_low": math.nan,
        "prediction_high": math.nan,
        "tau2": math.nan,
        "i2_percent": math.nan,
    }
    if k < 2:
        return empty
    y = usable["estimate"].to_numpy(float)
    variance = np.square(usable["se"].to_numpy(float))

    def objective(tau2: float) -> float:
        total_variance = variance + tau2
        weights = 1.0 / total_variance
        mean = np.sum(weights * y) / np.sum(weights)
        return float(
            0.5
            * (
                np.sum(np.log(total_variance))
                + np.log(np.sum(weights))
                + np.sum(weights * np.square(y - mean))
            )
        )

    upper = max(float(np.var(y, ddof=1) * 20), float(np.max(variance) * 20), 1e-6)
    fit = optimize.minimize_scalar(objective, bounds=(0.0, upper), method="bounded")
    tau2 = max(0.0, float(fit.x))
    weights = 1.0 / (variance + tau2)
    estimate = float(np.sum(weights * y) / np.sum(weights))
    residual_q = float(np.sum(weights * np.square(y - estimate)))
    modified_hk = max(1.0, residual_q / (k - 1))
    se = math.sqrt(modified_hk / float(np.sum(weights)))
    critical = float(stats.t.ppf(0.975, df=k - 1))
    ci_low, ci_high = estimate - critical * se, estimate + critical * se
    p_value = float(2 * stats.t.sf(abs(estimate / se), df=k - 1)) if se > 0 else math.nan
    fixed_weights = 1.0 / variance
    fixed_mean = float(np.sum(fixed_weights * y) / np.sum(fixed_weights))
    q_fixed = float(np.sum(fixed_weights * np.square(y - fixed_mean)))
    i2 = max(0.0, (q_fixed - (k - 1)) / q_fixed * 100) if q_fixed > 0 else 0.0
    if k >= 3:
        prediction_critical = float(stats.t.ppf(0.975, df=k - 2))
        prediction_se = math.sqrt(tau2 + se * se)
        prediction_low = estimate - prediction_critical * prediction_se
        prediction_high = estimate + prediction_critical * prediction_se
    else:
        prediction_low = prediction_high = math.nan
    return {
        "reml_n_studies": k,
        "reml_estimate": estimate,
        "reml_ci_low": ci_low,
        "reml_ci_high": ci_high,
        "reml_p": p_value,
        "prediction_low": prediction_low,
        "prediction_high": prediction_high,
        "tau2": tau2,
        "i2_percent": i2,
    }






def extract_cells() -> tuple[
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    dict[str, object],
]:
    if not ATLAS.exists():
        raise FileNotFoundError(ATLAS)
    with h5py.File(ATLAS, "r") as handle:
        study = read_categorical(handle, "obs/study_id")
        donor = read_categorical(handle, "obs/donor_id")
        tissue = read_categorical(handle, "obs/sample_type")
        lineage = read_categorical(handle, "obs/cell_type_middle_crc_atlas")
        treatment = read_categorical(handle, "obs/treatment_status_before_resection")
        matrix_type = read_categorical(handle, "obs/matrix_type")
        n_observations = len(study)

        base_mask = np.asarray(tissue.isin(["normal", "tumor"])) & np.asarray(
            lineage.isin(MYELOID_TYPES)
        )
        base_rows = np.flatnonzero(base_mask)
        base = pd.DataFrame(
            {
                "study": np.asarray(study[base_rows].astype(str)),
                "donor": np.asarray(donor[base_rows].astype(str)),
                "tissue": np.asarray(tissue[base_rows].astype(str)),
                "lineage": np.asarray(lineage[base_rows].astype(str)),
                "treatment": np.asarray(treatment[base_rows].astype(str)),
            }
        )
        naive = base.loc[base["treatment"].eq("naive")].copy()
        independent = naive.loc[~naive["study"].isin(EXCLUDED_MAINLINE_STUDIES)].copy()
        primary_pairs = paired_keys(independent, MIN_CELLS_PER_TISSUE)
        primary_index = pd.MultiIndex.from_frame(independent[["study", "donor"]])
        independent_selected = primary_index.isin(primary_pairs)
        selected_base_indices = independent.index.to_numpy()[independent_selected]
        selected_rows = base_rows[selected_base_indices]
        selected = independent.loc[independent_selected].reset_index(drop=True)
        selected_matrix_type = np.asarray(matrix_type[selected_rows].astype(str))

        gene_symbol = pd.Series(read_categorical(handle, "raw/var/GeneSymbol"), dtype="string")
        feature_name = pd.Series(read_categorical(handle, "raw/var/feature_name"), dtype="string")
        var_names = pd.Series(decode(handle["raw/var/_index"][:]), dtype="string")
        resolved_symbol = gene_symbol.fillna(feature_name).fillna(var_names).str.upper()
        mapping = pd.DataFrame(
            {
                "gene_index": np.arange(len(resolved_symbol)),
                "gene_symbol": gene_symbol,
                "feature_name": feature_name,
                "var_name": var_names,
                "resolved_symbol": resolved_symbol,
                "atlas_n_cells": handle["raw/var/n_cells"][:],
            }
        )
        candidates = mapping.loc[mapping["resolved_symbol"].eq("SPP1")].copy()
        if candidates.empty:
            raise RuntimeError("SPP1 was not found in raw/var")
        candidates = candidates.sort_values(
            ["atlas_n_cells", "gene_index"], ascending=[False, True]
        ).reset_index(drop=True)
        selected_gene_index = int(candidates.iloc[0]["gene_index"])
        candidates["selected"] = candidates["gene_index"].eq(selected_gene_index)

        row_position = np.full(n_observations, -1, dtype=np.int32)
        row_position[selected_rows] = np.arange(len(selected_rows), dtype=np.int32)
        row_sums = np.zeros(len(selected_rows), dtype=np.float64)
        spp1_counts = np.zeros(len(selected_rows), dtype=np.float64)
        maximum_integer_deviation = 0.0
        minimum_selected_value = math.inf
        indptr = handle["raw/X/indptr"][:].astype(np.int64, copy=False)
        windows = make_windows(selected_rows)
        print(
            f"Extracting raw counts for {len(selected_rows):,} myeloid cells "
            f"from {len(primary_pairs)} paired donors in {len(windows):,} windows.",
            flush=True,
        )
        for window_index, (start, end) in enumerate(windows, start=1):
            pointer_start = int(indptr[start])
            pointer_end = int(indptr[end + 1])
            if pointer_end <= pointer_start:
                continue
            indices = handle["raw/X/indices"][pointer_start:pointer_end].astype(
                np.int64, copy=False
            )
            values = np.asarray(handle["raw/X/data"][pointer_start:pointer_end], dtype=float)
            row_counts = np.diff(indptr[start : end + 2])
            global_rows = np.repeat(np.arange(start, end + 1, dtype=np.int64), row_counts)
            positions = row_position[global_rows]
            keep = positions >= 0
            if keep.any():
                kept_values = values[keep]
                kept_positions = positions[keep]
                np.add.at(row_sums, kept_positions, kept_values)
                maximum_integer_deviation = max(
                    maximum_integer_deviation,
                    float(np.max(np.abs(kept_values - np.rint(kept_values)))),
                )
                minimum_selected_value = min(minimum_selected_value, float(np.min(kept_values)))
                target_keep = keep & (indices == selected_gene_index)
                if target_keep.any():
                    np.add.at(spp1_counts, positions[target_keep], values[target_keep])
            if window_index % 500 == 0 or window_index == len(windows):
                print(f"  windows complete: {window_index:,}/{len(windows):,}", flush=True)

    if not np.allclose(row_sums, np.rint(row_sums), atol=1e-6, rtol=0):
        raise RuntimeError("raw/X row sums are not integer-valued")
    if not np.allclose(spp1_counts, np.rint(spp1_counts), atol=1e-6, rtol=0):
        raise RuntimeError("SPP1 raw counts are not integer-valued")
    total_integer = np.rint(row_sums).astype(np.int64)
    spp1_integer = np.rint(spp1_counts).astype(np.int64)
    if np.any(spp1_integer > total_integer):
        raise RuntimeError("SPP1 count exceeds raw/X row sum")

    cell = selected.copy()
    cell.insert(0, "atlas_row", selected_rows)
    cell["total_counts"] = total_integer
    cell["spp1_count"] = spp1_integer
    cell["observed_detection"] = (spp1_integer > 0).astype(np.int8)
    cell["depth_eligible"] = total_integer >= RAREFACTION_TARGET
    cell["fixed_depth_detection"] = np.nan
    eligible = cell["depth_eligible"].to_numpy(bool)
    cell.loc[eligible, "fixed_depth_detection"] = expected_rarefied_detection(
        total_integer[eligible], spp1_integer[eligible], RAREFACTION_TARGET
    )

    depth_cells = cell.loc[cell["depth_eligible"]].copy()
    depth_pairs = paired_keys(depth_cells, MIN_CELLS_PER_TISSUE)
    depth_index = pd.MultiIndex.from_frame(depth_cells[["study", "donor"]])
    matched = depth_cells.loc[depth_index.isin(depth_pairs)].copy().reset_index(drop=True)

    base_pair_counts = pair_counts_by_study(base, MIN_CELLS_PER_TISSUE)
    naive_pair_counts = pair_counts_by_study(naive, MIN_CELLS_PER_TISSUE)
    independent_pair_counts = pair_counts_by_study(independent, MIN_CELLS_PER_TISSUE)
    depth_pair_counts = pair_counts_by_study(matched, MIN_CELLS_PER_TISSUE)
    flow_studies = sorted(set(base["study"]) | set(EXCLUDED_MAINLINE_STUDIES))
    flow_rows: list[dict[str, object]] = []
    for study_name in flow_studies:
        accession, overlap_role = EXCLUDED_MAINLINE_STUDIES.get(study_name, ("", ""))
        base_study = base.loc[base["study"].eq(study_name)]
        naive_study = naive.loc[naive["study"].eq(study_name)]
        primary_study = cell.loc[cell["study"].eq(study_name)]
        matched_study = matched.loc[matched["study"].eq(study_name)]
        primary_n = int(independent_pair_counts.get(study_name, 0))
        depth_n = int(depth_pair_counts.get(study_name, 0))
        if accession:
            decision = "exclude_mainline_overlap"
        elif primary_n == 0:
            decision = "exclude_no_primary_eligible_pair"
        elif depth_n == 0:
            decision = "primary_retained_depth_sensitivity_lost"
        else:
            decision = "retain_primary_and_depth_sensitivity"
        flow_rows.append(
            {
                "study": study_name,
                "base_myeloid_cells": int(len(base_study)),
                "base_pairs_min20": int(base_pair_counts.get(study_name, 0)),
                "naive_myeloid_cells": int(len(naive_study)),
                "naive_pairs_min20": int(naive_pair_counts.get(study_name, 0)),
                "mainline_overlap_accession": accession,
                "mainline_overlap_role": overlap_role,
                "primary_reference_cells": int(len(primary_study)),
                "primary_reference_pairs": primary_n,
                "depth_eligible_cells_in_primary_pairs": int(
                    primary_study["depth_eligible"].sum()
                ),
                "depth_sensitivity_cells": int(len(matched_study)),
                "depth_sensitivity_pairs": depth_n,
                "decision": decision,
            }
        )
    flow = pd.DataFrame(flow_rows)

    extraction_qa = {
        "base_myeloid_cells": int(len(base)),
        "primary_reference_cells": int(len(cell)),
        "primary_reference_pairs": int(len(primary_pairs)),
        "primary_reference_studies": int(cell["study"].nunique()),
        "depth_sensitivity_cells": int(len(matched)),
        "depth_sensitivity_pairs": int(len(depth_pairs)),
        "depth_sensitivity_studies": int(matched["study"].nunique()),
        "matrix_types": ";".join(sorted(set(selected_matrix_type))),
        "all_matrix_type_raw": bool(set(selected_matrix_type).issubset({"raw", "raw counts"})),
        "minimum_sparse_value": float(minimum_selected_value),
        "maximum_integer_deviation": float(maximum_integer_deviation),
        "minimum_total_counts_primary": int(total_integer.min()),
        "maximum_total_counts_primary": int(total_integer.max()),
        "minimum_total_counts_depth": int(matched["total_counts"].min()),
        "selected_gene_index": selected_gene_index,
        "spp1_mapping_candidates": int(len(candidates)),
    }
    return cell, matched, candidates, flow, extraction_qa


def build_effects(
    matched: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    group = (
        matched.groupby(["study", "donor", "tissue"], observed=True)
        .agg(
            n_cells=("atlas_row", "size"),
            mean_total_counts=("total_counts", "mean"),
            observed_detection=("observed_detection", "mean"),
            fixed_depth_detection=("fixed_depth_detection", "mean"),
        )
        .reset_index()
    )
    delta_parts: list[pd.DataFrame] = []
    for metric in ("observed_detection", "fixed_depth_detection"):
        values = group.pivot(
            index=["study", "donor"], columns="tissue", values=metric
        ).reset_index()
        counts = group.pivot(
            index=["study", "donor"], columns="tissue", values="n_cells"
        ).reset_index().rename(
            columns={"normal": "n_cells_normal", "tumor": "n_cells_tumor"}
        )
        values = values.merge(counts, on=["study", "donor"], validate="one_to_one")
        values["metric"] = metric
        values["delta"] = values["tumor"] - values["normal"]
        delta_parts.append(values)
    donor = pd.concat(delta_parts, ignore_index=True)

    study_rows: list[dict[str, object]] = []
    for (metric, study_name), rows in donor.groupby(["metric", "study"], sort=True):
        values = rows["delta"].to_numpy(float)
        n_pairs = len(values)
        estimate = float(np.mean(values))
        se = float(np.std(values, ddof=1) / math.sqrt(n_pairs)) if n_pairs >= 2 else math.nan
        critical = float(stats.t.ppf(0.975, n_pairs - 1)) if n_pairs >= 2 else math.nan
        study_rows.append(
            {
                "metric": metric,
                "study": study_name,
                "n_pairs": n_pairs,
                "estimate": estimate,
                "se": se,
                "ci_low": estimate - critical * se if n_pairs >= 2 else math.nan,
                "ci_high": estimate + critical * se if n_pairs >= 2 else math.nan,
            }
        )
    study_effects = pd.DataFrame(study_rows)

    donor_wide = donor.pivot(
        index=["study", "donor"], columns="metric", values="delta"
    ).reset_index()
    by_study = {
        name: rows.reset_index(drop=True)
        for name, rows in donor_wide.groupby("study", sort=True)
    }
    study_names = list(by_study)
    rng = np.random.default_rng(RANDOM_SEED)
    bootstrap = np.empty((BOOTSTRAP_ITERATIONS, 2), dtype=float)
    metrics = ["observed_detection", "fixed_depth_detection"]
    for iteration in range(BOOTSTRAP_ITERATIONS):
        sampled_studies = rng.choice(study_names, size=len(study_names), replace=True)
        sampled_study_means = np.empty((len(sampled_studies), len(metrics)), dtype=float)
        for position, study_name in enumerate(sampled_studies):
            rows = by_study[str(study_name)]
            sampled_rows = rng.integers(0, len(rows), size=len(rows))
            sampled_study_means[position, :] = rows.loc[sampled_rows, metrics].mean().to_numpy()
        bootstrap[iteration, :] = sampled_study_means.mean(axis=0)
    bootstrap_frame = pd.DataFrame(bootstrap, columns=metrics)
    bootstrap_frame.insert(0, "iteration", np.arange(1, BOOTSTRAP_ITERATIONS + 1))

    meta_rows: list[dict[str, object]] = []
    for metric in metrics:
        rows = study_effects.loc[study_effects["metric"].eq(metric)].copy()
        estimates = rows["estimate"].to_numpy(float)
        ci_low, ci_high = np.quantile(bootstrap_frame[metric], [0.025, 0.975])
        record: dict[str, object] = {
            "metric": metric,
            "n_pairs": int(donor.loc[donor["metric"].eq(metric), ["study", "donor"]].drop_duplicates().shape[0]),
            "n_studies": int(len(rows)),
            "equal_study_estimate": float(np.mean(estimates)),
            "hierarchical_bootstrap_ci_low": float(ci_low),
            "hierarchical_bootstrap_ci_high": float(ci_high),
            "exact_study_signflip_p": exact_study_signflip_p(estimates),
            "n_positive_studies": int(np.sum(estimates > 0)),
            "n_negative_studies": int(np.sum(estimates < 0)),
            "n_zero_studies": int(np.sum(estimates == 0)),
            "positive_study_fraction": float(np.mean(estimates > 0)),
        }
        record.update(reml_meta(rows))
        meta_rows.append(record)
    meta = pd.DataFrame(meta_rows)
    return group, donor, study_effects, meta, bootstrap_frame


def build_gate_ledger(
    cell: pd.DataFrame,
    matched: pd.DataFrame,
    meta: pd.DataFrame,
    extraction_qa: dict[str, object],
    primary_context: pd.Series,
) -> pd.DataFrame:
    fixed = meta.loc[meta["metric"].eq("fixed_depth_detection")].iloc[0]
    observed = meta.loc[meta["metric"].eq("observed_detection")].iloc[0]
    coverage_pass = bool(fixed["n_pairs"] >= 50 and fixed["n_studies"] >= 8)
    direction_pass = bool(
        fixed["equal_study_estimate"] > 0
        and fixed["hierarchical_bootstrap_ci_low"] > 0
        and fixed["positive_study_fraction"] >= 0.70
        and np.sign(fixed["equal_study_estimate"])
        == np.sign(observed["equal_study_estimate"])
    )
    checks = [
        ("raw_integer_counts", extraction_qa["maximum_integer_deviation"] <= 1e-6, f"max deviation={extraction_qa['maximum_integer_deviation']:.3g}"),
        ("spp1_within_library", bool((cell["spp1_count"] <= cell["total_counts"]).all()), "all SPP1 counts <= raw row sums"),
        ("depth_floor", bool((matched["total_counts"] >= RAREFACTION_TARGET).all()), f"minimum={matched['total_counts'].min()}"),
        ("no_mainline_overlap", not matched["study"].isin(EXCLUDED_MAINLINE_STUDIES).any(), ";".join(sorted(set(matched["study"]) & set(EXCLUDED_MAINLINE_STUDIES)))),
        ("primary_reference_reconciliation", int(extraction_qa["primary_reference_pairs"]) == int(primary_context["n_pairs"]) and int(extraction_qa["primary_reference_studies"]) == int(primary_context["n_studies"]), f"extracted={extraction_qa['primary_reference_pairs']}/{extraction_qa['primary_reference_studies']}; reference={int(primary_context['n_pairs'])}/{int(primary_context['n_studies'])}"),
        ("informative_coverage", coverage_pass, f"pairs={int(fixed['n_pairs'])}; studies={int(fixed['n_studies'])}"),
        ("fixed_depth_positive", fixed["equal_study_estimate"] > 0, f"estimate={fixed['equal_study_estimate']:.6f}"),
        ("fixed_depth_interval_excludes_zero", fixed["hierarchical_bootstrap_ci_low"] > 0, f"CI={fixed['hierarchical_bootstrap_ci_low']:.6f} to {fixed['hierarchical_bootstrap_ci_high']:.6f}"),
        ("study_direction_70_percent", fixed["positive_study_fraction"] >= 0.70, f"positive={int(fixed['n_positive_studies'])}/{int(fixed['n_studies'])}"),
        ("matched_frame_same_sign", np.sign(fixed["equal_study_estimate"]) == np.sign(observed["equal_study_estimate"]), f"observed={observed['equal_study_estimate']:.6f}; fixed={fixed['equal_study_estimate']:.6f}"),
        ("directional_robustness_gate", direction_pass, "all four directional criteria"),
    ]
    return pd.DataFrame(
        [{"gate": name, "status": "pass" if status else "fail", "evidence": evidence} for name, status, evidence in checks]
    )








def main() -> None:
    primary_meta = pd.read_csv(PRIMARY_META)
    primary_context = primary_meta.loc[
        primary_meta["specification"].eq("external_naive_all_myeloid_min20")
        & primary_meta["feature_type"].eq("target")
        & primary_meta["feature"].eq("SPP1")
        & primary_meta["metric"].eq("detection")
    ].iloc[0]

    cell, matched, mapping, flow, extraction_qa = extract_cells()
    group, donor, study_effects, meta, bootstrap = build_effects(matched)
    gates = build_gate_ledger(cell, matched, meta, extraction_qa, primary_context)

    cell.to_csv(CELL_FILE, index=False, compression="gzip")
    group.to_csv(GROUP_FILE, index=False)
    donor.to_csv(DONOR_FILE, index=False)
    study_effects.to_csv(STUDY_FILE, index=False)
    meta.to_csv(META_FILE, index=False)
    bootstrap.to_csv(BOOT_FILE, index=False, compression="gzip")
    flow.to_csv(FLOW_FILE, index=False)
    mapping.to_csv(MAPPING_FILE, index=False)
    gates.to_csv(GATE_FILE, index=False)

    qa = pd.DataFrame(
        [
            {"check": key, "value": value}
            for key, value in {
                **extraction_qa,
                "python_version": platform.python_version(),
                "numpy_version": np.__version__,
                "pandas_version": pd.__version__,
                "scipy_version": scipy.__version__,
                "bootstrap_iterations": BOOTSTRAP_ITERATIONS,
                "random_seed": RANDOM_SEED,
                "rarefaction_target": RAREFACTION_TARGET,
                "minimum_cells_per_tissue": MIN_CELLS_PER_TISSUE,
            }.items()
        ]
    )
    qa.to_csv(QA_FILE, index=False)


    print(meta.to_markdown(index=False))
    print()
    print(gates.to_markdown(index=False))
    if gates.loc[gates["status"].eq("fail")].shape[0]:
        raise SystemExit("One or more prespecified gates failed; see gate ledger")


if __name__ == "__main__":
    main()
