from __future__ import annotations

import hashlib

import math

from pathlib import Path

import anndata as ad

import numpy as np

import pandas as pd

from scipy.stats import rankdata

from sklearn.linear_model import LogisticRegression

from sklearn.metrics import balanced_accuracy_score, confusion_matrix

from sklearn.pipeline import make_pipeline

from sklearn.preprocessing import StandardScaler

from workflow_paths import ROOT, CODE_ROOT

DATA_DIR = ROOT / "data" / "external" / "matusiak2024_spatial_mac_map"

RESULT_DIR = ROOT / "results/source_tables"

FIGURE_DIR = ROOT / "figures"

H5AD = DATA_DIR / "CODEX_AnnData_combined_expression_and_metadata.h5ad"

CLINICAL = DATA_DIR / "sample_clinical_data_Spatial_Mac_Map.xlsx"

REGION_META = DATA_DIR / "tissue_region_meta_data_CODEX_spatial_MAC_Map.csv"

SEED_CLASSIFIER = 2026082801

SEED_BOOTSTRAP = 2026082802

N_BOOTSTRAP = 20_000

SAMPLE_PER_REGION_CLASS = 500

PRIMARY_PROBABILITY = 0.70

TARGETS = ["SPP1", "HLADR"]

MACRO_ANCHORS = {"CD68_MACs", "CD163_MACs", "FOLR2_MACs", "LYVE1_MACs"}

EPI_ANCHORS = {"Epi", "CA9_Epi"}

FIBRO_ANCHORS = {"FAP_Fibro", "PDGFRb_Fibro", "CD34_Fibro"}

WITHHELD_AUTHOR_LABEL = "SPP1_MACs"

AUTHOR_BROAD_MACRO = MACRO_ANCHORS | {WITHHELD_AUTHOR_LABEL}

CLASS_ORDER = ["Macrophage", "Epithelial", "Fibroblast", "Other"]

SOURCE_ORDER = ["Macrophage", "Fibroblast", "Epithelial", "Other", "Unassigned"]

def stable_seed(label: str, base: int = SEED_BOOTSTRAP) -> int:
    digest = hashlib.sha256(label.encode("utf-8")).digest()
    return base ^ int.from_bytes(digest[:4], "little")

def write_csv(frame: pd.DataFrame, name: str) -> Path:
    path = RESULT_DIR / name
    frame.to_csv(path, index=False, encoding="utf-8")
    return path

def normalize_region(value: object) -> str:
    text = str(value).strip()
    if text.lower().startswith("reg"):
        number = int(float(text[3:]))
    else:
        number = int(float(text))
    return f"reg{number:03d}"

def target_excluded_robust_scale(
    matrix: np.ndarray, regions: np.ndarray, feature_names: list[str]
) -> tuple[np.ndarray, pd.DataFrame]:
    scaled = np.empty_like(matrix, dtype=np.float32)
    diagnostics: list[dict[str, object]] = []
    for region in sorted(np.unique(regions)):
        rows = np.flatnonzero(regions == region)
        block = matrix[rows].astype(np.float64, copy=False)
        median = np.nanmedian(block, axis=0)
        q25, q75 = np.nanquantile(block, [0.25, 0.75], axis=0)
        scale = q75 - q25
        mad = 1.4826 * np.nanmedian(np.abs(block - median), axis=0)
        scale = np.where(scale > 1e-8, scale, mad)
        scale = np.where(scale > 1e-8, scale, 1.0)
        transformed = np.clip((block - median) / scale, -12.0, 12.0)
        scaled[rows] = transformed.astype(np.float32)
        for marker, med, denominator in zip(feature_names, median, scale):
            diagnostics.append(
                {
                    "region": region,
                    "marker": marker,
                    "median": float(med),
                    "robust_scale": float(denominator),
                    "n_cells": int(len(rows)),
                }
            )
    return scaled, pd.DataFrame(diagnostics)

def anchor_class(author_label: str) -> str | None:
    if author_label == WITHHELD_AUTHOR_LABEL:
        return None
    if author_label in MACRO_ANCHORS:
        return "Macrophage"
    if author_label in EPI_ANCHORS:
        return "Epithelial"
    if author_label in FIBRO_ANCHORS:
        return "Fibroblast"
    return "Other"

def balanced_training_indices(
    regions: np.ndarray,
    labels: np.ndarray,
    eligible: np.ndarray,
    seed: int,
) -> np.ndarray:
    rng = np.random.default_rng(seed)
    selected: list[np.ndarray] = []
    for region in sorted(np.unique(regions[eligible])):
        for class_name in CLASS_ORDER:
            candidates = np.flatnonzero(
                eligible & (regions == region) & (labels == class_name)
            )
            if candidates.size == 0:
                continue
            take = min(SAMPLE_PER_REGION_CLASS, candidates.size)
            selected.append(rng.choice(candidates, size=take, replace=False))
    if not selected:
        raise RuntimeError("No classifier anchors were sampled")
    return np.concatenate(selected)

def build_classifier(
    features: np.ndarray,
    regions: np.ndarray,
    labels: np.ndarray,
    anchor_mask: np.ndarray,
    tumor_mask: np.ndarray,
    scenario: str,
) -> tuple[np.ndarray, np.ndarray, pd.DataFrame, pd.DataFrame, dict[str, object]]:
    train_sample = balanced_training_indices(
        regions, labels, anchor_mask, stable_seed(scenario, SEED_CLASSIFIER)
    )

    cv_rows: list[dict[str, object]] = []
    cv_truth: list[np.ndarray] = []
    cv_prediction: list[np.ndarray] = []
    for region in sorted(np.unique(regions[tumor_mask])):
        test = np.flatnonzero(anchor_mask & (regions == region))
        train = train_sample[regions[train_sample] != region]
        if test.size == 0 or train.size == 0:
            continue
        model = make_pipeline(
            StandardScaler(),
            LogisticRegression(
                C=1.0,
                solver="lbfgs",
                max_iter=1_000,
                class_weight="balanced",
                random_state=stable_seed(f"{scenario}:{region}", SEED_CLASSIFIER),
            ),
        )
        model.fit(features[train], labels[train])
        prediction = model.predict(features[test])
        truth_macro = labels[test] == "Macrophage"
        pred_macro = prediction == "Macrophage"
        if np.unique(truth_macro).size == 2:
            score = balanced_accuracy_score(truth_macro, pred_macro)
        else:
            score = math.nan
        matrix = confusion_matrix(truth_macro, pred_macro, labels=[False, True])
        cv_rows.append(
            {
                "scenario": scenario,
                "region": region,
                "n_anchor_test": int(test.size),
                "n_macro_truth": int(truth_macro.sum()),
                "n_nonmacro_truth": int((~truth_macro).sum()),
                "balanced_accuracy_macro_vs_nonmacro": float(score),
                "true_nonmacro_pred_nonmacro": int(matrix[0, 0]),
                "true_nonmacro_pred_macro": int(matrix[0, 1]),
                "true_macro_pred_nonmacro": int(matrix[1, 0]),
                "true_macro_pred_macro": int(matrix[1, 1]),
            }
        )
        cv_truth.append(truth_macro)
        cv_prediction.append(pred_macro)

    all_truth = np.concatenate(cv_truth)
    all_prediction = np.concatenate(cv_prediction)
    overall_balanced_accuracy = float(
        balanced_accuracy_score(all_truth, all_prediction)
    )

    final_model = make_pipeline(
        StandardScaler(),
        LogisticRegression(
            C=1.0,
            solver="lbfgs",
            max_iter=1_000,
            class_weight="balanced",
            random_state=stable_seed(f"{scenario}:final", SEED_CLASSIFIER),
        ),
    )
    final_model.fit(features[train_sample], labels[train_sample])
    probabilities = final_model.predict_proba(features)
    class_names = final_model.named_steps["logisticregression"].classes_.astype(str)
    maximum = probabilities.max(axis=1)
    prediction = class_names[np.argmax(probabilities, axis=1)]

    training_summary = (
        pd.DataFrame(
            {
                "region": regions[train_sample],
                "anchor_class": labels[train_sample],
            }
        )
        .groupby(["region", "anchor_class"], observed=True)
        .size()
        .rename("n_training_cells")
        .reset_index()
    )
    training_summary.insert(0, "scenario", scenario)

    diagnostics = {
        "scenario": scenario,
        "n_training_cells": int(train_sample.size),
        "overall_cv_balanced_accuracy_macro_vs_nonmacro": overall_balanced_accuracy,
        "minimum_region_cv_balanced_accuracy": float(
            np.nanmin(
                pd.DataFrame(cv_rows)["balanced_accuracy_macro_vs_nonmacro"]
            )
        ),
        "classes": "|".join(class_names),
        "maximum_iterations": int(
            np.max(final_model.named_steps["logisticregression"].n_iter_)
        ),
    }
    return prediction, maximum, pd.DataFrame(cv_rows), training_summary, diagnostics

def rank01(values: np.ndarray) -> np.ndarray:
    return rankdata(values, method="average") / (len(values) + 1.0)

def residual_correlation(
    target_matrix: np.ndarray,
    background_matrix: np.ndarray,
    adjustment: str,
) -> tuple[float, float, float, float]:
    n_cells = target_matrix.shape[0]
    spp1_rank = rank01(target_matrix[:, 0])
    hladr_rank = rank01(target_matrix[:, 1])
    background_ranks = rankdata(background_matrix, axis=0, method="average") / (
        n_cells + 1.0
    )
    background_load = np.mean(background_ranks, axis=1)

    if adjustment == "quadratic":
        design = np.column_stack(
            [np.ones(n_cells), background_load, background_load**2]
        )
    elif adjustment == "linear":
        design = np.column_stack([np.ones(n_cells), background_load])
    elif adjustment == "none":
        design = np.ones((n_cells, 1))
    else:
        raise ValueError(f"Unknown adjustment: {adjustment}")

    spp1_residual = spp1_rank - design @ np.linalg.lstsq(
        design, spp1_rank, rcond=None
    )[0]
    hladr_residual = hladr_rank - design @ np.linalg.lstsq(
        design, hladr_rank, rcond=None
    )[0]
    correlation = float(np.corrcoef(spp1_residual, hladr_residual)[0, 1])
    correlation = float(np.clip(correlation, -0.999999, 0.999999))
    fisher_z = float(np.arctanh(correlation))

    q25, q75 = np.quantile(spp1_rank, [0.25, 0.75])
    bottom = hladr_rank[spp1_rank <= q25]
    top = hladr_rank[spp1_rank >= q75]
    quartile_difference = float(np.mean(top) - np.mean(bottom))
    return correlation, fisher_z, quartile_difference, float(np.mean(background_load))

def compute_region_effects(
    cells: pd.DataFrame,
    target_matrix: np.ndarray,
    background_matrix: np.ndarray,
    macrophage_mask: np.ndarray,
    scenario: str,
    adjustment: str,
) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for region in sorted(cells.loc[cells["is_tumor"], "region"].unique()):
        indices = np.flatnonzero(
            cells["is_tumor"].to_numpy(bool)
            & (cells["region"].to_numpy(str) == region)
            & macrophage_mask
        )
        patient_values = cells.loc[indices, "patient_id"].dropna().unique()
        if len(patient_values) != 1:
            raise RuntimeError(f"Region {region} does not map to one patient")
        row: dict[str, object] = {
            "scenario": scenario,
            "adjustment": adjustment,
            "region": region,
            "patient_id": str(patient_values[0]),
            "n_macrophages": int(indices.size),
            "eligible": bool(indices.size >= 50),
            "correlation": math.nan,
            "fisher_z": math.nan,
            "hla_rank_top_minus_bottom_spp1_quartile": math.nan,
            "mean_background_load": math.nan,
        }
        if indices.size >= 50:
            corr, z_value, quartile, background = residual_correlation(
                target_matrix[indices], background_matrix[indices], adjustment
            )
            row.update(
                {
                    "correlation": corr,
                    "fisher_z": z_value,
                    "hla_rank_top_minus_bottom_spp1_quartile": quartile,
                    "mean_background_load": background,
                }
            )
        rows.append(row)
    return pd.DataFrame(rows)

def aggregate_patients(
    region_effects: pd.DataFrame, effect_column: str
) -> pd.DataFrame:
    eligible = region_effects.loc[
        region_effects["eligible"] & region_effects[effect_column].notna()
    ]
    return (
        eligible.groupby("patient_id", observed=True)
        .agg(
            patient_effect=(effect_column, "mean"),
            n_regions=("region", "nunique"),
            n_macrophages=("n_macrophages", "sum"),
        )
        .reset_index()
    )

def exact_signflip_mean(values: np.ndarray) -> float:
    values = np.asarray(values, dtype=float)
    n = values.size
    observed = abs(float(np.mean(values)))
    if n <= 20:
        pattern_ids = np.arange(1 << n, dtype=np.uint32)[:, None]
        positions = np.arange(n, dtype=np.uint32)[None, :]
        signs = 1.0 - 2.0 * ((pattern_ids >> positions) & 1).astype(float)
        permuted = np.abs(np.mean(signs * values[None, :], axis=1))
        return float(np.mean(permuted >= observed - 1e-12))
    rng = np.random.default_rng(stable_seed("signflip"))
    exceed = 0
    total = 99_999
    for _ in range(total):
        signs = rng.choice([-1.0, 1.0], size=n)
        exceed += abs(float(np.mean(signs * values))) >= observed - 1e-12
    return float((exceed + 1) / (total + 1))

def infer_patient_effects(
    patient_effects: pd.DataFrame,
    scenario: str,
    effect_scale: str,
) -> dict[str, object]:
    values = patient_effects["patient_effect"].to_numpy(float)
    if values.size == 0 or np.any(~np.isfinite(values)):
        return {
            "scenario": scenario,
            "effect_scale": effect_scale,
            "n_patients": int(values.size),
            "estimate": math.nan,
            "ci95_lower": math.nan,
            "ci95_upper": math.nan,
            "ci90_lower": math.nan,
            "ci90_upper": math.nan,
            "backtransformed_estimate": math.nan,
            "backtransformed_ci95_lower": math.nan,
            "backtransformed_ci95_upper": math.nan,
            "backtransformed_ci90_lower": math.nan,
            "backtransformed_ci90_upper": math.nan,
            "signflip_p": math.nan,
        }
    rng = np.random.default_rng(stable_seed(f"bootstrap:{scenario}"))
    draws = rng.integers(0, values.size, size=(N_BOOTSTRAP, values.size))
    bootstrap = np.mean(values[draws], axis=1)
    ci95 = np.quantile(bootstrap, [0.025, 0.975])
    ci90 = np.quantile(bootstrap, [0.05, 0.95])
    estimate = float(np.mean(values))
    if effect_scale == "fisher_z":
        transform = np.tanh
    else:
        transform = lambda value: value
    return {
        "scenario": scenario,
        "effect_scale": effect_scale,
        "n_patients": int(values.size),
        "estimate": estimate,
        "ci95_lower": float(ci95[0]),
        "ci95_upper": float(ci95[1]),
        "ci90_lower": float(ci90[0]),
        "ci90_upper": float(ci90[1]),
        "backtransformed_estimate": float(transform(estimate)),
        "backtransformed_ci95_lower": float(transform(ci95[0])),
        "backtransformed_ci95_upper": float(transform(ci95[1])),
        "backtransformed_ci90_lower": float(transform(ci90[0])),
        "backtransformed_ci90_upper": float(transform(ci90[1])),
        "signflip_p": exact_signflip_mean(values),
    }

def main() -> int:
    RESULT_DIR.mkdir(parents=True, exist_ok=True)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    required = [H5AD, CLINICAL, REGION_META]
    missing = [str(path) for path in required if not path.exists()]
    if missing:
        raise FileNotFoundError(f"Missing frozen inputs: {missing}")

    adata = ad.read_h5ad(H5AD)
    marker_names = list(map(str, adata.var_names))
    for target in TARGETS:
        if target not in marker_names:
            raise RuntimeError(f"Required target absent: {target}")
    colon_mask = adata.obs["sample"].astype(str).eq("Colon").to_numpy()
    obs = adata.obs.loc[colon_mask].reset_index(drop=True).copy()
    matrix = np.asarray(adata.X[colon_mask], dtype=np.float32)
    obs = obs.rename(columns={"cell_type": "author_cell_type"})
    obs["region"] = obs["region_num"].astype(str).map(normalize_region)

    region_metadata = pd.read_csv(REGION_META)
    region_metadata = region_metadata.loc[
        region_metadata["tissue"].astype(str).str.lower().eq("colon")
    ].copy()
    region_metadata["region"] = region_metadata["reg"].map(normalize_region)
    region_metadata["patient_id_region_file"] = (
        region_metadata["patient_number"].astype("Int64").astype(str)
    )
    region_metadata = region_metadata.rename(columns={"type": "type_region_file"})

    clinical = pd.read_excel(CLINICAL, sheet_name="sample_clinical_data_Macrophage")
    clinical = clinical.loc[clinical["tissue"].astype(str).str.lower().eq("colon")].copy()
    clinical["region_type_clinical"] = clinical["region"].astype(str)
    clinical["patient_id_clinical_file"] = (
        clinical["patient_number"].astype("Int64").astype(str)
    )
    clinical["region"] = clinical["reg"].map(normalize_region)

    metadata_audit = pd.DataFrame({"region": sorted(obs["region"].unique())})
    metadata_audit = metadata_audit.merge(
        region_metadata[
            ["region", "patient_id_region_file", "type_region_file", "donor_number"]
        ],
        on="region",
        how="left",
    ).merge(
        clinical[
            [
                "region",
                "patient_id_clinical_file",
                "region_type_clinical",
                "diagnostic_subtype",
            ]
        ],
        on="region",
        how="left",
    )
    metadata_audit["patient_match"] = (
        metadata_audit["patient_id_region_file"]
        == metadata_audit["patient_id_clinical_file"]
    )
    metadata_audit["region_type_match"] = (
        metadata_audit["type_region_file"].astype(str).str.upper()
        == metadata_audit["region_type_clinical"].astype(str).str.upper()
    )
    write_csv(metadata_audit, "matusiak2024_codex_metadata_audit.csv")
    if metadata_audit["patient_id_region_file"].isna().any():
        raise RuntimeError("One or more AnnData regions lack patient metadata")
    tumor_metadata_rows = metadata_audit["type_region_file"].astype(str).str.upper().isin(
        ["CT", "IF"]
    )
    if not metadata_audit.loc[tumor_metadata_rows, "patient_match"].all():
        raise RuntimeError("Patient identifiers disagree across public metadata files")

    patient_map = metadata_audit.set_index("region")["patient_id_region_file"]
    type_map = metadata_audit.set_index("region")["type_region_file"]
    obs["patient_id"] = obs["region"].map(patient_map)
    obs["region_type"] = obs["region"].map(type_map)
    obs["is_tumor"] = obs["region_type"].astype(str).str.upper().isin(["CT", "IF"])

    target_indices = [marker_names.index(target) for target in TARGETS]
    background_indices = [
        index for index, marker in enumerate(marker_names) if marker not in TARGETS
    ]
    background_names = [marker_names[index] for index in background_indices]
    target_matrix = matrix[:, target_indices].astype(np.float64)
    background_raw = matrix[:, background_indices].astype(np.float64)
    scaled_background, scaling_diagnostics = target_excluded_robust_scale(
        background_raw, obs["region"].to_numpy(str), background_names
    )
    write_csv(scaling_diagnostics, "matusiak2024_codex_target_excluded_scaling.csv")

    obs["anchor_class"] = obs["author_cell_type"].astype(str).map(anchor_class)
    labels = obs["anchor_class"].fillna("").to_numpy(str)
    anchor_mask = obs["anchor_class"].notna().to_numpy()
    tumor_mask = obs["is_tumor"].to_numpy(bool)

    feature_specs = {
        "full_target_excluded": np.ones(len(background_names), dtype=bool),
        "exclude_folr2_lyve1": np.array(
            [name not in {"FOLR2", "LYVE1"} for name in background_names],
            dtype=bool,
        ),
    }
    classifier_outputs: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    cv_tables: list[pd.DataFrame] = []
    training_tables: list[pd.DataFrame] = []
    classifier_diagnostics: list[dict[str, object]] = []
    feature_rows: list[dict[str, object]] = []
    for scenario, feature_mask in feature_specs.items():
        prediction, probability, cv, training, diagnostics = build_classifier(
            scaled_background[:, feature_mask],
            obs["region"].to_numpy(str),
            labels,
            anchor_mask,
            tumor_mask,
            scenario,
        )
        classifier_outputs[scenario] = (prediction, probability)
        cv_tables.append(cv)
        training_tables.append(training)
        classifier_diagnostics.append(diagnostics)
        for marker, included in zip(background_names, feature_mask):
            feature_rows.append(
                {
                    "scenario": scenario,
                    "marker": marker,
                    "included": bool(included),
                    "target_excluded": False,
                    "exclusion_reason": "included"
                    if included
                    else "frozen_FOLR2_LYVE1_sensitivity_exclusion",
                }
            )
        for target in TARGETS:
            feature_rows.append(
                {
                    "scenario": scenario,
                    "marker": target,
                    "included": False,
                    "target_excluded": True,
                    "exclusion_reason": "primary_target_exclusion",
                }
            )
    cv_table = pd.concat(cv_tables, ignore_index=True)
    write_csv(cv_table, "matusiak2024_codex_classifier_region_cv.csv")
    write_csv(
        pd.concat(training_tables, ignore_index=True),
        "matusiak2024_codex_classifier_training_balance.csv",
    )
    write_csv(
        pd.DataFrame(classifier_diagnostics),
        "matusiak2024_codex_classifier_diagnostics.csv",
    )
    write_csv(
        pd.DataFrame(feature_rows), "matusiak2024_codex_classifier_features.csv"
    )

    primary_prediction, primary_probability = classifier_outputs["full_target_excluded"]
    reduced_prediction, reduced_probability = classifier_outputs["exclude_folr2_lyve1"]
    assignment_rows: list[dict[str, object]] = []
    for scenario, (prediction, probability) in classifier_outputs.items():
        for threshold in [0.60, 0.70, 0.80]:
            assigned = np.where(probability >= threshold, prediction, "Unassigned")
            for lineage in SOURCE_ORDER:
                assignment_rows.append(
                    {
                        "scenario": scenario,
                        "probability_threshold": threshold,
                        "lineage": lineage,
                        "n_tumor_cells": int(np.sum(tumor_mask & (assigned == lineage))),
                        "fraction_tumor_cells": float(
                            np.mean(assigned[tumor_mask] == lineage)
                        ),
                    }
                )
    assignment_summary = pd.DataFrame(assignment_rows)
    write_csv(assignment_summary, "matusiak2024_codex_assignment_summary.csv")
    withheld_rows: list[dict[str, object]] = []
    withheld_mask = tumor_mask & (
        obs["author_cell_type"].astype(str).to_numpy() == WITHHELD_AUTHOR_LABEL
    )
    for scenario, (prediction, probability) in classifier_outputs.items():
        for threshold in [0.60, 0.70, 0.80]:
            assigned = np.where(probability >= threshold, prediction, "Unassigned")
            denominator = int(withheld_mask.sum())
            for lineage in SOURCE_ORDER:
                count = int(np.sum(withheld_mask & (assigned == lineage)))
                withheld_rows.append(
                    {
                        "scenario": scenario,
                        "probability_threshold": threshold,
                        "assigned_lineage": lineage,
                        "n_withheld_author_spp1_macs": count,
                        "fraction_withheld_author_spp1_macs": count / denominator,
                        "denominator": denominator,
                    }
                )
    write_csv(
        pd.DataFrame(withheld_rows),
        "matusiak2024_codex_withheld_spp1_macs_assignment.csv",
    )

    mask_specs: dict[str, tuple[np.ndarray, str]] = {
        "primary_p070_quadratic": (
            (primary_prediction == "Macrophage")
            & (primary_probability >= PRIMARY_PROBABILITY),
            "quadratic",
        ),
        "probability_p060_quadratic": (
            (primary_prediction == "Macrophage") & (primary_probability >= 0.60),
            "quadratic",
        ),
        "probability_p080_quadratic": (
            (primary_prediction == "Macrophage") & (primary_probability >= 0.80),
            "quadratic",
        ),
        "feature_reduced_p070_quadratic": (
            (reduced_prediction == "Macrophage") & (reduced_probability >= 0.70),
            "quadratic",
        ),
        "primary_p070_unadjusted": (
            (primary_prediction == "Macrophage")
            & (primary_probability >= PRIMARY_PROBABILITY),
            "none",
        ),
        "primary_p070_linear": (
            (primary_prediction == "Macrophage")
            & (primary_probability >= PRIMARY_PROBABILITY),
            "linear",
        ),
        "author_broad_macrophage_target_aware": (
            obs["author_cell_type"].astype(str).isin(AUTHOR_BROAD_MACRO).to_numpy(),
            "quadratic",
        ),
    }

    all_region_effects: list[pd.DataFrame] = []
    all_patient_effects: list[pd.DataFrame] = []
    sensitivity_rows: list[dict[str, object]] = []
    patient_effect_lookup: dict[str, pd.DataFrame] = {}
    for scenario, (macro_mask, adjustment) in mask_specs.items():
        region_effects = compute_region_effects(
            obs,
            target_matrix,
            background_raw,
            macro_mask,
            scenario,
            adjustment,
        )
        patient_effects = aggregate_patients(region_effects, "fisher_z")
        patient_effects.insert(0, "scenario", scenario)
        summary = infer_patient_effects(patient_effects, scenario, "fisher_z")
        all_region_effects.append(region_effects)
        all_patient_effects.append(patient_effects)
        sensitivity_rows.append(summary)
        patient_effect_lookup[scenario] = patient_effects

    primary_regions = all_region_effects[0]
    quartile_patients = aggregate_patients(
        primary_regions, "hla_rank_top_minus_bottom_spp1_quartile"
    )
    quartile_summary = infer_patient_effects(
        quartile_patients, "primary_top_minus_bottom_quartile", "rank_difference"
    )
    sensitivity_rows.append(quartile_summary)

    region_effects_all = pd.concat(all_region_effects, ignore_index=True)
    patient_effects_all = pd.concat(all_patient_effects, ignore_index=True)
    sensitivity_summary = pd.DataFrame(sensitivity_rows)
    write_csv(region_effects_all, "matusiak2024_codex_region_topology_effects.csv")
    write_csv(patient_effects_all, "matusiak2024_codex_patient_topology_effects.csv")
    write_csv(sensitivity_summary, "matusiak2024_codex_topology_summary.csv")

    return 0

if __name__ == '__main__':
    main()
