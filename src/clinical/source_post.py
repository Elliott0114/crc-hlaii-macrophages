from __future__ import annotations

import gzip

import hashlib

import itertools

from pathlib import Path

from scipy.io import mmread

import numpy as np

import pandas as pd

from workflow_paths import ROOT, CODE_ROOT

DATA_DIR = ROOT / "data" / "external_validation" / "gse205506"

SOURCE_DIR = DATA_DIR / "CRC_ICB_source"

TABLE_DIR = ROOT / "results/source_tables"

SAMPLE_INVENTORY = TABLE_DIR / "gse205506_ici_sample_inventory.csv"

CLINICAL_XLSX = SOURCE_DIR / "S153561082300137X-mmc2.xlsx"

BASE_SEED = 20260710

BOOTSTRAPS = 10_000

RAREFACTION_ITERATIONS = 1_000

PRIMARY_MIN_MYELOID = 20

TARGETS = ["CSF1R", "MMP9", "SPP1", "S100A9"]

PROGRAMS = {
    "myeloid": ["LYZ", "LST1", "TYROBP", "CD68", "CD14", "MS4A7", "FCGR3A"],
    "apc_mhcii": ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA"],
    "spp1_macrophage": ["APOE", "LGALS3", "TREM2"],
    "neutrophil": ["S100A8", "FCGR3B", "CSF3R", "MPO", "ELANE", "PRTN3"],
}

BROAD_MARKERS = {
    "myeloid": PROGRAMS["myeloid"],
    "t_nk": ["CD3D", "CD3E", "CD2", "TRAC", "NKG7", "GNLY"],
    "b_plasma": ["MS4A1", "CD79A", "CD79B", "MZB1", "JCHAIN"],
    "epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19", "CEACAM5"],
    "fibroblast": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "ACTA2"],
    "endothelial": ["PECAM1", "VWF", "KDR", "ENG", "CLDN5"],
}

PRIMARY_ENDPOINTS = {
    "program_apc_mhcii": {"direction": 1, "label": "APC/MHC-II program", "expected": "pCR higher"},
    "target_SPP1": {"direction": -1, "label": "SPP1", "expected": "pCR lower"},
    "program_neutrophil": {"direction": -1, "label": "target-free neutrophil program", "expected": "pCR lower"},
}

OUTCOME_BOUNDARY = (
    "Independent observational pCR association in dMMR/MSI-H neoadjuvant PD-1-treated CRC; "
    "not a response classifier, causal treatment mechanism, pMMR/MSS generalization, target engagement, efficacy, or actionability."
)

def require(path: Path) -> Path:
    if not path.exists():
        raise FileNotFoundError(path)
    return path

def stable_seed(*parts: object) -> int:
    digest = hashlib.sha256("|".join(map(str, parts)).encode("utf-8")).digest()
    return (BASE_SEED + int.from_bytes(digest[:8], "little")) % (2**32 - 1)

def holm_adjust(values: pd.Series) -> pd.Series:
    p = pd.to_numeric(values, errors="coerce").to_numpy(dtype=float)
    out = np.full(len(p), np.nan)
    valid = np.flatnonzero(np.isfinite(p))
    if not len(valid):
        return pd.Series(out, index=values.index)
    order = valid[np.argsort(p[valid])]
    adjusted = np.maximum.accumulate(p[order] * (len(valid) - np.arange(len(valid))))
    out[order] = np.minimum(adjusted, 1.0)
    return pd.Series(out, index=values.index)

def read_clinical() -> pd.DataFrame:
    raw = pd.read_excel(require(CLINICAL_XLSX), header=None)
    patient_mask = raw.iloc[:, 1].astype(str).str.fullmatch(r"P\d+")
    table = raw.loc[patient_mask, :11].copy()
    table.columns = [
        "treatment_regimen",
        "patient_id",
        "tumor_anatomical_location",
        "mmr_defective_protein",
        "microsatellite_status",
        "clinical_stage",
        "sex",
        "age",
        "pre_treatment_tumor_available",
        "post_treatment_tumor_available",
        "post_treatment_normal_available",
        "treatment_response",
    ]
    table["treatment_regimen"] = table["treatment_regimen"].ffill().astype(str).str.strip()
    table["patient_id"] = table["patient_id"].astype(str).str.strip()
    table["treatment_response"] = table["treatment_response"].astype(str).str.strip()
    table["pcr"] = table["treatment_response"].eq("pCR").astype(int)
    table["regimen_class"] = np.where(
        table["treatment_regimen"].str.contains("celecoxib", case=False, na=False),
        "anti_pd1_celecoxib",
        "anti_pd1",
    )
    table["colon_only"] = ~table["tumor_anatomical_location"].astype(str).str.contains("rectum", case=False, na=False)
    table["age"] = pd.to_numeric(table["age"], errors="coerce")
    for column in [
        "pre_treatment_tumor_available",
        "post_treatment_tumor_available",
        "post_treatment_normal_available",
    ]:
        table[column] = table[column].astype(str).str.upper().eq("Y")
    if table["patient_id"].duplicated().any() or len(table) != 19:
        raise ValueError("Clinical Table S1 did not resolve to 19 unique patients")
    if table["pcr"].sum() != 15 or (1 - table["pcr"]).sum() != 4:
        raise ValueError("Unexpected GSE205506 response distribution")
    return table.reset_index(drop=True)

def read_samples(clinical: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    samples = pd.read_csv(require(SAMPLE_INVENTORY))
    samples["sampling_stage"] = np.select(
        [
            samples["tissue_status"].eq("tumor") & samples["treatment_class"].eq("untreated"),
            samples["tissue_status"].eq("tumor") & ~samples["treatment_class"].eq("untreated"),
            samples["tissue_status"].eq("normal"),
        ],
        ["pre_treatment_tumor", "post_treatment_tumor", "post_treatment_normal"],
        default="unmapped",
    )
    samples = samples.merge(
        clinical[
            [
                "patient_id",
                "treatment_response",
                "pcr",
                "regimen_class",
                "colon_only",
                "clinical_stage",
                "age",
                "sex",
            ]
        ],
        on="patient_id",
        how="left",
        validate="many_to_one",
    )
    if samples["pcr"].isna().any() or (samples["sampling_stage"] == "unmapped").any():
        raise ValueError("Sample-to-clinical mapping is incomplete")

    audit_rows = []
    stage_to_column = {
        "pre_treatment_tumor": "pre_treatment_tumor_available",
        "post_treatment_tumor": "post_treatment_tumor_available",
        "post_treatment_normal": "post_treatment_normal_available",
    }
    for _, patient in clinical.iterrows():
        observed = samples[samples["patient_id"].eq(patient["patient_id"])]
        for stage, column in stage_to_column.items():
            observed_present = bool(observed["sampling_stage"].eq(stage).any())
            expected_present = bool(patient[column])
            audit_rows.append(
                {
                    "patient_id": patient["patient_id"],
                    "sampling_stage": stage,
                    "expected_present_table_s1": expected_present,
                    "observed_present_geo": observed_present,
                    "mapping_status": "pass" if expected_present == observed_present else "fail",
                }
            )
    return samples, pd.DataFrame(audit_rows)

def read_features(path: Path) -> pd.DataFrame:
    table = pd.read_csv(path, sep="\t", header=None)
    if table.shape[1] == 2:
        table[2] = "Gene Expression"
    table = table.iloc[:, :3]
    table.columns = ["gene_id", "gene_symbol", "feature_type"]
    return table

def robust_mito_threshold(values: np.ndarray) -> float:
    if not len(values):
        return np.nan
    median = float(np.median(values))
    mad = float(np.median(np.abs(values - median)) * 1.4826)
    return min(0.25, max(0.05, median + 3 * mad))

def equal_cell_rarefaction(
    selected_counts: dict[str, np.ndarray],
    umi: np.ndarray,
    keep: np.ndarray,
    sample_id: str,
) -> dict[str, float]:
    indices = np.flatnonzero(keep)
    output_names = ["program_apc_mhcii", "target_SPP1", "program_neutrophil"]
    if len(indices) < PRIMARY_MIN_MYELOID:
        return {f"rarefied20_{name}": np.nan for name in output_names}
    rng = np.random.default_rng(stable_seed(sample_id, "equal_cell_rarefaction20"))
    if len(indices) == PRIMARY_MIN_MYELOID:
        sampled = indices.reshape(1, -1)
    else:
        sampled = np.vstack(
            [
                rng.choice(indices, PRIMARY_MIN_MYELOID, replace=False)
                for _ in range(RAREFACTION_ITERATIONS)
            ]
        )
    library_sums = umi[sampled].sum(axis=1)

    def gene_log_cpm(gene: str) -> np.ndarray:
        raw = selected_counts[gene][sampled].sum(axis=1)
        return np.log1p(raw / np.maximum(library_sums, 1) * 1_000_000)

    values = {
        "target_SPP1": gene_log_cpm("SPP1"),
        "program_apc_mhcii": np.mean(
            np.vstack([gene_log_cpm(gene) for gene in PROGRAMS["apc_mhcii"]]), axis=0
        ),
        "program_neutrophil": np.mean(
            np.vstack([gene_log_cpm(gene) for gene in PROGRAMS["neutrophil"]]), axis=0
        ),
    }
    return {f"rarefied20_{name}": float(np.median(values[name])) for name in output_names}

def extract_sample(sample: pd.Series) -> tuple[list[dict[str, object]], dict[str, object]]:
    feature_path = ROOT / str(sample["features_file"])
    matrix_path = ROOT / str(sample["matrix_file"])
    features = read_features(feature_path)
    with gzip.open(matrix_path, "rb") as handle:
        matrix = mmread(handle).tocsc()

    umi = np.asarray(matrix.sum(axis=0)).ravel().astype(float)
    n_genes = np.diff(matrix.indptr)
    initial = (n_genes >= 500) & (n_genes <= 5_000) & (umi >= 400) & (umi <= 25_000)
    is_gene_expression = features["feature_type"].eq("Gene Expression").to_numpy()
    mito_rows = np.flatnonzero(
        features["gene_symbol"].astype(str).str.upper().str.startswith("MT-").to_numpy() & is_gene_expression
    )
    mito_fraction = np.asarray(matrix[mito_rows, :].sum(axis=0)).ravel() / np.maximum(umi, 1)

    wanted = sorted(set(TARGETS).union(*PROGRAMS.values()).union(*BROAD_MARKERS.values()))
    selected_counts: dict[str, np.ndarray] = {}
    available: dict[str, bool] = {}
    for gene in wanted:
        rows = np.flatnonzero(features["gene_symbol"].eq(gene).to_numpy() & is_gene_expression)
        selected_counts[gene] = (
            np.asarray(matrix[rows, :].sum(axis=0)).ravel().astype(float) if len(rows) else np.zeros(matrix.shape[1])
        )
        available[gene] = bool(len(rows))

    log_cp10k = {gene: np.log1p(values / np.maximum(umi, 1) * 10_000) for gene, values in selected_counts.items()}
    broad_scores = {
        name: np.mean(np.vstack([log_cp10k[gene] for gene in genes]), axis=0)
        for name, genes in BROAD_MARKERS.items()
    }
    broad_names = list(broad_scores)
    broad_matrix = np.vstack([broad_scores[name] for name in broad_names])
    broad_label = np.asarray(broad_names)[np.argmax(broad_matrix, axis=0)]
    myeloid_detected = np.sum(np.vstack([selected_counts[gene] > 0 for gene in PROGRAMS["myeloid"]]), axis=0)
    preliminary = (
        initial
        & (broad_label == "myeloid")
        & (broad_scores["myeloid"] > 0.05)
        & (myeloid_detected >= 2)
    )
    mito_threshold = robust_mito_threshold(mito_fraction[preliminary])
    scenario_masks = {
        "primary_robust_mito": preliminary & (mito_fraction <= mito_threshold),
        "sensitivity_fixed_mito20": preliminary & (mito_fraction <= 0.20),
        "sensitivity_fixed_mito25": preliminary & (mito_fraction <= 0.25),
    }

    rows = []
    for scenario, keep in scenario_masks.items():
        n_kept = int(keep.sum())
        library_sum = float(umi[keep].sum())
        row: dict[str, object] = {
            "sample_id": sample["sample_id"],
            "geo_accession": sample["geo_accession"],
            "patient_id": sample["patient_id"],
            "sampling_stage": sample["sampling_stage"],
            "tissue_status": sample["tissue_status"],
            "regimen_class": sample["regimen_class"],
            "treatment_response": sample["treatment_response"],
            "pcr": int(sample["pcr"]),
            "colon_only": bool(sample["colon_only"]),
            "qc_scenario": scenario,
            "n_myeloid_cells": n_kept,
            "myeloid_library_sum": library_sum,
        }
        for gene in TARGETS:
            raw_sum = float(selected_counts[gene][keep].sum())
            row[f"target_{gene}"] = float(np.log1p(raw_sum / library_sum * 1_000_000)) if library_sum > 0 else np.nan
            row[f"detection_{gene}"] = float(np.mean(selected_counts[gene][keep] > 0)) if n_kept else np.nan
        for gene in sorted(set(PROGRAMS["apc_mhcii"] + PROGRAMS["neutrophil"])):
            raw_sum = float(selected_counts[gene][keep].sum())
            row[f"gene_{gene}"] = float(np.log1p(raw_sum / library_sum * 1_000_000)) if library_sum > 0 else np.nan
        for program, genes in PROGRAMS.items():
            values = []
            for gene in genes:
                raw_sum = float(selected_counts[gene][keep].sum())
                values.append(np.log1p(raw_sum / library_sum * 1_000_000) if library_sum > 0 else np.nan)
            row[f"program_{program}"] = float(np.nanmean(values)) if np.isfinite(values).any() else np.nan
        if scenario == "primary_robust_mito":
            row.update(equal_cell_rarefaction(selected_counts, umi, keep, str(sample["sample_id"])))
        else:
            row.update(
                {
                    "rarefied20_program_apc_mhcii": np.nan,
                    "rarefied20_target_SPP1": np.nan,
                    "rarefied20_program_neutrophil": np.nan,
                }
            )
        rows.append(row)

    qc = {
        "sample_id": sample["sample_id"],
        "patient_id": sample["patient_id"],
        "sampling_stage": sample["sampling_stage"],
        "regimen_class": sample["regimen_class"],
        "treatment_response": sample["treatment_response"],
        "n_matrix_barcodes": matrix.shape[1],
        "n_initial_qc": int(initial.sum()),
        "n_preliminary_target_free_myeloid": int(preliminary.sum()),
        "n_primary_myeloid": int(scenario_masks["primary_robust_mito"].sum()),
        "n_fixed_mito20_myeloid": int(scenario_masks["sensitivity_fixed_mito20"].sum()),
        "n_fixed_mito25_myeloid": int(scenario_masks["sensitivity_fixed_mito25"].sum()),
        "myeloid_mito_threshold": mito_threshold,
        "target_free_gate": True,
        "all_program_genes_available": all(available[gene] for genes in PROGRAMS.values() for gene in genes),
    }
    return rows, qc

def build_sample_features(samples: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    feature_rows: list[dict[str, object]] = []
    qc_rows: list[dict[str, object]] = []
    for index, sample in samples.iterrows():
        rows, qc = extract_sample(sample)
        feature_rows.extend(rows)
        qc_rows.append(qc)
        print(
            f"GSE205506 sample {index + 1}/{len(samples)}: {sample['sample_id']} "
            f"initial={qc['n_initial_qc']} myeloid={qc['n_primary_myeloid']}",
            flush=True,
        )
    return pd.DataFrame(feature_rows), pd.DataFrame(qc_rows)

def cliff_delta(case: np.ndarray, control: np.ndarray) -> float:
    if not len(case) or not len(control):
        return np.nan
    return float(np.sign(case[:, None] - control[None, :]).mean())

def bootstrap_effect(case: np.ndarray, control: np.ndarray, seed: int) -> tuple[float, float, float, float]:
    rng = np.random.default_rng(seed)
    cliff_values = np.empty(BOOTSTRAPS)
    median_values = np.empty(BOOTSTRAPS)
    for i in range(BOOTSTRAPS):
        sampled_case = rng.choice(case, len(case), replace=True)
        sampled_control = rng.choice(control, len(control), replace=True)
        cliff_values[i] = cliff_delta(sampled_case, sampled_control)
        median_values[i] = np.median(sampled_case) - np.median(sampled_control)
    cliff_ci = np.quantile(cliff_values, [0.025, 0.975])
    median_ci = np.quantile(median_values, [0.025, 0.975])
    return float(cliff_ci[0]), float(cliff_ci[1]), float(median_ci[0]), float(median_ci[1])

def enumerate_non_pcr_masks(response: np.ndarray, strata: np.ndarray | None = None) -> list[np.ndarray]:
    n = len(response)
    if strata is None:
        k = int((response == 0).sum())
        masks = []
        for indices in itertools.combinations(range(n), k):
            mask = np.zeros(n, dtype=bool)
            mask[list(indices)] = True
            masks.append(mask)
        return masks

    group_options = []
    for group in pd.unique(strata):
        indices = np.flatnonzero(strata == group)
        k = int(((response == 0) & (strata == group)).sum())
        group_options.append([tuple(choice) for choice in itertools.combinations(indices, k)])
    masks = []
    for selected in itertools.product(*group_options):
        mask = np.zeros(n, dtype=bool)
        for indices in selected:
            mask[list(indices)] = True
        masks.append(mask)
    return masks

def exact_max_t(
    aligned_values: np.ndarray,
    response: np.ndarray,
    strata: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, int]:
    scales = np.nanstd(aligned_values, axis=0, ddof=1)
    scales[~np.isfinite(scales) | (scales == 0)] = 1.0
    observed_non = response == 0

    def statistics(non_mask: np.ndarray) -> np.ndarray:
        pcr_mask = ~non_mask
        return (
            np.nanmean(aligned_values[pcr_mask, :], axis=0)
            - np.nanmean(aligned_values[non_mask, :], axis=0)
        ) / scales

    observed = statistics(observed_non)
    masks = enumerate_non_pcr_masks(response, strata=strata)
    permuted = np.vstack([statistics(mask) for mask in masks])
    raw_p = np.mean(np.abs(permuted) >= np.abs(observed), axis=0)
    max_stat = np.max(np.abs(permuted), axis=1)
    max_t_p = np.asarray([np.mean(max_stat >= abs(value)) for value in observed])
    return raw_p, max_t_p, len(masks)

def analyze_response(
    data: pd.DataFrame,
    analysis_id: str,
    analysis_unit: str = "patient_post_treatment_tumor_myeloid_pseudobulk",
    claim_boundary: str = OUTCOME_BOUNDARY,
) -> pd.DataFrame:
    features = list(PRIMARY_ENDPOINTS)
    data = data.dropna(subset=["pcr", *features]).drop_duplicates("patient_id").copy()
    if data["pcr"].nunique() < 2 or min(data["pcr"].value_counts()) < 2:
        return pd.DataFrame()
    directions = np.asarray([PRIMARY_ENDPOINTS[feature]["direction"] for feature in features])
    original_values = data[features].to_numpy(dtype=float)
    aligned_values = original_values * directions
    response = data["pcr"].to_numpy(dtype=int)
    raw_p, max_t_p, n_permutations = exact_max_t(aligned_values, response)
    stratified_raw, stratified_max_t, n_stratified = exact_max_t(
        aligned_values,
        response,
        strata=data["regimen_class"].astype(str).to_numpy(),
    )

    rows = []
    for index, feature in enumerate(features):
        pcr_original = original_values[response == 1, index]
        non_original = original_values[response == 0, index]
        pcr_aligned = aligned_values[response == 1, index]
        non_aligned = aligned_values[response == 0, index]
        cliff = cliff_delta(pcr_aligned, non_aligned)
        cliff_low, cliff_high, median_low, median_high = bootstrap_effect(
            pcr_aligned,
            non_aligned,
            stable_seed(analysis_id, feature),
        )
        loo = []
        for patient in data.loc[data["pcr"].eq(0), "patient_id"]:
            keep = ~data["patient_id"].eq(patient).to_numpy()
            loo.append(cliff_delta(aligned_values[keep & (response == 1), index], aligned_values[keep & (response == 0), index]))
        rows.append(
            {
                "analysis_id": analysis_id,
                "feature": feature,
                "feature_label": PRIMARY_ENDPOINTS[feature]["label"],
                "expected_direction": PRIMARY_ENDPOINTS[feature]["expected"],
                "n_patients": len(data),
                "n_pcr": int((response == 1).sum()),
                "n_non_pcr": int((response == 0).sum()),
                "pcr_median": float(np.median(pcr_original)),
                "non_pcr_median": float(np.median(non_original)),
                "median_pcr_minus_non_pcr": float(np.median(pcr_original) - np.median(non_original)),
                "oriented_median_difference": float(np.median(pcr_aligned) - np.median(non_aligned)),
                "oriented_median_ci_low": median_low,
                "oriented_median_ci_high": median_high,
                "oriented_cliff_delta": cliff,
                "oriented_cliff_ci_low": cliff_low,
                "oriented_cliff_ci_high": cliff_high,
                "exact_two_sided_p": float(raw_p[index]),
                "exact_maxT_fwer_p": float(max_t_p[index]),
                "n_exact_label_permutations": n_permutations,
                "regimen_stratified_exact_p": float(stratified_raw[index]),
                "regimen_stratified_maxT_fwer_p": float(stratified_max_t[index]),
                "n_regimen_stratified_permutations": n_stratified,
                "leave_one_non_pcr_positive_fraction": float(np.mean(np.asarray(loo) > 0)) if loo else np.nan,
                "analysis_unit": analysis_unit,
                "claim_boundary": claim_boundary,
            }
        )
    table = pd.DataFrame(rows)
    table["exact_holm_p"] = holm_adjust(table["exact_two_sided_p"])
    return table

def build_response_analyses(sample_features: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    post = sample_features[sample_features["sampling_stage"].eq("post_treatment_tumor")].copy()
    primary_data = post[
        post["qc_scenario"].eq("primary_robust_mito")
        & post["n_myeloid_cells"].ge(PRIMARY_MIN_MYELOID)
    ]
    primary = analyze_response(primary_data, "primary_robust_mito_min20")

    specifications = [
        ("primary_robust_mito_min10", "primary_robust_mito", 10, None),
        ("primary_robust_mito_min30", "primary_robust_mito", 30, None),
        ("fixed_mito20_min20", "sensitivity_fixed_mito20", 20, None),
        ("fixed_mito25_min20", "sensitivity_fixed_mito25", 20, None),
        ("primary_colon_only_min20", "primary_robust_mito", 20, "colon"),
        ("primary_anti_pd1_only_min10", "primary_robust_mito", 10, "anti_pd1"),
    ]
    sensitivity_rows = []
    for analysis_id, scenario, minimum, subset in specifications:
        selected = post[post["qc_scenario"].eq(scenario) & post["n_myeloid_cells"].ge(minimum)].copy()
        if subset == "colon":
            selected = selected[selected["colon_only"]]
        if subset == "anti_pd1":
            selected = selected[selected["regimen_class"].eq("anti_pd1")]
        result = analyze_response(selected, analysis_id)
        if not result.empty:
            sensitivity_rows.append(result)
    rarefied = post[
        post["qc_scenario"].eq("primary_robust_mito")
        & post["n_myeloid_cells"].ge(PRIMARY_MIN_MYELOID)
    ].copy()
    for feature in PRIMARY_ENDPOINTS:
        rarefied[feature] = rarefied[f"rarefied20_{feature}"]
    rarefied_result = analyze_response(
        rarefied,
        "primary_equal_cell_rarefaction20",
        analysis_unit="patient_post_treatment_tumor_equal_20_myeloid_cells",
        claim_boundary=(
            "Technical equal-cell-count rarefaction sensitivity; 1,000 within-sample subsamples when more than "
            "20 cells were available. It is not an independent cohort or additional biological sample size."
        ),
    )
    if not rarefied_result.empty:
        sensitivity_rows.append(rarefied_result)
    sensitivity = pd.concat(sensitivity_rows, ignore_index=True) if sensitivity_rows else pd.DataFrame()
    if not sensitivity.empty:
        positive_fraction = sensitivity.groupby("feature")["oriented_cliff_delta"].apply(lambda values: values.gt(0).mean())
        primary["sensitivity_positive_direction_fraction"] = primary["feature"].map(positive_fraction)
    else:
        primary["sensitivity_positive_direction_fraction"] = np.nan
    primary["replication_tier"] = np.select(
        [
            primary["oriented_cliff_delta"].gt(0)
            & primary["oriented_cliff_ci_low"].gt(0)
            & primary["exact_maxT_fwer_p"].lt(0.05),
            primary["oriented_cliff_delta"].gt(0) & primary["oriented_cliff_ci_low"].gt(0),
            primary["oriented_cliff_delta"].gt(0),
        ],
        [
            "familywise_and_interval_supported",
            "direction_and_interval_supported_but_not_familywise",
            "directionally_concordant_imprecise",
        ],
        default="direction_not_replicated",
    )
    return primary, sensitivity
