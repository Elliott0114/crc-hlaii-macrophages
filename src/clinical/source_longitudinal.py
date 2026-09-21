from __future__ import annotations

import gzip

import re

import shlex

from pathlib import Path

from scipy import stats

import numpy as np

import pandas as pd

from workflow_paths import ROOT, CODE_ROOT

DATA_DIR = ROOT / "data" / "external_validation" / "gse236581"

METADATA = DATA_DIR / "GSE236581_CRC-ICB_metadata.txt.gz"

CLINICAL_XLSX = DATA_DIR / "S1535610824002344_mmc2_table_s1.xlsx"

MIN_MYELIOD_CELLS = 20

MIN_TARGET_POSITIVE = 3

MIN_STATE_TOTAL_CELLS_FOR_INFERENCE = 100

MIN_STATE_PATIENTS_FOR_INFERENCE = 10

TARGETS = ["CSF1R", "MMP9", "SPP1", "S100A9"]

MYELOID_STATES = ["monocyte_macrophage", "apc_dendritic", "spp1_macrophage", "neutrophil"]

PROGRAMS = {
    "myeloid": ["LYZ", "LST1", "TYROBP", "CD68", "CD14", "MS4A7", "FCGR3A"],
    "apc_mhcii": ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA"],
    "spp1_macrophage": ["APOE", "LGALS3", "TREM2"],
    "neutrophil": ["S100A8", "FCGR3B", "CSF3R", "MPO", "ELANE", "PRTN3"],
}

COUPLING_PAIRS = {
    "CSF1R__apc_mhcii": ("CSF1R", "apc_mhcii"),
    "CSF1R__spp1_macrophage": ("CSF1R", "spp1_macrophage"),
    "MMP9__neutrophil": ("MMP9", "neutrophil"),
}

def require(path: Path) -> Path:
    if not path.exists():
        raise FileNotFoundError(path)
    return path

def source_sample_id(label: object) -> str:
    text = str(label).strip()
    return re.sub(r"^CRC(?=\d)", "P", text)

def reference_state(major: str, subtype: str) -> str:
    if subtype.startswith("c53_Neu_"):
        return "neutrophil"
    if subtype.startswith(("c54_pDC_", "c55_pDC_", "c56_tDC_", "c57_cDC_", "c58_cDC_", "c59_cDC_", "c60_cDC_")):
        return "apc_dendritic"
    if subtype.startswith("c64_Mph_SPP1"):
        return "spp1_macrophage"
    if subtype.startswith("c52_Mast_"):
        return "mast"
    if major == "Mye":
        return "monocyte_macrophage"
    return "other"

def read_clinical() -> tuple[pd.DataFrame, pd.DataFrame]:
    clinical = pd.read_excel(require(CLINICAL_XLSX), sheet_name="scRNA-seq patient meta", header=1)
    clinical = clinical.rename(
        columns={
            "Patient ID": "patient_id",
            "Cancer Type": "cancer_type",
            "dMMR/pMMR": "mmr_status",
            "MSI/MSS": "msi_status",
            "Tumor Regression Ratio": "tumor_regression_ratio",
            "Response": "response",
            "TRG status": "trg_status",
            "Treatment Regimen": "treatment_regimen",
        }
    )
    clinical["patient_id"] = clinical["patient_id"].astype(str).str.strip()
    clinical["tumor_regression_ratio"] = pd.to_numeric(clinical["tumor_regression_ratio"], errors="coerce")
    clinical["response"] = clinical["response"].astype(str).str.strip()
    clinical["response_ordinal"] = clinical["response"].map({"SD": 0.0, "PR": 1.0, "CR": 2.0})
    clinical["dmmr"] = clinical["mmr_status"].astype(str).str.strip().eq("dMMR").astype(int)
    clinical["treatment_regimen"] = clinical["treatment_regimen"].astype(str).str.replace(r"\s+", " ", regex=True).str.strip()
    clinical["combination_chemotherapy"] = clinical["treatment_regimen"].str.contains("CapeOx", case=False, na=False).astype(int)
    clinical["crc_only"] = clinical["cancer_type"].astype(str).str.strip().eq("CRC")

    samples = pd.read_excel(require(CLINICAL_XLSX), sheet_name="scRNA-seq sample meta", header=1)
    samples = samples.rename(
        columns={
            "Sample ID": "source_sample_id",
            "Patient ID": "patient_id",
            "Biopsy Site": "biopsy_site",
            "Treatment Stage": "treatment_stage",
            "Sampling Stage": "sampling_stage",
            "Treatment point": "treatment_point",
        }
    )
    for column in ["source_sample_id", "patient_id", "biopsy_site", "treatment_stage", "sampling_stage", "treatment_point"]:
        samples[column] = samples[column].astype(str).str.strip()
    return clinical, samples

def read_metadata(samples: pd.DataFrame) -> pd.DataFrame:
    with gzip.open(require(METADATA), "rt", encoding="utf-8") as handle:
        header = shlex.split(handle.readline().strip())
    columns = ["cell_barcode"] + header
    usecols = ["nCount_RNA", "Ident", "Patient", "Tissue", "MajorCellType", "SubCellType"]
    table = pd.read_csv(
        METADATA,
        sep=" ",
        quotechar='"',
        engine="python",
        names=columns,
        skiprows=1,
        usecols=usecols,
    )
    table = table.rename(columns={"Patient": "patient_id"})
    table["patient_id"] = table["patient_id"].astype(str).str.strip()
    table["source_sample_id"] = table["Ident"].map(source_sample_id)
    table["nCount_RNA"] = pd.to_numeric(table["nCount_RNA"], errors="coerce").fillna(0.0)
    sample_map = samples[["source_sample_id", "patient_id", "biopsy_site", "treatment_stage"]].drop_duplicates()
    table = table.merge(
        sample_map,
        on=["source_sample_id", "patient_id"],
        how="left",
        validate="many_to_one",
    )
    missing=table[['biopsy_site','treatment_stage']].isna().any(axis=1)
    if missing.any():
        keys=table.loc[missing,['source_sample_id','patient_id']].drop_duplicates().to_dict('records')
        raise ValueError(f"Incomplete clinical sample mapping: {keys}")
    table["reference_state"] = [
        reference_state(str(major), str(subtype))
        for major, subtype in zip(table["MajorCellType"], table["SubCellType"], strict=False)
    ]
    table["tumor"] = table["biopsy_site"].eq("Tumor")
    table["immune"] = table["MajorCellType"].isin(["B", "T", "ILC", "Mye"])
    table["eligible_myeloid"] = table["reference_state"].isin(MYELOID_STATES)
    return table.reset_index(drop=True)

def build_composition(metadata: pd.DataFrame, clinical: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    use = metadata[metadata["tumor"] & metadata["treatment_stage"].isin(["Pre", "Post"])].copy()
    counts = (
        use.groupby(["patient_id", "treatment_stage", "reference_state"], dropna=False)
        .size()
        .rename("n_cells")
        .reset_index()
    )
    immune = (
        use[use["immune"]]
        .groupby(["patient_id", "treatment_stage"])
        .size()
        .rename("n_immune_cells")
    )
    eligible = (
        use[use["eligible_myeloid"]]
        .groupby(["patient_id", "treatment_stage"])
        .size()
        .rename("n_eligible_myeloid_cells")
    )
    wide = counts[counts["reference_state"].isin(MYELOID_STATES)].pivot_table(
        index=["patient_id", "treatment_stage"], columns="reference_state", values="n_cells", fill_value=0
    )
    for state in MYELOID_STATES:
        if state not in wide:
            wide[state] = 0
    wide = wide[MYELOID_STATES].join(immune, how="outer").join(eligible, how="outer").fillna(0).reset_index()
    wide = wide.merge(clinical[["patient_id"]], on="patient_id", how="right").fillna({"treatment_stage": "missing"})
    total = wide[MYELOID_STATES].sum(axis=1)
    for state in MYELOID_STATES:
        wide[f"composition_alr_{state}"] = np.log((wide[state] + 0.5) / (total - wide[state] + 0.5))
    wide["composition_myeloid_among_immune"] = np.log(
        (wide["n_eligible_myeloid_cells"] + 0.5)
        / (wide["n_immune_cells"] - wide["n_eligible_myeloid_cells"] + 0.5)
    )
    wide["claim_boundary"] = "Patient-stage author-label composition log-ratio; not absolute histologic abundance."
    return counts, wide

def aggregate_expression_and_coupling(
    metadata: pd.DataFrame,
    arrays: dict[str, np.ndarray],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    groups = []
    coupling_rows = []
    for patient_id in sorted(metadata["patient_id"].dropna().unique()):
        for stage in ["Pre", "Post"]:
            mask = (
                metadata["patient_id"].eq(patient_id)
                & metadata["tumor"]
                & metadata["treatment_stage"].eq(stage)
                & metadata["eligible_myeloid"]
            ).to_numpy()
            index = np.flatnonzero(mask)
            n_cells = len(index)
            if n_cells == 0:
                continue
            library = metadata.loc[mask, "nCount_RNA"].to_numpy(dtype=float)
            library_sum = float(library.sum())
            row: dict[str, object] = {
                "patient_id": patient_id,
                "treatment_stage": stage,
                "n_eligible_myeloid_cells": n_cells,
                "full_library_sum": library_sum,
            }
            log_cpm: dict[str, float] = {}
            for gene, values in arrays.items():
                raw_sum = float(values[index].sum())
                log_cpm[gene] = float(np.log1p(1_000_000.0 * raw_sum / library_sum)) if library_sum > 0 else np.nan
            for target in TARGETS:
                row[f"target_{target}"] = log_cpm[target]
                row[f"detection_{target}"] = float(np.mean(arrays[target][index] > 0))
            for gene in sorted(set(PROGRAMS["apc_mhcii"] + PROGRAMS["neutrophil"])):
                row[f"gene_{gene}"] = log_cpm[gene]
            for program, genes in PROGRAMS.items():
                row[f"program_{program}"] = float(np.mean([log_cpm[gene] for gene in genes]))
            row["claim_boundary"] = "Patient-stage target/program pseudobulk using the full-library denominator."
            groups.append(row)

            cell_library = np.maximum(library, 1.0)
            for pair, (target, program) in COUPLING_PAIRS.items():
                target_norm = np.log1p(arrays[target][index].astype(float) * 10_000.0 / cell_library)
                context_matrix = [
                    np.log1p(arrays[gene][index].astype(float) * 10_000.0 / cell_library)
                    for gene in PROGRAMS[program]
                ]
                context = np.mean(np.vstack(context_matrix), axis=0)
                n_positive = int(np.sum(arrays[target][index] > 0))
                valid = (
                    n_cells >= MIN_MYELIOD_CELLS
                    and n_positive >= MIN_TARGET_POSITIVE
                    and np.unique(target_norm).size >= 3
                    and np.unique(context).size >= 5
                )
                rho = float(stats.spearmanr(target_norm, context).statistic) if valid else np.nan
                coupling_rows.append(
                    {
                        "patient_id": patient_id,
                        "treatment_stage": stage,
                        "pair": pair,
                        "target": target,
                        "target_free_program": program,
                        "n_cells": n_cells,
                        "n_target_positive": n_positive,
                        "rho": rho,
                        "fisher_z": float(np.arctanh(np.clip(rho, -0.999999, 0.999999))) if np.isfinite(rho) else np.nan,
                        "valid": valid,
                        "claim_boundary": "One coupling coefficient per patient-stage; target excluded from the context program.",
                    }
                )
    return pd.DataFrame(groups), pd.DataFrame(coupling_rows)

def make_feature_table(
    composition: pd.DataFrame,
    expression: pd.DataFrame,
    coupling: pd.DataFrame,
    clinical: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    comp_features = ["composition_myeloid_among_immune"] + [f"composition_alr_{state}" for state in MYELOID_STATES]
    expr_features = [f"target_{target}" for target in TARGETS] + [f"program_{program}" for program in PROGRAMS]

    stage = composition[["patient_id", "treatment_stage", "n_eligible_myeloid_cells"] + comp_features].merge(
        expression[["patient_id", "treatment_stage"] + expr_features],
        on=["patient_id", "treatment_stage"],
        how="outer",
        suffixes=("_composition", "_expression"),
    )
    coupling_wide = coupling.pivot_table(
        index=["patient_id", "treatment_stage"], columns="pair", values="fisher_z", aggfunc="first"
    ).add_prefix("coupling_").reset_index()
    stage = stage.merge(coupling_wide, on=["patient_id", "treatment_stage"], how="outer")
    stage = stage.merge(clinical, on="patient_id", how="left", validate="many_to_one")

    feature_columns = comp_features + expr_features + [f"coupling_{pair}" for pair in COUPLING_PAIRS]
    inference_status = {feature: "inferential" for feature in feature_columns}
    baseline_composition = composition[composition["treatment_stage"].eq("Pre")]
    for state in MYELOID_STATES:
        total_cells = int(baseline_composition[state].sum())
        positive_patients = int((baseline_composition[state] > 0).sum())
        feature = f"composition_alr_{state}"
        if total_cells < MIN_STATE_TOTAL_CELLS_FOR_INFERENCE or positive_patients < MIN_STATE_PATIENTS_FOR_INFERENCE:
            inference_status[feature] = (
                f"sparse_descriptive_only_total_cells_{total_cells}_positive_patients_{positive_patients}"
            )
    pre = stage[stage["treatment_stage"].eq("Pre")].set_index("patient_id")
    post = stage[stage["treatment_stage"].eq("Post")].set_index("patient_id")
    records = []
    for feature in feature_columns:
        family = "composition" if feature.startswith("composition_") else "coupling" if feature.startswith("coupling_") else "expression_program"
        for patient_id in clinical["patient_id"]:
            baseline = pre.at[patient_id, feature] if patient_id in pre.index and feature in pre else np.nan
            post_value = post.at[patient_id, feature] if patient_id in post.index and feature in post else np.nan
            records.append(
                {
                    "patient_id": patient_id,
                    "feature_family": family,
                    "feature": feature,
                    "inference_status": inference_status[feature],
                    "baseline_value": baseline,
                    "post_value": post_value,
                    "post_minus_pre": post_value - baseline if np.isfinite(baseline) and np.isfinite(post_value) else np.nan,
                }
            )
    long = pd.DataFrame(records).merge(clinical, on="patient_id", how="left", validate="many_to_one")
    return stage.reset_index(drop=True), long
