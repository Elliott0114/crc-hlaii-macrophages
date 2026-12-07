"""Source data helpers for GSE236581."""

from __future__ import annotations

import gzip

import re

import shlex

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

DATA_DIR = ROOT / "data" / "external_validation" / "gse236581"

METADATA = DATA_DIR / "GSE236581_CRC-ICB_metadata.txt.gz"

CLINICAL_XLSX = DATA_DIR / "S1535610824002344_mmc2_table_s1.xlsx"

MYELOID_STATES = ["monocyte_macrophage", "apc_dendritic", "spp1_macrophage", "neutrophil"]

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
    table["reference_state"] = [
        reference_state(str(major), str(subtype))
        for major, subtype in zip(table["MajorCellType"], table["SubCellType"], strict=False)
    ]
    table["tumor"] = table["biopsy_site"].eq("Tumor")
    table["immune"] = table["MajorCellType"].isin(["B", "T", "ILC", "Mye"])
    table["eligible_myeloid"] = table["reference_state"].isin(MYELOID_STATES)
    return table.reset_index(drop=True)
