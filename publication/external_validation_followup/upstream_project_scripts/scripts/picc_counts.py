"""Source data helpers for GSE205506."""

from __future__ import annotations

import gzip

import hashlib

from pathlib import Path

from scipy.io import mmread

import numpy as np

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

TABLE_DIR = ROOT / "results" / "manuscript_tables"

SAMPLE_INVENTORY = TABLE_DIR / "gse205506_ici_sample_inventory.csv"

BASE_SEED = 20260828

RAREFACTIONS = 1_000

RAREFACTION_CELLS = 20

MODULES = {
    "mhcii_transcription": ["CIITA", "RFX5", "RFXANK", "RFXAP"],
    "endosomal_processing_loading": ["CTSS", "IFI30", "CD74", "HLA-DMA", "HLA-DMB"],
    "surface_mhcii_heterodimers": [
        "HLA-DRA",
        "HLA-DRB1",
        "HLA-DPA1",
        "HLA-DPB1",
        "HLA-DQA1",
        "HLA-DQB1",
    ],
    "costimulation": ["CD40", "CD80", "CD86"],
    "checkpoint_counterregulation": ["CD274", "PDCD1LG2"],
}

ALL_GENES = [gene for genes in MODULES.values() for gene in genes]

MYELOID_GENES = ["LYZ", "LST1", "TYROBP", "CD68", "CD14", "MS4A7", "FCGR3A"]

BROAD_MARKERS = {
    "myeloid": MYELOID_GENES,
    "t_nk": ["CD3D", "CD3E", "CD2", "TRAC", "NKG7", "GNLY"],
    "b_plasma": ["MS4A1", "CD79A", "CD79B", "MZB1", "JCHAIN"],
    "epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19", "CEACAM5"],
    "fibroblast": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "ACTA2"],
    "endothelial": ["PECAM1", "VWF", "KDR", "ENG", "CLDN5"],
}

CLAIM_BOUNDARY = (
    "Target-free myeloid raw-count pseudobulk in GSE205506; cells are nested within samples "
    "and patients and do not constitute independent biological replicates."
)

def require(path: Path) -> Path:
    if not path.exists():
        raise FileNotFoundError(path)
    return path

def stable_seed(*parts: object) -> int:
    key = "|".join([str(BASE_SEED), *map(str, parts)])
    return int.from_bytes(hashlib.sha256(key.encode("utf-8")).digest()[:8], "little")

def read_features(path: Path) -> pd.DataFrame:
    table = pd.read_csv(path, sep="\t", header=None)
    if table.shape[1] == 2:
        table[2] = "Gene Expression"
    table = table.iloc[:, :3].copy()
    table.columns = ["gene_id", "gene_symbol", "feature_type"]
    return table

def robust_mito_threshold(values: np.ndarray) -> float:
    if not len(values):
        return np.nan
    median = float(np.median(values))
    mad = float(np.median(np.abs(values - median)) * 1.4826)
    return min(0.25, max(0.05, median + 3 * mad))

def rarefied_modules(
    selected_counts: dict[str, np.ndarray],
    umi: np.ndarray,
    keep: np.ndarray,
    sample_id: str,
) -> dict[str, float]:
    indices = np.flatnonzero(keep)
    if len(indices) < RAREFACTION_CELLS:
        return {f"rarefied20_module_{module}": np.nan for module in MODULES}
    rng = np.random.default_rng(stable_seed(sample_id, "rarefaction20"))
    if len(indices) == RAREFACTION_CELLS:
        sampled = indices.reshape(1, -1)
    else:
        sampled = np.vstack(
            [
                rng.choice(indices, RAREFACTION_CELLS, replace=False)
                for _ in range(RAREFACTIONS)
            ]
        )
    library_sums = umi[sampled].sum(axis=1)
    gene_values = {
        gene: np.log1p(
            selected_counts[gene][sampled].sum(axis=1)
            / np.maximum(library_sums, 1)
            * 1_000_000
        )
        for gene in ALL_GENES
    }
    return {
        f"rarefied20_module_{module}": float(
            np.median(np.mean(np.vstack([gene_values[gene] for gene in genes]), axis=0))
        )
        for module, genes in MODULES.items()
    }

def extract_sample(sample: pd.Series) -> tuple[list[dict[str, object]], dict[str, object]]:
    feature_path = require(ROOT / str(sample["features_file"]))
    matrix_path = require(ROOT / str(sample["matrix_file"]))
    features = read_features(feature_path)
    with gzip.open(matrix_path, "rb") as handle:
        matrix = mmread(handle).tocsc()

    umi = np.asarray(matrix.sum(axis=0)).ravel().astype(float)
    n_genes = np.diff(matrix.indptr)
    initial = (n_genes >= 500) & (n_genes <= 5_000) & (umi >= 400) & (umi <= 25_000)
    gene_expression = features["feature_type"].eq("Gene Expression").to_numpy()
    mito_rows = np.flatnonzero(
        features["gene_symbol"]
        .astype(str)
        .str.upper()
        .str.startswith("MT-")
        .to_numpy()
        & gene_expression
    )
    mito_fraction = np.asarray(matrix[mito_rows, :].sum(axis=0)).ravel() / np.maximum(umi, 1)

    gate_genes = sorted(set().union(*BROAD_MARKERS.values()))
    wanted = sorted(set(ALL_GENES).union(gate_genes))
    selected_counts: dict[str, np.ndarray] = {}
    gene_available: dict[str, bool] = {}
    for gene in wanted:
        rows = np.flatnonzero(
            features["gene_symbol"].eq(gene).to_numpy() & gene_expression
        )
        selected_counts[gene] = (
            np.asarray(matrix[rows, :].sum(axis=0)).ravel().astype(float)
            if len(rows)
            else np.zeros(matrix.shape[1], dtype=float)
        )
        gene_available[gene] = bool(len(rows))

    log_cp10k = {
        gene: np.log1p(values / np.maximum(umi, 1) * 10_000)
        for gene, values in selected_counts.items()
    }
    broad_scores = {
        name: np.mean(np.vstack([log_cp10k[gene] for gene in genes]), axis=0)
        for name, genes in BROAD_MARKERS.items()
    }
    broad_names = list(broad_scores)
    broad_matrix = np.vstack([broad_scores[name] for name in broad_names])
    broad_label = np.asarray(broad_names)[np.argmax(broad_matrix, axis=0)]
    myeloid_detected = np.sum(
        np.vstack([selected_counts[gene] > 0 for gene in MYELOID_GENES]), axis=0
    )
    preliminary = (
        initial
        & (broad_label == "myeloid")
        & (broad_scores["myeloid"] > 0.05)
        & (myeloid_detected >= 2)
    )
    mito_threshold = robust_mito_threshold(mito_fraction[preliminary])
    masks = {
        "primary_robust_mito": preliminary & (mito_fraction <= mito_threshold),
        "sensitivity_fixed_mito20": preliminary & (mito_fraction <= 0.20),
        "sensitivity_fixed_mito25": preliminary & (mito_fraction <= 0.25),
    }

    output_rows: list[dict[str, object]] = []
    for scenario, keep in masks.items():
        n_cells = int(keep.sum())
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
            "n_myeloid_cells": n_cells,
            "myeloid_library_sum": library_sum,
        }
        for gene in ALL_GENES:
            raw_sum = float(selected_counts[gene][keep].sum())
            row[f"raw_gene_{gene}"] = raw_sum
            row[f"gene_{gene}"] = (
                float(np.log1p(raw_sum / library_sum * 1_000_000))
                if library_sum > 0
                else np.nan
            )
        for module, genes in MODULES.items():
            row[f"module_{module}"] = float(
                np.mean([row[f"gene_{gene}"] for gene in genes])
            )
        if scenario == "primary_robust_mito":
            row.update(rarefied_modules(selected_counts, umi, keep, str(sample["sample_id"])))
        else:
            row.update({f"rarefied20_module_{module}": np.nan for module in MODULES})
        row["claim_boundary"] = CLAIM_BOUNDARY
        output_rows.append(row)

    qc = {
        "sample_id": sample["sample_id"],
        "patient_id": sample["patient_id"],
        "sampling_stage": sample["sampling_stage"],
        "n_matrix_barcodes": matrix.shape[1],
        "n_initial_qc": int(initial.sum()),
        "n_preliminary_target_free_myeloid": int(preliminary.sum()),
        "n_primary_myeloid": int(masks["primary_robust_mito"].sum()),
        "n_fixed_mito20_myeloid": int(masks["sensitivity_fixed_mito20"].sum()),
        "n_fixed_mito25_myeloid": int(masks["sensitivity_fixed_mito25"].sum()),
        "myeloid_mito_threshold": mito_threshold,
        "n_frozen_genes_present": int(sum(gene_available[gene] for gene in ALL_GENES)),
        "missing_frozen_genes": ";".join(
            gene for gene in ALL_GENES if not gene_available[gene]
        ),
        "antigen_genes_excluded_from_cell_gate": not bool(set(ALL_GENES) & set(gate_genes)),
    }
    return output_rows, qc
