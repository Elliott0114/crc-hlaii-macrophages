"""Source data helpers for GSE236581."""

from __future__ import annotations

import importlib.util

from pathlib import Path

import numpy as np

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

DATA_DIR = ROOT / "data" / "external_validation" / "gse236581"

BASE_SCRIPT = ROOT / "scripts" / "longitudinal_metadata.py"

FEATURES = DATA_DIR / "GSE236581_features.tsv.gz"

CACHE = DATA_DIR / "GSE236581_antigen_machinery_20gene_entries.tsv.gz"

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

GENES = sorted({gene for genes in MODULES.values() for gene in genes})

COMPARTMENTS = {
    "eligible_myeloid": {"monocyte_macrophage", "apc_dendritic", "spp1_macrophage", "neutrophil"},
    "macrophage_lineage": {"monocyte_macrophage", "spp1_macrophage"},
    "monocyte_macrophage": {"monocyte_macrophage"},
    "apc_dendritic": {"apc_dendritic"},
}

def require(path: Path) -> Path:
    if not path.exists():
        raise FileNotFoundError(path)
    return path

def load_base_module():
    spec = importlib.util.spec_from_file_location("gse236581_response_base", BASE_SCRIPT)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot import {BASE_SCRIPT}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def read_feature_hits() -> tuple[pd.DataFrame, pd.DataFrame]:
    features = pd.read_csv(
        require(FEATURES),
        sep="\t",
        header=None,
        names=["feature_id", "gene_symbol", "feature_type"],
    )
    features["gene_symbol"] = features["gene_symbol"].astype(str).str.upper()
    features["feature_row_1based"] = np.arange(1, len(features) + 1, dtype=np.int64)
    hits = features[features["gene_symbol"].isin(GENES)].copy()
    missing = sorted(set(GENES) - set(hits["gene_symbol"]))
    duplicated = sorted(hits.loc[hits["gene_symbol"].duplicated(keep=False), "gene_symbol"].unique())
    if missing or duplicated:
        raise ValueError(f"Frozen-gene feature mapping invalid: missing={missing}; duplicated={duplicated}")
    return features, hits.sort_values("feature_row_1based")

def load_counts(hits: pd.DataFrame, n_cells: int) -> tuple[dict[str, np.ndarray], dict[str, int]]:
    row_to_gene = dict(
        zip(hits["feature_row_1based"].astype(int), hits["gene_symbol"].astype(str), strict=False)
    )
    arrays = {gene: np.zeros(n_cells, dtype=np.float32) for gene in GENES}
    entries = 0
    invalid_rows = 0
    invalid_cells = 0
    for chunk in pd.read_csv(
        require(CACHE),
        sep=r"\s+",
        names=["feature_row", "cell_col", "count"],
        chunksize=500_000,
    ):
        chunk["gene"] = chunk["feature_row"].map(row_to_gene)
        invalid_rows += int(chunk["gene"].isna().sum())
        chunk = chunk[chunk["gene"].notna()].copy()
        cells = chunk["cell_col"].to_numpy(dtype=np.int64) - 1
        valid = (cells >= 0) & (cells < n_cells)
        invalid_cells += int((~valid).sum())
        chunk = chunk.loc[valid]
        cells = cells[valid]
        for gene in GENES:
            mask = chunk["gene"].eq(gene).to_numpy()
            if not np.any(mask):
                continue
            np.add.at(
                arrays[gene],
                cells[mask],
                chunk.loc[mask, "count"].to_numpy(dtype=np.float32),
            )
            entries += int(mask.sum())
    return arrays, {
        "selected_entries": entries,
        "invalid_cache_rows": invalid_rows,
        "invalid_cache_cells": invalid_cells,
    }
