"""Source data helpers for GSE205506."""

from __future__ import annotations

from pathlib import Path

import numpy as np

import pandas as pd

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
