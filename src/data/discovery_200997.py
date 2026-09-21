from __future__ import annotations

import csv

import gzip

import numpy as np

import pandas as pd

from workflow_paths import ROOT, CODE_ROOT

DATA_DIR = ROOT / "data" / "external_validation" / "gse200997"

ANNOTATION = DATA_DIR / "GSE200997_GEO_processed_CRC_10X_cell_annotation.csv.gz"

MATRIX = DATA_DIR / "GSE200997_GEO_processed_CRC_10X_raw_UMI_count_matrix.csv.gz"

def read_annotation() -> pd.DataFrame:
    if not ANNOTATION.exists():
        raise FileNotFoundError(ANNOTATION)
    ann = pd.read_csv(ANNOTATION)
    first = ann.columns[0]
    ann = ann.rename(columns={first: "cell_id"})
    for col in ["samples", "Condition", "Location", "MSI_Status", "bulk_prediction", "prediction"]:
        if col not in ann.columns:
            ann[col] = ""
    return ann

def extract_wanted_counts(wanted: list[str]) -> tuple[pd.DataFrame, pd.Series, pd.DataFrame]:
    if not MATRIX.exists():
        raise FileNotFoundError(MATRIX)
    wanted_set = set(wanted)
    found: dict[str, np.ndarray] = {}
    with gzip.open(MATRIX, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        cell_ids = header[1:]
        n_cells = len(cell_ids)
        library_size = np.zeros(n_cells, dtype=np.float64)
        n_genes = 0
        for row in reader:
            if not row:
                continue
            gene = row[0].strip()
            values = np.fromiter((float(x) if x else 0.0 for x in row[1:]), dtype=np.float32, count=n_cells)
            library_size += values
            n_genes += 1
            if gene in wanted_set:
                found[gene] = values
    if not found:
        raise ValueError("No requested genes were found in GSE200997 matrix")
    counts = pd.DataFrame({gene: values for gene, values in found.items()}, index=cell_ids)
    library = pd.Series(library_size, index=cell_ids, name="library_size")
    inventory = pd.DataFrame(
        {
            "matrix_cells": [n_cells],
            "matrix_genes_scanned": [n_genes],
            "wanted_genes": [len(wanted)],
            "wanted_genes_found": [len(found)],
        }
    )
    return counts, library, inventory

def normalize_counts(counts: pd.DataFrame, library: pd.Series) -> pd.DataFrame:
    aligned_library = library.reindex(counts.index).replace(0, np.nan)
    norm = counts.div(aligned_library, axis=0) * 10000.0
    return np.log1p(norm).fillna(0.0)

def mean_score(expr: pd.DataFrame, genes: list[str]) -> tuple[pd.Series, list[str]]:
    available = [gene for gene in genes if gene in expr.columns]
    if not available:
        return pd.Series(np.nan, index=expr.index), []
    return expr[available].mean(axis=1), available
