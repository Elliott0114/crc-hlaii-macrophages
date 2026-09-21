from __future__ import annotations

import gzip

import numpy as np

import pandas as pd

from workflow_paths import ROOT, CODE_ROOT

DATA_DIR = ROOT / "data" / "expression_cache"

MATRIX_PATH = DATA_DIR / "GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz"

def extract_marker_matrix(markers: list[str]) -> tuple[pd.DataFrame, list[str], int]:
    wanted = set(markers)
    rows: dict[str, np.ndarray] = {}
    total_gene_rows = 0
    with gzip.open(MATRIX_PATH, "rt", encoding="utf-8", errors="replace") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        cell_ids = header[1:]
        for line in handle:
            total_gene_rows += 1
            parts = line.rstrip("\n").split("\t")
            if not parts:
                continue
            gene = parts[0].split("|")[0]
            if gene in wanted:
                rows[gene] = np.asarray(parts[1:], dtype=np.float32)
    found = sorted(rows)
    missing = sorted(wanted - set(found))
    expression = pd.DataFrame({gene: rows[gene] for gene in found}, index=cell_ids)
    expression.index.name = "Index"
    return expression, missing, total_gene_rows
