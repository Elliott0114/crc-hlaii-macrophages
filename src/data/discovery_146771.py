from __future__ import annotations

import gzip

import numpy as np

import pandas as pd

from workflow_paths import ROOT, CODE_ROOT

DATA_DIR = ROOT / "data" / "expression_cache"

TPM_PATH = DATA_DIR / "GSE146771_CRC.Leukocyte.10x.TPM.txt.gz"

def split_geo_space_line(line: str) -> list[str]:
    return [token.strip('"') for token in line.rstrip("\n").split()]

def extract_marker_matrix(markers: list[str]) -> tuple[pd.DataFrame, list[str], int, str]:
    wanted = set(markers)
    rows: dict[str, np.ndarray] = {}
    total_rows = 0
    first_col_name = ""
    with gzip.open(TPM_PATH, "rt", encoding="utf-8", errors="replace") as handle:
        header = split_geo_space_line(handle.readline())
        if not header:
            raise ValueError(f"Empty matrix header in {TPM_PATH}")
        if header[0].startswith("P_"):
            first_col_name = "<implicit_gene_symbol>"
            cell_ids = header
        else:
            first_col_name = header[0]
            cell_ids = header[1:]
        for line in handle:
            total_rows += 1
            parts = split_geo_space_line(line)
            if not parts:
                continue
            gene = parts[0].split("|")[0]
            if gene in wanted:
                values = parts[1:]
                if len(values) != len(cell_ids):
                    raise ValueError(
                        f"Row length mismatch for {gene}: {len(values)} values versus {len(cell_ids)} cells"
                    )
                rows[gene] = np.asarray(values, dtype=np.float32)
    found = sorted(rows)
    missing = sorted(wanted - set(found))
    expression = pd.DataFrame({gene: rows[gene] for gene in found}, index=cell_ids)
    expression.index.name = "matrix_cell_id"
    return expression, missing, total_rows, first_col_name
