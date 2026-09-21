from __future__ import annotations

import numpy as np

import pandas as pd

APC_GENES = ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA"]

EXPRESSION_GENES = APC_GENES + ["SPP1"]

COMPARTMENTS = {
    "eligible_myeloid": {"monocyte_macrophage", "apc_dendritic", "spp1_macrophage", "neutrophil"},
    "macrophage_lineage": {"monocyte_macrophage", "spp1_macrophage"},
    "monocyte_macrophage": {"monocyte_macrophage"},
}

CLAIM_BOUNDARY = (
    "Patient-level observational decomposition of paired single-cell samples; not lineage tracing, "
    "causal mediation, antigen-presentation function, treatment efficacy, or response prediction."
)

def aggregate_compartment_expression(
    metadata: pd.DataFrame,
    arrays: dict[str, np.ndarray],
    patient_ids: list[str],
) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for patient_id in patient_ids:
        for stage in ["Pre", "Post"]:
            base_mask = (
                metadata["patient_id"].eq(patient_id)
                & metadata["tumor"]
                & metadata["treatment_stage"].eq(stage)
            )
            for compartment, states in COMPARTMENTS.items():
                mask = (base_mask & metadata["reference_state"].isin(states)).to_numpy()
                index = np.flatnonzero(mask)
                library_sum = float(metadata.loc[mask, "nCount_RNA"].sum())
                row: dict[str, object] = {
                    "patient_id": patient_id,
                    "treatment_stage": stage,
                    "compartment": compartment,
                    "n_cells": len(index),
                    "full_library_sum": library_sum,
                }
                log_cpm: dict[str, float] = {}
                for gene in EXPRESSION_GENES:
                    raw_sum = float(arrays[gene][index].sum()) if len(index) else 0.0
                    value = (
                        float(np.log1p(1_000_000.0 * raw_sum / library_sum))
                        if library_sum > 0
                        else np.nan
                    )
                    row[f"raw_count_{gene}"] = raw_sum
                    row[f"gene_{gene}"] = value
                    log_cpm[gene] = value
                row["program_apc_mhcii"] = float(np.mean([log_cpm[gene] for gene in APC_GENES]))
                row["target_SPP1"] = log_cpm["SPP1"]
                row["claim_boundary"] = CLAIM_BOUNDARY
                rows.append(row)
    return pd.DataFrame(rows)

def build_decomposition_composition(composition: pd.DataFrame) -> pd.DataFrame:
    table = composition[composition["treatment_stage"].isin(["Pre", "Post"])].copy()
    table["n_macrophage_lineage"] = table["monocyte_macrophage"] + table["spp1_macrophage"]
    table["composition_alr_spp1_within_macrophage"] = np.log(
        (table["spp1_macrophage"] + 0.5) / (table["monocyte_macrophage"] + 0.5)
    )
    table["claim_boundary_decomposition"] = (
        "Author-state relative composition with 0.5-cell pseudocount; not absolute histologic abundance."
    )
    return table
