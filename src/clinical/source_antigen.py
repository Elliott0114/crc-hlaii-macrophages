from __future__ import annotations

import numpy as np

import pandas as pd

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

LEGACY_APC_GENES = ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA"]

COMPARTMENTS = {
    "eligible_myeloid": {"monocyte_macrophage", "apc_dendritic", "spp1_macrophage", "neutrophil"},
    "macrophage_lineage": {"monocyte_macrophage", "spp1_macrophage"},
    "monocyte_macrophage": {"monocyte_macrophage"},
    "apc_dendritic": {"apc_dendritic"},
}

CLAIM_BOUNDARY = (
    "Patient-stage raw-count pseudobulk with a complete-transcriptome library denominator; "
    "not surface protein, peptide loading, antigen specificity, T-cell activation, or treatment causality."
)

def aggregate(
    metadata: pd.DataFrame,
    arrays: dict[str, np.ndarray],
    patient_ids: list[str],
) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for patient_id in patient_ids:
        for stage in ["Pre", "Post"]:
            base = (
                metadata["patient_id"].eq(patient_id)
                & metadata["tumor"]
                & metadata["treatment_stage"].eq(stage)
            )
            for compartment, states in COMPARTMENTS.items():
                mask = (base & metadata["reference_state"].isin(states)).to_numpy()
                index = np.flatnonzero(mask)
                library_sum = float(metadata.loc[mask, "nCount_RNA"].sum())
                row: dict[str, object] = {
                    "patient_id": patient_id,
                    "treatment_stage": stage,
                    "compartment": compartment,
                    "n_cells": len(index),
                    "full_library_sum": library_sum,
                }
                gene_values: dict[str, float] = {}
                for gene in GENES:
                    raw_count = float(arrays[gene][index].sum()) if len(index) else 0.0
                    log_cpm = (
                        float(np.log1p(1_000_000.0 * raw_count / library_sum))
                        if library_sum > 0
                        else np.nan
                    )
                    row[f"raw_count_{gene}"] = raw_count
                    row[f"gene_{gene}"] = log_cpm
                    gene_values[gene] = log_cpm
                for module, genes in MODULES.items():
                    row[f"module_{module}"] = float(np.mean([gene_values[gene] for gene in genes]))
                row["legacy_program_apc_mhcii"] = float(
                    np.mean([gene_values[gene] for gene in LEGACY_APC_GENES])
                )
                row["claim_boundary"] = CLAIM_BOUNDARY
                rows.append(row)
    return pd.DataFrame(rows)
