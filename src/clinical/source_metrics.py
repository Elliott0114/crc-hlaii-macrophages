from __future__ import annotations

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

ALL_GENES = [gene for genes in MODULES.values() for gene in genes]

CLAIM_BOUNDARY = (
    "Paired patient-level pseudobulk RNA association; not surface protein, peptide loading, "
    "antigen specificity, productive T-cell activation, treatment causality, or response prediction."
)

def build_patient_deltas(stage: pd.DataFrame, reference: pd.DataFrame) -> pd.DataFrame:
    clinical_columns = [
        "patient_id",
        "tumor_regression_ratio",
        "response_ordinal",
        "response",
        "dmmr",
        "combination_chemotherapy",
        "crc_only",
        "cancer_type",
        "mmr_status",
        "treatment_regimen",
    ]
    clinical = reference[clinical_columns].drop_duplicates("patient_id")
    composition = reference.pivot(
        index="patient_id",
        columns="treatment_stage",
        values="composition_alr_apc_dendritic",
    )
    composition_delta = (
        composition["Post"] - composition["Pre"]
    ).rename("delta_composition_alr_apc_dendritic")

    value_columns = [f"module_{module}" for module in MODULES]
    value_columns += [f"gene_{gene}" for gene in ALL_GENES]
    rows = []
    for compartment, subset in stage.groupby("compartment", sort=False):
        indexed = subset.set_index(["patient_id", "treatment_stage"])
        patients = sorted(subset["patient_id"].unique())
        for patient_id in patients:
            pre = indexed.loc[(patient_id, "Pre")]
            post = indexed.loc[(patient_id, "Post")]
            row: dict[str, object] = {
                "patient_id": patient_id,
                "compartment": compartment,
                "pre_n_cells": int(pre["n_cells"]),
                "post_n_cells": int(post["n_cells"]),
                "min_stage_n_cells": int(min(pre["n_cells"], post["n_cells"])),
            }
            for column in value_columns:
                label = column.removeprefix("module_").removeprefix("gene_")
                prefix = "delta_module" if column.startswith("module_") else "delta_gene"
                row[f"{prefix}_{label}"] = float(post[column] - pre[column])
            rows.append(row)
    deltas = pd.DataFrame(rows).merge(clinical, on="patient_id", how="left", validate="many_to_one")
    deltas = deltas.merge(composition_delta, on="patient_id", how="left", validate="many_to_one")
    deltas["claim_boundary"] = CLAIM_BOUNDARY
    return deltas
