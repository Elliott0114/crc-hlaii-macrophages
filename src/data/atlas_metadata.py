"""Inventory project resources and atlas metadata before new expression analyses."""
from pathlib import Path
from datetime import datetime, timezone
import json
import os
import sys
import h5py
import numpy as np
import pandas as pd

from workflow_paths import ROOT, CODE_ROOT
OUT = ROOT / "results/atlas"
ATLAS = ROOT / 'data/atlas/crc_atlas_core_czi.h5ad'


def read_obs(f, key):
    obj = f[f"obs/{key}"]
    if isinstance(obj, h5py.Group):
        return pd.Categorical.from_codes(obj["codes"][:], obj["categories"].asstr()[:])
    return obj.asstr()[:] if obj.dtype.kind in "OS" else obj[:]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    with h5py.File(ATLAS, "r") as f:
        lineage = read_obs(f, "cell_type_middle_crc_atlas")
        idx = np.flatnonzero(np.isin(lineage, ["Macrophage", "Monocyte", "Dendritic cell"]))
        cols = ["study_id", "donor_id", "sample_id", "sample_type", "cell_type_middle_crc_atlas",
                "cell_type_fine_crc_atlas", "treatment_status_before_resection", "matrix_type",
                "disease", "medical_condition", "tissue_type", "anatomic_region", "anatomic_location",
                "cancer_type", "tissue", "mismatch_repair_deficiency_status", "study_doi", "study_pmid"]
        obs = pd.DataFrame({k: np.asarray(read_obs(f, k))[idx] for k in cols})
        obs.insert(0, "atlas_row", idx)
    obs.to_csv(OUT / "atlas_myeloid_metadata.tsv.gz", sep="\t", index=False, encoding="utf-8")
    groups = [c for c in cols if c not in ["donor_id", "sample_id", "study_doi", "study_pmid", "mismatch_repair_deficiency_status"]]
    summary = obs.groupby(groups, dropna=False).agg(cells=("atlas_row", "size"),
                          donors=("donor_id", "nunique"), samples=("sample_id", "nunique")).reset_index()
    summary.to_csv(OUT / "atlas_metadata_strata.tsv", sep="\t", index=False, encoding="utf-8")
    donor = obs.groupby(["study_id", "donor_id", "sample_id", "sample_type", "disease", "medical_condition",
                        "cell_type_middle_crc_atlas", "matrix_type", "treatment_status_before_resection"],
                       dropna=False).size().rename("cells").reset_index()
    donor.to_csv(OUT / "atlas_donor_sample_coverage.tsv", sep="\t", index=False, encoding="utf-8")
    studies = obs.groupby("study_id").agg(cells=("atlas_row", "size"), donors=("donor_id", "nunique"),
                        samples=("sample_id", "nunique"), doi=("study_doi", "first"), pmid=("study_pmid", "first"))
    studies.to_csv(OUT / "atlas_study_resources.tsv", sep="\t", encoding="utf-8")


if __name__ == "__main__":
    main()
