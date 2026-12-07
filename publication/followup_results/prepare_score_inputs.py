"""Prepare inputs for the archived five-gene analysis from a public RNA run (Linux)."""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse


def prepare(original, atlas_results, project):
    archive = project / "reports/primary"
    audit = project / "reports/sensitivity"
    sys.path.insert(0, str(archive / "scripts"))
    from prepare_data import CFG, DEFS, IDENTITY, scores
    from common import save

    atlas = original / "results/atlas"
    historical = project / "results/atlas"
    historical.mkdir(parents=True, exist_ok=False)
    for name in ("atlas_macrophage_counts.npz", "atlas_macrophage_cells.tsv.gz", "atlas_macrophage_features.tsv"):
        (historical / name).symlink_to((atlas / name).resolve(strict=True))

    selected = pd.read_csv(original / "results/refined/rna/cell_values.tsv.gz", sep="\t",
                           usecols=["atlas_row", "total_umi", "background_umi"], float_precision="round_trip")
    metadata = pd.read_csv(atlas / "atlas_macrophage_cells.tsv.gz", sep="\t",
                           usecols=["atlas_row", "study_id", "donor_id"])
    index = pd.Index(metadata.atlas_row).get_indexer(selected.atlas_row)
    if len(index) != 26110 or min(index) < 0 or not selected.atlas_row.is_unique:
        raise ValueError("Expected 26,110 unique mapped tumour cells")
    matrix = sparse.load_npz(atlas / "atlas_macrophage_counts.npz")[index]
    libraries = matrix.sum(axis=1).A1.astype(float)
    np.testing.assert_array_equal(libraries, selected.total_umi)
    features = pd.read_csv(atlas / "atlas_macrophage_features.tsv", sep="\t")
    features = features.sort_values(["atlas_n_cells", "gene_index"], ascending=[False, True])
    features = features.drop_duplicates("gene_symbol").set_index("gene_symbol")
    markers = set(CFG["monocyte_markers"]).union(*IDENTITY["gates"].values())
    genes = sorted((markers | set(DEFS["depth_exclusion_genes"])) & set(features.index))
    counts = matrix[:, features.loc[genes, "gene_index"].to_numpy()].toarray()
    frame = scores(metadata.iloc[index], counts, genes, libraries)
    np.testing.assert_array_equal(frame.background_umi, selected.background_umi)
    if frame.groupby(["study_id", "donor_id"]).ngroups != 51 or frame.study_id.nunique() != 9:
        raise ValueError("Expected 51 patients from nine studies")
    save(frame, "results/rna/main_cells.csv.gz")

    controls = pd.read_csv(atlas_results / "component_patients.csv", float_precision="round_trip")
    controls = controls.loc[controls.model.eq("expanded") & controls.target.eq("inflammatory"),
                            ["population", "study_id", "donor_id", "target", "endpoint", "model", "rho"]].copy()
    controls["model"] = "full"
    output = audit / "results/independent_rna_patients.csv"
    output.parent.mkdir(exist_ok=True, parents=True)
    controls.to_csv(output, index=False, float_format="%.17g")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("original", "atlas_results", "project"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    prepare(args.original.resolve(), args.atlas_results.resolve(), args.project.resolve())
