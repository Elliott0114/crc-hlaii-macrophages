"""Rebuild the columns used by spatial_extra.py from the two published Matusiak files."""
import argparse
import gzip
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile

import anndata as ad
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits
from spatial_contrasts import primary_contrasts

from spatial_classifier_helpers import (
    SEED_CLASSIFIER, TARGETS, anchor_class, balanced_training_indices,
    normalize_region, stable_seed, target_excluded_robust_scale,
)

INPUTS = {
    "CODEX_AnnData_combined_expression_and_metadata.h5ad":
        "e4e91adbddb87b7407281676bfd1a88d3f748d57c2c1f103ab8427529eb2e8c4",
    "tissue_region_meta_data_CODEX_spatial_MAC_Map.csv":
        "739031f5646c1bf9cae59002521dcca3e1d5cba42cc59a9fcad3931d35ee969f",
}


def make_table(directory):
    for name, expected in INPUTS.items():
        with (directory / name).open("rb") as file:
            if hashlib.file_digest(file, "sha256").hexdigest() != expected:
                raise ValueError(f"File differs from the public release: {name}")
    adata = ad.read_h5ad(directory / next(iter(INPUTS)))
    colon = adata.obs["sample"].astype(str).eq("Colon").to_numpy()
    obs = adata.obs.loc[colon].reset_index(drop=True).rename(columns={"cell_type": "author_cell_type"})
    markers = list(map(str, adata.var_names))
    expression = np.asarray(adata.X[colon], dtype=np.float64)
    meta = pd.read_csv(directory / "tissue_region_meta_data_CODEX_spatial_MAC_Map.csv")
    meta = meta[meta.tissue.str.lower().eq("colon")].copy()
    meta.index = meta.reg.map(normalize_region)
    obs["region"] = obs.region_num.astype(str).map(normalize_region)
    obs["patient_id"] = obs.region.map(meta.patient_number.astype("Int64").astype(str))
    is_tumour = obs.region.map(meta["type"]).str.upper().isin(["CT", "IF"])
    if obs.patient_id.isna().any():
        raise ValueError("An annotated colon region lacks a patient mapping")
    regions = obs.region.to_numpy(str)
    background = [m for m in markers if m not in TARGETS]
    scaled, _ = target_excluded_robust_scale(
        expression[:, [markers.index(m) for m in background]], regions, background)
    classes = obs.author_cell_type.astype(str).map(anchor_class)
    labels = classes.fillna("").to_numpy(str)
    training = balanced_training_indices(regions, labels, classes.notna().to_numpy(),
                                         stable_seed("full_target_excluded", SEED_CLASSIFIER))
    selected = np.zeros(len(obs), dtype=bool)
    with threadpool_limits(limits=1):
        for patient in sorted(obs.patient_id.unique()):
            held_out = obs.patient_id.eq(patient).to_numpy()
            train = training[~held_out[training]]
            model = make_pipeline(StandardScaler(), LogisticRegression(
                C=1., solver="lbfgs", max_iter=1000, class_weight="balanced", random_state=SEED_CLASSIFIER))
            model.fit(scaled[train], labels[train])
            p = model.predict_proba(scaled[held_out])
            selected[held_out] = (model.classes_[p.argmax(axis=1)] == "Macrophage") & (p.max(axis=1) >= .70)
    obs["patient_crossfit"] = selected
    for marker in ["HLADR", "CD3"]:
        obs[marker] = expression[:, markers.index(marker)]
    blocks = []
    for _, region in obs[is_tumour].groupby("region"):
        block = region[["patient_id", "region", "x", "y", "author_cell_type",
                        "patient_crossfit", "HLADR", "CD3"]].copy()
        xy = block[["x", "y"]].to_numpy()
        _, nearest = cKDTree(xy).query(xy, k=32, workers=2)
        neighbours = np.stack([row[row != i][:20] for i, row in enumerate(nearest)])
        is_t = block.author_cell_type.isin(["CD4T", "CD8T", "Treg"]).to_numpy()
        block["totalT"] = is_t[neighbours].mean(axis=1)
        blocks.append(block)
    return pd.concat(blocks, ignore_index=True)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("input", type=Path, help="directory holding the two public source files, or a frozen spatial_cells.tsv.gz with --frozen-table")
    cli.add_argument("output", type=Path, help="new or empty output directory")
    cli.add_argument("--frozen-table", action="store_true", help="replay the previously frozen intermediate rather than refitting")
    cli.add_argument("--keep-input", action="store_true", help="retain the reconstructed cell table locally")
    args = cli.parse_args()
    dest = args.output.resolve()
    dest.mkdir(parents=True, exist_ok=True)
    if any(dest.iterdir()):
        cli.error("Choose a new or empty output directory")
    geometry = Path(__file__).resolve().parent / "workflow/companion/stage3/spatial_extra.py"
    if not geometry.is_file():
        cli.error("Keep this script at the root of the extracted analysis directory archive")
    with tempfile.TemporaryDirectory(dir=dest) as name:
        work = Path(name)
        table = work / "original_spatial.tsv.gz"
        source = args.input.resolve()
        if args.frozen_table:
            with gzip.open(source, "rb") as fh:
                payload = hashlib.file_digest(fh, "sha256").hexdigest()
            if payload != "00fcaed366ab73f22ba31c75d7f936b3996bdb27bb114818e1d11ba376beb749":
                raise ValueError("Uncompressed table differs from the frozen spatial input")
            table.symlink_to(source)
        else:
            make_table(source).to_csv(table, sep="\t", index=False, encoding="utf-8")
        t = pd.read_csv(table, sep="\t", usecols=["patient_id","region","x","y","author_cell_type","patient_crossfit","HLADR","totalT"])
        print(f"{len(t)} tumour-region cells, {t.patient_id.nunique()} patients, {t.region.nunique()} regions, "
              f"{int(t.patient_crossfit.sum())} classifier-selected cells", flush=True)
        primary_contrasts(t).to_csv(work / "primary_neighbourhood_contrasts.csv", index=False)
        subprocess.run([sys.executable, str(geometry)], cwd=work, check=True)
        for file in ["primary_neighbourhood_contrasts.csv", "spatial_scale_region.csv", "spatial_scale_summary.csv"]:
            (work / file).replace(dest / file)
        if args.keep_input and not args.frozen_table:
            (work / "original_spatial.tsv.gz").replace(dest / "spatial_geometry_input.tsv.gz")


if __name__ == "__main__":
    main()
