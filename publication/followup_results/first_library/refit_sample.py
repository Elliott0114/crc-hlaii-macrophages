"""Refit ambient RNA and the fully adjusted inflammatory/HLA-II association for GSM9113377."""
import argparse
import hashlib
import io
import json
import subprocess
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread

HERE = Path(__file__).resolve().parent
MODES = ("GeneFull_Ex50pAS", "Gene")
COVARIATES = ["SPP1", "CXCL9", "background_umi", "C1Q", "monocyte_associated",
              "IFNG_response", "resident_associated"]
RULES = json.loads((HERE / "rules.json").read_text())

def read_sample(path):
    with tarfile.open(path) as archive:
        nested = next((m for m in archive.getmembers() if m.name.startswith("GSM9113377_")), None)
        if nested:
            with tarfile.open(fileobj=io.BytesIO(archive.extractfile(nested).read())) as sample:
                return read_matrix(sample)
        return read_matrix(archive)

def read_matrix(sample):
    items = {Path(m.name).name: m for m in sample.getmembers() if m.isfile()}
    def data(name):
        return io.BytesIO(sample.extractfile(items[name]).read())
    genes = pd.read_csv(data("genes.tsv"), sep="\t", header=None, dtype=str, keep_default_na=False)
    barcode_bytes = data("barcodes.tsv").read()
    if hashlib.sha256(barcode_bytes).hexdigest() != RULES["barcode_file_sha256"]:
        raise ValueError("The public GSM9113377 barcodes or their original order differ.")
    cells = pd.read_csv(io.BytesIO(barcode_bytes), header=None, dtype=str)[0]
    counts = mmread(data("matrix.mtx")).tocsr()
    assert counts.shape == (len(genes), len(cells)) and cells.is_unique
    symbols = genes[1].replace(RULES["aliases"])
    codes, names = pd.factorize(symbols, sort=False)
    grouped = sparse.csr_matrix((np.ones(len(codes), dtype=int), (codes, np.arange(len(codes)))),
                                shape=(len(names), len(codes))) @ counts
    grouped = grouped.tocsc()
    grouped.sort_indices()
    return cells, names, grouped

def prepare(directory, mode, cells, genes, counts):
    directory.mkdir(parents=True, exist_ok=True)
    profiles = pd.read_csv(HERE / (mode + "_profiles.tsv.gz"), sep="\t", keep_default_na=False)
    assert profiles.gene.tolist() == genes.tolist()
    profiles[["gene", "all"]].rename(columns={"all": "background_UMI"}).to_csv(
        directory / "soup.tsv", sep="\t", index=False)
    for vec, fname in [(counts.indices, "i.bin"), (counts.indptr, "p.bin"), (counts.data, "x.bin")]:
        assert vec.max() < 2**31
        np.asarray(vec, dtype="<i4").tofile(directory / fname)
    depth = np.asarray(counts.sum(axis=0)).ravel()
    wanted = sorted(set(RULES["depth_exclusion"]) | set(sum(RULES["gates"].values(), [])))
    background = depth - np.asarray(counts[genes.isin(RULES["depth_exclusion"])].sum(axis=0)).ravel()
    eligible = (depth >= 1500) & (background > 0)
    assert int(eligible.sum()) == 6479
    clusters = pd.read_csv(HERE / "clusters.tsv.gz", sep="\t")["cluster"]
    assert len(cells) == len(clusters) == 11037
    pd.DataFrame({"barcode": cells, "cluster": clusters, "frozen": eligible.astype(int)}).to_csv(
        directory / "cells.tsv", sep="\t", index=False)
    (directory / "excluded.txt").write_text("\n".join(wanted) + "\n")

def scores(file):
    d = pd.read_csv(file, sep="\t", float_precision="round_trip").set_index("barcode")
    total = d.pop("total_umi")
    norm = np.log1p(d.div(total, axis=0) * 10000)
    frame = pd.DataFrame(index=d.index)
    for label, members in RULES["scores"].items():
        present = [g for g in members if g in norm]
        assert len(present) >= .8 * len(members)
        frame[label] = norm[present].mean(axis=1)
    frame["background_umi"] = total - d[d.columns.intersection(RULES["depth_exclusion"])].sum(axis=1)
    gates = {group: (d[g] > 0).sum(axis=1) >= 2 for group, g in RULES["gates"].items()}
    excluded = ["T", "B", "epithelial", "fibroblast", "endothelial", "mast", "granulocyte",
                "dendritic", "monocyte"]
    keep = gates["myeloid"] & gates["macrophage"] & ~pd.DataFrame({k: gates[k] for k in excluded}).any(axis=1)
    assert (frame.background_umi > 0).all()
    return frame, keep

def partial(frame):
    ranks = frame[["inflammatory", "HLAII"] + COVARIATES].rank(method="average").to_numpy()
    cov = ranks[:, 2:]
    cov = np.column_stack((np.ones(len(cov)), cov[:, np.ptp(cov, axis=0) > 0]))
    residuals = ranks[:, :2] - cov @ np.linalg.pinv(cov) @ ranks[:, :2]
    return float(np.corrcoef(residuals.T)[0, 1])

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", type=Path, required=True, help="GEO series tar or GSM9113377 sample tar")
    parser.add_argument("--soupx-r", type=Path, required=True, help="R source folder of pinned SoupX")
    parser.add_argument("--work", type=Path, required=True, help="empty output directory")
    parser.add_argument("--rscript", default="Rscript")
    opts = parser.parse_args()
    if opts.work.exists() and any(opts.work.iterdir()):
        raise ValueError("Use an empty output directory.")
    cells, genes, counts = read_sample(opts.counts)
    reference = pd.read_csv(HERE.parent / "GSE302903_first_library_ambient.csv").set_index("STARsolo_count_mode")
    records = []
    for mode in MODES:
        dest = opts.work / mode
        prepare(dest, mode, cells, genes, counts)
        subprocess.run([opts.rscript, str(HERE / "estimate.R"), str(dest), str(opts.soupx_r)], check=True)
        raw, original = scores(dest / "uncorrected.tsv")
        corrected, regated = scores(dest / "soupx_integer.tsv")
        assert raw.index.equals(corrected.index)
        row = reference.loc[mode]
        fit = pd.read_csv(dest / "fit.tsv", sep="\t").iloc[0]
        values = [100 * fit.rho, int(original.sum()), int(regated.sum()), partial(raw[original]),
                  partial(corrected[original]), partial(corrected[regated])]
        columns = ["SoupX_percent", "original_low_monocyte_cells", "corrected_regated_low_monocyte_cells",
                   "author_raw_partial_rho", "corrected_fixed_cells_partial_rho", "corrected_regated_partial_rho"]
        np.testing.assert_allclose(values, row[columns].to_numpy(dtype=float), atol=1e-10, rtol=0)
        records.append({"STARsolo_count_mode": mode, **dict(zip(columns, values))})
    output = pd.DataFrame(records)
    output.to_csv(opts.work / "refitted.csv", index=False)
    print(output.to_string(index=False))
if __name__ == "__main__":
    main()
