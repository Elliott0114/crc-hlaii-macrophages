"""Read only annotated macrophage columns from original 10x matrices; compare donors."""
import gzip
import io
import itertools
import json
import re
import tarfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse, stats
from statsmodels.stats.multitest import multipletests
from src.rna.states import APC, OUT, rarefied, partial_rho

from workflow_paths import ROOT, CODE_ROOT
DATA = ROOT / "data/external_validation/gse214695"
MACRO = {"M0", "M1", "M2", "IDA macrophage"}
GENES = ["SPP1", "CXCL9"] + APC + ["LST1", "TYROBP", "CD68", "CSF1R", "FCER1G", "EPCAM", "COL1A1", "CD3D", "MS4A1"]


def extract():
    anno = pd.read_csv(DATA / "GSE214695_cell_annotation.csv.gz").rename(columns={"Unnamed: 0": "author_cell_id"})
    anno = anno[anno.nanostring_reference.isin(MACRO)].copy()
    assert not anno.duplicated(["sample", "cell_id"]).any()
    cells, flow, coverage = [], [], []
    with tarfile.open(DATA / "GSE214695_RAW.tar") as tar:
        members = {m.name: m for m in tar.getmembers() if m.isfile()}
        pd.DataFrame([dict(name=m.name, bytes=m.size) for m in members.values()]).to_csv(OUT / "ibd_archive_members.tsv", sep="\t", index=False, encoding="utf-8")
        for filename in sorted(n for n in members if n.endswith("_matrix.mtx.gz")):
            prefix = filename.removesuffix("_matrix.mtx.gz")
            sample = prefix.split("_")[1].replace("-", "")
            a = anno[anno["sample"] == sample].copy().reset_index(drop=True)
            wanted = dict(zip(a.cell_id, range(len(a))))
            positions = {}
            with gzip.GzipFile(fileobj=tar.extractfile(prefix + "_barcodes.tsv.gz")) as f:
                for i, line in enumerate(f):
                    cell = line.decode("utf-8").strip()
                    if cell in wanted:
                        positions[i] = wanted[cell]
            if len(positions) != len(a):
                raise ValueError(f"Barcode mapping incomplete for {sample}: {len(positions)}/{len(a)}")
            with gzip.GzipFile(fileobj=tar.extractfile(prefix + "_features.tsv.gz")) as f:
                features = pd.read_csv(f, sep="\t", header=None, names=["gene_id", "gene_symbol", "feature_type"])
            assert features.feature_type.eq("Gene Expression").all()
            gene_indices = {}
            for gene in GENES:
                hits = np.flatnonzero(features.gene_symbol.eq(gene))
                coverage.append(dict(sample=sample, gene=gene, matching_features=len(hits)))
                assert len(hits) == 1, (sample, gene, hits)
                gene_indices[gene] = int(hits[0])
            values, rr, cc = [], [], []
            with gzip.GzipFile(fileobj=tar.extractfile(filename)) as f:
                text = io.TextIOWrapper(f, encoding="utf-8")
                line = text.readline()
                assert line.startswith("%%MatrixMarket matrix coordinate integer")
                line = text.readline()
                while line.startswith("%"):
                    line = text.readline()
                ngenes, ncells, nnz = map(int, line.split())
                assert ngenes == len(features)
                lookup = np.full(ncells, -1, dtype=np.int32)
                for i, pos in positions.items():
                    lookup[i] = pos
                scanned = 0
                for chunk in pd.read_csv(text, sep=r"\s+", header=None, names=["gene", "cell", "count"],
                                         dtype=np.int32, chunksize=500000):
                    scanned += len(chunk)
                    pos = lookup[chunk.cell.to_numpy() - 1]
                    keep = pos >= 0
                    rr.append(pos[keep])
                    cc.append(chunk.gene.to_numpy()[keep] - 1)
                    values.append(chunk["count"].to_numpy()[keep])
                assert scanned == nnz
            mat = sparse.csr_matrix((np.concatenate(values), (np.concatenate(rr), np.concatenate(cc))), shape=(len(a), ngenes))
            assert (mat.data >= 0).all()
            a["total_counts"] = np.asarray(mat.sum(axis=1)).ravel()
            a["detected_features"] = np.diff(mat.indptr)
            a["condition"] = re.sub(r"\d+", "", sample)
            a["gsm"] = prefix.split("_")[0]
            for gene, j in gene_indices.items():
                a[f"count_{gene}"] = mat[:, j].toarray().ravel()
            cells.append(a)
            flow.append(dict(sample=sample, condition=a.condition.iloc[0], author_macrophages=len(a),
                             cells_min1500=int(a.total_counts.ge(1500).sum()), total_matrix_barcodes=ncells,
                             total_matrix_nonzero=nnz, features=ngenes))
            print(f"{sample}: {len(a)} annotated macrophages, {int(a.total_counts.ge(1500).sum())} at >=1500 UMI", flush=True)
    cell = pd.concat(cells, ignore_index=True)
    cell.to_csv(OUT / "ibd_macrophage_raw_cell_metrics.tsv.gz", sep="\t", index=False, encoding="utf-8")
    pd.DataFrame(flow).to_csv(OUT / "ibd_sample_flow.tsv", sep="\t", index=False, encoding="utf-8")
    pd.DataFrame(coverage).to_csv(OUT / "ibd_gene_coverage.tsv", sep="\t", index=False, encoding="utf-8")
    return cell


def compare(control, disease, seed):
    x, y = control.to_numpy(), disease.to_numpy()
    n, m = len(x), len(y)
    pooled = np.r_[x, y]
    observed = y.mean() - x.mean()
    # Exhaustive donor label permutation, independent groups.
    null = []
    for selected in itertools.combinations(range(n + m), n):
        sx = pooled[list(selected)].sum()
        null.append((pooled.sum() - sx) / m - sx / n)
    p = np.mean(np.abs(null) >= abs(observed) - 1e-12)
    rng = np.random.default_rng(seed)
    boot = y[rng.integers(0, m, size=(20000, m))].mean(axis=1) - x[rng.integers(0, n, size=(20000, n))].mean(axis=1)
    lo, hi = np.quantile(boot, [0.025, 0.975])
    return dict(control_n=n, disease_n=m, difference=observed, ci_low=lo, ci_high=hi, exact_permutation_p=p,
                permutations=len(null), control_mean=x.mean(), disease_mean=y.mean())


def main():
    p = OUT / "ibd_macrophage_raw_cell_metrics.tsv.gz"
    raw = pd.read_csv(p, sep="\t") if p.exists() else extract()
    cell = raw[raw.total_counts >= 1500].copy()
    n = cell.groupby("sample").size()
    cell = cell[cell["sample"].isin(n[n >= 20].index)].copy()
    total = cell.total_counts.to_numpy()
    for gene in ["SPP1", "CXCL9"] + APC:
        cell[f"rare_{gene}"] = rarefied(total, cell[f"count_{gene}"].to_numpy())
        cell[f"log_{gene}"] = np.log1p(cell[f"count_{gene}"].to_numpy() / total * 1e4)
    cell["HLAII"] = cell[[f"rare_{g}" for g in APC]].mean(axis=1)
    cell["SPP1"], cell["CXCL9"] = cell.rare_SPP1, cell.rare_CXCL9
    sample = cell.groupby(["sample", "condition"])[["SPP1", "CXCL9", "HLAII"]].mean().reset_index()
    sample["n_cells"] = sample["sample"].map(cell.groupby("sample").size())
    sample.to_csv(OUT / "ibd_patient_endpoints.tsv", sep="\t", index=False, encoding="utf-8")
    results = []
    for condition in ["UC", "CD"]:
        for endpoint in ["SPP1", "CXCL9", "HLAII"]:
            c, d = sample[sample.condition == "HC"][endpoint], sample[sample.condition == condition][endpoint]
            if len(c) < 3 or len(d) < 3:
                results.append(dict(condition=condition, endpoint=endpoint, status="insufficient_donors"))
            else:
                results.append(dict(condition=condition, endpoint=endpoint, status="analyzed", **compare(c, d, 20260909)))
    result = pd.DataFrame(results)
    result["holm_p_6"] = multipletests(result.exact_permutation_p.fillna(1), method="holm")[1]
    result.to_csv(OUT / "ibd_comparison_summary.tsv", sep="\t", index=False, encoding="utf-8")
    relation = []
    for sample_id, g in cell.groupby("sample", sort=True):
        bg = g.total_counts - g[[f"count_{z}" for z in ["SPP1", "CXCL9"] + APC]].sum(axis=1)
        cov = stats.rankdata(np.log1p(bg))[:, None]
        hla = g[[f"log_{z}" for z in APC]].mean(axis=1).to_numpy()
        relation.append(dict(sample=sample_id, condition=g.condition.iloc[0], n_cells=len(g),
            spp1_rho=partial_rho(g.log_SPP1.to_numpy(), hla, cov), cxcl9_rho=partial_rho(g.log_CXCL9.to_numpy(), hla, cov)))
    pd.DataFrame(relation).to_csv(OUT / "ibd_patient_relationships.tsv", sep="\t", index=False, encoding="utf-8")
    cell.to_csv(OUT / "ibd_analysis_cells.tsv.gz", sep="\t", index=False, encoding="utf-8")
    print(result.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
