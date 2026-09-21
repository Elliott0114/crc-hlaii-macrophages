"""Extract the full measured count profiles of the external paired macrophage frame."""
from pathlib import Path
import hashlib
import json
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from src.data.atlas_metadata import OUT, ATLAS

EXCLUDED = {"Lee_2020_Nat_Genet", "Zhang_2020_Cell", "Khaliq_2022_Genome_Biol",
            "Chen_2024_Cancer_Cell", "Li_2023_Cancer_Cell", "Wang_2023_Sci_Adv"}


def field(f, key):
    obj = f[key]
    if isinstance(obj, h5py.Group):
        return np.asarray(pd.Categorical.from_codes(obj["codes"][:], obj["categories"].asstr()[:]))
    return obj.asstr()[:] if obj.dtype.kind in "OS" else obj[:]


def main():
    obs = pd.read_csv(OUT / "atlas_myeloid_metadata.tsv.gz", sep="\t", low_memory=False)
    obs = obs[(obs.cell_type_middle_crc_atlas == "Macrophage") &
              (obs.treatment_status_before_resection == "naive") &
              obs.sample_type.isin(["normal", "tumor"]) & ~obs.study_id.isin(EXCLUDED)].copy()
    counts = obs.groupby(["study_id", "donor_id", "sample_type"]).size().unstack(fill_value=0)
    eligible = counts[(counts.normal >= 20) & (counts.tumor >= 20)].index
    obs = obs[pd.MultiIndex.from_frame(obs[["study_id", "donor_id"]]).isin(eligible)]
    obs = obs.sort_values("atlas_row").reset_index(drop=True)
    assert len(eligible) == 57 and len(obs) == 38612
    assert obs.matrix_type.eq("raw counts").all()
    selected = obs.atlas_row.to_numpy()
    windows = []
    lo = prev = int(selected[0])
    for row in selected[1:]:
        if row - prev > 6 or row - lo >= 500:
            windows.append((lo, prev))
            lo = int(row)
        prev = int(row)
    windows.append((lo, prev))
    pieces = []
    with h5py.File(ATLAS, "r") as f:
        ptr = f["raw/X/indptr"][:].astype(np.int64)
        n_genes = int(f["raw/X"].attrs["shape"][1])
        symbols = pd.Series(field(f, "raw/var/GeneSymbol"), dtype="string")
        symbols = symbols.fillna(pd.Series(field(f, "raw/var/feature_name"), dtype="string"))
        symbols = symbols.fillna(pd.Series(field(f, "raw/var/_index"), dtype="string")).str.upper()
        var = pd.DataFrame(dict(gene_index=np.arange(n_genes), gene_symbol=symbols,
                               atlas_n_cells=field(f, "raw/var/n_cells")))
        var.to_csv(OUT / "atlas_macrophage_features.tsv", sep="\t", index=False, encoding="utf-8")
        print(f"Reading {len(obs):,} macrophages across {len(windows):,} windows", flush=True)
        for i, (a, b) in enumerate(windows):
            start, end = int(ptr[a]), int(ptr[b + 1])
            vals = f["raw/X/data"][start:end]
            assert np.isfinite(vals).all() and (vals >= 0).all() and np.equal(vals, np.rint(vals)).all()
            mat = sparse.csr_matrix((np.rint(vals).astype(np.int32), f["raw/X/indices"][start:end],
                                     ptr[a:b + 2] - start), shape=(b - a + 1, n_genes))
            rows = selected[np.searchsorted(selected, a):np.searchsorted(selected, b + 1)] - a
            pieces.append(mat[rows])
            if (i + 1) % 2000 == 0:
                print(f"Windows {i + 1:,}/{len(windows):,}", flush=True)
    x = sparse.vstack(pieces, format="csr")
    assert x.shape == (len(obs), n_genes)
    obs["available_feature_umi"] = np.asarray(x.sum(axis=1)).ravel()
    obs["detected_features"] = np.diff(x.indptr)
    sparse.save_npz(OUT / "atlas_macrophage_counts.npz", x)
    obs.to_csv(OUT / "atlas_macrophage_cells.tsv.gz", sep="\t", index=False, encoding="utf-8")
    records = []
    for name in ["atlas_macrophage_counts.npz", "atlas_macrophage_cells.tsv.gz", "atlas_macrophage_features.tsv"]:
        p = OUT / name
        with p.open("rb") as fh:
            sha = hashlib.file_digest(fh, "sha256").hexdigest()
        records.append(dict(file=name, bytes=p.stat().st_size, sha256=sha))
    (OUT / "atlas_extraction.json").write_text(json.dumps(dict(cells=len(obs), pairs=len(eligible),
        studies=obs.study_id.nunique(), genes=n_genes, nnz=x.nnz, files=records), indent=2), encoding="utf-8")
    print((OUT / "atlas_extraction.json").read_text(encoding="utf-8"), flush=True)


if __name__ == "__main__":
    main()
