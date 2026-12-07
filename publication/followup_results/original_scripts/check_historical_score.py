"""Apply the July gene list to the frozen Atlas model and compare it with the submitted score."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

HERE = Path(__file__).resolve().parent
AUDIT = HERE.parent
PROJECT = HERE.parents[2]
JULY_GENES = ["S100A8", "S100A9", "IL1B", "LCN2", "CXCL8"]
sys.path.insert(0, str(AUDIT / "scripts"))
from independent_rna import distribution, rho
from paths import read

source = PROJECT / "results/atlas"
old = PROJECT / "reports/primary"
cells = read(old / "results/rna/main_cells.csv.gz", low_memory=False)
metadata = read(source / "atlas_macrophage_cells.tsv.gz", usecols=["atlas_row"])
features = read(source / "atlas_macrophage_features.tsv")
definitions = json.loads((old / "inputs/gene_definitions.json").read_text(encoding="utf-8"))
three = definitions["programs"]["inflammatory"]
extra = [gene for gene in JULY_GENES if gene not in three]
assert len(cells) == 26110 and set(extra) == {"LCN2", "CXCL8"}
assert not set(extra) & set(definitions["depth_exclusion_genes"])
columns = features[features.gene_symbol.isin(JULY_GENES)].set_index("gene_symbol", verify_integrity=True)
indices = pd.Index(metadata.atlas_row).get_indexer(cells.atlas_row)
assert min(indices) >= 0 and cells.atlas_row.is_unique
matrix = sparse.load_npz(source / "atlas_macrophage_counts.npz")[indices]
total = np.asarray(matrix.sum(axis=1)).ravel()
np.testing.assert_array_equal(total, cells.total_umi)
raw = pd.DataFrame(matrix[:, columns.loc[three + extra, "gene_index"]].toarray(), columns=three + extra)
normalised = np.log1p(raw.div(total, axis="index") * 1e4)
np.testing.assert_allclose(normalised[three].mean(axis=1), cells.inflammatory, atol=1e-12, rtol=0)
cells["five"] = normalised[three + extra].mean(axis=1)
cells["common_depth"] = cells.background_umi - raw[extra].sum(axis=1)
assert cells.common_depth.ge(0).all()
primary = read(AUDIT / "results/independent_rna_patients.csv").query("model=='full' and target=='inflammatory'")
base_cov = ["SPP1", "CXCL9", "background_umi", "C1Q", "monocyte_associated", "IFNG_response", "resident_associated"]
common_cov = ["common_depth" if name == "background_umi" else name for name in base_cov]
summary = []
checks = {}
for population, frame in [("original", cells), ("strict_low", cells[cells.strict_macrophage & ~cells.identity_monocyte])]:
    for endpoint in ("HLAII", "DR"):
        rows = []
        for (study, donor), block in frame.groupby(["study_id", "donor_id"], sort=True):
            rows.append(dict(study_id=study, donor_id=donor, n_cells=len(block),
                             submitted=rho(block, "inflammatory", endpoint, base_cov),
                             three_common_depth=rho(block, "inflammatory", endpoint, common_cov),
                             five_common_depth=rho(block, "five", endpoint, common_cov)))
        fits = pd.DataFrame(rows)
        published = primary[(primary.population == population) & (primary.endpoint == endpoint)]
        match = published.merge(fits, on=["study_id", "donor_id"], validate="one_to_one")
        assert len(match) == len(fits) == len(published)
        np.testing.assert_allclose(match.rho, match.submitted, equal_nan=True, atol=1e-11, rtol=0)
        names = ["submitted", "three_common_depth", "five_common_depth"]
        common = fits.dropna(subset=names).copy()
        n_patients = len(common)
        z = ["z_" + label for label in names]
        common[z] = np.arctanh(common[names].clip(-0.99999, 0.99999))
        point, draws = distribution(common, z, seed=42, draws=20000)
        samples = np.column_stack([draws, draws[:, 2] - draws[:, 1], draws[:, 1] - draws[:, 0]])
        estimates = [*point, point[2] - point[1], point[1] - point[0]]
        low, high = np.quantile(samples, [0.025, 0.975], axis=0)
        checks[population + "_" + endpoint] = int(match.rho.notna().sum())
        for i, name in enumerate([*names, "five_minus_three_common_depth", "three_depth_change"]):
            summary.append(dict(population=population, endpoint=endpoint, comparison=name,
                                patients=n_patients, studies=common.study_id.nunique(),
                                cells=int(common.n_cells.sum()), estimate=estimates[i],
                                pointwise_low=low[i], pointwise_high=high[i]))
result = pd.DataFrame(summary)
result.to_csv(HERE / "historical_scores.csv", index=False, encoding="utf-8")
sources = [source / "atlas_macrophage_cells.tsv.gz", source / "atlas_macrophage_features.tsv",
           source / "atlas_macrophage_counts.npz", old / "results/rna/main_cells.csv.gz",
           old / "inputs/gene_definitions.json", AUDIT / "results/independent_rna_patients.csv",
           AUDIT / "scripts/independent_rna.py", AUDIT / "scripts/paths.py",
           Path(__file__).resolve()]
hashes = {}
for file in sources:
    with file.open("rb") as handle:
        hashes[str(file.relative_to(PROJECT))] = hashlib.file_digest(handle, "sha256").hexdigest()
qc = dict(historical_programme="S100A8A9_inflammatory_context",
          july=JULY_GENES, submitted=three, extra_depth_exclusions=extra, reproduced_patient_counts=checks,
          bootstrap_seed=42, draws=20000, sha256=hashes)
(HERE / "score_provenance.json").write_text(json.dumps(qc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
print(result.query("endpoint=='HLAII'").round(5).to_string(index=False))
