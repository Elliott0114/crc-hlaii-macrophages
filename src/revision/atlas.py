"""Fit the revision RNA models using the cell matrix from the original public workflow."""

import numpy as np
import pandas as pd
from scipy import sparse

from src.common.refined import fisher, holm, partial, summarize
from src.rna.conditional_and_holdout import BASE, ENDPOINTS, KNOWN, PROGRAMS
from .heldout import run as heldout
from .partition import partition
from .scoring import TARGETS, gates, identity_masks, study_correlations


def run(original, genes, out):
    frame = pd.read_csv(
        original / "refined/rna/cell_values.tsv.gz", sep="\t", float_precision="round_trip"
    )
    keys = ["study_id", "donor_id"]
    if (len(frame), frame.groupby(keys).ngroups, frame.study_id.nunique()) != (26110, 51, 9):
        raise ValueError(
            "The original tumour-cell analysis frame must contain 26,110 cells, 51 patients and nine studies"
        )
    if not frame.atlas_row.is_unique or not frame.sample_type.eq("tumor").all():
        raise ValueError("The Atlas cell keys or tissue labels differ from the primary cohort")
    atlas = original / "atlas"
    cells = pd.read_csv(atlas / "atlas_macrophage_cells.tsv.gz", sep="\t", usecols=["atlas_row"])
    indices = pd.Index(cells.atlas_row).get_indexer(frame.atlas_row)
    if (indices < 0).any():
        raise ValueError("Missing primary cells in the original count matrix")
    raw = sparse.load_npz(atlas / "atlas_macrophage_counts.npz")[indices]
    np.testing.assert_array_equal(raw.sum(axis=1).A1, frame.total_umi)
    features = pd.read_csv(atlas / "atlas_macrophage_features.tsv", sep="\t")
    canonical = (
        features.sort_values(["atlas_n_cells", "gene_index"], ascending=[False, True])
        .drop_duplicates("gene_symbol")
        .sort_values("gene_index")
    )
    background_genes = canonical.loc[
        canonical.gene_symbol.isin(genes["depth_exclusion_genes"]), "gene_index"
    ]
    np.testing.assert_array_equal(
        frame.total_umi - raw[:, background_genes].sum(axis=1).A1, frame.background_umi
    )
    counts = pd.DataFrame(
        raw[:, background_genes].toarray(), columns=canonical.loc[background_genes.index, "gene_symbol"]
    )
    logged = np.log1p(counts.div(frame.total_umi, axis=0) * 10_000)
    definitions = {**genes["programs"], **genes["controls"], **genes["endpoints"]}
    singles = [
        "SPP1",
        "CXCL9",
        *genes["programs"]["inflammatory"],
        *genes["programs"]["resident_associated"],
    ]
    for name, members in {**definitions, **{gene: [gene] for gene in singles}}.items():
        present = [gene for gene in members if gene in logged]
        if len(present) < 0.8 * len(members):
            raise ValueError(f"Insufficient Atlas gene coverage for {name}")
        np.testing.assert_allclose(
            logged[present].mean(axis=1), frame[name], rtol=0, atol=1e-12, err_msg=name
        )
    monocyte_genes = genes["controls"]["monocyte_associated"]
    marker_names = sorted(set(monocyte_genes).union(*gates().values()))
    marker_indices = canonical.set_index("gene_symbol").loc[marker_names, "gene_index"]
    marker_counts = pd.DataFrame(raw[:, marker_indices].toarray(), columns=marker_names)
    _, low = identity_masks(marker_counts, monocyte_genes)
    components = []
    resident = genes["programs"]["resident_associated"]
    targets = PROGRAMS + resident + genes["programs"]["inflammatory"]
    for population, subset in [("original", frame), ("strict_low", frame[low])]:
        for (study, donor), patient in subset.groupby(keys):
            for score in targets:
                other = (
                    "inflammatory"
                    if score in ["resident_associated", *resident]
                    else "resident_associated"
                )
                models = {
                    "base": BASE,
                    "C1Q_adjusted": BASE + KNOWN[:1],
                    "expanded": BASE + KNOWN + [other],
                }
                if population == "original" and score in PROGRAMS:
                    models.update(C1Q_monocyte_adjusted=BASE + KNOWN[:2], known_contexts=BASE + KNOWN)
                for endpoint in ENDPOINTS:
                    for model, covariates in models.items():
                        components.append(
                            dict(
                                population=population,
                                study_id=study,
                                donor_id=donor,
                                program=score,
                                endpoint=endpoint,
                                model=model,
                                **partial(patient, score, endpoint, covariates),
                            )
                        )
    fits = pd.DataFrame(components)
    fits["effect"] = fisher(fits.rho)
    patients = fits.loc[fits.population.eq("original") & fits.program.isin(PROGRAMS)].drop(
        columns="population"
    )
    patients.to_csv(out / "conditional_patients.csv", index=False)
    columns = ["program", "endpoint", "model"]
    table = pd.DataFrame(
        [
            dict(zip(columns, key), **summarize(g, correlation=True))
            for key, g in patients.groupby(columns)
        ]
    )
    full = table.model.eq("expanded")
    table.loc[full, "holm_p"] = holm(table.loc[full]).holm_p
    table.to_csv(out / "conditional_summary.csv", index=False)
    components = fits.loc[fits.model.isin(["base", "C1Q_adjusted", "expanded"])].rename(
        columns={"program": "target"}
    )
    components.to_csv(out / "component_patients.csv", index=False)
    keys = ["population", "target", "endpoint", "model"]

    # The original four tests above keep their original seed. The revision analyses use seed 42.
    summaries = []
    for key, group in components.groupby(keys):
        valid = group.dropna(subset=["rho"])
        point, draws = study_correlations(valid, ["rho"])
        lo, hi = np.quantile(draws[:, 0], [0.025, 0.975])
        summaries.append(
            dict(
                zip(keys, key),
                n_units=len(valid),
                n_clusters=valid.study_id.nunique(),
                estimate=point[0],
                ci_low=lo,
                ci_high=hi,
            )
        )
    pd.DataFrame(summaries).to_csv(out / "component_summary.csv", index=False)
    original = components[components.population.eq("original") & components.target.isin(TARGETS)]
    leave_out = []
    for study in sorted(original.study_id.unique()):
        for key, group in original[original.study_id.ne(study)].groupby(keys):
            summary = summarize(group, correlation=True, seed=42)
            values = {
                col: summary[col] for col in ("n_units", "n_clusters", "estimate", "ci_low", "ci_high")
            }
            leave_out.append(dict(zip(keys, key), excluded_study=study, **values))
    pd.DataFrame(leave_out).to_csv(out / "leave_one_study_out_summary.csv", index=False)
    partition(frame, out)
    heldout(frame, raw[:, canonical.gene_index.to_numpy()], canonical, genes, out)
