"""Assemble manuscript source data from retained analyses and new patient summaries."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from src.rna.states import OUT, TARGETS, multilevel_summary
from src.data.atlas_metadata import ROOT

DEST = ROOT / "results/figure_inputs"
TABLE = ROOT / "results/source_tables"


def main():
    DEST.mkdir(parents=True, exist_ok=True)
    source_files = []

    def read(p, sep=","):
        source_files.append(Path(p))
        return pd.read_csv(p, sep=sep, low_memory=False)

    def save(data, name):
        data.to_csv(DEST / name, sep="\t", index=False, encoding="utf-8")

    d = read(TABLE / "patient_level_singlecell_dataset_effects.csv")
    d = d[d.target_gene == "SPP1"].copy()
    d = d.rename(columns={"dataset": "study", "n_paired_patients": "n_pairs", "mean_detection_delta": "estimate",
                          "bootstrap_ci_low": "ci_low", "bootstrap_ci_high": "ci_high"})
    d["cohort"] = "Discovery"
    e = read(TABLE / "crc_atlas_external_paired_study_effects.csv")
    e = e[(e.specification == "external_naive_all_myeloid_min20") & (e.feature == "SPP1") & (e.metric == "detection")].copy()
    e["cohort"] = "External"
    forest = pd.concat([d, e], ignore_index=True)[["study", "cohort", "n_pairs", "estimate", "ci_low", "ci_high"]]
    assert len(forest) == 13 and forest.n_pairs.sum() == 99
    save(forest, "figure1_study_effects.tsv")
    disc = read(TABLE / "patient_level_singlecell_hierarchical_meta.csv")
    disc = disc[disc.target_gene == "SPP1"].iloc[0]
    ext = read(TABLE / "crc_atlas_external_paired_meta_summary.csv")
    anchor = ext[(ext.specification == "external_naive_all_myeloid_min20") & ext.feature.isin(["SPP1", "apc_mhcii"]) & (ext.metric == "detection")].copy()
    save(anchor, "figure1_external_summary.tsv")
    decomp = read(TABLE / "crc_atlas_decomposition_meta_summary.csv")
    decomp = decomp[(decomp.specification == "primary_all_three_lineages_min1") & decomp.feature.isin(["SPP1", "apc_mhcii"])]
    save(decomp, "figure1_lineage_components.tsv")
    depth = read(ROOT / "results/depth/depth_standardized_spp1_meta_summary.csv")
    save(depth, "figure1_depth_summary.tsv")
    save(read(TABLE / "patient_level_singlecell_paired_deltas.csv").query("target_gene == 'SPP1'").drop(columns=["claim_boundary"]), "figure1_discovery_patients.tsv")
    save(read(ROOT / "results/depth/depth_standardized_spp1_study_effects.csv"), "figureS1_depth_studies.tsv")
    cell = read(OUT / "state_cell_metrics.tsv.gz", "\t")
    sample = cell.groupby(["study_id", "donor_id", "sample_type"], sort=True)[TARGETS].mean().reset_index()
    save(sample, "figure2_paired_macrophage_endpoints.tsv")
    patient = sample.pivot(index=["study_id", "donor_id"], columns="sample_type", values=TARGETS)
    effects = pd.DataFrame({t: patient[(t, "tumor")] - patient[(t, "normal")] for t in TARGETS}).reset_index()
    summary = pd.DataFrame([dict(endpoint=t, **multilevel_summary(effects, t)) for t in TARGETS])
    summary["holm_p_3"] = multipletests(summary.study_signflip_p, method="holm")[1]
    save(effects, "figure2_macrophage_patient_differences.tsv")
    save(summary, "figure2_macrophage_summary.tsv")
    abundance_targets = [t + "_lognorm" for t in TARGETS]
    abundance = cell.groupby(["study_id", "donor_id", "sample_type"])[abundance_targets].mean().unstack()
    abundance_effects = pd.DataFrame({t: abundance[(t, "tumor")] - abundance[(t, "normal")] for t in abundance_targets}).reset_index()
    abundance_summary = pd.DataFrame([dict(endpoint=t, **multilevel_summary(abundance_effects, t)) for t in abundance_targets])
    abundance_summary["holm_p_3"] = multipletests(abundance_summary.study_signflip_p, method="holm")[1]
    save(abundance_effects, "table_macrophage_abundance_patients.tsv")
    save(abundance_summary, "table_macrophage_abundance_summary.tsv")
    save(read(OUT / "cxcl9_spp1_hlaii_patient_relationships.tsv", "\t"), "figure2_cell_relationships.tsv")
    save(read(OUT / "cxcl9_spp1_hlaii_relationship_summary.tsv", "\t"), "figure2_cell_relationship_summary.tsv")
    state = read(OUT / "state_decomposition_summary.tsv", "\t")
    save(state, "figure2_state_decomposition.tsv")
    save(read(OUT / "state_common_support.tsv", "\t"), "figureS2_state_support.tsv")
    save(read(OUT / "state_markers.tsv", "\t"), "figureS2_state_markers.tsv")
    save(read(OUT / "normalization_relationship_summary.tsv", "\t"), "figureS3_normalization.tsv")
    save(read(TABLE / "matusiak2024_codex_topology_summary.csv"), "figure3_protein_summary.tsv")
    clinical = ROOT / "results/longitudinal"
    save(read(clinical / "clinical_associations.tsv", "\t"), "figure4_clinical_associations.tsv")
    save(read(clinical / "clinical_patient_frame.tsv", "\t"), "figure4_patient_data.tsv")
    save(read(clinical / "clinical_direct_contrasts.tsv", "\t"), "figureS5_direct_contrasts.tsv")
    save(read(OUT / "ibd_patient_endpoints.tsv", "\t"), "figureS4_ibd_patients.tsv")
    save(read(OUT / "ibd_comparison_summary.tsv", "\t"), "figureS4_ibd_comparisons.tsv")
    manifest = []
    for p in sorted(set(source_files)):
        with p.open("rb") as f:
            digest = hashlib.file_digest(f, "sha256").hexdigest()
        manifest.append(dict(path=str(p.relative_to(ROOT)), sha256=digest, bytes=p.stat().st_size))
    pd.DataFrame(manifest).to_csv(DEST / "source_manifest.tsv", sep="\t", index=False, encoding="utf-8")
    numbers = dict(discovery=dict(n=22, estimate=disc.dataset_balanced_mean_delta,
        ci_low=disc.hierarchical_bootstrap_ci_low, ci_high=disc.hierarchical_bootstrap_ci_high),
        external=anchor.to_dict(orient="records"), macrophage_paired=summary.to_dict(orient="records"))
    (OUT / "manuscript_core_numbers.json").write_text(json.dumps(numbers, indent=2), encoding="utf-8")
    modules=read(ROOT/'results/context/rna_endpoint_definitions.tsv','\t')
    contexts={'FOLR2-related':['FOLR2','LYVE1','SELENOP'],'Inflammatory':['IL1B','S100A8','S100A9'],
        'Original interferon':['ISG15','IFIT1','IFIT3','MX1','ISG20'],'Lysosomal':['LAMP1','LAMP2','CTSD','PSAP','GPNMB']}
    original_union=sorted(set(['SPP1','CXCL9']+sum([s.split(';') for s in modules.genes],[])+sum(contexts.values(),[])))
    cfg=json.loads((ROOT/'results/expanded/rna/gene_definitions.json').read_text(encoding='utf-8'))
    sets={'Early eight-gene depth':['SPP1','CXCL9']+cfg['endpoints']['HLAII'],
        'Original aligned depth':original_union,'Expanded common depth':cfg['depth_exclusion_genes'],**contexts,**cfg['controls']}
    definitions=pd.DataFrame([dict(definition=k,gene=g) for k,genes in sets.items() for g in genes])
    definitions.to_csv(ROOT/'results/refined/gene_depth_definitions.tsv',sep='\t',index=False)
    print(summary.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
