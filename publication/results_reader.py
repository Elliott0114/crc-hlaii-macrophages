"""Read numerical evidence from the archived CSV files."""
import pandas as pd
FILES = {
    "Atlas primary": "replay/results/reproduction/expanded_rna_summary.csv",
    "Individual genes": "results/independent_rna_summary.csv",
    "Gene omissions": "results/original_score_omission_summary.csv",
    "State marker contexts": "results/atlas_state_study_context.csv",
    "Tissue state markers": "results/tissue_state_top5_markers.csv",
    "Variance partition": "replay/results/rna/folr2_c1q_partition_summary.csv",
    "Held-out": "replay/results/rna/programme_cv_summary.csv",
    "Matching family": "results/original_matching_Holm8.csv",
    "C1Q matching": "results/matching_common_support_balance.csv",
    "External flow": "results/external_rna_flow.csv",
    "GSE294300": "replay/external/results/GSE294300_summary.csv",
    "GSE302903 GEO": "replay/external/results/external_rna_summary.csv",
    "GSE302903 listed": "results/external_GSE302903_clinical10.csv",
    "Four state stages": "results/state_four_stages.csv",
    "State paired differences": "results/state_paired_differences.csv",
    "Patient state estimates": "results/independent_state_patients.csv",
    "Patient eligibility": "results/patient_eligibility_all_frames_frozen.csv",
    "Tissue decomposition": "replay/stage2/shared_state_summary.csv",
    "Tissue selection": "results/tissue_state_representativeness.csv",
    "Cohort flow": "results/cohort_flow_verified.csv",
    "Protein": "replay/stage2/codex_panel_summary.csv",
    "Protein marker inventory": "results/verified_protein_panels.csv",
    "Local anatomy": "replay/stage2/codex_anatomy_summary.csv",
    "External anatomy": "replay/schurch/bern_summary.csv",
    "Spatial tie bounds": "results/spatial_cutoff_tie_bounds.csv",
    "T-cell log ratios": "results/T_composition_summary.csv",
    "Clinical correlations": "results/clinical_correlations.csv",
    "Patient influence": "results/clinical_loo_summary.csv",
    "Post-treatment exact": "results/clinical_posttreatment_exact.csv",
    "Post-treatment composition": "results/posttreatment_composition_summary.csv",
    "Clinical marker fractions": "results/posttreatment_composition_patients.csv",
    "Pathways": "replay/stage2/pathway_summary.csv",
    "IBD": "results/IBD_exact_Holm.csv",
    "Reported and recalculated": "results/reported_and_recalculated.csv"
}

def read_results(root,name):
    return pd.read_csv(root/FILES[name],float_precision="round_trip")
