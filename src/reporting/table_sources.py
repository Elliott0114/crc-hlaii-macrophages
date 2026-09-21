"""Connect every retained supplementary block to freshly computed results."""
import json
import pandas as pd
from workflow_paths import ROOT, CODE_ROOT

FILES = {
 'D04':'context/additional_source_final_frame.tsv',
 'D05':'context/additional_source_metadata_frame.tsv',
 'D07':'figure_inputs/figure1_study_effects.tsv',
 'D08':'figure_inputs/figure1_lineage_components.tsv',
 'D09':'atlas/state_decomposition_summary.tsv',
 'D10':'atlas/state_common_support.tsv',
 'D11':'context/state_leave_study_out.tsv',
 'D12':'context/rna_within_summary.tsv',
 'D13':'context/rna_context_summary.tsv',
 'D14':'context/rna_context_patients.tsv',
 'D15':'atlas/cxcl9_spp1_hlaii_relationship_summary.tsv',
 'D16':'atlas/normalization_relationship_summary.tsv',
 'D17':'context/rna_context_sensitivity_summary.tsv',
 'D18':'context/rna_between_summary.tsv',
 'D19':'context/rna_sparse_normal_sensitivity.tsv',
 'D20':'context/rna_tissue_matched_summary.tsv',
 'D21':'context/additional_source_relationship_summary.tsv',
 'D22':'context/additional_source_study_effects.tsv',
 'D23':'matching_spatial/rna_constant_covariates.tsv',
 'D24':'matching_spatial/rna_coverage.tsv',
 'D25':'matching_spatial/rna_matching_balance.tsv',
 'D26':'matching_spatial/rna_patient_effects.tsv',
 'D27':'matching_spatial/rna_summary.tsv',
 'D28':'context/protein_marker_gate_definition.tsv',
 'D29':'context/protein_patient_holdout_cv.tsv',
 'D30':'context/protein_withheld_spp1_recall.tsv',
 'D31':'matching_spatial/protein_classifier_cv.tsv',
 'D32':'matching_spatial/protein_folr2_measurement_quality.tsv',
 'D33':'matching_spatial/protein_withheld_phenotype_assignment.tsv',
 'D34':'source_tables/matusiak2024_codex_topology_summary.csv',
 'D35':'context/protein_correlation_summary.tsv',
 'D36':'matching_spatial/protein_panel_summary.tsv',
 'D37':'matching_spatial/protein_summary.tsv',
 'D38':'context/protein_neighborhood_sensitivity_summary.tsv',
 'D39':'context/protein_neighborhood_summary.tsv',
 'D40':'context/protein_spatial_leave_patient_out.tsv',
 'D41':'matching_spatial/protein_spatial_coverage.tsv',
 'D42':'matching_spatial/protein_tcell_label_markers.tsv',
 'D43':'matching_spatial/protein_patient_effects.tsv',
 'D44':'longitudinal/clinical_associations.tsv',
 'D45':'context/clinical_alignment_associations.tsv',
 'D46':'context/clinical_composition_associations.tsv',
 'D47':'context/clinical_dependent_lineage_contrasts.tsv',
 'D48':'context/clinical_direct_delta_correlations.tsv',
 'D49':'longitudinal/clinical_direct_contrasts.tsv',
 'D51':'context/clinical_analysis_coverage.tsv',
 'D52':'context/clinical_lineage_patient_deltas.tsv',
 'D53':'context/clinical_myeloid_composition.tsv',
 'D54':'atlas/ibd_patient_endpoints.tsv',
 'D55':'atlas/ibd_sample_flow.tsv',
 'D56':'source_tables/gse205506_response_primary_associations.csv',
 'D57':'source_tables/gse205506_antigen_machinery_core_associations.csv',
}

def read(rel):
    p=ROOT/'results'/rel
    return pd.read_csv(p,sep=',' if '.csv' in p.name else '\t',low_memory=False)

def frames():
    result={key:read(rel) for key,rel in FILES.items()}
    result['D43']=result['D43'].query("site=='all' and adjustment in ['SPP1','SPP1_totalT']").reset_index(drop=True)
    result['D44']=result['D44'].query("analysis!='all22_delta_extension'").reset_index(drop=True)
    det=read('figure_inputs/figure2_macrophage_summary.tsv').assign(scale='expected detection probability at 1500 UMI')
    exp=read('figure_inputs/table_macrophage_abundance_summary.tsv').assign(scale='mean log(1 + count / total * 10000)')
    result['D06']=pd.concat([det,exp],ignore_index=True)
    atlas=result['D07'].query("cohort=='External'").rename(columns={'n_pairs':'primary_pairs'})
    depth=read('figure_inputs/figureS1_depth_studies.tsv').query("metric=='fixed_depth_detection'")[['study','n_pairs']].rename(columns={'n_pairs':'depth_myeloid_pairs'})
    mac=read('figure_inputs/figure2_macrophage_patient_differences.tsv').groupby('study_id').size().rename('depth_macrophage_pairs').rename_axis('study').reset_index()
    common=result['D10'].query('k==4 and mincell==5 and eligible==True').groupby('study_id').size().rename('common_state_pairs').rename_axis('study').reset_index()
    atlas=atlas.merge(depth,on='study',how='left').merge(mac,on='study',how='left').merge(common,on='study',how='left')
    for c in ['depth_myeloid_pairs','depth_macrophage_pairs','common_state_pairs']:atlas[c]=atlas[c].fillna(0).astype(int)
    provenance=read('atlas/atlas_study_resources.tsv')
    result['D02']=atlas.merge(provenance[['study_id','doi','pmid']],left_on='study',right_on='study_id',how='left').drop(columns='study_id')
    clinical=read('longitudinal/clinical_patient_frame.tsv')
    original=pd.read_excel(ROOT/'data/external_validation/gse236581/S1535610824002344_mmc2_table_s1.xlsx',sheet_name='scRNA-seq patient meta',header=1).rename(columns={'Patient ID':'patient_id'})
    cols=['patient_id','Age','Gender','Tumor Location','TNM','Tumor stage','dMMR/pMMR','MSI/MSS','Treatment Regimen']
    result['D50']=clinical.merge(original[cols],on='patient_id',validate='one_to_one').query('crc_only').reset_index(drop=True)
    discovery=read('source_tables/patient_level_singlecell_paired_deltas.csv').query("target_gene=='SPP1'").groupby('dataset').size()
    resources=json.loads((CODE_ROOT/'config/resource_roles.json').read_text(encoding='utf-8'))
    counts=[int(discovery[k]) for k in ['GSE132465','GSE146771','GSE200997']]+[
        int(atlas.primary_pairs.sum()),int(atlas.depth_myeloid_pairs.sum()),int(atlas.depth_macrophage_pairs.sum()),
        int(result['D15'].n_patients.max()),int(atlas.common_state_pairs.sum()),int(result['D28'].patient_id.nunique()),
        int(clinical.crc_only.sum()),int((clinical.crc_only&clinical.both_stages_ge20_cells).sum()),len(result['D54'])]
    result['D01']=pd.DataFrame(resources['cohorts'])
    result['D01'].insert(1,'included_n',counts)
    result['D03']=pd.DataFrame(resources['source_families'])
    return result
