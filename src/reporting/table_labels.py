import json, re, csv, difflib

VALUES={
 'legacy_HLAII':'Six-gene HLA-II','legacy_apc':'Six-gene HLA-II','apc_mhcii':'Six-gene HLA-II',
 'HLAII':'Six-gene HLA-II','hlaii':'Six-gene HLA-II',
 'resident_associated':'FOLR2/LYVE1/SELENOP gene set','inflammatory':'IL1B/S100A8/S100A9 gene set',
 'interferon_response':'Interferon-response gene set','lysosomal':'Lysosomal gene set',
 'spp1_gene':'SPP1','spp1_excluded_program':'APOE/LGALS3/TREM2 gene set',
 'surface_mhcii_heterodimers':'HLA-II heterodimer transcripts','heterodimer':'HLA-II heterodimer transcripts',
 'mhcii_transcription':'HLA-II transcriptional regulators','endosomal_processing_loading':'Antigen processing and loading',
 'regulation':'HLA-II transcriptional regulators','loading':'Antigen processing and loading',
 'author_macrophage':'Published macrophage labels','marker_gate':'Lineage-marker gating',
 'patient_crossfit':'Cell classifier with patient-held-out validation',
 'folr2_excluded_crossfit':'Cell classifier excluding FOLR2, with patient-held-out validation',
 'eligible_myeloid':'All myeloid cells','macrophage_lineage':'Monocytes and macrophages',
 'monocyte_macrophage':'Monocytes and macrophages','apc_dendritic':'Dendritic cells',
 'spp1_macrophage':'SPP1 macrophages','T_cell':'T cells','totalT':'Total local T-cell proportion',
 'HLADR':'HLA-DR','CRC_all_available':'All available CRC patients',
 'CRC_MMR_regimen_adjusted':'Adjusted for MMR status and treatment regimen',
 'CRC_min20':'At least 20 cells at each treatment stage',
 'dMMR_monotherapy':'dMMR, anti-PD-1 monotherapy','dMMR_monotherapy_min20':'dMMR, anti-PD-1 monotherapy; at least 20 cells per stage',
 'crc20_delta':'Treatment changes in 20 CRC patients','crc20_delta_adjusted':'Treatment changes, adjusted for MMR and chemotherapy',
 'crc20_baseline_control':'Pretreatment measurements in 20 CRC patients',
 'crc16_min20_delta':'Treatment changes in 16 CRC patients with at least 20 myeloid cells per stage',
 'crc16_min20_delta_adjusted':'Treatment changes in 16 CRC patients, adjusted for MMR and chemotherapy',
 'all22_delta_extension':'Treatment changes in all 22 source patients (including two gastric cancers)',
 'high_spp1':'SPP1 at or above the within-patient positive-expression median',
 'matched':'Matched cells','SPP1_upper_half':'Cells with higher SPP1 expression',
 'raw_counts':'Raw counts','logcount':'Log-transformed counts','lognorm':'Log-normalized expression',
 'total_umi':'Normalization by total UMI count','target_excluded_umi':'Normalization excluding target-gene counts',
 'excluded_denominator':'Normalization excluding target and gene-set counts',
 'expected1500':'Expected detection at 1,500 UMIs','fisher_z':'Fisher z',
 'SPP1_totalT':'SPP1 and total local T-cell proportion',
 'SPP1_background':'SPP1 and background protein adjustment',
 'SPP1_other_neighborhood':'SPP1 and other neighbourhood-cell proportion adjustment',
 'SPP1_own_CD3':'SPP1 and central-cell CD3 adjustment',
 'marker_T_fraction':'Local T-cell proportion from lineage markers',
 'neighbor_CD3_rank':'Mean neighbouring CD3 rank',
 'FOLR2_HLADR':'FOLR2 and HLA-DR','FOLR2_totalT':'FOLR2 and local T-cell proportion',
 'HLADR_totalT':'HLA-DR and local T-cell proportion',
 'HLADR_totalT_FOLR2':'HLA-DR and local T-cell proportion, adjusted for FOLR2',
 'HLADR_CD4T':'HLA-DR and local CD4 T-cell proportion',
 'HLADR_CD8T':'HLA-DR and local CD8 T-cell proportion','HLADR_Treg':'HLA-DR and local Treg proportion',
 'within_lineage_component':'Within-cell-type expression contribution',
 'composition_component':'Cell-proportion contribution','total_difference':'Total tumour–normal difference',
 'full_difference':'Difference using all eligible cells',
 'heterodimer_minus_costimulation':'HLA-II heterodimer minus costimulation correlation',
 'spp1_decline_minus_program_decline':'SPP1 decline minus APOE/LGALS3/TREM2 decline correlation',
 'primary_p070_quadratic':'Assignment probability ≥0.70; quadratic protein adjustment',
 'full_target_excluded':'Classifier excluding SPP1 and HLA-DR',
 'exclude_folr2_lyve1':'Classifier also excluding FOLR2 and LYVE1',
 'frozen_FOLR2_LYVE1_sensitivity_exclusion':'FOLR2 and LYVE1 excluded in sensitivity analysis',
 'primary_target_exclusion':'SPP1 and HLA-DR excluded from classifier',
 'individual_genes':'Individual genes','gene_omission':'Leave-one-gene-out analysis',
 'primary_all_three_lineages_min1':'Monocytes, macrophages and dendritic cells; at least one cell',
 'monocyte_macrophage_dendritic':'Monocytes, macrophages and dendritic cells',
 'all_myeloid_min20':'All myeloid cells; at least 20 cells','all_myeloid':'All myeloid cells',
 'macrophage_all_nonzero':'Macrophages; at least one cell','macrophage_min20':'Macrophages; at least 20 cells',
 'canonical_marker_only':'Established lineage markers only','source_marker':'Published marker labels',
 'author_subtype':'Published cell subtypes','other_unassigned':'Other or unassigned cells',
 'grid3':'3 × 3 spatial-block adjustment','grid4':'4 × 4 spatial-block adjustment','grid5':'5 × 5 spatial-block adjustment',
 'grid3_same_frame':'Same cells as 3 × 3 analysis, without spatial adjustment',
 'grid4_same_frame':'Same cells as 4 × 4 analysis, without spatial adjustment',
 'grid5_same_frame':'Same cells as 5 × 5 analysis, without spatial adjustment',
 'tumor_regression_ratio':'Tumour regression ratio','tumor':'Tumour','normal':'Non-tumour',
 'pre':'Pretreatment','post':'Post-treatment',
 'patient_pairs_reranked':'Paired-patient resampling, with ranks recomputed',
 'conditional_on_stratum_counts':'Conditional on stratum sample sizes',
 'primary_consensus':'Consensus cell labels',
 'primary_robust_mito_min20':'Mitochondrial RNA filter; at least 20 cells',
}

HEADERS={
 'included_n':'Number included','unit':'Unit of observation','n_patients':'Patients (n)',
 'n_studies':'Studies (n)','n_pairs':'Pairs (n)','n_cells':'Cells (n)',
 'cells':'Cells (n)','donors':'Donors (n)','primary_pairs':'Primary tumour–normal pairs (n)',
 'n_regions':'Regions (n)','n_macrophages':'Macrophages (n)','n_genes':'Genes (n)',
 'study_id':'Study identifier','donor_id':'Donor identifier','patient_id':'Patient identifier',
 'program':'Gene set','representation':'RNA measurement method','definition':'Cell identification method',
 'specification':'Analysis method','scenario':'Analysis method','endpoint':'Outcome or expression measure',
 'feature':'Expression measure','effect_scale':'Effect scale','adjustment':'Adjustment variables',
 'scale':'Expression scale','k':'Number of cell states or neighbours (see Methods)',
 'mincell':'Minimum cells per state and tissue','min5':'At least five positive cells required',
 'rho':'Spearman correlation (ρ)','fisher_z':'Fisher z','spp1_z':'SPP1 correlation (Fisher z)',
 'cxcl9_z':'CXCL9 correlation (Fisher z)','z_difference':'Difference in Fisher z',
 'spp1_rho':'SPP1 correlation (ρ)','cxcl9_rho':'CXCL9 correlation (ρ)',
 'ci_low':'95% CI, lower','ci_high':'95% CI, upper',
 'rho_ci_low':'95% CI for ρ, lower','rho_ci_high':'95% CI for ρ, upper',
 'ci95_low':'95% CI, lower','ci95_high':'95% CI, upper',
 'ci95_lower':'95% CI, lower','ci95_upper':'95% CI, upper',
 'ci90_lower':'90% CI, lower','ci90_upper':'90% CI, upper',
 'bonferroni_ci97_5_low':'Bonferroni 97.5% CI, lower','bonferroni_ci97_5_high':'Bonferroni 97.5% CI, upper',
 'backtransformed_estimate':'Correlation after inverse Fisher transformation',
 'backtransformed_ci95_lower':'95% CI for correlation, lower','backtransformed_ci95_upper':'95% CI for correlation, upper',
 'backtransformed_ci90_lower':'90% CI for correlation, lower','backtransformed_ci90_upper':'90% CI for correlation, upper',
 'equal_study_estimate':'Estimate with equal study weights',
 'hierarchical_bootstrap_ci_low':'Hierarchical-bootstrap 95% CI, lower',
 'hierarchical_bootstrap_ci_high':'Hierarchical-bootstrap 95% CI, upper',
 'study_signflip_p':'Study-level sign-flip P value','signflip_p':'Sign-flip P value',
 'exact_study_signflip_p':'Exact study-level sign-flip P value','p':'P value',
 'holm_p':'Holm-adjusted P value','family_size':'Tests in adjustment family (n)',
 'new_six_test_family':'Included in the six-comparison spatial test family',
 'family':'Multiple-testing family','normal_coverage':'Non-tumour cells in shared states (proportion)',
 'tumor_coverage':'Tumour cells in shared states (proportion)',
 'common_states':'States present in both tissues (n)','eligible':'Meets inclusion criteria',
 'n_before':'Cells before spatial filtering (n)','n_after':'Cells after spatial filtering (n)',
 'q25':'25th percentile','q75':'75th percentile','mean_z':'Mean Fisher z',
 'heldout_phenotypes_in_training':'Excluded cell types present in training (n)',
 'heldout_patient_in_training':'Test-patient cells present in training (n)',
 'new_assigned':'Predicted cell type','assigned':'Predicted cell type',
 'reported_effect':'Effect estimate','n_units':'Observations (n)','n_clusters':'Aggregation groups (n)',
 'doi':'DOI','pmid':'PubMed ID','mmr':'MMR status','dmmr':'dMMR',
 'primary_holm_p':'Holm-adjusted P value',
 'holm_p_8_context_tests':'Holm-adjusted P value (eight gene-set comparisons)',
 'positive_clusters':'Groups with positive estimates (n)',
 'negative_clusters':'Groups with negative estimates (n)',
 'study_min':'Lowest study estimate','study_max':'Highest study estimate',
 'source_url':'Source URL',
}

DROP={'inference_role','claim_boundary','claim_boundary_decomposition','replication_tier',
      'canonical_counting_location','action','boundary','specification_role','paired_result_status'}

IDENTIFIERS={'study_id','donor_id','patient_id','sample','region','omitted_patient','omitted_study','source_url','doi','pmid','file','worksheet','table'}

def readable(value):
    if value in VALUES:return VALUES[value]
    for prefix in ['patient_crossfit','marker_gate','author_macrophage','folr2_excluded_crossfit']:
        if value.startswith(prefix+'_'):return VALUES[prefix]+'; '+readable(value[len(prefix)+1:])
    match=re.fullmatch(r'(.+)_(10|20|30)_(T_cell|epithelial)',value)
    if match:return readable(match[1])+'; '+match[2]+' nearest cells; '+readable(match[3])+' proportion'
    for prefix,meaning in [('baseline_','Pretreatment: '),('delta_','Change: ')]:
        if value.startswith(prefix):return meaning+readable(value[len(prefix):])
    if '_without_' in value:
        left,right=value.split('_without_',1);return readable(left)+' (excluding '+right+')'
    if value.endswith('_MACs'):return value[:-5]+' macrophages'
    if value.startswith('composition_alr_'):return 'Additive log-ratio: '+readable(value[16:])
    if value.startswith('fraction_'):return 'Proportion: '+readable(value[9:])
    if value.startswith('holm_p_'):return 'Holm-adjusted P value ('+value[7:].replace('_',' ')+')'
    if value.startswith('n_'):return value[2:].replace('_',' ').capitalize()+' (n)'
    if '_' in value and not any(c in value for c in ['/',':','\\']) and not re.search(r'20\d\d|\.tsv|\.h5ad',value):
        s=value.replace('legacy_HLAII','six-gene HLA-II').replace('legacy_apc','six-gene HLA-II')
        s=s.replace('legacy','six-gene').replace('hlaii','HLA-II').replace('HLAII','HLA-II').replace('_',' ')
        for a,b in [('ci95','95% CI'),('ci90','90% CI'),('ci97 5','97.5% CI'),('fdr','FDR'),('umi','UMI'),('spp1','SPP1'),('cxcl9','CXCL9'),('apc mhcii','HLA-II'),('ci low','CI, lower'),('ci high','CI, upper')]:s=s.replace(a,b)
        return s[:1].upper()+s[1:]
    return value

def header(value,sheet):
    if value=='k':return 'Neighbours (n)' if 'protein' in sheet.lower() else 'Cell states (n)'
    if value in HEADERS:return HEADERS[value]
    if value in VALUES:return VALUES[value]
    return readable(value)[:1].upper()+readable(value)[1:]
