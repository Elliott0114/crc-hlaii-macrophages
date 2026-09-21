"""Independent post-treatment endpoint families, starting with public raw counts."""
import json
import numpy as np
import pandas as pd
from workflow_paths import ROOT
from src.clinical import source_post_matrices as files
from src.clinical import source_post as initial
from src.clinical import source_post_antigen as antigen
from src.clinical import source_post_statistics as stats

def main():
    tables=ROOT/'results/source_tables'
    files.ensure_raw_files()
    samples=files.sample_metadata()
    samples.to_csv(tables/'gse205506_ici_sample_inventory.csv',index=False,encoding='utf-8')
    clinical=initial.read_clinical()
    clinical.to_csv(tables/'gse205506_response_clinical_metadata.csv',index=False,encoding='utf-8')
    samples,mapping=initial.read_samples(clinical)
    sample_features,qc=initial.build_sample_features(samples)
    primary,sensitivity=initial.build_response_analyses(sample_features)
    for name,frame in [('primary_associations',primary),('sensitivity_associations',sensitivity),
                       ('sample_features',sample_features),('sample_qc',qc),('sample_stage_mapping',mapping)]:
        frame.to_csv(tables/f'gse205506_response_{name}.csv',index=False,encoding='utf-8')
    rows=[];checks=[]
    for index,sample in samples.iterrows():
        result,check=antigen.extract_sample(sample)
        rows.extend(result);checks.append(check)
        print('Antigen pseudobulk',index+1,len(samples),sample.sample_id,flush=True)
    data=pd.DataFrame(rows);checks=pd.DataFrame(checks)
    assert checks.n_frozen_genes_present.eq(len(antigen.ALL_GENES)).all()
    assert checks.antigen_genes_excluded_from_cell_gate.all()
    data.to_csv(tables/'gse205506_antigen_machinery_sample_features.csv',index=False,encoding='utf-8')
    availability=pd.DataFrame({'gene':antigen.ALL_GENES,
        'module':[next(m for m,gs in antigen.MODULES.items() if g in gs) for g in antigen.ALL_GENES],
        'n_samples_present':len(checks),'n_samples_total':len(checks)})
    availability.to_csv(tables/'gse205506_antigen_machinery_feature_availability.csv',index=False,encoding='utf-8')
    primary_data=stats.build_primary_data(data)
    association,*_=stats.core_analysis(primary_data)
    # The seventh published row is the separate checkpoint sensitivity.
    values=primary_data.module_checkpoint_counterregulation.to_numpy(float)
    response=primary_data.pcr.to_numpy(int)
    effect=stats.response_effect(values,response)
    permutation,_=stats.permutation_effects(values,response)
    one,two=stats.exact_p_values(permutation,np.asarray([effect]))
    boot,median_boot=stats.bootstrap_effect(values,response,'checkpoint_counterregulation')
    interval=np.quantile(boot,[.025,.975]);median_interval=np.quantile(median_boot,[.025,.975])
    row=dict(feature_type='secondary_checkpoint_module',feature='checkpoint_counterregulation',
        n_patients=len(primary_data),n_pcr=int((response==1).sum()),n_non_pcr=int((response==0).sum()),
        pcr_median=float(np.median(values[response==1])),non_pcr_median=float(np.median(values[response==0])),
        median_pcr_minus_non_pcr=float(np.median(values[response==1])-np.median(values[response==0])),
        median_difference_ci_low=median_interval[0],median_difference_ci_high=median_interval[1],
        oriented_cliff_delta=effect,cliff_ci_low=interval[0],cliff_ci_high=interval[1],
        exact_p_one_sided=one[0],exact_p_two_sided=two[0],westfall_young_max_abs_fwer=np.nan,
        n_exact_label_allocations=len(permutation),
        loo_non_pcr_positive_fraction=float(np.mean(stats.loo_non_pcr(values,response)>0)),
        loo_non_pcr_min_effect=float(np.min(stats.loo_non_pcr(values,response))),
        loo_non_pcr_max_effect=float(np.max(stats.loo_non_pcr(values,response))),claim_boundary=stats.CLAIM_BOUNDARY)
    association=pd.concat([association,pd.DataFrame([row])],ignore_index=True)
    association.to_csv(tables/'gse205506_antigen_machinery_core_associations.csv',index=False,encoding='utf-8')

if __name__=='__main__':main()
