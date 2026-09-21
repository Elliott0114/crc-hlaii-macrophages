"""Baseline/changes and patient-level costimulation checks, without new clinical claims."""
from src.common.refined import *

COMPARTMENTS=['eligible_myeloid','macrophage_lineage']
HETERODIMER=['HLA-DRA','HLA-DRB1','HLA-DPA1','HLA-DPB1','HLA-DQA1','HLA-DQB1']

def rank_correlation(a,b,baseline=None):
    values=np.column_stack([a,b] if baseline is None else [a,b,baseline])
    assert np.isfinite(values).all()
    ranks=stats.rankdata(values,axis=0)
    if np.any(np.ptp(ranks[:,:2],axis=0)==0):return np.nan
    if baseline is None:return float(np.corrcoef(ranks[:,:2].T)[0,1])
    design=np.column_stack([np.ones(len(ranks)),ranks[:,2]])
    residual=ranks[:,:2]-design@np.linalg.lstsq(design,ranks[:,:2],rcond=None)[0]
    return float(np.corrcoef(residual.T)[0,1])

def longitudinal():
    machinery=pd.read_csv(TABLES/'gse236581_antigen_machinery_patient_stage.csv')
    legacy=pd.read_csv(TABLES/'gse236581_decomposition_patient_stage_expression.csv')
    keys=['patient_id','treatment_stage','compartment']
    stage=machinery.merge(legacy[keys+['n_cells','full_library_sum','gene_SPP1','raw_count_SPP1']],on=keys,
        suffixes=('','_legacy'),validate='one_to_one')
    assert np.array_equal(stage.n_cells,stage.n_cells_legacy) and np.allclose(stage.full_library_sum,stage.full_library_sum_legacy)
    clinical=pd.read_csv(TABLES/'gse236581_response_clinical_metadata.csv').query('crc_only').set_index('patient_id')
    assert len(clinical)==20
    stage=stage[stage.patient_id.isin(clinical.index)&stage.compartment.isin(COMPARTMENTS)].copy()
    stage['heterodimer']=stage[['gene_'+g for g in HETERODIMER]].mean(axis=1)
    assert np.allclose(stage.heterodimer,stage.module_surface_mhcii_heterodimers)
    assert np.allclose(stage.gene_SPP1,np.log1p(stage.raw_count_SPP1/stage.full_library_sum*1e6))
    for gene in HETERODIMER:
        assert np.allclose(stage['gene_'+gene],np.log1p(stage['raw_count_'+gene]/stage.full_library_sum*1e6))
    rows=[];effects=[]
    prior=pd.read_csv(REVIEW/'clinical_lineage_patient_deltas.tsv',sep='\t').set_index(['compartment','patient_id'])
    for compartment,g in stage.groupby('compartment'):
        pre=g[g.treatment_stage.eq('Pre')].set_index('patient_id').reindex(clinical.index)
        post=g[g.treatment_stage.eq('Post')].set_index('patient_id').reindex(clinical.index)
        frame=clinical[['tumor_regression_ratio','dmmr','combination_chemotherapy']].copy()
        frame['compartment']=compartment;frame['pre_cells']=pre.n_cells;frame['post_cells']=post.n_cells
        frame['both_ge20']=(frame[['pre_cells','post_cells']]>=20).all(axis=1)
        for endpoint,column in [('SPP1','gene_SPP1'),('heterodimer','heterodimer')]:
            frame['pre_'+endpoint]=pre[column];frame['post_'+endpoint]=post[column]
            frame['delta_'+endpoint]=post[column]-pre[column]
            assert np.allclose(frame['delta_'+endpoint],prior.loc[(compartment,frame.index),'delta_'+endpoint].to_numpy())
        frame=frame.reset_index();rows.append(frame)
        for label,sub in [('all_available',frame),('both_stages_ge20',frame[frame.both_ge20]),
                          ('dMMR_monotherapy',frame[frame.dmmr.eq(1)&frame.combination_chemotherapy.eq(0)])]:
            for endpoint in ['SPP1','heterodimer']:
                before=sub['pre_'+endpoint];delta=sub['delta_'+endpoint];response=sub.tumor_regression_ratio
                effects.append(dict(compartment=compartment,analysis=label,endpoint=endpoint,n_patients=len(sub),
                    baseline_change_rho=rank_correlation(before,delta),change_regression_rho=rank_correlation(delta,response),
                    baseline_adjusted_change_regression_rho=rank_correlation(delta,response,before),
                    inference='Descriptive sensitivity; no added clinical significance tests'))
    patients=pd.concat(rows,ignore_index=True)
    save(patients,'clinical/longitudinal_patients.tsv');save(pd.DataFrame(effects),'clinical/baseline_sensitivity.tsv')
    save(stage,'clinical/patient_stage_values.tsv')
    return pd.DataFrame(effects)

def delta(a,b):return float(np.sign(a[:,None]-b[None,:]).mean())

def costimulation():
    data=pd.read_csv(TABLES/'gse205506_antigen_machinery_sample_features.csv')
    data=data[data.sampling_stage.eq('post_treatment_tumor')&data.qc_scenario.eq('primary_robust_mito')&data.n_myeloid_cells.ge(20)].copy()
    assert data.patient_id.is_unique and len(data)==13 and data.pcr.value_counts().to_dict()=={1:9,0:4}
    genes=['CD40','CD80','CD86']
    modules=['mhcii_transcription','endosomal_processing_loading','surface_mhcii_heterodimers','costimulation']
    for gene in genes:
        assert np.allclose(data['gene_'+gene],np.log1p(data['raw_gene_'+gene]/data.myeloid_library_sum*1e6))
    assert np.allclose(data.module_costimulation,data[['gene_'+g for g in genes]].mean(axis=1))
    values=data[['module_'+m for m in modules]].to_numpy(float);group=data.pcr.to_numpy(bool)
    observed=np.array([delta(values[group,j],values[~group,j]) for j in range(4)])
    null=[]
    for chosen in itertools.combinations(range(13),9):
        mask=np.zeros(13,dtype=bool);mask[list(chosen)]=True
        null.append([delta(values[mask,j],values[~mask,j]) for j in range(4)])
    null=np.asarray(null)
    p=(np.abs(null)>=np.abs(observed)-1e-12).mean(axis=0)
    max_p=(np.max(np.abs(null),axis=1)[:,None]>=np.abs(observed)-1e-12).mean(axis=0)
    summary=pd.DataFrame(dict(module=modules,cliff_delta=observed,exact_p=p,maxT_p=max_p,n_permutations=len(null)))
    prior=pd.read_csv(TABLES/'gse205506_antigen_machinery_core_associations.csv').query("feature_type=='core_module'").set_index('feature')
    assert np.allclose(observed,prior.loc[modules,'oriented_cliff_delta'])
    assert np.allclose(max_p,prior.loc[modules,'westfall_young_max_abs_fwer'])
    rng=np.random.default_rng(SEED)
    a=data.loc[data.pcr.eq(1),'module_costimulation'].to_numpy();b=data.loc[data.pcr.eq(0),'module_costimulation'].to_numpy()
    aa=a[rng.integers(len(a),size=(BOOT,len(a)))];bb=b[rng.integers(len(b),size=(BOOT,len(b)))]
    boot=np.sign(aa[:,:,None]-bb[:,None,:]).mean(axis=(1,2))
    assert (boot==-1).all()
    patient=data[['patient_id','sample_id','pcr','regimen_class','n_myeloid_cells','myeloid_library_sum','module_costimulation']+
        ['gene_'+g for g in genes]+['raw_gene_'+g for g in genes]].sort_values(['pcr','patient_id'])
    coverage=[]
    availability=pd.read_csv(TABLES/'gse205506_antigen_machinery_feature_availability.csv').set_index('gene')
    for gene in genes:
        for response,g in patient.groupby('pcr'):
            coverage.append(dict(gene=gene,pcr=response,n_patients=len(g),n_pseudobulk_detected=int(g['raw_gene_'+gene].gt(0).sum()),
                min_raw_count=g['raw_gene_'+gene].min(),median_raw_count=g['raw_gene_'+gene].median(),
                gene_present_in_all_source_feature_tables=bool(availability.loc[gene,'n_samples_present']==availability.loc[gene,'n_samples_total']),
                coverage_unit='Patient pseudobulk; does not estimate the fraction of positive cells'))
    save(patient,'clinical/costimulation_patients.tsv');save(pd.DataFrame(coverage),'clinical/costimulation_gene_coverage.tsv')
    save(summary,'clinical/post_treatment_recomputation.tsv')
    return dict(n_patients=13,n_pcr=9,n_non_pcr=4,costimulation_delta=-1.,
        costimulation_bootstrap_ci=[-1.,-1.],bootstrap_interpretation='Empirical complete separation produces a degenerate within-group bootstrap interval; not zero population uncertainty',
        original_four_module_exact_maxT_reproduced=True)

def main():
    write_json(OUT/'clinical/analysis_specification.json',dict(formation='Approved exploratory revision after prior results',
        endpoints=['SPP1','heterodimer'],compartments=COMPARTMENTS,baseline_adjustment='Corresponding pretreatment endpoint rank only',
        inference='Descriptive baseline sensitivity, no additional P values',post_treatment_genes=['CD40','CD80','CD86'],
        preserve_original_four_module_exact_maxT_family=True))
    result=longitudinal();check=costimulation()
    write_json(OUT/'clinical/validation.json',dict(n_crc_patients=20,original_deltas_reproduced=True,**check))
    print(result.to_string(index=False),flush=True);print(check,flush=True)

if __name__=='__main__':main()
