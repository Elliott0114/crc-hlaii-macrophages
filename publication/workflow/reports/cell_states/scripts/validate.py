"""Validate preserved measurements, exclusions, state reconstruction and inference."""
from shared import *
from scipy import sparse, stats
import re, importlib.metadata, platform
from estimate import state_partial, paired_bootstrap

def main():
    p=protocol(); checks=[]
    def check(name,value,detail=''):
        checks.append(dict(check=name,pass_=bool(value),detail=str(detail)))
        assert value,(name,detail)
    fit=json.loads((RUN/'provenance/state_fit_complete.json').read_text(encoding='utf-8'))
    end=json.loads((RUN/'provenance/estimation_complete.json').read_text(encoding='utf-8'))
    check('protocol_frozen_before_fit_and_effects',p['created_utc']<fit['completed_utc']<end['completed_utc'])
    check('one_state_specification',fit['n_state_specs_evaluated']==1)
    excluded=set(read(RUN/'inputs/excluded_symbols.csv').gene)|set(read(RUN/'inputs/excluded_ensembl_aliases.csv').gene_symbol)
    features=read(RUN/'results/state_selected_features.csv')
    check('no_forbidden_selected_features',not (set(features.gene_symbol)&excluded))
    check('no_regex_excluded_features',not features.gene_symbol.str.match(p['states']['exclusions_regex']).any())
    states=read(RUN/'results/cell_states.csv.gz')
    check('unique_state_assignment_per_cell',states.cell_id.is_unique)
    genes=read(RUN/'inputs/common_allowed_features.csv').gene_symbol
    reconstruction=[]
    for source in SOURCES:
        f=cells(source)
        check(source+'_original_cells_retained',set(f.cell_id)==set(states.loc[states.source.eq(source),'cell_id']))
        x=sparse.load_npz(RUN/f'cache/{source}_allowed_counts.npz')
        for study,g in f.groupby('study_id',sort=True):
            m=np.load(RUN/'models'/f'{study}.npz')
            local=(sparse.diags(10000/g.total_umi.to_numpy())@x[g.index][:,m['gene_indices']]).toarray()
            log=np.log1p(local)
            scaled=np.clip((log-m['center'])/m['sd'],-p['states']['clip'],p['states']['clip'])
            pc=(scaled-m['pca_mean'])@m['pca_components'].T
            label=((pc[:,None,:]-m['centroids'][None,:,:])**2).sum(axis=2).argmin(axis=1)
            ref=states.set_index('cell_id').loc[g.cell_id]
            check(study+'_state_reconstruction',np.array_equal(label,ref.state))
            check(study+'_training_balance',ref.loc[ref.training_cell].groupby('donor_id').size().max()<=p['states']['max_training_cells_per_patient'])
            selected=features.loc[features.study_id.eq(study),'gene_symbol'].tolist()
            check(study+'_feature_indices',selected==genes.iloc[m['gene_indices']].tolist())
    reproduction=read(RUN/'results/original_model_reproduction.csv')
    check('all_original_patient_models_equal',reproduction.reproduced.all(),len(reproduction))
    cov=read(RUN/'results/patient_state_coverage.csv')
    check('state_support_uses_original_20_cell_floor',np.array_equal(cov.retained,cov.n_cells.ge(20)))
    patient=read(RUN/'results/patient_effects_all.csv')
    paired=read(RUN/'results/patient_paired_effects.csv')
    summary_table=read(RUN/'results/effect_summary.csv')
    deltas=read(RUN/'results/paired_effect_differences.csv')
    check('all_four_fixed_target_endpoints',set(zip(patient.target,patient.endpoint))=={('inflammatory','HLAII'),('inflammatory','DR'),('S100A9','HLAII'),('S100A9','DR')})
    pivot=patient.pivot(index=['source','population']+KEYS+['target','endpoint'],columns='model',values='n_cells')
    check('b_c_identical_cell_counts',(pivot.b_supported==pivot.c_state_adjusted).all())
    single=patient.loc[patient.n_supported_states.eq(1)].pivot(index=['source','population']+KEYS+['target','endpoint'],columns='model',values='rho')
    check('single_supported_state_b_equals_c',np.allclose(single.b_supported,single.c_state_adjusted,atol=1e-12,equal_nan=True))
    estimable=patient.loc[patient.reason.eq('ok')]
    check('estimable_models_keep_df_floor',estimable.residual_df.ge(10).all())
    check('no_cell_iid_CIs',patient.rho_ci_low.isna().all() and patient.rho_ci_high.isna().all())
    check('GSE302903_concordant_excludes_only_T3',not paired.loc[paired.analysis_set.eq('clinical_concordant'),'donor_id'].eq('T3').any())
    keys=['source','analysis_set','population','target','endpoint']
    for key,g in paired.groupby(keys,sort=True):
        mask=np.ones(len(summary_table),dtype=bool)
        dm=np.ones(len(deltas),dtype=bool)
        for col,val in zip(keys,key):
            mask&=summary_table[col].eq(val);dm&=deltas[col].eq(val)
        s=summary_table.loc[mask].set_index('model')
        for prefix,model in [('a','a_common_patients'),('b','b_supported'),('c','c_state_adjusted')]:
            reference=summary(g,column=prefix+'_z',correlation=True,seed=p['seed'],draws=p['bootstrap_draws'])
            check('|'.join(key)+'|'+model+'_independent_summary',np.allclose(s.loc[model,['estimate','ci_low','ci_high']].to_numpy(float),[reference[x] for x in ['estimate','ci_low','ci_high']],atol=1e-12))
        for contrast,col in [('support_b_minus_a','support_delta_z'),('state_c_minus_b','state_delta_z'),('total_c_minus_a','total_delta_z')]:
            reference=summary(g,column=col,correlation=False,seed=p['seed'],draws=p['bootstrap_draws'])
            d=deltas.loc[dm&deltas.contrast.eq(contrast)&deltas.metric.eq('Fisher_z')].iloc[0]
            check('|'.join(key)+'|'+contrast+'_independent_delta',np.allclose(d[['estimate','ci_low','ci_high']].to_numpy(float),[reference[x] for x in ['estimate','ci_low','ci_high']],atol=1e-12))
    # Check the new categorical-design implementation independently on one real patient per source.
    support=read(RUN/'results/population_cell_support.csv.gz')
    for source in SOURCES:
        f=cells(source).merge(states[['cell_id','state']],on='cell_id',validate='one_to_one')
        ids=support.loc[support.source.eq(source)&support.population.eq('strict_monocyte_marker_low')&support.supported,'cell_id']
        eligible=f.loc[f.cell_id.isin(ids)]
        study,donor=eligible.groupby(KEYS).size().sort_values(ascending=False).index[0]
        g=eligible.loc[eligible.study_id.eq(study)&eligible.donor_id.eq(donor)]
        variables=g[['inflammatory','HLAII']+COVARIATES]
        ranks=variables.rank(method='average').to_numpy()
        design=np.column_stack([np.ones(len(g)),ranks[:,2:],pd.get_dummies(g.state,drop_first=True,dtype=float).to_numpy()])
        # Moore-Penrose projection is an independent calculation of the same estimand.
        residual=ranks[:,:2]-design@np.linalg.pinv(design)@ranks[:,:2]
        independent=np.corrcoef(residual.T)[0,1]
        check(source+'_independent_state_partial',np.isclose(independent,state_partial(g,'inflammatory','HLAII')['rho'],atol=1e-10))
    check('exclusion_list_hash',sha(RUN/'inputs/excluded_symbols.csv')==p['excluded_symbols_sha256'])
    check('analysis_specification_hash',sha(RUN/'inputs/frozen_protocol.json')==(RUN/'inputs/frozen_protocol.sha256').read_text().strip())
    save(pd.DataFrame(checks),'provenance/validation_checks.csv')
    write_json('provenance/validation.json',dict(total=len(checks),passed=sum(x['pass_'] for x in checks),
        failed=sum(not x['pass_'] for x in checks),frozen_protocol_sha256=sha(RUN/'inputs/frozen_protocol.json'),
        checked_parameter_files=2))
    write_json('provenance/environment.json',dict(python=sys.version,platform=platform.platform(),
        packages={name:importlib.metadata.version(name) for name in ['numpy','pandas','scipy','scikit-learn','scanpy','anndata','matplotlib','PyMuPDF']}))
    print('Validation passed:',len(checks),flush=True)

if __name__=='__main__':
    main()
