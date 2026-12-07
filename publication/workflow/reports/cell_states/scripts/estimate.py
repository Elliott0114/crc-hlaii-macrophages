"""Patient-level full adjustment, support selection and state conditioning.

Seed 42; 20000 hierarchical biological-unit resamples. No cell-iid inference.
"""
from shared import *
from scipy import stats
from datetime import datetime, timezone

def state_partial(frame,target,endpoint):
    baseline=partial(frame,target,endpoint,COVARIATES)
    if baseline['reason']!='ok':
        return baseline
    values=stats.rankdata(frame[[target,endpoint]+COVARIATES].to_numpy(float),axis=0)
    keep=np.ptp(values[:,2:],axis=0)>0
    indicators=pd.get_dummies(frame.state,drop_first=True,dtype=float).to_numpy()
    design=np.column_stack([np.ones(len(frame)),values[:,2:][:,keep],indicators])
    rank=np.linalg.matrix_rank(design)
    residual=values[:,:2]-design@np.linalg.lstsq(design,values[:,:2],rcond=None)[0]
    result={**baseline,'rho':np.nan,'design_rank':int(rank),'residual_df':len(frame)-rank-1,
        'n_state_indicators':indicators.shape[1]}
    if result['residual_df']<CFG['minimum_residual_df']:
        return {**result,'reason':'insufficient_residual_df'}
    if np.min(residual.std(axis=0))<=1e-9:
        return {**result,'reason':'constant_residual'}
    return {**result,'rho':float(np.corrcoef(residual.T)[0,1]),'reason':'ok'}

def paired_bootstrap(frame,p):
    """Identical biological-unit draws for all three effects, including repeated studies."""
    columns=['a_z','b_z','c_z']
    groups=[g[columns].to_numpy(float) for _,g in frame.groupby('study_id',sort=True)]
    k=len(groups)
    rng=np.random.default_rng(p['seed'])
    chosen=rng.integers(k,size=(p['bootstrap_draws'],k))
    boot=np.zeros((p['bootstrap_draws'],3))
    for j,g in enumerate(groups):
        positions,_=np.where(chosen==j)
        indices=rng.integers(len(g),size=(len(positions),len(g)))
        sampled=g[indices].mean(axis=1)
        np.add.at(boot,positions,sampled/k)
    point=np.mean([g.mean(axis=0) for g in groups],axis=0)
    return point,boot

def previous_results(source):
    path={'Atlas':OLD/'results/rna/identity_patients.csv',
        'GSE294300':DEC1/'results/GSE294300_patient_results.csv',
        'GSE302903':DEC1/'results/external_rna_patient_results.csv'}[source]
    f=read(path)
    return f.loc[f.model.eq('expanded')].copy()

def main():
    p=protocol()
    state=read(RUN/'results/cell_states.csv.gz')
    patients=[];coverage=[];state_coverage=[];reproduction=[];memberships=[]
    for source in SOURCES:
        f=cells(source).merge(state[['cell_id','state']],on='cell_id',how='left',validate='one_to_one')
        assert f.state.notna().all()
        prev=previous_results(source)
        for population in p['populations'][source]:
            pop_mask=np.ones(len(f),dtype=bool) if population=='original' else f[population].to_numpy(bool)
            full=f.loc[pop_mask].copy()
            for (study,donor), original in f.groupby(KEYS,sort=True):
                g=full.loc[full.study_id.eq(study)&full.donor_id.eq(donor)]
                counts=g.groupby('state').size()
                allowed=set(counts[counts>=p['minimum_cells']].index)
                supported=g.loc[g.state.isin(allowed)].copy()
                identifiers=dict(source=source,population=population,study_id=study,donor_id=donor)
                coverage.append(dict(**identifiers,n_source_frame_cells=len(original),n_population_cells=len(g),
                    n_supported_cells=len(supported),n_removed_small_state_cells=len(g)-len(supported),
                    n_observed_states=len(counts),n_supported_states=len(allowed),
                    supported_fraction=len(supported)/len(g) if len(g) else 0,
                    support_reason='ok' if len(supported)>=p['minimum_cells'] else 'no_patient_state_with_20_cells',
                    gse302903_concordant=(source!='GSE302903' or donor!='T3')))
                for s in range(p['states']['k']):
                    state_coverage.append(dict(**identifiers,state=s,n_cells=int(counts.get(s,0)),retained=s in allowed))
                membership=g[['cell_id']].copy()
                membership['source']=source;membership['population']=population
                membership['supported']=g.state.isin(allowed).to_numpy()
                memberships.append(membership)
                for target in ['inflammatory','S100A9']:
                    for endpoint in ['HLAII','DR']:
                        original_result=partial(g,target,endpoint,COVARIATES)
                        ref=prev.loc[prev.population.eq('all' if population=='original' else population)&prev.study_id.eq(study)&prev.donor_id.eq(donor)&prev.target.eq(target)&prev.endpoint.eq(endpoint)]
                        assert len(ref)==1, (source,population,study,donor,target,endpoint)
                        expected=ref.rho.iloc[0]
                        equal=bool(np.isclose(original_result['rho'],expected,atol=1e-12,rtol=0,equal_nan=True))
                        reproduction.append(dict(**identifiers,target=target,endpoint=endpoint,reproduced=equal,
                            previous_rho=expected,new_rho=original_result['rho']))
                        assert equal
                        for model,result in [('a_original',original_result),
                            ('b_supported',partial(supported,target,endpoint,COVARIATES)),
                            ('c_state_adjusted',state_partial(supported,target,endpoint))]:
                            patients.append(dict(**identifiers,target=target,endpoint=endpoint,model=model,**result,
                                n_supported_states=len(allowed),
                                rho_ci_low=np.nan,rho_ci_high=np.nan,
                                individual_interval_status='not_estimated: cells are not independent biological replicates'))
    pat=pd.DataFrame(patients);pat['effect']=fisher(pat.rho)
    save(pat,'results/patient_effects_all.csv')
    cover=pd.DataFrame(coverage)
    save(cover,'results/patient_coverage.csv')
    save(pd.DataFrame(state_coverage),'results/patient_state_coverage.csv')
    save(pd.concat(memberships,ignore_index=True),'results/population_cell_support.csv.gz')
    save(pd.DataFrame(reproduction),'results/original_model_reproduction.csv')
    result=[];delta=[];paired_tables=[];eligibility=[]
    for source in SOURCES:
        variants=['all'] if source!='GSE302903' else ['GEO_all','clinical_concordant']
        for variant in variants:
            subset=pat.loc[pat.source.eq(source)].copy()
            for (population,target,endpoint),g0 in subset.groupby(['population','target','endpoint'],sort=True):
                identifiers=dict(source=source,analysis_set=variant,population=population,target=target,endpoint=endpoint)
                reasons=g0.pivot(index=KEYS,columns='model',values='reason').reset_index()
                reasons['metadata_eligible']=~(reasons.donor_id.eq('T3') & (variant=='clinical_concordant'))
                reasons['common_estimable']=reasons[['a_original','b_supported','c_state_adjusted']].eq('ok').all(axis=1)&reasons.metadata_eligible
                for col,val in identifiers.items():reasons[col]=val
                eligibility.append(reasons)
                g=g0.loc[~g0.donor_id.eq('T3')] if variant=='clinical_concordant' else g0
                original=g.loc[g.model.eq('a_original')&g.reason.eq('ok')]
                interval='pointwise hierarchical study/patient bootstrap' if source=='Atlas' else 'pointwise patient bootstrap; one external source'
                ss=summary(original,correlation=True,seed=p['seed'],draws=p['bootstrap_draws'])
                result.append(dict(**identifiers,model='a_all_eligible',**{**ss,'interval':interval},
                    n_cells=int(original.n_cells.sum())))
                wide=g.pivot(index=KEYS,columns='model',values='rho').dropna().reset_index()
                wide=wide.rename(columns={'a_original':'a_rho','b_supported':'b_rho','c_state_adjusted':'c_rho'})
                for col in ['a','b','c']:wide[col+'_z']=fisher(wide[col+'_rho'])
                for col,val in identifiers.items():wide[col]=val
                wide['support_delta_rho']=wide.b_rho-wide.a_rho
                wide['state_delta_rho']=wide.c_rho-wide.b_rho
                wide['total_delta_rho']=wide.c_rho-wide.a_rho
                wide['support_delta_z']=wide.b_z-wide.a_z
                wide['state_delta_z']=wide.c_z-wide.b_z
                wide['total_delta_z']=wide.c_z-wide.a_z
                wide['individual_delta_interval_status']='not_estimated: biological-unit paired intervals in paired_effect_differences.csv'
                paired_tables.append(wide)
                if not len(wide):
                    for model in ['a_common_patients','b_supported','c_state_adjusted']:
                        result.append(dict(**identifiers,model=model,n_patients=0,n_studies=0,estimate=np.nan,ci_low=np.nan,ci_high=np.nan,n_cells=0,interval=interval))
                    continue
                point,boot=paired_bootstrap(wide,p)
                for j,model in enumerate(['a_common_patients','b_supported','c_state_adjusted']):
                    ci=np.quantile(np.tanh(boot[:,j]),[.025,.975])
                    original_model=['a_original','b_supported','c_state_adjusted'][j]
                    n=g.loc[g.model.eq(original_model)].merge(wide[KEYS],on=KEYS,validate='one_to_one').n_cells.sum()
                    result.append(dict(**identifiers,model=model,n_patients=len(wide),n_studies=wide.study_id.nunique(),
                        estimate=float(np.tanh(point[j])),ci_low=ci[0],ci_high=ci[1],n_cells=int(n),interval=interval,
                        weighting='equal_study' if source=='Atlas' else 'equal_patient'))
                for title,i,j in [('support_b_minus_a',0,1),('state_c_minus_b',1,2),('total_c_minus_a',0,2)]:
                    for metric in ['rho','Fisher_z']:
                        values=np.tanh(boot) if metric=='rho' else boot
                        estimates=np.tanh(point) if metric=='rho' else point
                        ci=np.quantile(values[:,j]-values[:,i],[.025,.975])
                        delta.append(dict(**identifiers,contrast=title,metric=metric,estimate=estimates[j]-estimates[i],
                            ci_low=ci[0],ci_high=ci[1],n_patients=len(wide),n_studies=wide.study_id.nunique(),
                            interval=interval+'; synchronized paired draws'))
    save(pd.DataFrame(result),'results/effect_summary.csv')
    save(pd.DataFrame(delta),'results/paired_effect_differences.csv')
    save(pd.concat(paired_tables,ignore_index=True),'results/patient_paired_effects.csv')
    save(pd.concat(eligibility,ignore_index=True),'results/patient_eligibility_all_frames.csv')
    write_json('provenance/estimation_complete.json',dict(completed_utc=datetime.now(timezone.utc).isoformat(),
        original_model_checks=len(reproduction),all_original_models_reproduced=True,
        protocol_sha256=sha(RUN/'inputs/frozen_protocol.json'),new_p_values=False,
        bootstrap_draws=p['bootstrap_draws'],seed=p['seed']))
    print('Models complete. Original patient/model estimates reproduced:',len(reproduction),flush=True)
    r=pd.DataFrame(result)
    print(r.loc[r.target.eq('inflammatory')&r.endpoint.eq('HLAII'),['source','analysis_set','population','model','n_patients','n_studies','n_cells','estimate','ci_low','ci_high']].to_string(index=False),flush=True)

if __name__=='__main__':
    main()
