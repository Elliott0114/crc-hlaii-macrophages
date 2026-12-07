"""User-requested fixed coverage sensitivity; no new state or association fitting.

Seed 42; 20000 synchronized biological-unit draws for sufficiently covered sets.
"""
from shared import *
from estimate import paired_bootstrap
from datetime import datetime, timezone

def main():
    p=protocol()
    addendum=RUN/'inputs/multistate_addendum.json'
    if not addendum.exists():
        write_json('inputs/multistate_addendum.json',dict(created_utc=datetime.now(timezone.utc).isoformat(),
            trigger='Explicit follow-up delegation after primary frozen analysis; single-state patients provide no extra state constraint.',
            fixed_filter='B/C jointly estimable and at least two supported states under the existing fixed state fit and >=20-cell support rule.',
            target='inflammatory',endpoint='HLAII',new_state_or_effect_models=False,
            uncertainty_rule='Descriptive point estimates only when fewer than 10 patients remain; otherwise fixed synchronized study/patient bootstrap (Atlas) or patient bootstrap (external). This is an interval-reporting rule, not an eligibility or effect-selection threshold.',
            seed=42,bootstrap_draws=20000,notes='No external pooling; same-cell C minus B is state conditioning. A all and A same-patient values distinguish coverage selection. Main analysis remains unchanged.'))
        (RUN/'inputs/multistate_addendum.sha256').write_text(sha(addendum)+'\n',encoding='utf-8')
    assert sha(addendum)==(RUN/'inputs/multistate_addendum.sha256').read_text(encoding='utf-8').strip()
    pat=read(RUN/'results/patient_effects_all.csv')
    pat=pat.loc[pat.target.eq('inflammatory')&pat.endpoint.eq('HLAII')]
    cover=read(RUN/'results/patient_coverage.csv')
    aggregate=read(RUN/'results/effect_summary.csv')
    summary_rows=[];difference_rows=[];patient_rows=[];exclusions=[]
    for source in SOURCES:
        variants=['all'] if source!='GSE302903' else ['GEO_all','clinical_concordant']
        for variant in variants:
            for population in p['populations'][source]:
                ids=dict(source=source,analysis_set=variant,population=population,target='inflammatory',endpoint='HLAII')
                f=pat.loc[pat.source.eq(source)&pat.population.eq(population)]
                if variant=='clinical_concordant':f=f.loc[~f.donor_id.eq('T3')]
                nstates=f.loc[f.model.eq('b_supported'),KEYS+['n_supported_states']]
                eligible=f.pivot(index=KEYS,columns='model',values='reason').reset_index().merge(nstates,on=KEYS,validate='one_to_one')
                eligible['multistate_eligible']=eligible.b_supported.eq('ok')&eligible.c_state_adjusted.eq('ok')&eligible.n_supported_states.ge(2)
                for col,val in ids.items():eligible[col]=val
                exclusions.append(eligible)
                selected=eligible.loc[eligible.multistate_eligible,KEYS]
                g=f.merge(selected,on=KEYS,validate='many_to_one')
                wide=g.pivot(index=KEYS,columns='model',values='rho').reset_index().rename(columns={'a_original':'a_rho','b_supported':'b_rho','c_state_adjusted':'c_rho'})
                # Original A is estimable for all selected B/C patients in these fixed data.
                assert wide[['a_rho','b_rho','c_rho']].notna().all().all()
                for col in ['a','b','c']:wide[col+'_z']=fisher(wide[col+'_rho'])
                for col,val in ids.items():wide[col]=val
                wide['state_delta_rho']=wide.c_rho-wide.b_rho
                wide['state_delta_z']=wide.c_z-wide.b_z
                patient_rows.append(wide)
                n=len(wide);ns=wide.study_id.nunique()
                sufficient=n>=10
                status='pointwise biological-unit bootstrap' if sufficient else 'descriptive only: fewer than 10 patients'
                if n:
                    point=wide.groupby('study_id')[['a_z','b_z','c_z']].mean().mean().to_numpy()
                    if sufficient:point,boot=paired_bootstrap(wide,p)
                else:point=np.full(3,np.nan)
                base=aggregate.loc[(aggregate.source.eq(source))&(aggregate.analysis_set.eq(variant))&(aggregate.population.eq(population))&aggregate.target.eq('inflammatory')&aggregate.endpoint.eq('HLAII')&aggregate.model.eq('a_all_eligible')].iloc[0]
                summary_rows.append(dict(**ids,model='a_all_eligible',n_patients=base.n_patients,n_studies=base.n_studies,n_cells=base.n_cells,estimate=base.estimate,ci_low=base.ci_low,ci_high=base.ci_high,interval_status=base.interval))
                for j,model in enumerate(['a_common_patients','b_supported','c_state_adjusted']):
                    ci=np.quantile(np.tanh(boot[:,j]),[.025,.975]) if sufficient else [np.nan,np.nan]
                    old_model=['a_original','b_supported','c_state_adjusted'][j]
                    summary_rows.append(dict(**ids,model=model,n_patients=n,n_studies=ns,
                        n_cells=int(g.loc[g.model.eq(old_model),'n_cells'].sum()),estimate=np.tanh(point[j]),
                        ci_low=ci[0],ci_high=ci[1],interval_status=status))
                for metric in ['rho','Fisher_z']:
                    vals=np.tanh(point) if metric=='rho' else point
                    if sufficient:
                        boots=np.tanh(boot) if metric=='rho' else boot
                        ci=np.quantile(boots[:,2]-boots[:,1],[.025,.975])
                    else:ci=[np.nan,np.nan]
                    difference_rows.append(dict(**ids,contrast='state_c_minus_b',metric=metric,n_patients=n,n_studies=ns,
                        n_cells=int(g.loc[g.model.eq('b_supported'),'n_cells'].sum()),estimate=vals[2]-vals[1],
                        ci_low=ci[0],ci_high=ci[1],interval_status=status))
    save(pd.DataFrame(summary_rows),'results/multistate_effect_summary.csv')
    save(pd.DataFrame(difference_rows),'results/multistate_paired_differences.csv')
    save(pd.concat(patient_rows,ignore_index=True),'results/multistate_patient_effects.csv')
    save(pd.concat(exclusions,ignore_index=True),'results/multistate_eligibility.csv')
    state=read(RUN/'results/cell_states.csv.gz')
    state_qc=[]
    for source in SOURCES:
        f=cells(source).merge(state[['cell_id','state']],on='cell_id',validate='one_to_one')
        for (study,s),g in f.groupby(['study_id','state'],sort=True):
            values=dict(source=source,study_id=study,state=s,n_cells=len(g),n_patients=g.donor_id.nunique())
            for col in ['strict_macrophage','strict_monocyte_marker_low']+[c for c in g if c.startswith('identity_') and not c.endswith('_score')]:
                values['n_'+col]=int(g[col].sum())
            state_qc.append(values)
    save(pd.DataFrame(state_qc),'results/state_identity_coverage.csv')
    # Trace the additional loss from 50/9 to 49/8, without changing any eligibility rules.
    low=pat.loc[pat.source.eq('Atlas')&pat.population.eq('strict_monocyte_marker_low')]
    lost=low.pivot(index=KEYS,columns='model',values='reason').reset_index()
    lost=lost.loc[lost.a_original.eq('ok')&(~lost.b_supported.eq('ok')|~lost.c_state_adjusted.eq('ok'))]
    trace=lost.merge(cover.loc[cover.source.eq('Atlas')&cover.population.eq('strict_monocyte_marker_low')],on=KEYS,validate='one_to_one')
    save(trace,'results/atlas_additional_patient_exclusion.csv')
    details=read(RUN/'results/patient_state_coverage.csv')
    save(details.loc[details.source.eq('Atlas')&details.population.eq('strict_monocyte_marker_low')].merge(lost[KEYS],on=KEYS,validate='many_to_one'), 'results/atlas_excluded_patient_state_counts.csv')
    print(pd.DataFrame(summary_rows).to_string(index=False),flush=True)
    print('PAIRED DIFFERENCES',flush=True)
    print(pd.DataFrame(difference_rows).query("metric=='rho'").to_string(index=False),flush=True)
    print('ADDITIONAL LOSS',trace.to_string(index=False),flush=True)

if __name__=='__main__':
    main()
