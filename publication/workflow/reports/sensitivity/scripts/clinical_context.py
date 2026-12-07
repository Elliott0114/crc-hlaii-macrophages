"""Independent clinical recomputation from stage-level counts, exact donor permutations."""
from paths import *
from scipy import stats
from itertools import combinations
from statsmodels.stats.multitest import multipletests
import random
HLA=['HLA-DRA','HLA-DRB1','HLA-DPA1','HLA-DPB1','HLA-DQA1','HLA-DQB1']
tab=ROOT/'results/manuscript_tables'
def batched(a,b):
    x=stats.rankdata(a,axis=1);y=stats.rankdata(b,axis=1)
    x-=x.mean(1)[:,None];y-=y.mean(1)[:,None]
    with np.errstate(invalid='ignore',divide='ignore'): return (x*y).sum(1)/np.sqrt((x*x).sum(1)*(y*y).sum(1))
def patient_analysis():
    f=read(historical/'clinical/patient_stage_values.tsv')
    print('compartments',f.compartment.unique())
    f=f[f.compartment.isin(['eligible_myeloid','macrophage_lineage'])]
    for endpoint,genes in [('heterodimer',HLA),('SPP1',['SPP1'])]:
        x=f[['raw_count_'+g for g in genes]].to_numpy()/f.full_library_sum.to_numpy()[:,None]*1e6
        f[endpoint]=np.log1p(x).mean(1)
    labels=read(historical/'clinical/longitudinal_patients.tsv')
    q=f.set_index(['patient_id','compartment','treatment_stage'])
    deltas=q.xs('Post',level=2)[['heterodimer','SPP1']]-q.xs('Pre',level=2)[['heterodimer','SPP1']]
    idx=labels.set_index(['patient_id','compartment']).sort_index();deltas=deltas.loc[idx.index]
    assert np.allclose(deltas.heterodimer,idx.delta_heterodimer,atol=1e-12) and np.allclose(deltas.SPP1,idx.delta_SPP1,atol=1e-12)
    cov=q.n_cells.unstack().min(axis=1).ge(20).unstack()
    groups=idx.xs('eligible_myeloid',level=1)
    scheme=pd.crosstab(groups.dmmr,groups.combination_chemotherapy);write(scheme.reset_index(),'results/treatment_design.csv')
    out=[];loo=[]
    for tag,ids in [('all20',cov.index),('common10',cov[cov.all(axis=1)].index)]:
        ids=sorted(ids);n=len(ids);y=groups.loc[ids,'tumor_regression_ratio'].to_numpy()
        # Common-10 analysis used Python Random, continuing the stream for the SPP1 comparison.
        rng=random.Random(42)
        for end in ['heterodimer','SPP1']:
            w=deltas[end].unstack().loc[ids,['eligible_myeloid','macrophage_lineage']].to_numpy()
            rr=[stats.spearmanr(w[:,j],y).statistic for j in range(2)]
            indices=np.array([[rng.randrange(n) for _ in ids] for _ in range(20000)])
            a,b=(batched(w[:,j][indices],y[indices]) for j in range(2))
            for name,v,point,al in [('whole',a,rr[0],.05),('lineage',b,rr[1],.05),('whole_minus_lineage',a-b,rr[0]-rr[1],.025)]:
                lo,hi=np.nanquantile(v,[al/2,1-al/2]);out.append(dict(population=tag,patients=n,endpoint=end,quantity=name,estimate=point,confidence=1-al,lo=lo,hi=hi,interval='paired within-person bootstrap draws; ranks recomputed per draw'))
            for i,patient in enumerate(ids):
                take=np.arange(n)!=i; wr,lr=[stats.spearmanr(w[take,j],y[take]).statistic for j in range(2)]
                loo.append(dict(population=tag,endpoint=end,excluded=patient,n=n-1,whole=wr,lineage=lr,difference=wr-lr))
    write(out,'results/clinical_correlations.csv');write(loo,'results/clinical_loo.csv')
    rows=[]
    for label,g in labels.groupby('compartment'):
        for stage in ['pre','post']:
            rows.append(dict(compartment=label,stage=stage,patients=len(g),cells=int(g[stage+'_cells'].sum()),both_stages_at_least20=int(g.both_ge20.sum())))
    write(rows,'results/clinical_flow.csv')
def exact():
    response=read(tab/'gse205506_response_sample_features.csv')
    machinery=read(tab/'gse205506_antigen_machinery_sample_features.csv')
    frames=[]
    for f in [response,machinery]:
        f=f[f.sampling_stage.eq('post_treatment_tumor')&f.qc_scenario.eq('primary_robust_mito')&f.n_myeloid_cells.ge(20)].sort_values('patient_id')
        assert f.patient_id.is_unique and len(f)==13
        frames.append(f)
    f,a=frames; assert f.patient_id.tolist()==a.patient_id.tolist()
    rows=[]
    for family,frame,cols,signs in [('response_three',f,['program_apc_mhcii','target_SPP1','program_neutrophil'],[1,-1,-1]),('machinery_four',a,['module_'+x for x in ['mhcii_transcription','endosomal_processing_loading','surface_mhcii_heterodimers','costimulation']],[1]*4)]:
        # Mann–Whitney rank sums give the same oriented Cliff's delta, including ties.
        z=stats.rankdata(frame[cols],axis=0);true=frame.pcr.astype(bool).to_numpy();n1=sum(true);n0=sum(~true)
        def effect(w):return ((2*(z[w].sum(0)-n1*(n1+1)/2)/(n1*n0))-1)*np.array(signs)
        deltas=effect(true)
        values=frame[cols].to_numpy(float)*np.array(signs)
        def test_stat(mask):
            if family=='response_three':
                return (values[mask].mean(0)-values[~mask].mean(0))/values.std(0,ddof=1)
            return effect(mask)
        obs=test_stat(true); perms=np.stack([test_stat(np.isin(np.arange(len(frame)),choice)) for choice in combinations(range(len(frame)),n1)])
        for j,name in enumerate(cols):
            raw=(abs(perms[:,j])>=abs(obs[j])-1e-12).mean()
            adjusted=(np.max(abs(perms),axis=1)>=abs(obs[j])-1e-12).mean()
            ref=read(tab/('gse205506_response_primary_associations.csv' if family=='response_three' else 'gse205506_antigen_machinery_core_associations.csv'))
            rr=ref.loc[ref.feature.eq(name.removeprefix('module_'))].iloc[0]
            assert np.isclose(adjusted,rr.get('exact_maxT_fwer_p',rr.get('westfall_young_max_abs_fwer'))) and np.isclose(deltas[j],rr.oriented_cliff_delta)
            rows.append(dict(family=family,endpoint=name,patients=13,pCR=n1,allocations=len(perms),delta=deltas[j],effect_orientation='pCR minus non-pCR' if signs[j]==1 else 'non-pCR minus pCR (original orientation)',nominal=raw,maxT=adjusted,statistic='standardized mean difference' if family=='response_three' else 'Cliff delta'))
    write(rows,'results/clinical_posttreatment_exact.csv')
def ibd():
    f=read(ROOT/'results/atlas/ibd_patient_endpoints.tsv')
    rows=[]
    for disease in ['UC','CD']:
        a=f[f.condition.isin(['HC',disease])];n=int((a.condition==disease).sum())
        for gene in ['SPP1','CXCL9','HLAII']:
            v=a[gene].to_numpy();observed=v[a.condition.eq(disease)].mean()-v[a.condition.eq('HC')].mean()
            allocations=[np.isin(np.arange(len(a)),i) for i in combinations(range(len(a)),n)]
            permutations=np.array([v[i].mean()-v[~i].mean() for i in allocations])
            rows.append(dict(comparison=disease+'-HC',endpoint=gene,disease_n=n,HC_n=len(a)-n,effect=observed,allocations=len(permutations),p=(abs(permutations)>=abs(observed)-1e-12).mean()))
    result=pd.DataFrame(rows);result['holm_6']=multipletests(result.p,method='holm')[1]
    write(result,'results/IBD_exact_Holm.csv')
if __name__=='__main__':patient_analysis();exact();ibd()
