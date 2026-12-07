"""Biological and molecular yield sensitivities on the original 20 treated patients and six-chain endpoint."""
from pathlib import Path
import importlib.util
import json
import numpy as np
import pandas as pd
from scipy.stats import rankdata

out=Path(__file__).resolve().parents[1]; project=out.parents[2]
spec=json.loads((out/'clinical_depth_specification.json').read_text(encoding='utf-8'))
clinical=project/'results/refined/clinical'
frozen=pd.read_csv(clinical/'patient_stage_values.tsv',sep='\t').set_index(['patient_id','treatment_stage','compartment'])
original=pd.read_csv(clinical/'longitudinal_patients.tsv',sep='\t').set_index(['patient_id','compartment'])
module=importlib.util.spec_from_file_location('published_extraction',project/'scripts/longitudinal_counts.py')
extract=importlib.util.module_from_spec(module);module.loader.exec_module(extract)
base=extract.load_base_module(); _,samples=base.read_clinical(); meta=base.read_metadata(samples)
_,hits=extract.read_feature_hits(); arrays,checks=extract.load_counts(hits,len(meta))
assert checks['invalid_cache_rows']==checks['invalid_cache_cells']==0
genes=['HLA-DRA','HLA-DRB1','HLA-DPA1','HLA-DPB1','HLA-DQA1','HLA-DQB1']
comp=['eligible_myeloid','macrophage_lineage']
pats=sorted(original.xs(comp[0],level=1).index);assert len(pats)==20
D=2048;seed=spec['seed'];rng=np.random.default_rng(seed)
cells=np.column_stack([arrays[g] for g in genes]+[meta.nCount_RNA.to_numpy()]).astype(np.int64)
def score(t):
    return np.log1p(1e6*t[...,:6]/t[...,6,None]).mean(axis=-1)
rows=[]
for p in pats:
    groups={}
    for t in ['Pre','Post']:
        mask=meta.patient_id.eq(p)&meta.tumor&meta.treatment_stage.eq(t)
        indices=[np.flatnonzero(mask & meta.reference_state.isin(extract.COMPARTMENTS[k])) for k in comp]
        assert np.isin(indices[1],indices[0]).all()
        for k,ids in zip(comp,indices):
            ref=frozen.loc[(p,t,k)];a=cells[ids].sum(axis=0)
            assert len(ids)==ref.n_cells and a[-1]==ref.full_library_sum
            assert np.array_equal(a[:6],ref[['raw_count_'+g for g in genes]].to_numpy(int))
            assert abs(score(a)-ref.heterodimer)<1e-12
            groups[(t,k)]=ids
    m=min([20]+[len(j) for j in groups.values()])
    umi=min(int(cells[j,-1].sum()) for j in groups.values())
    for t in ['Pre','Post']:
        whole,lin=[groups[t,k] for k in comp];mask=np.searchsorted(whole,lin)
        draws=[[],[]]
        for start in range(0,D,64):
            prior=rng.random((min(64,D-start),len(whole)))
            for j,(ids,keys) in enumerate(((whole,prior),(lin,prior[:,mask]))):
                take=np.argpartition(keys,m-1,axis=1)[:,:m]
                draws[j].extend(score(cells[ids[take]].sum(axis=1)))
        for j,k in enumerate(comp):
            ids=groups[t,k];s=cells[ids].sum(axis=0)
            bins=np.r_[s[:6], s[-1]-s[:6].sum()]
            draw=rng.multivariate_hypergeometric(bins,umi,size=D,method='marginals')
            u=score(np.column_stack([draw[:,:6],np.full(D,umi)]));r=np.asarray(draws[j])
            for a,ss in [('observed',np.repeat(score(s),D)),('cell_yield',r),('UMI_depth',u)]:
                rows.append(dict(patient=p,stage=t,compartment=k,method=a,full_cells=len(ids),full_umi=s[-1],matched_cells=m,matched_umi=umi,score=ss.mean(),half1=ss[:D//2].mean(),half2=ss[D//2:].mean()))
stage=pd.DataFrame(rows);stage.to_csv(out/'results/clinical_depth_patient_stages.csv',index=False)
def corr(x,y):
    a=rankdata(x,axis=-1);b=rankdata(y,axis=-1)
    a-=a.mean(-1,keepdims=True);b-=b.mean(-1,keepdims=True)
    den=np.sqrt((a*a).sum(-1)*(b*b).sum(-1))
    return np.divide((a*b).sum(-1),den,out=np.full(den.shape,np.nan),where=den>0)
common=[p for p in pats if all(original.loc[(p,k)].both_ge20 for k in comp)];assert len(common)==10
summary=[]
for name,group in [('all20',pats),('nested10',common)]:
    y=np.array([original.loc[(p,comp[0])].tumor_regression_ratio for p in group]);n=len(group)
    ix=np.vstack([np.arange(n),np.random.default_rng(seed).integers(n,size=(20000,n))])
    for method,tab in stage.groupby('method'):
        g=tab.set_index(['patient','compartment','stage'])
        def effects(field):
            v=g[field].unstack('stage');wide=(v.Post-v.Pre).unstack('compartment').loc[group,comp].to_numpy()
            a,b=(corr(wide[:,k][ix],y[ix]) for k in range(2));return np.array([a,b,a-b])
        E=effects('score');ha,hb=effects('half1')[:,0],effects('half2')[:,0]
        if method=='observed':
            verify=pd.read_csv(out.parent/'results/clinical_correlations.csv').query("endpoint=='heterodimer' and population==@name") if name=='all20' else pd.read_csv(out.parent/'results/clinical_correlations.csv').query("endpoint=='heterodimer' and population=='common10'")
            np.testing.assert_allclose(E[:,0],verify.set_index('quantity').loc[['whole','lineage','whole_minus_lineage'],'estimate'],atol=1e-12)
        avail=tab[tab.patient.isin(group)].drop_duplicates('patient')
        for j,what in enumerate(['whole','lineage','whole_minus_lineage']):
            lo,hi=np.nanquantile(E[j,1:],[.025,.975])
            summary.append(dict(frame=name,patients=n,method=method,quantity=what,estimate=E[j,0],lo=lo,hi=hi,technical_first_half=ha[j],technical_second_half=hb[j],min_equal_cells=avail.matched_cells.min(),median_equal_cells=avail.matched_cells.median(),max_equal_cells=avail.matched_cells.max(),min_equal_UMI=avail.matched_umi.min(),median_equal_UMI=avail.matched_umi.median(),max_equal_UMI=avail.matched_umi.max()))
res=pd.DataFrame(summary);res.to_csv(out/'results/clinical_depth_summary.csv',index=False)
print(res[['frame','method','quantity','estimate','lo','hi','technical_first_half','technical_second_half']].round(3).to_string(index=False))
