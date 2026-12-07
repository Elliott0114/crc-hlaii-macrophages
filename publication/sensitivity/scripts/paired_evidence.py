"""Paired biological-unit contrasts; same patient draw for both arms of each difference."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import rankdata
out=Path(__file__).resolve().parents[1];base=out.parent;old=base/'ambient_and_spatial/results'
stage=base/'replay/stage2'
def estimate(x):
    return [float(x[0]),*np.quantile(x[1:],[.025,.975])]
region=pd.read_csv(stage/'codex_panel_regions.csv').query("spec=='panel'")
wide=region.pivot(index=['patient','region'],columns='definition',values='rho')
summ=pd.read_csv(stage/'codex_panel_summary.csv').query("spec=='panel'").set_index('definition')
comps=[('marker_gate','retained_anchor_classifier'),('gate_only_vs_retained','retained_only_vs_gate'),('gate_intersect_retained','marker_gate'),('gate_intersect_retained','retained_anchor_classifier')]
rows=[];pats=[]
for gate,clf in comps:
    common=wide[[gate,clf]].dropna()
    v=np.arctanh(common.clip(-.99999,.99999)).groupby('patient').mean()
    for pid,row in v.iterrows():pats.append(dict(patient=pid,gate=gate,classifier=clf,gate_z=row.iloc[0],comparison_z=row.iloc[1]))
    arr=v.to_numpy();ix=np.random.default_rng(42).integers(len(v),size=(20000,len(v)))
    val=np.tanh(np.vstack([arr.mean(axis=0),arr[ix].mean(axis=1)]))
    r=dict(gate=gate,comparison=clf,patients=len(v),regions=len(common))
    for lab,t in [('gate',val[:,0]),('comparison',val[:,1]),('paired_difference',val[:,0]-val[:,1])]:
        r[lab+'_rho'],r[lab+'_lo'],r[lab+'_hi']=estimate(t)
    if gate=='marker_gate':
        np.testing.assert_allclose(val[0],[summ.at[gate,'estimate'],summ.at[clf,'estimate']],atol=1e-12,rtol=0)
    rows.append(r)
pd.DataFrame(rows).to_csv(out/'results/paired_protein_definitions.csv',index=False)
pd.DataFrame(pats).to_csv(out/'results/paired_protein_patients.csv',index=False)
c=pd.read_csv(old/'clinical_log_contributions_patients.csv')
def spearman(a,b):
    x=rankdata(a,axis=1);y=rankdata(b,axis=1)
    x-=x.mean(axis=1,keepdims=True);y-=y.mean(axis=1,keepdims=True)
    with np.errstate(invalid='ignore',divide='ignore'):
        return (x*y).sum(axis=1)/np.sqrt((x*x).sum(axis=1)*(y*y).sum(axis=1))
res=[]
for name,g in [('all20',c),('nested10',c.loc[c.common10])]:
    n=len(g);ix=np.vstack([np.arange(n),np.random.default_rng(42).integers(n,size=(20000,n))])
    y=g.response.to_numpy()[ix]
    left=spearman(g.gene_abundance_within_bins.to_numpy()[ix],y)
    for term in ['recovered_cell_mix','library_per_recovered_cell']:
        right=spearman(g[term].to_numpy()[ix],y)
        ok=np.isfinite(left)&np.isfinite(right);assert ok[0]
        delta=left[ok]-right[ok];point,lo,hi=estimate(delta)
        res.append(dict(population=name,n=n,contrast='gene_abundance_within_bins minus '+term,first_rho=left[0],second_rho=right[0],difference=point,ci_low=lo,ci_high=hi,bootstrap_valid=int(ok.sum()-1)))
pd.DataFrame(res).to_csv(out/'results/clinical_dependent_component_differences.csv',index=False)
# Distinguish restriction to contributing regions from restriction to the local pairs.
rr=pd.read_csv(stage/'codex_anatomy_regions.csv').query("method=='grid_and_epi_tertile'")
pair=pd.read_csv(old/'spatial_exchange_pairs.csv')
local=pair.groupby(['patient','region']).difference_pp.mean().rename('local_pairs')
region=rr.set_index(['patient','region']).join(local)
assert len(region)==21 and region.local_pairs.notna().sum()==19
rows=[]
for k,t,m in [('all21',region,'conditioned_pp'),('same19',region.dropna(subset=['local_pairs']),'conditioned_pp'),('local19',region.dropna(subset=['local_pairs']),'local_pairs')]:
    y=t[m].groupby('patient').mean();ix=np.random.default_rng(42).integers(len(y),size=(20000,len(y)))
    p,l,h=estimate(np.r_[y.mean(),y.to_numpy()[ix].mean(axis=1)])
    rows.append(dict(frame=k,patients=len(y),regions=len(t),cells=(int(t[['n_high','n_low']].sum().sum()) if k!='local19' else 2*len(pair)),estimate=p,lo=l,hi=h))
pd.DataFrame(rows).to_csv(out/'results/original_spatial_support_steps.csv',index=False)
