"""All three omissions on the submitted score, original full adjustment, paired hierarchical uncertainty."""
import sys
from pathlib import Path
import numpy as np,pandas as pd
out=Path(__file__).resolve().parents[1];base=out.parent
sys.path.insert(0,str(base/'scripts'))
from independent_rna import rho,distribution,read,oldrna
cols=['IL1B','S100A8','S100A9']
cov=['SPP1','CXCL9','background_umi','C1Q','monocyte_associated','IFNG_response','resident_associated']
df=read(oldrna/'main_cells.csv.gz',usecols=['study_id','donor_id','inflammatory','HLAII','DR',*cols,*cov])
assert len(df)==26110 and np.allclose(df[cols].mean(axis=1),df.inflammatory,atol=1e-12)
scores=['inflammatory']
for c in cols:
    key='omit_'+c;df[key]=df[[g for g in cols if g!=c]].mean(axis=1);scores.append(key)
rows=[]
for (study,pat),g in df.groupby(['study_id','donor_id']):
    for endpoint in ('HLAII','DR'):
        rows.append(dict(study_id=study,donor_id=pat,endpoint=endpoint,n_cells=len(g),**{s:rho(g,s,endpoint,cov) for s in scores}))
v=pd.DataFrame(rows);v.to_csv(out/'results/score_omissions_patients.csv',index=False)
ref=pd.read_csv(base/'results/independent_rna_patients.csv').query("population=='original' and model=='full' and target=='inflammatory'")
check=v.merge(ref,on=['study_id','donor_id','endpoint'],validate='one_to_one');assert len(check)==102 and np.allclose(check.rho,check.inflammatory,atol=1e-11)
summary=[]
for end,t in v.groupby('endpoint'):
    assert len(t)==51 and t[scores].notna().all().all()
    t=t.copy();t[scores]=np.arctanh(t[scores].clip(-.99999,.99999));pt,draws=distribution(t,scores)
    for j,k in enumerate(scores):
        l,h=np.quantile(draws[:,j],[.025,.975]);dl,dh=np.quantile(draws[:,j]-draws[:,0],[.025,.975])
        summary.append(dict(endpoint=end,score=k,patients=len(t),studies=t.study_id.nunique(),cells=t.n_cells.sum(),rho=pt[j],lo=l,hi=h,difference_from_original=pt[j]-pt[0],difference_lo=dl,difference_hi=dh))
pd.DataFrame(summary).to_csv(out/'results/score_omissions_summary.csv',index=False)
print(pd.DataFrame(summary).round(4).to_string(index=False))
