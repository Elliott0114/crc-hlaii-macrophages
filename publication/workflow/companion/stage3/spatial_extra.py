import pandas as pd, numpy as np
from scipy.spatial import cKDTree
from scipy.stats import rankdata
from collections import defaultdict
d=pd.read_csv('original_spatial.tsv.gz',sep='\t')
out=[]
for (p,r),g in d.groupby(['patient_id','region']):
 g=g.reset_index(drop=True); xy=g[['x','y']].to_numpy(); labels=g.author_cell_type.to_numpy()
 _,idx=cKDTree(xy).query(xy,k=64); idx=np.stack([z[z!=i][:40] for i,z in enumerate(idx)])
 _,idx32=cKDTree(xy).query(xy,k=32); idx20=np.stack([z[z!=i][:20] for i,z in enumerate(idx32)])
 T=np.isin(labels,['CD4T','CD8T','Treg']); epi=np.isin(labels,['Epi','CA9_Epi'])
 h=g.patient_crossfit.to_numpy(); lo,hi=np.quantile(g.HLADR[h],[.25,.75]); high=g.HLADR.to_numpy()>=hi; low=g.HLADR.to_numpy()<=lo
 avail=np.flatnonzero(h&(high^low))
 print(r,"fraction of identical 20-neighbour T-cell shares",np.mean(np.isclose(T[idx20].mean(1),g.totalT)),flush=True)
 if not epi.any():continue
 dist=cKDTree(xy[epi]).query(xy)[0]; bins=np.searchsorted(np.quantile(dist[h],[1/3,2/3]),dist,'right')
 for k in (10,20,40):
  n=idx20[:,:k] if k<=20 else idx; y=T[n].mean(1)
  cd3=rankdata(g.CD3.to_numpy())/(len(g)+1)
  signals=np.column_stack([y,cd3[n].mean(1),(cd3[n]*T[n]).mean(1),(cd3[n]*(~T[n])).mean(1)])
  for ang in (0,30,60):
   theta=np.deg2rad(ang); uv=xy@np.array([[np.cos(theta),-np.sin(theta)],[np.sin(theta),np.cos(theta)]])
   norm=(uv-uv.min(0))/np.ptp(uv,axis=0); grid=np.minimum(3,(norm*4).astype(int)); key=(grid[:,0]*4+grid[:,1])*3+bins
   for rep in ([-1]+list(range(32)) if k==20 and ang==0 else [-1]):
    if rep<0: pick=avail
    else:
     rng=np.random.default_rng(rep); seen=np.zeros(len(g),bool); pick=[]
     for j in rng.permutation(avail):
      ns=n[j]; if_PLACEHOLDER=seen[j]
      if if_PLACEHOLDER or seen[ns].any():continue
      seen[ns]=True;seen[j]=True;pick.append(j)
     pick=np.array(pick,int)
    weights=[]; effects=[]
    for s in np.unique(key[pick]):
     z=pick[key[pick]==s]; a=z[high[z]]; b=z[low[z]]
     if min(len(a),len(b))<(3 if rep<0 else 1): continue
     weights.append(2*len(a)*len(b)/(len(a)+len(b)));effects.append(signals[a].mean(0)-signals[b].mean(0))
    if weights:
     result=np.average(effects,axis=0,weights=weights)
     out.append([p,r,k,ang,rep,len(pick),*result])
x=pd.DataFrame(out,columns=['patient','region','k','angle','rep','candidate_cells','T','CD3','CD3_labelled_T_contribution','CD3_other_contribution'])
x.to_csv('spatial_scale_region.csv',index=False)
a=[]
for (k,angle,rep),g in x.groupby(['k','angle','rep']):
 for y in x.columns[-4:]:
  v=g.groupby('patient')[y].mean().to_numpy()*100
  boot=v[np.random.default_rng(42).integers(len(v),size=(20000,len(v)))].mean(1)
  a.append([k,angle,rep,y,len(v),g.region.nunique(),v.mean(),*np.quantile(boot,[.025,.975])])
s=pd.DataFrame(a,columns=['k','angle','rep','metric','patients','regions','estimate','lo','hi'])
s.to_csv('spatial_scale_summary.csv',index=False)
print(s[(s.rep==-1)&(s.metric.eq('T')|((s.k==20)&(s.angle==0)))].to_string(index=False))
z=s[(s.rep>=0)&s.metric.eq('T')]
print('Nonoverlapping selections across 32 fixed seeds:',z[['patients','regions','estimate']].quantile([0,.5,1]).to_string())
# Report estimate differences from the archived implementation explicitly.
