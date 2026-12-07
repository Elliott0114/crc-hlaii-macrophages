"""Schurch invasive front sensitivity, frozen after metadata review and before computing outcome."""
import pandas as pd,numpy as np
from scipy.spatial import cKDTree
import hashlib
P='bern.csv'
assert hashlib.file_digest(open(P,'rb'),'sha256').hexdigest()=='416cc3926a7a900ce3b22a33be699535ca35ae85fca4585a8ba5dad6d7f3c677'
m={'HLA-DR - MHC-II:Cyc_5_ch_2':'hla','CD163 - macrophages:Cyc_17_ch_3':'cd163','CD68 - macrophages:Cyc_18_ch_4':'cd68','CD3 - T cells:Cyc_16_ch_4':'cd3','Cytokeratin - epithelia:Cyc_10_ch_2':'ck','X:X':'x','Y:Y':'y','File Name':'core','ClusterName':'cell','neighborhood name':'neighborhood','patients':'patient'}
d=pd.read_csv(P,usecols=[*m,'CellID','groups','spots']).rename(columns=m).sort_values('CellID')
assert d.CellID.is_unique and d.core.nunique()==140 and d.patient.nunique()==35
assert d.groupby('core')[['patient','groups','spots']].nunique().max().eq(1).all()
d=d[(d.cell!='dirt') & np.isfinite(d[['x','y','hla','cd163','cd68','cd3','ck']]).all(axis=1)].copy()
def grid(x):
 a=x.max()-x.min();return np.minimum(3,np.floor(4*(x-x.min())/a).astype(int)) if a else np.zeros(len(x),int)
def rank(v):return v.rank(method='average')/(len(v)+1)
T=['CD8+ T cells','CD4+ T cells CD45RO+','Tregs','CD4+ T cells','CD3+ T cells','CD4+ T cells GATA3+']
rec=[]; covered=[]; cont=[]
for core,g in d.groupby('core'):
 g=g.copy(); v=g[['x','y']].to_numpy(); assert len(v)>32
 _,i=cKDTree(v).query(v,k=32);idx=np.stack([j[j!=k][:20] for k,j in enumerate(i)])
 g['nT']=g.cell.isin(T).to_numpy()[idx].mean(1)
 g['bin']=grid(v[:,0])*4+grid(v[:,1]); isepi=g.cell.eq('tumor cells').to_numpy()
 if isepi.any():
  dist=cKDTree(v[isepi]).query(v)[0]; cuts=np.quantile(dist,[1/3,2/3]);g['d_bin']=np.searchsorted(cuts,dist,'right')
 else:g['d_bin']=-1
 gate=(np.maximum(rank(g.cd68),rank(g.cd163))>=.8)&(rank(g.ck)<.5)&(rank(g.cd3)<.75)
 named=g.cell.str.contains('macrophages',case=False,regex=False)
 for label,b in [('marker_gate',gate),('author_label',named)]:
  h=g[b].copy(); meta=dict(core=core,patient=int(g.patient.iloc[0]),grp=int(g.groups.iloc[0]),follicle_present=g.neighborhood.eq('Follicle').any(),definition=label)
  covered.append(dict(**meta,n_cells=len(g),n_macrophages=len(h),tumor_reference_cells=int(isepi.sum())))
  if len(h)<50:continue
  h['Yrank']=h.nT.rank();h['Xrank']=h.hla.rank()
  for tag in ('none','grid','grid_tumour_proxy'):
   if tag=='grid_tumour_proxy' and not isepi.any(): continue
   z=h[['Yrank','Xrank']].to_numpy(float)
   if tag!='none':
    if tag=='grid': cats=h.bin
    else: cats=h.bin*3+h.d_bin
    k=pd.DataFrame(z).groupby(cats.to_numpy()).transform('mean').to_numpy()
    z=z-k
   if z.std(0).min()==0: continue
   cont.append(dict(**meta,spec=tag,estimate=np.corrcoef(z.T)[0,1],zero_exposure=(h.hla==0).mean(),tied=1-h.hla.nunique()/len(h)))
  lo,hi=h.hla.quantile([.25,.75]); mask=(h.hla<=lo)^(h.hla>=hi)
  h=h[mask].copy();h['high']=h.hla>=hi
  if min(h.high.sum(),(~h.high).sum())<10:continue
  for method in ('original','grid','grid_tumour_proxy'):
   if method=='grid_tumour_proxy' and not isepi.any():continue
   h['stratum']=0 if method=='original' else h.bin if method=='grid' else h.bin*3+h.d_bin
   choose=[];counts=[];delta=[]
   for _,q in h.groupby('stratum'):
    a=q[q.high];b=q[~q.high];aN=len(a);bN=len(b)
    if min(aN,bN)<(10 if method=='original' else 3):continue
    choose.append(q);counts.append(2*aN*bN/(aN+bN));delta.append(a.nT.mean()-b.nT.mean())
   if not choose:continue
   z=pd.concat(choose);a=z[z.high]; b=z[~z.high]
   rec.append(dict(**meta,method=method,high=len(a),low=len(b),unadjusted_pp=100*(a.nT.mean()-b.nT.mean()),conditional_pp=100*np.average(delta,weights=counts)))

t=pd.DataFrame(cont); t.to_csv('bern_continuous_cores.csv',index=False)
b=[]
for (definition,spec),a in t.groupby(['definition','spec']):
 a=a.copy();a['z']=np.arctanh(np.clip(a.estimate,-.999999,.999999))
 x=a.groupby('patient').z.mean().to_numpy()
 rng=np.random.default_rng(42); boots=x[rng.integers(len(x),size=(20000,len(x)))].mean(1)
 b.append(dict(definition=definition,method=spec,patients=len(x),cores=len(a),median_zero=a.zero_exposure.median(),median_tied=a.tied.median(),rho=np.tanh(x.mean()),ci_low=np.tanh(np.quantile(boots,.025)),ci_high=np.tanh(np.quantile(boots,.975))))
d=pd.DataFrame(b);d.to_csv('bern_continuous_summary.csv',index=False);print(d.to_string(index=False))
