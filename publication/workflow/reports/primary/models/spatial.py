from common import RUN,ROOT,fisher
import scipy.stats as ss
import numpy as np,pandas as pd,anndata as ad
from scipy.spatial import cKDTree
from pathlib import Path
O=Path(__file__).resolve().parent
def out(x,n):pd.DataFrame(x).to_csv(O/(n+'.csv'),index=False)
def partial(x,y,z):
 R=ss.rankdata(np.column_stack([x,y]),axis=0)
 Z=np.column_stack([np.ones(len(x)),z]); rr=R-Z@np.linalg.lstsq(Z,R,rcond=None)[0]
 return np.corrcoef(rr.T)[0,1] if min(rr.std(0))>1.e-12 else np.nan
def boot(v,trans=None):
 v=np.asarray(v); v=v[np.isfinite(v)]
 if not len(v):return (0,np.nan,np.nan,np.nan)
 rng=np.random.default_rng(42); means=v[rng.integers(len(v),size=(20000,len(v)))].mean(1)
 a=np.r_[v.mean(),np.quantile(means,[.025,.975])]
 return (len(v),*(a if trans is None else trans(a)))
def block(v,k):
 span=np.ptp(v); return np.minimum(np.floor(k*(v-v.min())/span).astype(int),k-1) if span else np.zeros(len(v),int)
B=ROOT/'results/refined/protein'
d=pd.read_csv(B/'spatial_cells.tsv.gz',sep='\t')
f=ad.read_h5ad(ROOT/'data/external/matusiak2024_spatial_mac_map/CODEX_AnnData_combined_expression_and_metadata.h5ad')
meta=f.obs['sample'].astype(str).eq('Colon').to_numpy()
X=f.X[meta];X=np.asarray(X.toarray() if hasattr(X,'toarray') else X,float)
for k in ('FOLR2','SPP1','HLADR'):
 assert np.allclose(X[d.cell_row.to_numpy(),list(f.var_names).index(k)],d[k],atol=1e-8)
feat=[i for i,m in enumerate(f.var_names) if m not in ('FOLR2','SPP1','HLADR')]
p=[];a=[];t=[];j=[]
for (pid,reg),g in d.groupby(['patient_id','region']):
 for name in ('marker_gate','folr2_excluded_crossfit','retained_anchor_classifier','author_macrophage','gate75','gate85','gate_intersect_retained','gate_only_vs_retained','retained_only_vs_gate'):
  if name in g: h=g[g[name]]
  elif name.startswith('gate7') or name.startswith('gate8'):
   thr={'gate75':.75,'gate85':.85}[name]
   h=g[(g[['CD68_regional_rank','CD163_regional_rank']].max(axis=1)>=thr)&(g.PanCK_regional_rank<.5)&(g.EpCAM_regional_rank<.5)&(g.CD3_regional_rank<.75)]
  elif name=='gate_intersect_retained':h=g[g.marker_gate & g.retained_anchor_classifier]
  elif name=='gate_only_vs_retained':h=g[g.marker_gate & ~g.retained_anchor_classifier]
  else:h=g[~g.marker_gate & g.retained_anchor_classifier]
  j.append(dict(patient=pid,region=reg,definition=name,n_cells=len(h),**{v+'_median_rank':h[v+'_regional_rank'].median() for v in ('CD68','CD163','PanCK','EpCAM','CD3')}))
  if len(h)<50:continue
  bg=ss.rankdata(X[h.cell_row.to_numpy()][:,feat],axis=0).mean(1)/(len(h)+1)
  sp=ss.rankdata(h.SPP1)
  for tag,z in [('SPP1',sp),('panel',np.column_stack([sp,bg,bg**2]))]:
   p.append(dict(patient=pid,region=reg,definition=name,spec=tag,cells=len(h),rho=partial(h.FOLR2,h.HLADR,z)))
 g=g.copy(); xy=g[['x','y']].to_numpy()
 _,ids=cKDTree(xy).query(xy,k=32)
 ids=np.stack([r[r!=i][:20] for i,r in enumerate(ids)])
 classes=g.author_cell_type.to_numpy()
 isT=np.isin(classes,['CD4T','CD8T','Treg'])
 vals=isT[ids].mean(1); assert np.allclose(vals,g.totalT)
 for lab in ('CD4T','CD8T','Treg'):g['n'+lab]=(classes[ids]==lab).sum(1)
 epi=np.isin(classes,['Epi','CA9_Epi'])
 if epi.any():g['epi_distance']=cKDTree(xy[epi]).query(xy)[0]
 else:g['epi_distance']=np.nan
 g['gx']=block(xy[:,0],4);g['gy']=block(xy[:,1],4)
 h=g[g.patient_crossfit].copy()
 lo,hi=h.HLADR.quantile([.25,.75]); high=h.HLADR>=hi; low=h.HLADR<=lo; assert len(h)>=50
 h=h[high^low].copy(); h['hi']=h.HLADR>=hi
 for tag in ('original','grid','epi_tertile','grid_and_epi_tertile'):
  if tag=='original':h['s']=0
  elif tag=='grid':h['s']=h.gx*4+h.gy
  else:
   if not epi.any():continue
   # All originally classifier-positive cells set distance breaks; labels never reset.
   dist=g.loc[g.patient_crossfit,'epi_distance']
   br=np.quantile(dist,[1/3,2/3]); bins=np.searchsorted(br,h.epi_distance.to_numpy(),side='right')
   h['s']=bins+(h.gx*4+h.gy)*3 if tag.startswith('grid') else bins
  groups=[];weights=[];delta=[];nn=[]
  for _,q in h.groupby('s'):
   u=q[q.hi];v=q[~q.hi]; nh=len(u);nl=len(v)
   if min(nh,nl)<(10 if tag=='original' else 3):continue
   groups.append(q);weights.append(2*nh*nl/(nh+nl));delta.append(u.totalT.mean()-v.totalT.mean());nn.append((nh,nl))
  if not groups:continue
  clip=pd.concat(groups); u=clip[clip.hi];v=clip[~clip.hi]
  a.append(dict(patient=pid,region=reg,method=tag,n_high=len(u),n_low=len(v),strata=len(groups),unadjusted_pp=(u.totalT.mean()-v.totalT.mean())*100,conditioned_pp=np.average(delta,weights=weights)*100))
  if tag=='original':
   for lab in ('CD4T','CD8T','Treg'):
    cc='n'+lab
    den=[x[['nCD4T','nCD8T','nTreg']].to_numpy().sum() for x in (u,v)]
    if min(den)>0:t.append(dict(patient=pid,region=reg,subtype=lab,high_T=int(den[0]),low_T=int(den[1]),high_fraction=u[cc].sum()/den[0],low_fraction=v[cc].sum()/den[1],difference_pp=(u[cc].sum()/den[0]-v[cc].sum()/den[1])*100))
p=pd.DataFrame(p);out(p,'codex_panel_regions');out(j,'codex_definition_profiles')
s=[]
for (key,spec),q in p.groupby(['definition','spec']):
 q=q[np.isfinite(q.rho)].copy();q['z']=fisher(q.rho)
 if q.empty:continue
 n,r,l,u=boot(q.groupby('patient').z.mean(),np.tanh)
 s.append(dict(definition=key,spec=spec,patients=n,regions=len(q),n_cells=q.cells.sum(),estimate=r,lo=l,hi=u))
out(s,'codex_panel_summary')
chk=pd.DataFrame(s).set_index(['definition','spec'])
assert abs(chk.loc[('marker_gate','panel'),'estimate']-.16254)<.001 and abs(chk.loc[('folr2_excluded_crossfit','panel'),'estimate']-.07668)<.001
a=pd.DataFrame(a);out(a,'codex_anatomy_regions')
s=[]
for tag,q in a.groupby('method'):
 q=q.copy();q['change_pp']=q.conditioned_pp-q.unadjusted_pp
 qp=q.groupby('patient')[['unadjusted_pp','conditioned_pp','change_pp']].mean()
 for typ in qp:
  n,v,l,u=boot(qp[typ]);s.append(dict(method=tag,measure=typ,patients=n,regions=len(q),n_cells=q.n_high.sum()+q.n_low.sum(),estimate=v,lo=l,hi=u))
out(s,'codex_anatomy_summary')
assert abs(float(pd.DataFrame(s).query("method=='original' and measure=='conditioned_pp'").estimate.iloc[0])-2.55593)<.01
t=pd.DataFrame(t);out(t,'codex_subtype_regions')
s=[]
for tag,q in t.groupby('subtype'):
 n,v,l,u=boot(q.groupby('patient').difference_pp.mean());s.append(dict(subtype=tag,patients=n,regions=len(q),estimate=v,lo=l,hi=u))
out(s,'codex_subtype_summary')
cv=pd.read_csv(B/'anchor_diagnostic_cv.tsv',sep='\t')
assert cv.withheld_patient_training_cells.eq(0).all()
out(cv.groupby('variant',as_index=False).agg(patients=('patient_id','nunique'),balanced_accuracy_median=('common_anchor_balanced_accuracy','median'),min_accuracy=('common_anchor_balanced_accuracy','min'),max_accuracy=('common_anchor_balanced_accuracy','max')),'codex_cv_audit')
print('Spatial panel, gate, and neighbourhood results complete',flush=True)
