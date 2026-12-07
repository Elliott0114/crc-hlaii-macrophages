from common import RUN,ROOT,BASE,KNOWN,PROGRAMS,ENDPOINTS,DEFS,partial,summary,fisher
import numpy as np,pandas as pd
from scipy import sparse,stats
from scipy.optimize import linear_sum_assignment
from pathlib import Path
O=Path(__file__).resolve().parent
def out(x,n):pd.DataFrame(x).to_csv(O/(n+'.csv'),index=False)
D=RUN/'results/rna'
f=pd.read_csv(D/'main_cells.csv.gz',low_memory=False)
f=f.sort_values('atlas_row',kind='stable').reset_index(names='source_index')
A=sparse.load_npz(D/'main_canonical_counts.npz')[f.source_index]
genes=pd.read_csv(D/'canonical_features.csv')
assert len(f)==A.shape[0] and len(genes)==A.shape[1] and genes.gene_symbol.is_unique
A.eliminate_zeros()
oid=ROOT/'results/atlas'
F=pd.read_csv(oid/'atlas_macrophage_features.tsv',sep='\t')
targets=sorted(set(sum((DEFS['programs'][k] for k in PROGRAMS),[])))
gid=pd.Series(np.arange(len(genes)),index=genes.gene_symbol)
cols=gid.loc[targets].to_numpy()
sub=A[:,cols].toarray()
r=np.full(sub.shape,np.inf)
for i in range(A.shape[0]):
 x=A.data[A.indptr[i]:A.indptr[i+1]]
 v=np.sort(x)
 ud=np.unique(sub[i][sub[i]>0])
 for val in ud:r[i,sub[i]==val]=len(v)-(np.searchsorted(v,val,'left')+np.searchsorted(v,val,'right')-1)/2
assert np.allclose(r[0][np.isfinite(r[0])],stats.rankdata(-A[0].toarray().ravel())[cols][np.isfinite(r[0])])
cov=[]
for p in PROGRAMS:
 select=[targets.index(x) for x in DEFS['programs'][p]]
 for mx in (1000,1500,2000):
  b=np.minimum(r[:,select],mx)
  f[p+'_'+str(mx)]=1-(b.sum(1)-6)/(3*mx-6)
  for study,g in f.groupby('study_id'):
   a=f.loc[g.index,p+'_'+str(mx)]
   cov.append(dict(program=p,maxRank=mx,study=study,n_cells=len(a),zero=(a==0).mean(),tied=1-a.nunique()/len(a),features=3,median_detected=np.median(A.getnnz(axis=1)[g.index])))
out(cov,'ucell_coverage')
# Duplicate-symbol alternative sums raw columns per exact symbol, with canonical endpoint baseline and covariates retained.
meta=pd.read_csv(oid/'atlas_macrophage_cells.tsv.gz',sep='\t',usecols=['atlas_row'])
ix=pd.Index(meta.atlas_row).get_indexer(f.atlas_row);assert ix.min()>=0
raw=sparse.load_npz(oid/'atlas_macrophage_counts.npz')[ix]
assert np.array_equal(np.asarray(raw.sum(axis=1)).ravel(),f.total_umi.to_numpy())
mapping=[]
for g in set(sum(DEFS['endpoints'].values(),[])):
 ff=F[F.gene_symbol.eq(g)].sort_values(['atlas_n_cells','gene_index'],ascending=[False,True])
 counts=np.asarray(raw[:,ff.gene_index.to_numpy()].sum(axis=1)).ravel()
 f[g+'_sum']=np.log1p(counts/f.total_umi*10000)
 mapping.append(dict(gene=g,features=len(ff),noncanonical_count_cells=int((counts!=raw[:,int(ff.gene_index.iloc[0])].toarray().ravel()).sum()),feature_indices=';'.join(map(str,ff.gene_index))))
out(mapping,'duplicate_features')
for e in ENDPOINTS:f[e+'_sum']=f[[g+'_sum' for g in DEFS['endpoints'][e]]].mean(axis=1)
rows=[]
for label,g in [('original',f),('strict_low_monocyte',f[f.strict_macrophage & ~f.identity_monocyte])]:
 for (s,p),h in g.groupby(['study_id','donor_id']):
  for x in PROGRAMS+['S100A8','S100A9','IL1B']:
   for e in ENDPOINTS:
    c=BASE+KNOWN+([PROGRAMS[1]] if x==PROGRAMS[0] else [PROGRAMS[0]])
    for tag,t,ep in [('original',x,e),('cells40',x,e),('sum_raw_duplicate_endpoint',x,e+'_sum')]+[(f'ucell{m}',x+'_'+str(m),e) for m in (1000,1500,2000) if x in PROGRAMS]:
     val=partial(h,t,ep,c) if tag!='cells40' or len(h)>=40 else dict(rho=np.nan,reason='fewer_than_40_cells',n_cells=len(h))
     rows.append(dict(population=label,study_id=s,donor_id=p,target=x,endpoint=e,spec=tag,**val))
df=pd.DataFrame(rows);out(df,'rna_patients'); ans=[]
for (pop,x,e,k),g in df.groupby(['population','target','endpoint','spec']):
 a=df[(df.population==pop)&(df.target==x)&(df.endpoint==e)&(df.spec=='original')]
 m=g.merge(a,on=['study_id','donor_id'],suffixes=('','_base'))
 m=m[m.rho.notna() & m.rho_base.notna()].copy()
 m['effect']=fisher(m.rho);m['base']=fisher(m.rho_base)
 ans.append(dict(population=pop,target=x,endpoint=e,spec=k,**summary(m,correlation=True),same_patient_original=summary(m,column='base',correlation=True)['estimate']))
out(ans,'rna_summary')
# Focal comparison: original and C1Q-conditioned matching from identical terciles and same rank-caliper definitions.
matches=[]
for (s,p),h in f.groupby(['study_id','donor_id']):
 h=h.sort_values('atlas_row')
 for fo in PROGRAMS:
  cut=h[fo].quantile([1/3,2/3]).to_numpy()
  il=np.where((h[fo]<=cut[0]) & (h[fo]<cut[1]))[0]; ih=np.where((h[fo]>=cut[1]) & (h[fo]>cut[0]))[0]
  if not len(il) or not len(ih):continue
  co=h[['SPP1','CXCL9','background_original','C1Q']].to_numpy()
  R=stats.rankdata(co,axis=0); R=R-R.mean(0); R/=np.where(R.std(0)>0,R.std(0),1)
  det=(co>0)
  for n in (3,4):
   dif=R[ih,None,:n]-R[None,il,:n]; valid=(np.abs(dif).max(2)<=.2)&(det[ih,None,:n]==det[None,il,:n]).all(2)
   cost=np.sqrt((dif*dif).sum(2));m=min(len(ih),len(il)); penalty=m+1
   ix,jx=linear_sum_assignment(np.where(valid,cost,penalty))
   good=valid[ix,jx]; hidx=ih[ix[good]];lidx=il[jx[good]]
   row=dict(study_id=s,donor_id=p,target=fo,model=('no_C1Q' if n==3 else 'with_C1Q'),n_pairs=len(hidx),n_high=len(ih),n_low=len(il),eligible=len(hidx)>=10)
   for j,key in enumerate(['SPP1','CXCL9','depth','C1Q']):
    row['mean_rank_difference_'+key]=float((R[hidx,j]-R[lidx,j]).mean()) if len(hidx) else np.nan
   for e in ENDPOINTS:
    z=stats.rankdata(h[e])/(len(h)+1)
    matches.append(dict(**row,endpoint=e,effect=float((z[hidx]-z[lidx]).mean()) if len(hidx)>=10 else np.nan))
m=pd.DataFrame(matches);out(m,'c1q_matching_patients')
s=[]
for (fo,e,k),g in m.groupby(['target','endpoint','model']):
 base=m[(m.target==fo)&(m.endpoint==e)&(m.model=='no_C1Q')]
 p=g.merge(base,on=['study_id','donor_id']); p=p.loc[p.effect_x.notna() & p.effect_y.notna()]
 s.append(dict(target=fo,endpoint=e,model=k,**summary(g),total_pairs=int(g.loc[g.eligible,'n_pairs'].sum()),matched_same_patient_baseline=summary(p.rename(columns={'effect_y':'effect'}))['estimate']))
out(s,'c1q_matching_summary')
# Common-patient decomposition of pre-existing, separately fitted states; no relabeling across studies.
st=pd.read_csv(oid/'state_patient_decomposition.tsv',sep='\t')
a=[]
for e,g in st.groupby('endpoint'):
 specs={(k,m):b for (k,m),b in g.groupby(['k','mincell'])}
 keys={k:set(zip(v.study_id,v.donor_id)) for k,v in specs.items()}
 common=set.intersection(*keys.values())
 for (k,m),v in specs.items():
  for pp,b in [('own',v),('common',v.loc[[key in common for key in zip(v.study_id,v.donor_id)]])]:
   for measure in ('within','composition','total','full_difference'):
    a.append(dict(endpoint=e,k=k,min_cells=m,population=pp,quantity=measure,**summary(b,column=measure)))
out(a,'shared_state_summary')
print('RNA, C1Q matching, shared-state analyses complete',flush=True)
