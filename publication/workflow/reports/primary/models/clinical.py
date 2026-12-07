from common import ROOT
import numpy as np,pandas as pd
from scipy import stats
from pathlib import Path
O=Path(__file__).resolve().parent
def out(x,n):pd.DataFrame(x).to_csv(O/(n+'.csv'),index=False)
B=ROOT/'results/refined/clinical'
x=pd.read_csv(B/'longitudinal_patients.tsv',sep='\t')
s=pd.read_csv(B/'patient_stage_values.tsv',sep='\t')
c=pd.read_csv(ROOT/'results/manuscript_tables/gse236581_decomposition_patient_stage_composition.csv')
g=['HLA-DRA','HLA-DRB1','HLA-DPA1','HLA-DPB1','HLA-DQA1','HLA-DQB1']
col=['raw_count_'+k for k in g]
print(x.compartment.unique(),s.compartment.unique())
def standard(k):
 return 'whole' if k in ('Whole myeloid','eligible_myeloid') else ('lineage' if k in ('Monocyte/macrophage union','macrophage_lineage') else 'other')
x['group']=x.compartment.map(standard);s['group']=s.compartment.map(standard)
assert set(x.group)=={'whole','lineage'}
s=s[s.group.isin(['whole','lineage'])].copy()
whole=x[x.group=='whole'].set_index('patient_id');line=x[x.group=='lineage'].set_index('patient_id').loc[whole.index]
common=whole.both_ge20 & line.both_ge20;assert common.sum()==10
assert abs(stats.spearmanr(whole.delta_heterodimer,whole.tumor_regression_ratio).statistic-.62406015)<1e-7
assert abs(stats.spearmanr(line.delta_heterodimer,line.tumor_regression_ratio).statistic-.32781955)<1e-7
w=s[s.group=='whole'].set_index(['patient_id','treatment_stage'])
l=s[s.group=='lineage'].set_index(['patient_id','treatment_stage']).loc[w.index]
count_cols=['n_cells','full_library_sum']+col
z=w[count_cols]-l[count_cols];assert (z>=0).all().all()
a=w[['n_cells','full_library_sum']].join(l[['n_cells','full_library_sum']],rsuffix='_lineage')
a['whole_umis_per_cell']=a.full_library_sum/a.n_cells
a['lineage_umis_per_cell']=a.full_library_sum_lineage/a.n_cells_lineage
a['mono_macro_fraction']=a.n_cells_lineage/a.n_cells
a['lineage_library_fraction']=a.full_library_sum_lineage/a.full_library_sum
a=a.reset_index().merge(c[['patient_id','treatment_stage','monocyte_macrophage','spp1_macrophage','neutrophil','apc_dendritic','n_eligible_myeloid_cells']],on=['patient_id','treatment_stage'],validate='one_to_one',how='left')
assert np.array_equal(a.n_cells,a.n_eligible_myeloid_cells)
for k in ['monocyte_macrophage','spp1_macrophage','neutrophil','apc_dendritic']:a['cell_fraction_'+k]=a[k]/a.n_cells
assert np.allclose(a[[k for k in a if k.startswith('cell_fraction')]].sum(1),1)
out(a,'clinical_coverage_patientstage')
a=a.set_index(['patient_id','treatment_stage']).select_dtypes(include='number')
b=a.xs('Post',level=1)-a.xs('Pre',level=1)
b=b.join(whole[['tumor_regression_ratio','dmmr','combination_chemotherapy']])
vals=[]
def bci(x,y):
 x=x.rank().to_numpy() if False else np.asarray(x);y=np.asarray(y)
 q=stats.spearmanr(x,y).statistic
 rng=np.random.default_rng(42);i=rng.integers(len(x),size=(20000,len(x)))
 def cor(x,y):
  x=stats.rankdata(x,axis=1);y=stats.rankdata(y,axis=1);x-=x.mean(1)[:,None];y-=y.mean(1)[:,None]
  with np.errstate(invalid='ignore',divide='ignore'):return (x*y).sum(1)/np.sqrt((x*x).sum(1)*(y*y).sum(1))
 k=cor(x[i],y[i]);return q,*np.nanquantile(k,[.025,.975])
for label,gp in [('all20',b),('common10',b.loc[common])]:
 for k in [v for v in b if v not in ('tumor_regression_ratio','dmmr','combination_chemotherapy')]:
  v=gp[[k,'tumor_regression_ratio']].dropna()
  if len(v)>3 and v[k].nunique()>1:
   rho,lci,uci=bci(v[k],v.tumor_regression_ratio)
   vals.append(dict(population=label,metric=k,patients=len(v),rho=rho,lo=lci,hi=uci))
out(vals,'clinical_coverage_regression')
# Exact two-bin symmetric decomposition on linear CPM, distinct from original log score.
vv=[]
for pid in whole.index:
 ds=[]
 for table in (w,l,z):
  q=table.loc[pid].loc[['Pre','Post']]
  if (q.full_library_sum<=0).any():break
  ds.append((q.full_library_sum.to_numpy(),q[col].to_numpy()/q.full_library_sum.to_numpy()[:,None]*1e6))
 if len(ds)!=3:continue
 (lib,y),(l1,y1),(l2,y2)=ds
 assert np.allclose((l1[:,None]*y1+l2[:,None]*y2)/lib[:,None],y,atol=1e-8)
 wt=np.column_stack([l1/lib,l2/lib]); yy=np.stack([y1,y2],axis=1)
 within=(wt.mean(0)[:,None]*np.diff(yy,axis=0)[0]).sum(0)
 mixture=(np.diff(wt,axis=0)[0,:,None]*yy.mean(0)).sum(0)
 assert np.allclose(within+mixture,np.diff(y,axis=0)[0],atol=1e-8)
 vv.append(dict(patient=pid,common10=bool(common.loc[pid]),within_CPM=within.mean(),mix_CPM=mixture.mean(),whole_CPM=(within+mixture).mean(),regression=whole.loc[pid,'tumor_regression_ratio']))
v=pd.DataFrame(vv);out(v,'clinical_decomp_patients')
rr=[]
for label,q in [('positive_library_both_bins',v),('common10_and_complete_bins',v[v.common10])]:
 for k in ['within_CPM','mix_CPM','whole_CPM']:
  if len(q)>=5:
   r,lo,hi=bci(q[k],q.regression)
   rr.append(dict(population=label,patients=len(q),measure=k,median=q[k].median(),rho=r,lo=lo,hi=hi))
out(rr,'clinical_decomp_summary')
print('Clinical coverage/composition and two-bin identity complete',flush=True)
