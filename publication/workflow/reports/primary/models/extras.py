from common import RUN,ROOT,BASE,KNOWN,DEFS,partial,summary,fisher
import numpy as np,pandas as pd
from scipy import sparse,stats
from pathlib import Path
import itertools
O=Path(__file__).resolve().parent
def out(x,n):pd.DataFrame(x).to_csv(O/(n+'.csv'),index=False)
D=RUN/'results/rna'
f=pd.read_csv(D/'main_cells.csv.gz',low_memory=False)
A=sparse.load_npz(D/'main_canonical_counts.npz')
G=pd.read_csv(D/'canonical_features.csv')
gid=pd.Series(range(len(G)),index=G.gene_symbol)
# Use published CRC marker panel named by Qi et al., not the full cluster signature. For the
# endpoint-independent biological follow-up use the submitted loading module with CD74 removed.
sets={'Qi_SPP1_marker_panel':['C1QC','MRC1','STAT1','PPARG'],
      'loading_without_HLAII_endpoint':['CTSS','IFI30','HLA-DMA','HLA-DMB']}
cols=sorted(set(sum(sets.values(),[])+['IRF1','STAT1','CIITA']+DEFS['endpoints']['HLAII']))
assert set(cols)<=set(gid.index)
x=pd.DataFrame(np.log1p(A[:,gid.loc[cols]].toarray()/f.total_umi.to_numpy()[:,None]*1e4),columns=cols)
assert np.allclose(x[DEFS['endpoints']['HLAII']].mean(1),f.HLAII,atol=1e-10)
f['HLA4']=x[['HLA-DRA','HLA-DRB1','HLA-DPA1','HLA-DPB1']].mean(1)
for g in ['CIITA','IRF1','STAT1']:f[g]=x[g]
q=[]
for name,gs in sets.items():
 f[name]=x[gs].mean(1)
 overlap=set(gs)&set(sum((DEFS['controls'][k] for k in KNOWN),[]))
 disjoint=sorted(set(gs)-overlap)
 f[name+'_disjoint']=x[disjoint].mean(1)
 q.append(dict(set=name,genes=';'.join(gs),covariate_overlap=';'.join(sorted(overlap)),disjoint=';'.join(disjoint)))
out(q,'pathway_definitions')
res=[]
for (s,p),g in f.groupby(['study_id','donor_id']):
 for xx,e,ctrl in [('Qi_SPP1_marker_panel','HLAII',BASE),
                   ('Qi_SPP1_marker_panel_disjoint','HLAII',BASE+KNOWN),
                   ('loading_without_HLAII_endpoint','HLAII',BASE+KNOWN),
                   ('CIITA','HLA4',BASE+KNOWN),('IRF1','HLA4',BASE+['C1Q','monocyte_associated']),
                   ('STAT1','HLA4',BASE+['C1Q','monocyte_associated']),
                   ('resident_associated','loading_without_HLAII_endpoint_disjoint',BASE+KNOWN+['inflammatory']),
                   ('inflammatory','loading_without_HLAII_endpoint_disjoint',BASE+KNOWN+['resident_associated'])]:
  res.append(dict(study_id=s,donor_id=p,target=xx,outcome=e,model=';'.join(ctrl),**partial(g,xx,e,ctrl)))
res=pd.DataFrame(res);out(res,'pathway_patients');res['effect']=fisher(res.rho)
out([dict(target=x,outcome=e,model=c,**summary(g,correlation=True)) for (x,e,c),g in res.groupby(['target','outcome','model'])],'pathway_summary')
# Patient sign randomization: flip patient contrasts as clusters; does not null spatial organization.
a=pd.read_csv(O/'codex_anatomy_regions.csv'); rr=[]
for h,g in a.groupby('method'):
 v=g.groupby('patient').conditioned_pp.mean().to_numpy()
 signs=np.array(list(itertools.product([-1,1],repeat=len(v))),dtype=np.int8)
 null=np.mean(signs*v,axis=1)
 rr.append(dict(model=h,patients=len(v),same_patient_signed_contrast_p=np.mean(np.abs(null)>=abs(v.mean())-1e-10)))
out(rr,'codex_patient_signflip')
# Explore fixed partitions and paired differences, reporting common patient coverage explicitly.
st=pd.read_csv(ROOT/'results/atlas/state_patient_decomposition.tsv',sep='\t')
main=st.query("endpoint=='HLAII' and k==4 and mincell==5")[['study_id','donor_id']].drop_duplicates()
cov=pd.read_csv(D/'retained_excluded_77_patients.csv')
print('coverage schema:',list(cov))
cohort=pd.read_csv(RUN/'results/reproduction/cohort_flow.csv')
cohort.to_csv(O/'figure1_flow_values.csv',index=False)
print('additional outcomes ready',flush=True)
