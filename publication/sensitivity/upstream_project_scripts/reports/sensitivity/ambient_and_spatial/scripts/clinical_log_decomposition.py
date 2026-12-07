"""Patient-paired three-factor decomposition of the original six-chain log pseudobulk score."""
from pathlib import Path
from itertools import permutations
import numpy as np
import pandas as pd
from scipy.stats import rankdata,spearmanr
out=Path(__file__).resolve().parents[1]
data=out.parents[2]/'results/refined/clinical'
s=pd.read_csv(data/'patient_stage_values.tsv',sep='\t')
x=pd.read_csv(data/'longitudinal_patients.tsv',sep='\t')
HLA=['HLA-DRA','HLA-DRB1','HLA-DPA1','HLA-DPB1','HLA-DQA1','HLA-DQB1']
cols=['n_cells','full_library_sum']+['raw_count_'+g for g in HLA]
def table(kind):return s[s.compartment.eq(kind)].set_index(['patient_id','treatment_stage'])[cols].sort_index()
whole=table('eligible_myeloid');lineage=table('macrophage_lineage');other=whole-lineage
assert len(whole)==40 and (other.to_numpy()>=0).all()
w=x[x.compartment.eq('eligible_myeloid')].set_index('patient_id')
l=x[x.compartment.eq('macrophage_lineage')].set_index('patient_id')
common=w.both_ge20 & l.both_ge20;assert len(w)==20 and common.sum()==10
names=['recovered_cell_mix','library_per_recovered_cell','gene_abundance_within_bins']
rows=[];excluded=[]
for pid,ref in w.iterrows():
    profiles=[]
    for stage in ['Pre','Post']:
        g=np.stack([b.loc[(pid,stage)].to_numpy(float) for b in [lineage,other]])
        if np.any(g[:,:2]<=0):break
        profiles.append([g[:,0]/g[:,0].sum(),g[:,1]/g[:,0],g[:,2:]/g[:,1,None]])
    if len(profiles)<2:
        excluded.append(pid);continue
    def score(v):
        fraction,quality,abundance=[profiles[t][j] for j,t in enumerate(v)]
        library_weight=fraction*quality
        return np.log1p(1e6*((library_weight/library_weight.sum())@abundance)).mean()
    s0=score([0,0,0]);s1=score([1,1,1])
    assert np.allclose([s0,s1,s1-s0],[ref.pre_heterodimer,ref.post_heterodimer,ref.delta_heterodimer],atol=1e-12,rtol=0)
    order_terms=[]
    for order in permutations(range(3)):
        active=[0,0,0];start=s0;increment=np.zeros(3)
        for j in order:
            active[j]=1;value=score(active);increment[j]=value-start;start=value
        order_terms.append(increment)
    phi=np.mean(order_terms,axis=0)
    assert abs(phi.sum()-(s1-s0))<1e-12
    rows.append(dict(patient=pid,common10=bool(common.loc[pid]),response=ref.tumor_regression_ratio,
                     total_change=s1-s0,**dict(zip(names,phi)),
                     pre_lineage=int(lineage.loc[(pid,'Pre'),'n_cells']),post_lineage=int(lineage.loc[(pid,'Post'),'n_cells'])))
df=pd.DataFrame(rows);df.to_csv(out/'results/clinical_log_contributions_patients.csv',index=False)
summary=[]
for pop,b in [('all_complete',df),('common_coverage',df[df.common10])]:
    idx=np.random.default_rng(42).integers(len(b),size=(20000,len(b)))
    def rank_correlation(v,y):
        a=rankdata(v,axis=1);z=rankdata(y,axis=1);a-=a.mean(1,keepdims=True);z-=z.mean(1,keepdims=True)
        den=np.sqrt((a*a).sum(1)*(z*z).sum(1))
        return np.divide((a*z).sum(1),den,out=np.full(len(a),np.nan),where=den>0)
    for m in ['total_change',*names]:
        vals=b[m].to_numpy();resp=b.response.to_numpy()
        rho=float(spearmanr(vals,resp).statistic);sims=rank_correlation(vals[idx],resp[idx])
        summary.append(dict(population=pop,patients=len(b),metric=m,median_log_change=np.median(vals),
                            regression_rho=rho,pointwise_low=np.nanquantile(sims,.025),pointwise_high=np.nanquantile(sims,.975),
                            usable_bootstrap=int(np.isfinite(sims).sum())))
print('Patients excluded for missing compartment',len(excluded))
pd.DataFrame(summary).to_csv(out/'results/clinical_log_contributions_summary.csv',index=False)
print(pd.DataFrame(summary).round(3).to_string(index=False))
