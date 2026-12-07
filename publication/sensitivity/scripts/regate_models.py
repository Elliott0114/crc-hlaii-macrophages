"""Separate the measurement change from reclassification on the same integer-correction scale."""
from pathlib import Path
import sys
import numpy as np,pandas as pd
out=Path(__file__).resolve().parents[1];base=out.parent;old=base/'ambient_and_spatial';proj=out.parents[2]
source=proj/'reports/external_rna'
sys.path.insert(0,str(proj/'reports/primary/scripts'))
from prepare_data import scores
from rna_identity import fit_population
from common import fisher
mp=pd.read_csv(source/'inputs/GSE294300_patient_map.csv').query("tissue=='tumour'").set_index('sample_id')
coverage=[];frames={};populations=['strict_macrophage','strict_monocyte_marker_low']
def membership(fr,pop):return fr.strict_macrophage if pop=='strict_macrophage' else fr.strict_macrophage & ~fr.identity_monocyte
for sample,row in mp.iterrows():
    w=out/'work'/sample;assert (w/'verified').exists()
    datasets={}
    for key in ['raw','corrected']:
        dat=pd.read_csv(w/(key+'.tsv.gz'),sep='\t');ids=dat.pop('barcode');total=dat.pop('total_umi').to_numpy()
        meta=pd.DataFrame(dict(barcode=ids,sample_id=sample,donor_id=row.donor_id,study_id='GSE294300'))
        datasets[key]=scores(meta,dat.to_numpy(),dat.columns.tolist(),total)
    a,b=datasets['raw'],datasets['corrected'];assert a.barcode.equals(b.barcode)
    for pop in populations:
        oldmask=membership(a,pop);newmask=membership(b,pop)
        coverage.append(dict(sample=sample,patient=row.donor_id,population=pop,source_QC=len(a),old=int(oldmask.sum()),corrected_gate=int(newmask.sum()),both=int((oldmask&newmask).sum()),old_only=int((oldmask&~newmask).sum()),corrected_only=int((newmask&~oldmask).sum())))
        for tag,mask in [('old',oldmask),('new',newmask),('intersection',oldmask&newmask)]:
            for transform,df in datasets.items():
                frames.setdefault((tag,transform,pop),[]).append(df.loc[mask].copy())
rows=[]
for (tag,measurement,pop),g in frames.items():
    fit=fit_population(pd.concat(g,ignore_index=True),pop).query("target in ['inflammatory','S100A9'] & model=='expanded'").copy()
    rows.append(fit.assign(arm=tag+'_'+measurement))
patient=pd.concat(rows,ignore_index=True)
prev=pd.read_csv(old/'results/ambient_patient_models.csv.gz').query("target in ['inflammatory','S100A9'] & model=='expanded' and method in ['uncorrected','soupx_integer']").copy()
prev['arm']=prev.method.map({'uncorrected':'old_raw','soupx_integer':'old_corrected'})
keys=['donor_id','population','target','endpoint','arm']
comp=prev.merge(patient,on=keys,suffixes=('_old','_new'),validate='one_to_one')
assert len(comp)==len(prev)
np.testing.assert_allclose(comp.rho_old,comp.rho_new,atol=1e-12,rtol=0,equal_nan=True)
assert (comp.reason_old==comp.reason_new).all()
patient.to_csv(out/'results/regate_patient_models.csv.gz',index=False)
flow=pd.DataFrame(coverage);flow.to_csv(out/'results/regate_patient_flow.csv',index=False);flow.groupby('population')[['source_QC','old','corrected_gate','both','old_only','corrected_only']].sum().reset_index().to_csv(out/'results/regate_flow_summary.csv',index=False)
summary=[];diffs=[];ledger=[]
arms=['old_raw','old_corrected','new_raw','new_corrected','intersection_raw','intersection_corrected']
for (pop,ep,tar),g in patient.groupby(['population','endpoint','target']):
    val=g.pivot(index='donor_id',columns='arm',values='rho').reindex(index=mp.donor_id,columns=arms)
    eligible=g.pivot(index='donor_id',columns='arm',values='common_estimable').reindex_like(val).eq(True)&val.notna()
    val=val.where(eligible);nn=g.pivot(index='donor_id',columns='arm',values='n_cells').reindex_like(val).fillna(0).astype(int)
    reasons=g.pivot(index='donor_id',columns='arm',values='reason').reindex_like(val).fillna('no_selected_cells')
    common=val.notna().all(axis=1)
    for donor in val.index:
        row=dict(donor=donor,population=pop,target=tar,endpoint=ep,common_estimable=bool(common.loc[donor]))
        for ar in arms:row[ar+'_reason']=reasons.at[donor,ar];row[ar+'_cells']=nn.at[donor,ar]
        ledger.append(row)
    for frame in ['arm_estimable','all_arms_common']:
        combined={}
        for a in arms:
            cohort=val[a].dropna() if frame=='arm_estimable' else val.loc[common,a]
            n=len(cohort)
            if n==0:continue
            draws=np.random.default_rng(42).integers(n,size=(20000,n));z=fisher(cohort.to_numpy())
            e=np.tanh(z.mean());rep=np.tanh(z[draws].mean(axis=1));lo,hi=np.quantile(rep,[.025,.975])
            summary.append(dict(population=pop,endpoint=ep,target=tar,frame=frame,arm=a,patients=n,cells=int(nn.loc[cohort.index,a].sum()),estimate=e,lo=lo,hi=hi))
            combined[a]=(e,rep)
        if frame=='all_arms_common' and len(combined)==6:
            for left,right in [('old_corrected','old_raw'),('new_corrected','old_corrected'),('new_raw','old_raw'),('new_corrected','new_raw'),('intersection_corrected','intersection_raw'),('new_corrected','old_raw')]:
                el,bl=combined[left];er,br=combined[right]
                l,h=np.quantile(bl-br,[.025,.975])
                diffs.append(dict(population=pop,endpoint=ep,target=tar,patients=int(common.sum()),lhs=left,rhs=right,difference=el-er,lo=l,hi=h))
pd.DataFrame(summary).to_csv(out/'results/regate_effect_summary.csv',index=False)
pd.DataFrame(diffs).to_csv(out/'results/regate_paired_changes.csv',index=False)
pd.DataFrame(ledger).to_csv(out/'results/regate_estimability.csv',index=False)
print('Verified archived raw and integer-corrected estimates/estimability on',len(comp),'patient-model rows.')
print(pd.DataFrame(summary).query("population=='strict_monocyte_marker_low' and target=='inflammatory' and endpoint=='HLAII'").to_string(index=False))
