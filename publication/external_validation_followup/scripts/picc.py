"""Rebuild paired tumour pseudobulks directly from the archived, source-mapped PICC count matrices."""
from pathlib import Path
import importlib.util,json,hashlib
from threadpoolctl import threadpool_limits
import numpy as np
import pandas as pd
from openpyxl import load_workbook

out=Path(__file__).resolve().parents[1];proj=out.parents[2];tables=proj/'results/manuscript_tables'
spec=importlib.util.spec_from_file_location('pinned_picc',proj/'scripts/picc_counts.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
m.ALL_GENES=[*m.ALL_GENES,'SPP1']
genes=m.MODULES['surface_mhcii_heterodimers'];assert len(genes)==6
book=load_workbook(out/'sources/picc_s1.xlsx',read_only=True,data_only=True)
rows=list(book.active.values);patients={r[1]:r for r in rows[3:] if isinstance(r[1],str) and r[1].startswith('P')}
assert len(patients)==19
both={pid for pid,r in patients.items() if r[8:10]==('Y','Y')};assert len(both)==8
old=pd.read_csv(tables/'gse205506_antigen_machinery_sample_features.csv',dtype={'sample_id':str})
inventory=pd.read_csv(m.SAMPLE_INVENTORY,dtype={'sample_id':str})
key=['patient_id','sample_id'];col=['sampling_stage','treatment_response','pcr','regimen_class','colon_only']
raw=inventory.merge(old.query("qc_scenario=='primary_robust_mito'")[key+col],on=key,validate='one_to_one')
cases=raw[raw.patient_id.isin(both)&raw.sampling_stage.isin(['pre_treatment_tumor','post_treatment_tumor'])]
assert len(cases)==16 and cases.groupby('patient_id').size().eq(2).all() and cases.groupby(['patient_id','sampling_stage']).size().eq(1).all()
comparison=[];inputs=[];result=[]
with threadpool_limits(limits=2):
    for _,sample in cases.iterrows():
        assert patients[sample.patient_id][11]==sample.treatment_response
        for name in ['matrix_file','features_file']:
            path=proj/sample[name]
            with path.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
            inputs.append(dict(file=sample[name],sha256=h,bytes=path.stat().st_size))
        outputs,_=m.extract_sample(sample)
        row=next(x for x in outputs if x['qc_scenario']=='primary_robust_mito')
        assert row['gene_SPP1']==np.log1p(row['raw_gene_SPP1']/row['myeloid_library_sum']*1e6)
        ref=old[(old.sample_id==row['sample_id'])&(old.qc_scenario=='primary_robust_mito')].iloc[0]
        cols=['myeloid_library_sum','n_myeloid_cells']+['raw_gene_'+g for g in genes]
        assert all(row[k]==ref[k] for k in cols)
        y=np.array([row['raw_gene_'+g] for g in genes]);score=float(np.log1p(1e6*y/row['myeloid_library_sum']).mean())
        np.testing.assert_allclose(score,ref.module_surface_mhcii_heterodimers,atol=1e-12,rtol=0)
        result.append({**{k:row[k] for k in ['patient_id','sampling_stage','pcr','regimen_class','raw_gene_SPP1','gene_SPP1',*cols]},'six_chain':score})
        print('verified stage',len(result),'of',len(cases),flush=True)
s=pd.DataFrame(result);s.to_csv(out/'work/picc_stages_local.csv',index=False)
d=s.pivot(index='patient_id',columns='sampling_stage',values=['six_chain','n_myeloid_cells'])
p=pd.DataFrame({'pre_cells':d['n_myeloid_cells']['pre_treatment_tumor'],'post_cells':d['n_myeloid_cells']['post_treatment_tumor'],'pre':d['six_chain']['pre_treatment_tumor'],'post':d['six_chain']['post_treatment_tumor']})
p['change']=p.post-p.pre;p['pcr']=s.groupby('patient_id').pcr.first();p.to_csv(out/'work/picc_patients_local.csv')
rows=[]
for tag,g in [('all_source_pairs',p),('both_at_least20',p[(p.pre_cells>=20)&(p.post_cells>=20)])]:
    non=g[g.pcr==0]; n=len(g);idx=np.random.default_rng(42).integers(n,size=(20000,n));y=g.change.to_numpy()
    l,h=np.quantile(np.median(y[idx],axis=1),[.025,.975])
    rows.append(dict(frame=tag,patients=n,pcr=int(g.pcr.sum()),non_pcr=len(non),pre_cells=int(g.pre_cells.sum()),post_cells=int(g.post_cells.sum()),positive_change=int((g.change>0).sum()),median=float(np.median(y)),median_boot_lo=l,median_boot_hi=h,pcr_median=float(g[g.pcr==1].change.median()),nonpcr_median=float(non.change.median()),nonpcr_ascending_rank=float(g.change.rank().loc[non.index[0]]) if len(non)==1 else None))
pd.DataFrame(rows).to_csv(out/'results/picc_paired_six_chain.csv',index=False);pd.DataFrame(inputs).to_csv(out/'work/picc_matrix_sha.csv',index=False)
print(pd.DataFrame(rows).round(4).to_string(index=False))
