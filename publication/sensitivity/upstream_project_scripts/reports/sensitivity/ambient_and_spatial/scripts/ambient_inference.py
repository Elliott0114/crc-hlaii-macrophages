"""Reproduce original and refit both corrected matrices on identical frozen cells, then paired patients."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parents[1];project=out.parents[2]
prev=project/'reports/external_rna'
sys.path.insert(0,str(project/'reports/primary/scripts'))
from common import fisher
from prepare_data import scores
from rna_identity import fit_population
frozen=pd.read_csv(prev/'results/GSE294300_cells.csv.gz',float_precision='round_trip')
old=pd.read_csv(prev/'results/GSE294300_patient_results.csv',float_precision='round_trip')
diag=pd.read_csv(out/'results/ambient_fit_diagnostics.csv')
frames={key:[] for key in ['uncorrected','soupx_fractional','soupx_integer']}
assert len(diag)==18
for sample in diag['sample']:
    d=out/'work/ambient'/sample
    ids=frozen.loc[frozen.sample_id.eq(sample)].copy().set_index('barcode',verify_integrity=True)
    for key in frames:
        if not (d/(key+'.tsv')).is_file():continue
        dat=pd.read_csv(d/(key+'.tsv'),sep='\t',float_precision='round_trip').set_index('barcode',verify_integrity=True)
        assert set(dat.index)==set(ids.index)
        if len(ids)==0:continue
        dat=dat.loc[ids.index];total=dat.pop('total_umi').to_numpy()
        meta=ids[['study_id','donor_id','sample_id']].reset_index()
        frame=scores(meta,dat.to_numpy(),list(dat.columns),total)
        assert np.isfinite(frame.background_umi).all()
        frame['original_low']=~ids.identity_monocyte.to_numpy()
        frames[key].append(frame)
tables=[]
for key,lst in frames.items():
    if not lst:continue
    f=pd.concat(lst,ignore_index=True)
    for pop,ff in [('strict_macrophage',f),('strict_monocyte_marker_low',f.loc[f.original_low])]:
        tables.append(fit_population(ff,pop).assign(method=key))
tab=pd.concat(tables,ignore_index=True)
keys=['donor_id','population','endpoint','target','model']
same=old.merge(tab.query("method=='uncorrected'"),on=keys,suffixes=('_archived','_now'),validate='one_to_one')
assert len(same)==len(old)
assert (same.reason_archived==same.reason_now).all()
np.testing.assert_allclose(same.rho_archived,same.rho_now,rtol=0,atol=1e-11,equal_nan=True)
tab.to_csv(out/'results/ambient_patient_models.csv.gz',index=False,float_format='%.17g')
rows=[]
t=tab.query("model=='expanded' and target in ['inflammatory','S100A9']")
for (pop,ep,target),g in t.groupby(['population','endpoint','target']):
    for key in ['soupx_fractional','soupx_integer']:
        wide=g.pivot(index='donor_id',columns='method',values='rho')
        flags=g.pivot(index='donor_id',columns='method',values='common_estimable')
        if key not in wide:continue
        paired=wide.loc[flags['uncorrected'].eq(True)&flags[key].eq(True),['uncorrected',key]].dropna()
        if paired.empty:continue
        n=len(paired);draw=np.random.default_rng(42).integers(n,size=(20000,n))
        z=fisher(paired.to_numpy())
        rep=np.tanh(z[draw].mean(axis=1));estimate=np.tanh(z.mean(axis=0))
        boot=np.column_stack([rep,rep[:,1]-rep[:,0]])
        ci=np.quantile(boot,[.025,.975],axis=0)
        q=dict(population=pop,endpoint=ep,target=target,corrected_method=key,studies=1,patients=n,
               same_cells=int(g[g.method.eq('uncorrected')&g.donor_id.isin(paired.index)].n_cells.sum()))
        for j,(name,e) in enumerate(zip(['raw','corrected','paired_change'],[estimate[0],estimate[1],estimate[1]-estimate[0]])):
            q.update({name:e,name+'_low':ci[0,j],name+'_high':ci[1,j]})
        rows.append(q)
pd.DataFrame(rows).to_csv(out/'results/ambient_paired_summary.csv',index=False)
print('Original numerical checks',len(same),'patient/model rows; max absolute error',np.nanmax(np.abs(same.rho_archived-same.rho_now)))
print(pd.DataFrame(rows).query("target=='inflammatory' and endpoint=='HLAII'").to_string(index=False))
