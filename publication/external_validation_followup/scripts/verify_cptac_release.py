"""Identify which primary-study matrix the portal served using all four target rows and case labels."""
from pathlib import Path
import json,numpy as np,pandas as pd
from scipy.stats import spearmanr
p=Path(__file__).resolve().parents[1];src=p/'sources';res=p/'results'
cases=pd.read_csv(p/'work/cptac_portal_tissue_cases_local.csv',index_col=0)
samples=pd.DataFrame(json.loads((src/'study_release_samples.json').read_text(encoding='utf-8')))
assert set(cases.index)<=set(samples.loc[samples.sampleType.eq('Primary Solid Tumor'),'patientId'])
out=[]
for i,assay in enumerate(['tumour TMT unshared log ratio','normal TMT unshared log ratio','tumour-normal log2 fold change','tumour label-free unshared counts']):
 a=pd.read_csv(src/f'primary_coad_{i}.cct',sep='\t',index_col=0)
 for gene in cases:
    x=cases[gene]; y=a.reindex([gene]).iloc[0].reindex(x.index);keep=x.notna()&y.notna()
    out.append(dict(primary_matrix=assay,protein=gene,case_overlap=int(keep.sum()),finite_in_portal=x.notna().sum(),identical_nonmissing_set=x.notna().equals(y.notna()),exact_or_rounding_matches=int(np.isclose(x[keep],y[keep],atol=1e-6,rtol=0).sum()),rank_correlation=spearmanr(x[keep],y[keep]).statistic if keep.sum()>1 else None))
pd.DataFrame(out).to_csv(res/'cptac_study_matrix_check.csv',index=False)
print(pd.DataFrame(out).groupby('primary_matrix')[['case_overlap','exact_or_rounding_matches']].sum().to_string())
