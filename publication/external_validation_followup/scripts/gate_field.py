"""On the unchanged field, describe where centre matches are available and how matching affects readout concordance."""
from pathlib import Path
import json,numpy as np,pandas as pd
from scipy import ndimage as nd
from scipy.stats import spearmanr
root=Path(__file__).resolve().parents[1];old=root.parent/'additional_checks'
s=pd.read_csv(root.parents[2]/'results/refined/protein/spatial_cells.tsv.gz',sep='\t').query("region=='reg020'").reset_index(drop=True)
m=pd.read_csv(root/'work/reg020_local_matches.csv.gz');m.index=m.deposited_row-1
assert (s.loc[m.index,['x','y']].values==m[['x','y']].values).all()
meta=json.loads((old/'results/reg020_native_channel_metadata.json').read_text(encoding='utf-8'))
z=np.load(root/'results/reg020_reconstructed_labels.npz')['territory'];ids=np.arange(1,1+int(z.max()))
for c in ['FOLR2','HLADR','CD68']:
 pixels=np.memmap(old/'work/reg020_verified.tif',dtype='>u2',mode='r',shape=z.shape,offset=meta[c]['offset'])
 m[c]=nd.mean(pixels,z,ids)[m.new_nucleus_id.to_numpy()-1]
rows=[];coabundance=[]
for cat,flag in [('all',np.ones(len(s),bool))]+[(g,s[g].isin([True,1,'True']).values) for g in ['marker_gate','folr2_excluded_crossfit','retained_anchor_classifier','author_macrophage']]:
 idx=m.index[flag[m.index]]
 assert len(idx)>1
 row=dict(selection=cat,deposited=int(sum(flag)),matched=len(idx),coverage=len(idx)/sum(flag))
 for c in ['FOLR2','HLADR','CD68']:row[c+'_cross_measure_rho']=spearmanr(m.loc[idx,c],s.loc[idx,c]).statistic
 rows.append(row)
 for label,objects in [('all_deposited',s.loc[flag]),('matched_deposited',s.loc[idx]),('matched_reconstructed',m.loc[idx])]:
    rho=spearmanr(objects.FOLR2,objects.HLADR).statistic
    coabundance.append(dict(field='reg020',selection=cat,source=label,objects=len(objects),unadjusted_FOLR2_HLADR_rho=rho))
pd.DataFrame(rows).to_csv(root/'results/reg020_match_by_macrophage_definition.csv',index=False)
pd.DataFrame(coabundance).to_csv(root/'results/reg020_same_cell_measurement_check.csv',index=False)
print(pd.DataFrame(rows).round(3).to_string(index=False))
