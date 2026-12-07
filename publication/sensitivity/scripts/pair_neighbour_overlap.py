"""Resolve shared neighbours algebraically on exactly the already published/frozen local pairs."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
out=Path(__file__).resolve().parents[1];proj=out.parents[2];q=out.parent/'ambient_and_spatial/results'
orig=pd.read_csv(proj/'results/refined/protein/spatial_cells.tsv.gz',sep='\t',usecols=['x','y','region','patient_id','cell_row','author_cell_type','totalT']).rename(columns={'patient_id':'patient','cell_row':'uid'})
orig['tcell']=orig.author_cell_type.isin(['CD4T','CD8T','Treg'])
p0=pd.read_csv(q/'spatial_exchange_pairs.csv').rename(columns={'high_cell_row':'high','low_cell_row':'low'})
m={'HLA-DR - MHC-II:Cyc_5_ch_2':'hla','CD163 - macrophages:Cyc_17_ch_3':'cd163','CD68 - macrophages:Cyc_18_ch_4':'cd68','CD3 - T cells:Cyc_16_ch_4':'cd3','Cytokeratin - epithelia:Cyc_10_ch_2':'ck','X:X':'x','Y:Y':'y','File Name':'region','ClusterName':'cell','patients':'patient','CellID':'uid'}
raw=proj/'reports/external_rna/downloads/schurch_raw.csv'
ext=pd.read_csv(raw,usecols=list(m)).rename(columns=m).sort_values('uid')
ext=ext[ext.cell.ne('dirt')&np.isfinite(ext[['x','y','hla','cd163','cd68','cd3','ck']]).all(axis=1)].copy()
ext['tcell']=ext.cell.isin(['CD8+ T cells','CD4+ T cells CD45RO+','Tregs','CD4+ T cells','CD3+ T cells','CD4+ T cells GATA3+'])
p1=pd.read_csv(out/'results/external_spatial_pairs.csv').rename(columns={'core':'region'})
rows=[]
for cohort,source,pairs in [('Matusiak',orig,p0),('Schurch',ext,p1)]:
    for (patient,region),batch in pairs.groupby(['patient','region']):
        g=source.loc[(source.region==region)&(source.patient==patient)]
        ids=pd.Index(g.uid); idx=ids.get_indexer(np.unique(batch[['low','high']].to_numpy()));assert (idx>=0).all()
        xy=g[['x','y']].to_numpy();active=g.tcell.to_numpy()
        nn=cKDTree(xy).query(xy[idx],k=32)[1]
        neigh={ids[i]:set(arr[arr!=i][:20]) for i,arr in zip(idx,nn)};assert all(len(n)==20 for n in neigh.values())
        for row in batch.itertuples():
            a=neigh[row.high];b=neigh[row.low];over=a&b
            only_a=int(sum(bool(active[k]) for k in a-b));only_b=int(sum(bool(active[k]) for k in b-a))
            assert abs(100*(only_a-only_b)/20-row.difference_pp)<1e-10
            rows.append(dict(cohort=cohort,patient=patient,region=region,overlap=len(over),t_in_overlap=int(sum(bool(active[k]) for k in over)),high_unique_T=only_a,low_unique_T=only_b,effect_pp=row.difference_pp))
r=pd.DataFrame(rows);r.to_csv(out/'results/neighbour_overlap_local_pairs.csv',index=False)
summ=[]
for cohort,g in r.groupby('cohort'):
    assert len(g)=={'Matusiak':181,'Schurch':180}[cohort]
    summ.append(dict(cohort=cohort,pairs=len(g),patients=g.patient.nunique(),regions=g.region.nunique(),median_shared=g.overlap.median(),q25_shared=g.overlap.quantile(.25),q75_shared=g.overlap.quantile(.75),min_shared=g.overlap.min(),max_shared=g.overlap.max(),all_twenty_shared=(g.overlap==20).sum(),within_pair_identity_verified=len(g),patient_equal_pp=g.groupby(['patient','region']).effect_pp.mean().groupby(level=0).mean().mean()))
pd.DataFrame(summ).to_csv(out/'results/neighbour_overlap_summary.csv',index=False);print(pd.DataFrame(summ).to_string(index=False))
