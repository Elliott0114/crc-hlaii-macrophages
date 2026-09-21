"""Post-result review sensitivity for shared non-target protein-panel variation."""
from src.common.matching import *
import anndata as ad
from src.protein.neighborhoods import RELATIONS,base

def main():
    cells=pd.read_csv(OUT/'protein_spatial_cells.tsv.gz',sep='\t')
    a=ad.read_h5ad(base.H5AD)
    x=np.asarray(a.X[a.obs['sample'].astype(str).eq('Colon').to_numpy()],float)
    features=[i for i,m in enumerate(a.var_names) if m not in ['FOLR2','SPP1','HLADR']]
    rows=[]
    for region,g in cells.groupby('region'):
        for definition in ['marker_gate','folr2_excluded_crossfit','author_macrophage']:
            sub=g[g[definition]].copy()
            if len(sub)<50:continue
            bg=rank_columns(x[sub.cell_row.to_numpy()][:,features]).mean(axis=1)/(len(sub)+1)
            for relation in ['FOLR2_HLADR','FOLR2_totalT','HLADR_totalT_FOLR2']:
                aa,bb,cc=RELATIONS[relation]
                cov=np.column_stack([rank_columns(sub[cc]),bg,bg**2])
                rho=partial(sub[aa],sub[bb],cov)
                rows.append(dict(region=region,patient_id=sub.patient_id.iloc[0],definition=definition,relation=relation,
                                 n_cells=len(sub),rho=rho,effect=fisher(rho)))
    d=pd.DataFrame(rows);patients=[];summaries=[]
    for (definition,relation),g in d.groupby(['definition','relation']):
        p=g.groupby('patient_id',as_index=False).agg(effect=('effect','mean'),n_regions=('effect','count'))
        patients.append(p.assign(definition=definition,relation=relation))
        summaries.append(dict(definition=definition,relation=relation,**summary(p,study='patient_id',correlation=True)))
    save(d,'protein_panel_regions.tsv');save(pd.concat(patients,ignore_index=True),'protein_panel_patients.tsv')
    result=pd.DataFrame(summaries);save(result,'protein_panel_summary.tsv')
    print(result.to_string(index=False),flush=True)

if __name__=='__main__':main()
