"""Check normalization, gene dependence, sparse SPP1 and spatial label sensitivity."""
from src.common.context import *
from scipy import stats
from scipy.spatial import cKDTree
import anndata as ad
rna = module_from_script('rna_sensitivity_base', 'src/rna/states.py')
protein = module_from_script('protein_sensitivity_base', 'src/protein/definitions.py')

def main():
    # Independent neighborhood marker definitions use neither SPP1 nor HLA-DR.
    a = ad.read_h5ad(protein.H5AD)
    colon = a.obs['sample'].astype(str).eq('Colon').to_numpy()
    x = np.asarray(a.X[colon],dtype=float)
    markers = list(map(str,a.var_names))
    cells = pd.read_csv(OUT/'protein_cell_classification.tsv.gz',sep='\t')
    assert len(cells)==len(x)
    rows=[]
    for region,sub in cells[cells.is_tumor].groupby('region'):
        ix = sub.index.to_numpy(); local=x[ix]
        ranked = stats.rankdata(local,axis=0)/(len(local)+1)
        vals = {m:ranked[:,markers.index(m)] for m in markers}
        _, neighbors = cKDTree(sub[['x','y']].to_numpy()).query(sub[['x','y']].to_numpy(),k=22,workers=2)
        neighbors=np.array([r[r!=i][:20] for i,r in enumerate(neighbors)])
        marker_t = (vals['CD3']>=.9)&(vals['CD68']<.75)
        exposures = {'marker_T_fraction':marker_t[neighbors].mean(axis=1),'neighbor_CD3_rank':vals['CD3'][neighbors].mean(axis=1)}
        eligible = sub.assigned.eq('Macrophage').to_numpy()
        for subset in ['all','SPP1_upper_half']:
            mask=eligible.copy()
            if subset=='SPP1_upper_half':
                mask &= local[:,markers.index('SPP1')] >= np.median(local[eligible,markers.index('SPP1')])
            if mask.sum()<50: continue
            spp=local[mask,markers.index('SPP1')]; hla=local[mask,markers.index('HLADR')]
            for exposure,value in exposures.items():
                for adjustment in ['SPP1','SPP1_own_CD3']:
                    z=stats.rankdata(spp)[:,None]
                    if adjustment=='SPP1_own_CD3': z=np.column_stack([z,stats.rankdata(vals['CD3'][mask])])
                    rho=rna.partial_rho(value[mask],hla,z)
                    rows.append(dict(region=region,patient_id=sub.patient_id.iloc[0],subset=subset,exposure=exposure,
                        adjustment=adjustment,n_cells=int(mask.sum()),rho=rho,fisher_z=fisher(rho)))
    frame=pd.DataFrame(rows); save(frame,'protein_neighborhood_sensitivity_regions.tsv')
    keys=['subset','exposure','adjustment']
    patients=frame.groupby(keys+['patient_id']).fisher_z.mean().rename('patient_effect').reset_index()
    save(patients,'protein_neighborhood_sensitivity_patients.tsv')
    rows=[]
    for key,g in patients.groupby(keys):
        rows.append(dict(zip(keys,key)) | protein.infer_patient_effects(g.dropna(subset=['patient_effect']),'_'.join(key),'fisher_z'))
    save(pd.DataFrame(rows),'protein_neighborhood_sensitivity_summary.tsv')
    primary=pd.read_csv(OUT/'protein_neighborhood_patients.tsv',sep='\t')
    primary=primary[(primary.definition=='patient_crossfit') & (primary.adjustment=='SPP1') & (primary.k==20)]
    rows=[]
    for neighborhood,g in primary.groupby('neighborhood'):
        for patient_id in g.patient_id:
            rows.append(dict(neighborhood=neighborhood,omitted_patient=patient_id,**protein.infer_patient_effects(
                g[g.patient_id!=patient_id],'loo_'+str(patient_id)+neighborhood,'fisher_z')))
    save(pd.DataFrame(rows),'protein_spatial_leave_patient_out.tsv')
    print('Context sensitivity complete',flush=True)

if __name__=='__main__':
    main()
