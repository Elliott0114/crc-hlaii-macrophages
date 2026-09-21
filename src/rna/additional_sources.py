"""Apply frozen RNA relations in source families outside the original external frame."""
from src.common.context import *
import json
import h5py
from scipy import sparse, stats
from statsmodels.stats.multitest import multipletests
rna=module_from_script('extension_source_base','src/rna/context.py')
inventory=module_from_script('atlas_inventory_source','src/data/atlas_metadata.py')

def main():
    obs=pd.read_csv(OLD/'atlas_myeloid_metadata.tsv.gz',sep='\t',low_memory=False)
    original=pd.read_csv(OLD/'state_cell_metrics.tsv.gz',sep='\t',usecols=['study_id','donor_id'])
    excluded=set(original.study_id)|{'Wu_2022_Cancer_Discov','Lee_2020_Nat_Genet','Zhang_2020_Cell',
        'Khaliq_2022_Genome_Biol','Chen_2024_Cancer_Cell','Li_2023_Cancer_Cell','Wang_2023_Sci_Adv',
        'Wang_2021_Adv_Sci'}  # SMART-seq read counts do not meet the UMI-depth contract.
    obs=obs[(obs.cell_type_middle_crc_atlas=='Macrophage')&(obs.sample_type=='tumor')&
        (obs.matrix_type=='raw counts')&(obs.treatment_status_before_resection=='naive')&~obs.study_id.isin(excluded)]
    obs=obs[obs.medical_condition.eq('colorectal cancer')&~obs.disease.eq('normal')&
        obs.tissue.isin(['transverse colon','sigmoid colon','rectum','ascending colon','descending colon',
            'rectosigmoid junction','caecum','hepatic cecum','right colon','colon'])].sort_values('atlas_row').reset_index(drop=True)
    assert not set(obs.study_id)&excluded
    save(obs.groupby('study_id').agg(patients=('donor_id','nunique'),cells=('atlas_row','size'),doi=('study_doi','first')).reset_index(),'additional_source_metadata_frame.tsv')
    genes=sorted(set(['SPP1','CXCL9']+sum(MODULES.values(),[])+sum(rna.CONTEXT.values(),[])))
    mapping=pd.read_csv(OLD/'atlas_macrophage_features.tsv',sep='\t').sort_values(
        ['atlas_n_cells','gene_index'],ascending=[False,True]).drop_duplicates('gene_symbol').set_index('gene_symbol').gene_index
    selected=obs.atlas_row.to_numpy(); windows=[]; lo=prev=int(selected[0])
    for row in selected[1:]:
        if row-prev>6 or row-lo>=500:
            windows.append((lo,prev));lo=int(row)
        prev=int(row)
    windows.append((lo,prev)); counts=[]; total=[]
    with h5py.File(inventory.ATLAS,'r') as f:
        ptr=f['raw/X/indptr'][:].astype(np.int64); ng=int(f['raw/X'].attrs['shape'][1])
        for a,b in windows:
            start,end=int(ptr[a]),int(ptr[b+1]); vals=f['raw/X/data'][start:end]
            assert np.isfinite(vals).all() and (vals>=0).all() and np.equal(vals,np.rint(vals)).all()
            mat=sparse.csr_matrix((vals,f['raw/X/indices'][start:end],ptr[a:b+2]-start),shape=(b-a+1,ng))
            ix=selected[np.searchsorted(selected,a):np.searchsorted(selected,b+1)]-a
            counts.append(mat[ix][:,mapping.loc[genes].to_numpy()].toarray())
            total.append(np.asarray(mat[ix].sum(axis=1)).ravel())
    count=np.vstack(counts); obs['total_umi']=np.concatenate(total)
    mask=obs.total_umi.ge(1500).to_numpy(); obs=obs[mask].reset_index(drop=True);count=count[mask]
    obs['n_eligible']=obs.groupby(['study_id','donor_id']).atlas_row.transform('size')
    mask=obs.n_eligible.ge(20).to_numpy(); obs=obs[mask].reset_index(drop=True);count=count[mask]
    values=pd.DataFrame(np.log1p(count/obs.total_umi.to_numpy()[:,None]*1e4),columns=genes)
    background=obs.total_umi.to_numpy()-count.sum(axis=1)
    assert (background>0).all()
    save(obs,'additional_source_cells.tsv.gz'); save(pd.DataFrame(count,columns=genes),'additional_source_target_counts.tsv.gz')
    rows=[]
    for (study,donor),g in obs.groupby(['study_id','donor_id']):
        ix=g.index; cov=stats.rankdata(background[ix])[:,None]
        for target,gs in {'SPP1':['SPP1'],'resident_associated':rna.CONTEXT['resident_associated'],'inflammatory':rna.CONTEXT['inflammatory']}.items():
            z=cov if target=='SPP1' else np.column_stack([cov,stats.rankdata(values.loc[ix,['SPP1','CXCL9']],axis=0)])
            for endpoint in ['legacy_HLAII','DR']:
                rho=rna.legacy.partial_rho(values.loc[ix,gs].mean(axis=1).to_numpy(),values.loc[ix,MODULES[endpoint]].mean(axis=1).to_numpy(),z)
                rows.append(dict(study_id=study,donor_id=donor,target=target,endpoint=endpoint,n_cells=len(g),rho=rho,fisher_z=fisher(rho)))
    patients=pd.DataFrame(rows);save(patients,'additional_source_relationship_patients.tsv')
    rows=[]
    for key,g in patients.groupby(['target','endpoint']):
        rows.append(dict(target=key[0],endpoint=key[1],**rna.summarize(g,'fisher_z')))
    summary=pd.DataFrame(rows)
    summary['holm_p_six_tests']=multipletests(summary.study_signflip_p,method='holm')[1]
    save(summary,'additional_source_relationship_summary.tsv')
    save(patients.groupby(['study_id','target','endpoint']).agg(n_patients=('donor_id','nunique'),mean_z=('fisher_z','mean')).reset_index(),'additional_source_study_effects.tsv')
    save(obs.groupby('study_id').agg(patients=('donor_id','nunique'),cells=('atlas_row','size'),doi=('study_doi','first')).reset_index(),'additional_source_final_frame.tsv')
    print(summary.to_string(index=False),flush=True)
    print('Additional source extension complete',flush=True)

if __name__=='__main__':main()
