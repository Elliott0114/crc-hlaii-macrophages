"""Fixed GSE302903 patient-level replication; seed 42; 20000 patient bootstraps.

Marker-defined identity is not an author annotation. No ambient correction or new
doublet exclusion is claimed. See method/fixed_analysis_rules.md, written first.
"""
from pathlib import Path
import sys, tarfile, io
RUN = Path(__file__).resolve().parents[1]
ROOT = RUN.parents[1]
OLD = ROOT / 'reports/primary'
sys.path.insert(0, str(OLD / 'scripts'))
from common import DEFS, IDENTITY, CFG, BASE, KNOWN, partial, fisher, summary
import numpy as np
import pandas as pd
from scipy.io import mmread

def save(frame, name):
    frame.to_csv(RUN / 'results' / name, index=False, float_format='%.17g')

def main():
    assert (RUN / 'provenance/new_cohort_source_checks.json').exists()
    mapping = pd.read_csv(RUN / 'inputs/GSE302903_patient_map.csv').set_index('sample_id')
    genesets = {**DEFS['programs'], **DEFS['endpoints'], **DEFS['controls']}
    marker_genes = set(sum(IDENTITY['gates'].values(), [])) | set(CFG['monocyte_markers'])
    wanted = sorted(set(DEFS['depth_exclusion_genes']) | marker_genes)
    required = set(sum(DEFS['programs'].values(), []) + sum(DEFS['endpoints'].values(), [])) | marker_genes | {'SPP1','CXCL9','C1QA','C1QB','C1QC'}
    patient_tables=[]; cover=[]; gene_records=[]; cells=[]
    with tarfile.open(RUN / 'downloads/GSE302903_RAW.tar') as archive:
        for member in archive.getmembers():
            gsm = member.name.split('_')[0]; donor = mapping.loc[gsm,'donor_id']
            with tarfile.open(fileobj=io.BytesIO(archive.extractfile(member).read()),mode='r:gz') as inner:
                genes = pd.read_csv(inner.extractfile('./genes.tsv'),sep='\t',header=None,dtype=str)
                barcodes = pd.read_csv(inner.extractfile('./barcodes.tsv'),header=None)[0].astype(str)
                counts = mmread(io.BytesIO(inner.extractfile('./matrix.mtx').read())).tocsr()
            assert counts.shape == (len(genes),len(barcodes))
            assert counts.data.min() >= 0 and np.equal(counts.data,np.floor(counts.data)).all()
            symbols = genes.iloc[:,1].replace(IDENTITY['aliases'])
            missing = sorted(required - set(symbols)); assert not missing, (gsm,missing)
            total = np.asarray(counts.sum(axis=0)).ravel().astype(float)
            # Aggregate duplicate canonical symbols on the raw-count scale before normalizing.
            available = [g for g in wanted if g in set(symbols)]
            raw = pd.DataFrame({g: np.asarray(counts[np.flatnonzero(symbols.eq(g))].sum(axis=0)).ravel() for g in available})
            for group, members in genesets.items():
                found = [g for g in members if g in raw]
                gene_records.append(dict(sample_id=gsm, gene_set=group, expected=len(members), mapped=len(found), missing=';'.join(set(members)-set(found))))
                assert len(found)/len(members) >= (.8 if group=='IFNG_response' else 1)
            with np.errstate(divide='ignore',invalid='ignore'):
                norm = np.log1p(raw.div(np.where(total>0,total,np.nan),axis=0)*10000)
            f = pd.DataFrame(dict(study_id='GSE302903',donor_id=donor,sample_id=gsm,barcode=barcodes,total_umi=total))
            for group, members in genesets.items(): f[group]=norm[[g for g in members if g in norm]].mean(axis=1)
            for gene in ['SPP1','CXCL9','IL1B','S100A8','S100A9']: f[gene]=norm[gene]
            f['background_umi']=total-raw[[g for g in DEFS['depth_exclusion_genes'] if g in raw]].sum(axis=1)
            for gate,members in IDENTITY['gates'].items(): f['identity_'+gate]=raw[members].gt(0).sum(axis=1).ge(2)
            f['identity_monocyte']=raw[CFG['monocyte_markers']].gt(0).sum(axis=1).ge(2)
            nonmyeloid=f[['identity_'+k for k in ['T','B','epithelial','fibroblast','endothelial','mast']]].any(axis=1)
            strict=f.identity_myeloid & f.identity_macrophage & ~nonmyeloid & ~f.identity_granulocyte & ~f.identity_dendritic
            eligible=f.total_umi.ge(1500) & f.background_umi.gt(0)
            populations={'strict_macrophage':strict & eligible,'strict_monocyte_marker_low':strict & ~f.identity_monocyte & eligible}
            retained=f.loc[populations['strict_macrophage']].copy()
            retained['strict_monocyte_marker_low']=~retained.identity_monocyte
            cells.append(retained)
            for pop,mask in populations.items():
                g=f.loc[mask]
                cover.append(dict(sample_id=gsm,donor_id=donor,population=pop,n_source_cells=len(f),n_depth_eligible=int(eligible.sum()),n_strict_before_depth=int(strict.sum()),n_cells=len(g)))
                for target in ['resident_associated','inflammatory','IL1B','S100A8','S100A9']:
                    other='inflammatory' if target=='resident_associated' else 'resident_associated'
                    for endpoint in ['HLAII','DR']:
                        for model,covs in {'base':BASE,'C1Q_adjusted':BASE+['C1Q'],'expanded':BASE+KNOWN+[other]}.items():
                            patient_tables.append(dict(study_id='GSE302903',donor_id=donor,sample_id=gsm,population=pop,target=target,endpoint=endpoint,model=model,covariates=';'.join(covs),**partial(g,target,endpoint,covs)))
            print(gsm,donor,'source',len(f),'strict',int(populations['strict_macrophage'].sum()),'low',int(populations['strict_monocyte_marker_low'].sum()),flush=True)
    p=pd.DataFrame(patient_tables);p['effect']=fisher(p.rho)
    p['common_estimable']=p.groupby(['population','donor_id','target','endpoint']).rho.transform(lambda v:v.notna().all())
    save(p,'external_rna_patient_results.csv');save(pd.DataFrame(cover),'external_rna_coverage.csv');save(pd.DataFrame(gene_records),'external_rna_gene_coverage.csv')
    pd.concat(cells,ignore_index=True).to_csv(RUN/'results/external_rna_cells.csv.gz',index=False,float_format='%.17g')
    keys=['population','target','endpoint','model']
    records=[]
    for key,g in p.loc[p.common_estimable].groupby(keys,sort=True):
        record=dict(zip(keys,key));record.update(summary(g,correlation=True,seed=42))
        record['interval']='pointwise patient bootstrap; single external source'
        records.append(record)
    save(pd.DataFrame(records),'external_rna_summary.csv')
    print('All fixed external models complete.',flush=True)

if __name__=='__main__': main()
