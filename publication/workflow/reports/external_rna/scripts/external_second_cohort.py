"""Independent in-house GSE294300 only; excludes public cohorts integrated in its paper.

Before inspecting effects: public cell/batch list, author QC 200-6000 genes and
mitochondrial fraction <=20%, then frozen >=1500 UMI and independent identity gates.
Same frozen models as GSE302903; no threshold tuning. Seed 42, 20000 bootstraps.
"""
from pathlib import Path
import sys,json,tarfile,gzip,io,re
RUN=Path(__file__).resolve().parents[1];ROOT=RUN.parents[1]
OLD=ROOT/'reports/primary'
sys.path.insert(0,str(OLD/'scripts'))
from common import DEFS,IDENTITY,CFG
from prepare_data import scores
from rna_identity import fit_population,aggregate
import numpy as np,pandas as pd
from scipy.io import mmread

def main():
    atlas=pd.read_csv(RUN/'results/atlas_patient_sample_accessions.csv',low_memory=False)
    meta=gzip.open(RUN/'downloads/GSE294300_family.soft.gz','rt',encoding='utf-8').read()
    mapping=[]
    for chunk in meta.split('^SAMPLE = ')[1:]:
        gsm=chunk.splitlines()[0]; title=re.search(r'!Sample_title = (.*)',chunk).group(1)
        mapping.append(dict(study_id='GSE294300',sample_id=gsm,donor_id=title.split(', ')[1],
                            tissue='tumour' if title.startswith('colorectal cancer') else 'adjacent normal',
                            treatment='treatment-naive; source Methods',bioproject='PRJNA1248964'))
    mapping=pd.DataFrame(mapping);mapping.to_csv(RUN/'inputs/GSE294300_patient_map.csv',index=False)
    tumour=mapping.loc[mapping.tissue.eq('tumour')].set_index('sample_id');assert len(tumour)==18 and tumour.donor_id.nunique()==18
    assert not atlas.GEO_sample_accession.astype(str).str.contains('|'.join(mapping.sample_id)).any()
    assert not atlas.NCBI_BioProject_accession.astype(str).str.contains('PRJNA1248964').any()
    ledger=pd.read_csv(RUN/'results/atlas_source_ledger.csv').fillna('')
    assert not ledger.loader_accessions.str.contains('GSE294300|PRJNA1248964').any()
    (RUN/'provenance/second_cohort_source_checks.json').write_text(json.dumps(dict(
        accession_overlap=False,n_source_patients=18,source_DOI='10.1186/s12967-026-08232-9',
        scope='Only in-house GSE294300; public GSE132465/GSE144735/GSE178341 used by source article are excluded.',
        patient_identity_limit='No universal registry for undocumented reuse.'),ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    batches=pd.read_csv(RUN/'downloads/GSE294300_cell_batch.tsv.gz',sep='\t');assert not batches.duplicated(['Cell','batch']).any()
    wanted=sorted(set(DEFS['depth_exclusion_genes'])|set(sum(IDENTITY['gates'].values(),[]))|set(CFG['monocyte_markers']))
    frames=[];coverage=[];features=[]
    with tarfile.open(RUN/'downloads/GSE294300_RAW.tar') as t:
        members={m.name:m for m in t.getmembers()}
        for gsm,row in tumour.iterrows():
            matrix_name=next(n for n in members if n.startswith(gsm+'_') and n.endswith('_matrix.mtx.gz'))
            stem=matrix_name[:-len('_matrix.mtx.gz')];batch=stem[len(gsm)+1:]
            genes=pd.read_csv(gzip.GzipFile(fileobj=t.extractfile(stem+'_features.tsv.gz')),sep='\t',header=None,dtype=str)
            barcodes=pd.read_csv(gzip.GzipFile(fileobj=t.extractfile(stem+'_barcodes.tsv.gz')),header=None)[0].astype(str)
            x=mmread(io.BytesIO(gzip.decompress(t.extractfile(matrix_name).read()))).tocsr()
            assert x.shape==(len(genes),len(barcodes)) and x.data.min()>=0 and np.equal(x.data,np.floor(x.data)).all()
            if genes.shape[1]>2:assert genes.iloc[:,2].eq('Gene Expression').all()
            names=genes.iloc[:,1].replace(IDENTITY['aliases'])
            listed_full=batches.loc[batches.batch.eq(batch),'Cell'].astype(str)
            # The combined public cell list renumbers the numeric suffix by batch.
            # Match DNA sequence only within the explicitly named sample, and require a bijection.
            listed=set(listed_full.str.replace(r'-\d+$','',regex=True))
            raw_dna=barcodes.str.replace(r'-\d+$','',regex=True)
            assert raw_dna.is_unique and len(listed)==len(listed_full)
            assert listed and listed<=set(raw_dna), (gsm,'unmapped public barcode sequences')
            keep=raw_dna.isin(listed).to_numpy();assert keep.sum()==len(listed)
            n_raw=len(barcodes)
            x=x[:,keep];barcodes=barcodes.loc[keep].reset_index(drop=True)
            totals=np.asarray(x.sum(axis=0)).ravel().astype(float)
            detected=np.asarray((x>0).sum(axis=0)).ravel()
            mito=np.asarray(x[np.flatnonzero(names.str.startswith('MT-'))].sum(axis=0)).ravel()/np.maximum(totals,1)
            qc=(detected>=200)&(detected<=6000)&(mito<=.2)&(totals>=1500)
            x=x[:,qc];totals=totals[qc];barcodes=barcodes.loc[qc].reset_index(drop=True)
            available=[g for g in wanted if g in set(names)]
            missing=set(wanted)-set(available)
            features.append(dict(sample_id=gsm,missing=';'.join(sorted(missing)),duplicates=';'.join(names[names.duplicated()].tolist())))
            raw=np.column_stack([np.asarray(x[np.flatnonzero(names.eq(g))].sum(axis=0)).ravel() for g in available])
            f=scores(pd.DataFrame(dict(study_id='GSE294300',donor_id=row.donor_id,sample_id=gsm,barcode=barcodes)),raw,available,totals)
            strict=f.strict_macrophage;low=strict&~f.identity_monocyte
            for pop,mask in [('strict_macrophage',strict),('strict_monocyte_marker_low',low)]:
                coverage.append(dict(sample_id=gsm,donor_id=row.donor_id,population=pop,n_raw_barcodes=n_raw,n_public_cell_list=len(listed),n_source_qc_and_depth=len(f),n_cells=int(mask.sum())))
            frames.append(f.loc[strict].copy())
            print(gsm,row.donor_id,'public list',len(listed),'QC/depth',len(f),'strict',int(strict.sum()),'low',int(low.sum()),flush=True)
    f=pd.concat(frames,ignore_index=True)
    f.to_csv(RUN/'results/GSE294300_cells.csv.gz',index=False,float_format='%.17g')
    tables=[fit_population(f,'strict_macrophage'),fit_population(f.loc[~f.identity_monocyte],'strict_monocyte_marker_low')]
    patients=pd.concat(tables,ignore_index=True)
    patients.to_csv(RUN/'results/GSE294300_patient_results.csv',index=False,float_format='%.17g')
    pd.DataFrame(aggregate(patients)).to_csv(RUN/'results/GSE294300_summary.csv',index=False,float_format='%.17g')
    pd.DataFrame(coverage).to_csv(RUN/'results/GSE294300_coverage.csv',index=False)
    pd.DataFrame(features).to_csv(RUN/'results/GSE294300_features.csv',index=False)
    print('GSE294300 all fixed models complete.',flush=True)

if __name__=='__main__':main()
