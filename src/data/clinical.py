"""Rebuild patient-stage pseudobulks from the public GSE236581 matrices."""
from pathlib import Path
import gzip
import subprocess
import numpy as np
import pandas as pd
from workflow_paths import ROOT
from src.clinical import source_longitudinal as source
from src.clinical import source_compartments as compartments
from src.clinical import source_antigen as antigen
from src.clinical import source_metrics as metrics

def main():
    folder = ROOT/'data/external_validation/gse236581'
    tables = ROOT/'results/source_tables'
    clinical,samples = source.read_clinical()
    metadata = source.read_metadata(samples)
    genes = sorted(set(source.TARGETS).union(*source.PROGRAMS.values()).union(antigen.GENES))
    features = pd.read_csv(folder/'GSE236581_features.tsv.gz',sep='\t',header=None)
    features.columns = ['feature_id','gene_symbol','feature_type']
    features['gene_symbol'] = features.gene_symbol.str.upper()
    features['row'] = np.arange(1,len(features)+1)
    hits = features[features.gene_symbol.isin(genes)]
    assert hits.gene_symbol.is_unique and set(genes)==set(hits.gene_symbol)
    mapping = dict(zip(hits.row,hits.gene_symbol))
    patterns = folder/'clinical_gene_rows.txt'
    patterns.write_text('\n'.join('^'+str(i)+'[[:space:]]' for i in mapping)+'\n',encoding='utf-8')
    selected = folder/'clinical_selected_entries.tsv.gz'
    # Regenerate the extraction: never consume an earlier project's selected cache.
    with selected.open('wb') as output:
        unzip = subprocess.Popen(['gzip','-dc',str(folder/'GSE236581_counts.mtx.gz')],stdout=subprocess.PIPE)
        match = subprocess.Popen(['rg','-N','-f',str(patterns)],stdin=unzip.stdout,stdout=subprocess.PIPE,env={**__import__('os').environ,'LC_ALL':'C'})
        unzip.stdout.close()
        zipped = subprocess.Popen(['gzip','-c'],stdin=match.stdout,stdout=output)
        match.stdout.close()
        codes = [zipped.wait(),match.wait(),unzip.wait()]
    if any(codes):raise RuntimeError(f'Clinical matrix extraction failed: {codes}')
    arrays = {gene:np.zeros(len(metadata),dtype=np.float32) for gene in genes}
    for chunk in pd.read_csv(selected,sep=r'\s+',names=['row','cell','count'],chunksize=500000):
        chunk['gene'] = chunk.row.map(mapping)
        assert chunk.gene.notna().all() and chunk.cell.between(1,len(metadata)).all()
        for gene,part in chunk.groupby('gene',sort=False):
            np.add.at(arrays[gene],part.cell.to_numpy(dtype=np.int64)-1,part['count'].to_numpy(dtype=np.float32))
    print('Extracted',len(genes),'genes from the public matrix',flush=True)
    _,composition = source.build_composition(metadata,clinical)
    selected_arrays = {g:arrays[g] for g in sorted(set(source.TARGETS).union(*source.PROGRAMS.values()))}
    expression,coupling = source.aggregate_expression_and_coupling(metadata,selected_arrays)
    stage,_ = source.make_feature_table(composition,expression,coupling,clinical)
    cexpr = compartments.aggregate_compartment_expression(metadata,arrays,clinical.patient_id.astype(str).tolist())
    comp = compartments.build_decomposition_composition(composition)
    machinery = antigen.aggregate(metadata,arrays,sorted(clinical.patient_id.astype(str)))
    frames = {
        'gse236581_response_clinical_metadata.csv':clinical,
        'gse236581_response_patient_stage_features.csv':stage,
        'gse236581_response_patient_stage_expression.csv':expression,
        'gse236581_response_patient_stage_composition.csv':composition,
        'gse236581_decomposition_patient_stage_expression.csv':cexpr,
        'gse236581_decomposition_patient_stage_composition.csv':comp,
        'gse236581_antigen_machinery_patient_stage.csv':machinery,
    }
    for name,frame in frames.items():frame.to_csv(tables/name,index=False,encoding='utf-8')
    delta = metrics.build_patient_deltas(machinery,stage)
    delta.to_csv(tables/'gse236581_antigen_machinery_patient_deltas.csv',index=False,encoding='utf-8')
    primary = delta.loc[delta.compartment.eq('eligible_myeloid')].sort_values('patient_id').reset_index(drop=True)
    assert len(primary)==22 and primary.patient_id.is_unique
    primary.to_csv(tables/'gse236581_antigen_machinery_primary_patient_metrics.csv',index=False,encoding='utf-8')

if __name__=='__main__':main()
