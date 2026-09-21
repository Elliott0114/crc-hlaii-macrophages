"""Record the RNA comparisons before calculating the new associations."""
from pathlib import Path
import hashlib
import json

from workflow_paths import ROOT, CODE_ROOT
OUT = ROOT / 'results/expanded/rna'
REPORT = ROOT / 'logs/expanded'
PROGRAMS = {
    'resident_associated': ['FOLR2', 'LYVE1', 'SELENOP'],
    'inflammatory': ['IL1B', 'S100A8', 'S100A9'],
}
ENDPOINTS = {
    'HLAII': ['HLA-DRA', 'HLA-DRB1', 'HLA-DPA1', 'HLA-DPB1', 'CD74', 'CIITA'],
    'DR': ['HLA-DRA', 'HLA-DRB1'],
}
CONTROLS = {
    'C1Q': ['C1QA', 'C1QB', 'C1QC'],
    'monocyte_associated': ['FCN1', 'VCAN', 'S100A12'],
}

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    REPORT.mkdir(parents=True, exist_ok=True)
    source = ROOT / 'data/pathway_priors/MSigDB_Hallmark_2020.tsv'
    rows = [s.split('\t') for s in source.read_text(encoding='utf-8').splitlines()]
    row = next(r for r in rows if r[0].lower() == 'interferon gamma response')
    genes = sorted(set(row[2:]) - {''})
    exclude = set(['SPP1', 'CXCL9'] + sum(PROGRAMS.values(), []) +
                  sum(ENDPOINTS.values(), []) + sum(CONTROLS.values(), []))
    controls = dict(CONTROLS)
    controls['IFNG_response'] = [g for g in genes if g not in exclude and not g.startswith('HLA-')]
    # Retain the earlier exclusion union as well, so added depth controls do not
    # reintroduce genes deliberately removed in the original context analysis.
    prior = ROOT / 'results/context/rna_endpoint_definitions.tsv'
    import csv
    prior_genes = set()
    with prior.open(encoding='utf-8') as handle:
        for r in csv.DictReader(handle, delimiter='\t'):
            prior_genes.update(r['genes'].split(';'))
    config = dict(seed=20260912, programs=PROGRAMS, endpoints=ENDPOINTS, controls=controls,
                  minimum_cells=20, minimum_umi=1500,
                  depth_exclusion_genes=sorted(exclude | prior_genes | set(genes)),
                  hallmark_source=str(source.relative_to(ROOT)),
                  hallmark_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                  hallmark_original_n=len(genes), hallmark_removed=sorted(set(genes)-set(controls['IFNG_response'])),
                  hallmark_reference='https://www.gsea-msigdb.org/gsea/msigdb/geneset_page.jsp?geneSetName=HALLMARK_INTERFERON_GAMMA_RESPONSE')
    path = OUT / 'gene_definitions.json'
    if path.exists():
        assert json.loads(path.read_text(encoding='utf-8')) == config
    else:
        path.write_text(json.dumps(config, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(f'Frozen {len(controls["IFNG_response"])} IFN-gamma-response genes; {len(config["depth_exclusion_genes"])} depth exclusions')

if __name__ == '__main__':
    main()
