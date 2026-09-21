"""Extract the source measurements used in the paired discovery analysis."""
from workflow_paths import ROOT
from src.data import discovery_132465 as a, discovery_146771 as b, discovery_200997 as c

TARGETS = ['CSF1R','MMP9','S100A9','CXCL8','SPP1','PADI4','ARG1','CXCR2']
MYELOID = ['LYZ','LST1','TYROBP','CD68','CD14','MS4A7','FCGR3A']

def main():
    for module,name,file in [(a,'gse132465_marker_preflight','extracted_marker_counts.csv'),
                             (b,'gse146771_marker_preflight','extracted_marker_tpm.csv')]:
        frame,*_ = module.extract_marker_matrix(TARGETS)
        out = ROOT/'results'/name
        out.mkdir(parents=True,exist_ok=True)
        frame.reset_index().to_csv(out/file,index=False,encoding='utf-8')
        print(name,frame.shape,flush=True)
    ann = c.read_annotation()
    counts,library,_ = c.extract_wanted_counts(sorted(set(TARGETS+MYELOID)))
    expr = c.normalize_counts(counts,library)
    ids = ann.cell_id[ann.cell_id.isin(expr.index)].tolist()
    cell = ann.set_index('cell_id').loc[ids].copy()
    expr = expr.loc[ids]
    for gene in TARGETS:cell['target_'+gene] = expr[gene]
    cell['marker_myeloid'] = c.mean_score(expr,MYELOID)[0].fillna(0.0)
    out = ROOT/'results/gse200997_external_validation'
    out.mkdir(parents=True,exist_ok=True)
    cell.reset_index().to_csv(out/'cell_level_scores.csv.gz',index=False,encoding='utf-8')

if __name__=='__main__':main()
