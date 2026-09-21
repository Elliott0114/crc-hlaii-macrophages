"""Patient-level state adjustment and source-held-out RNA comparisons."""
from pathlib import Path
import importlib.util
import json
import numpy as np
import pandas as pd
from scipy import sparse, stats

from workflow_paths import ROOT, CODE_ROOT
OLD = ROOT / 'results/atlas'
OUT = ROOT / 'results/expanded/rna'
CONFIG = json.loads((OUT / 'gene_definitions.json').read_text(encoding='utf-8'))
spec = importlib.util.spec_from_file_location('fixed_inference', CODE_ROOT / 'src/common/matching.py')
infer = importlib.util.module_from_spec(spec)
spec.loader.exec_module(infer)
infer.SEED = CONFIG['seed']
PROGRAMS, ENDPOINTS = CONFIG['programs'], CONFIG['endpoints']
BASE = ['SPP1', 'CXCL9', 'background_umi']
KNOWN = ['C1Q', 'monocyte_associated', 'IFNG_response']

def save(frame, name):
    frame.to_csv(OUT / name, sep='\t', index=False, encoding='utf-8')

def load_cells():
    obs = pd.read_csv(OLD / 'state_cell_metrics.tsv.gz', sep='\t', low_memory=False)
    rawobs = pd.read_csv(OLD / 'atlas_macrophage_cells.tsv.gz', sep='\t', low_memory=False)
    assert rawobs.atlas_row.is_unique and obs.atlas_row.is_unique
    idx = pd.Index(rawobs.atlas_row).get_indexer(obs.atlas_row)
    assert (idx >= 0).all()
    x = sparse.load_npz(OLD / 'atlas_macrophage_counts.npz')[idx]
    var = pd.read_csv(OLD / 'atlas_macrophage_features.tsv', sep='\t').sort_values(
        ['atlas_n_cells', 'gene_index'], ascending=[False, True]).drop_duplicates('gene_symbol')
    mapping = var.set_index('gene_symbol').gene_index
    wanted = CONFIG['depth_exclusion_genes']
    genes = [g for g in wanted if g in mapping.index]
    count = pd.DataFrame(x[:, mapping.loc[genes].to_numpy()].toarray(), columns=genes)
    total = obs.available_feature_umi.to_numpy(float)
    assert np.allclose(np.asarray(x.sum(axis=1)).ravel(), total)
    norm = np.log1p(count / total[:, None] * 1e4)
    frame = obs[['atlas_row', 'study_id', 'donor_id', 'sample_type']].copy()
    frame['total_umi'] = total
    frame['background_umi'] = total - count.sum(axis=1)
    assert frame.background_umi.gt(0).all()
    for gene in ['SPP1', 'CXCL9']:
        frame[gene] = norm[gene]
        assert np.allclose(frame[gene], obs[gene + '_lognorm'])
    definitions = {**PROGRAMS, **ENDPOINTS, **CONFIG['controls']}
    rows = []
    for name, targets in definitions.items():
        present = [g for g in targets if g in norm]
        if name == 'IFNG_response':
            assert len(present) / len(targets) >= .8
        else:
            assert set(targets) <= set(norm)
        frame[name] = norm[present].mean(axis=1)
        rows.append(dict(module=name, n_defined=len(targets), n_available=len(present),
                         genes=';'.join(present), missing_genes=';'.join(sorted(set(targets)-set(present)))))
    save(pd.DataFrame(rows), 'gene_coverage.tsv')
    save(frame, 'cell_values.tsv.gz')
    return frame


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    load_cells()
