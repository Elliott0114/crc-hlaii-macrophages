"""Read-only historical inference helpers; new outputs remain in this directory."""
from pathlib import Path
import sys, json, hashlib

sys.dont_write_bytecode = True
RUN = Path(__file__).resolve().parents[1]
ROOT = RUN.parents[1]
OLD = ROOT / 'reports/primary'
DEC1 = ROOT / 'reports/external_rna'
sys.path.insert(0, str(OLD / 'scripts'))
from common import CFG, DEFS, IDENTITY, BASE, KNOWN, partial, fisher, summary, h5_field
import numpy as np
import pandas as pd

KEYS = ['study_id', 'donor_id']
COVARIATES = BASE + KNOWN + ['resident_associated']
SOURCES = {
    'Atlas': OLD / 'results/rna/main_cells.csv.gz',
    'GSE294300': DEC1 / 'results/GSE294300_cells.csv.gz',
    'GSE302903': DEC1 / 'results/external_rna_cells.csv.gz',
}

def read(path, **kwargs):
    return pd.read_csv(path, float_precision='round_trip', **kwargs)

def save(frame, relative):
    path = RUN / relative
    assert RUN in path.resolve().parents
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, encoding='utf-8', float_format='%.17g')

def write_json(relative, value):
    path = RUN / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2,
        default=lambda x: x.item() if hasattr(x, 'item') else str(x)) + '\n', encoding='utf-8')

def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()

def cells(source):
    f = read(SOURCES[source], low_memory=False)
    f['source'] = source
    if source == 'Atlas':
        f['cell_id'] = 'atlas:' + f.atlas_row.astype(str)
    else:
        f['cell_id'] = f.sample_id + ':' + f.barcode
        f['strict_macrophage'] = True
    f['strict_monocyte_marker_low'] = f.strict_macrophage & ~f.identity_monocyte
    assert f.cell_id.is_unique
    return f

def protocol():
    p = RUN / 'inputs/frozen_protocol.json'
    expected = (RUN / 'inputs/frozen_protocol.sha256').read_text(encoding='utf-8').strip()
    assert sha(p) == expected, 'Frozen protocol changed'
    return json.loads(p.read_text(encoding='utf-8'))
