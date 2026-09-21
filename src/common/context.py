"""Shared definitions for the review-driven extension, 10 September 2026."""
from pathlib import Path
import importlib.util
import sys
import numpy as np
import pandas as pd

from workflow_paths import ROOT, CODE_ROOT
OLD = ROOT / 'results/atlas'
OUT = ROOT / 'results/context'
REPORT = ROOT / 'logs/context'
OUT.mkdir(parents=True, exist_ok=True)
REPORT.mkdir(parents=True, exist_ok=True)
SEED = 20260910
MODULES = {
    'legacy_HLAII': ['HLA-DRA', 'HLA-DRB1', 'HLA-DPA1', 'HLA-DPB1', 'CD74', 'CIITA'],
    'heterodimer': ['HLA-DRA', 'HLA-DRB1', 'HLA-DPA1', 'HLA-DPB1', 'HLA-DQA1', 'HLA-DQB1'],
    'DR': ['HLA-DRA', 'HLA-DRB1'],
    'DP': ['HLA-DPA1', 'HLA-DPB1'],
    'DQ': ['HLA-DQA1', 'HLA-DQB1'],
    'regulation': ['CIITA', 'RFX5', 'RFXANK', 'RFXAP'],
    'loading': ['CTSS', 'IFI30', 'CD74', 'HLA-DMA', 'HLA-DMB'],
}

def module_from_script(name, relative):
    p = CODE_ROOT / relative
    sys.path.insert(0, str(p.parent))
    spec = importlib.util.spec_from_file_location(name, p)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def save(frame, name):
    frame.to_csv(OUT / name, sep='\t', index=False, encoding='utf-8')

def fisher(r):
    return np.arctanh(np.clip(r, -0.99999, 0.99999))
