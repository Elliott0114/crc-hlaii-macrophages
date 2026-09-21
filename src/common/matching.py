"""Fixed estimators and paths for the focused manuscript revision."""
from pathlib import Path
import itertools
import json
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from workflow_paths import ROOT, CODE_ROOT
OLD = ROOT / 'results/atlas'
V5 = ROOT / 'results/context'
PREVIOUS = ROOT / 'logs/context'
OUT = ROOT / 'results/matching_spatial'
REPORT = ROOT / 'logs/matching_spatial'
OUT.mkdir(parents=True, exist_ok=True)
REPORT.mkdir(parents=True, exist_ok=True)
SEED = 20260910
PROGRAMS = ['resident_associated', 'inflammatory']
ENDPOINTS = ['legacy_HLAII', 'DR']

def save(frame, name):
    frame.to_csv(OUT / name, sep='\t', index=False, encoding='utf-8')

def rank_columns(x):
    return stats.rankdata(np.asarray(x), axis=0)

def partial(a, b, cov):
    a, b, cov = np.asarray(a), np.asarray(b), np.asarray(cov)
    if np.ptp(a) == 0 or np.ptp(b) == 0:
        return np.nan
    if cov.ndim == 1: cov = cov[:, None]
    cov = cov[:, np.ptp(cov, axis=0) > 0]
    z = np.column_stack([np.ones(len(a)), cov])
    values = np.column_stack([stats.rankdata(a), stats.rankdata(b)])
    residual = values - z @ np.linalg.lstsq(z, values, rcond=None)[0]
    return float(np.corrcoef(residual.T)[0, 1]) if np.min(residual.std(axis=0)) > 1e-9 else np.nan

def fisher(r):
    return np.arctanh(np.clip(r, -.99999, .99999))

def summary(frame, column='effect', study='study_id', correlation=False):
    groups = [g[column].dropna().to_numpy(float) for _, g in frame.groupby(study, sort=True)]
    groups = [x for x in groups if len(x)]
    k = len(groups)
    if not k:
        return dict(n_units=0, n_clusters=0, estimate=np.nan, ci_low=np.nan, ci_high=np.nan, p=1.)
    means = np.array([x.mean() for x in groups])
    rng = np.random.default_rng(SEED)
    chosen = rng.integers(k, size=(20000, k)); boot = np.zeros(20000)
    for j, values in enumerate(groups):
        rows, _ = np.where(chosen == j)
        draws = values[rng.integers(len(values), size=(len(rows), len(values)))].mean(axis=1)
        np.add.at(boot, rows, draws / k)
    signs = np.array(list(itertools.product([-1., 1.], repeat=k)))
    p = np.mean(np.abs(signs @ means / k) >= abs(means.mean()) - 1e-12)
    vals = np.r_[means.mean(), np.quantile(boot, [.025, .975])]
    if correlation: vals = np.tanh(vals)
    return dict(n_units=sum(map(len, groups)), n_clusters=k, estimate=vals[0], ci_low=vals[1], ci_high=vals[2],
                p=float(p), positive_clusters=int((means > 0).sum()), negative_clusters=int((means < 0).sum()))

def holm(frame, family_size):
    assert len(frame) == family_size
    frame['holm_p'] = multipletests(frame.p.fillna(1), method='holm')[1]
    return frame
