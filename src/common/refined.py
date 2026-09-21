"""Paths and patient/study-level estimators for the approved revision."""
from pathlib import Path
import hashlib
import itertools
import json
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from workflow_paths import ROOT, CODE_ROOT
OUT = ROOT / 'results/refined'
REPORT = ROOT / 'logs/refined'
RNA_OLD = ROOT / 'results/expanded/rna'
FOCUSED = ROOT / 'results/matching_spatial'
REVIEW = ROOT / 'results/context'
TABLES = ROOT / 'results/source_tables'
SEED = 20260920
BOOT = 20000

def save(frame, name):
    path = OUT / name
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep='\t', index=False, encoding='utf-8')

def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, default=lambda v: v.item())+'\n', encoding='utf-8')

def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for data in iter(lambda: handle.read(1 << 20), b''):
            h.update(data)
    return h.hexdigest()

def partial(frame, target, endpoint, covariates, minimum_df=10):
    values = frame[[target, endpoint] + covariates].to_numpy(float)
    if len(frame) < 20:
        return {'rho': np.nan, 'reason': 'fewer_than_20_cells', 'n_cells':len(frame)}
    if not np.isfinite(values).all():
        return {'rho': np.nan, 'reason':'nonfinite_values', 'n_cells':len(frame)}
    if np.any(np.ptp(values[:, :2], axis=0) == 0):
        return {'rho': np.nan, 'reason':'constant_target_or_endpoint', 'n_cells':len(frame)}
    ranks = stats.rankdata(values, axis=0)
    nonconstant = np.ptp(ranks[:, 2:], axis=0) > 0
    design = np.column_stack([np.ones(len(frame)), ranks[:, 2:][:, nonconstant]])
    rank = np.linalg.matrix_rank(design)
    residual_df = len(frame)-rank-1
    residual = ranks[:, :2] - design @ np.linalg.lstsq(design, ranks[:, :2], rcond=None)[0]
    reason = 'ok'
    rho = np.nan
    if residual_df < minimum_df:
        reason = 'insufficient_residual_df'
    elif np.min(residual.std(axis=0)) <= 1e-9:
        reason = 'constant_residual'
    else:
        rho = float(np.corrcoef(residual.T)[0,1])
    return dict(rho=rho, reason=reason, n_cells=len(frame), residual_df=residual_df,
                design_rank=rank, dropped_constant=';'.join(np.array(covariates)[~nonconstant]))

def summarize(frame, column='effect', study='study_id', correlation=False, seed=SEED):
    groups = [g[column].dropna().to_numpy(float) for _,g in frame.groupby(study, sort=True)]
    groups = [g for g in groups if len(g)]
    if not groups:
        return dict(n_units=0,n_clusters=0,estimate=np.nan,ci_low=np.nan,ci_high=np.nan,p=1.)
    means = np.array([g.mean() for g in groups]); k=len(groups)
    rng=np.random.default_rng(seed)
    slots=rng.integers(k,size=(BOOT,k)); boot=np.zeros(BOOT)
    for j,g in enumerate(groups):
        rows,_=np.where(slots==j)
        draws=g[rng.integers(len(g),size=(len(rows),len(g)))].mean(axis=1)
        np.add.at(boot,rows,draws/k)
    signs=np.array(list(itertools.product([-1.,1.],repeat=k)))
    p=float(np.mean(np.abs(signs@means/k)>=abs(means.mean())-1e-12))
    result=np.r_[means.mean(),np.quantile(boot,[.025,.975])]
    if correlation:result=np.tanh(result)
    return dict(n_units=sum(map(len,groups)),n_clusters=k,estimate=result[0],ci_low=result[1],ci_high=result[2],p=p,
                positive_clusters=int((means>0).sum()),negative_clusters=int((means<0).sum()))

def fisher(values):
    return np.arctanh(np.clip(values,-.99999,.99999))

def holm(frame):
    frame=frame.copy()
    frame['holm_p']=multipletests(frame.p.fillna(1),method='holm')[1]
    return frame
