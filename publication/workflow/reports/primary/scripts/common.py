"""Shared inference functions. Seeds 42 and 20260920. See method/environment.json."""
from pathlib import Path
import ctypes
import hashlib
import itertools
import json
import sys

sys.dont_write_bytecode = True
ctypes.CDLL(str(Path(sys.prefix) / 'lib/libstdc++.so.6'), mode=ctypes.RTLD_GLOBAL)
import numpy as np
import pandas as pd
from scipy import stats

RUN = Path(__file__).resolve().parents[1]
ROOT = RUN.parents[1]
CFG = json.loads((RUN / 'parameters.json').read_text(encoding='utf-8'))
DEFS = json.loads((RUN / 'inputs/gene_definitions.json').read_text(encoding='utf-8'))
IDENTITY = json.loads((RUN / 'inputs/identity_rules.json').read_text(encoding='utf-8'))
BASE = CFG['baseline_covariates']
KNOWN = ['C1Q', 'monocyte_associated', 'IFNG_response']
PROGRAMS = ['resident_associated', 'inflammatory']
ENDPOINTS = CFG['endpoints']
GROUPS = PROGRAMS + KNOWN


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


def partial(frame, target, endpoint, covariates):
    values = frame[[target, endpoint] + covariates].to_numpy(float)
    result = dict(n_cells=len(frame), rho=np.nan, reason='fewer_than_20_cells')
    if len(frame) < CFG['minimum_cells']:
        return result
    if not np.isfinite(values).all():
        return {**result, 'reason': 'nonfinite_values'}
    if np.any(np.ptp(values[:, :2], axis=0) == 0):
        return {**result, 'reason': 'constant_target_or_endpoint'}
    ranks = stats.rankdata(values, axis=0)
    keep = np.ptp(ranks[:, 2:], axis=0) > 0
    design = np.column_stack([np.ones(len(frame)), ranks[:, 2:][:, keep]])
    rank = np.linalg.matrix_rank(design)
    residual = ranks[:, :2] - design @ np.linalg.lstsq(design, ranks[:, :2], rcond=None)[0]
    result.update(residual_df=len(frame)-rank-1, design_rank=int(rank),
                  dropped_constant=';'.join(np.array(covariates)[~keep]))
    if result['residual_df'] < CFG['minimum_residual_df']:
        return {**result, 'reason': 'insufficient_residual_df'}
    if np.min(residual.std(axis=0)) <= 1e-9:
        return {**result, 'reason': 'constant_residual'}
    return {**result, 'rho': float(np.corrcoef(residual.T)[0, 1]), 'reason': 'ok'}


def fisher(values):
    return np.arctanh(np.clip(values, -.99999, .99999))


def summary(frame, column='effect', study='study_id', correlation=False,
            seed=42, draws=None, weighting='equal_study', test=False):
    """Hierarchical study/patient bootstrap; no cells treated as independent replicates."""
    draws = CFG['bootstrap_draws'] if draws is None else draws
    groups = [g[column].dropna().to_numpy(float) for _, g in frame.groupby(study, sort=True)]
    groups = [g for g in groups if len(g)]
    k = len(groups)
    if not k:
        return dict(n_patients=0, n_studies=0, estimate=np.nan, ci_low=np.nan, ci_high=np.nan)
    means = np.array([g.mean() for g in groups])
    rng = np.random.default_rng(seed)
    chosen = rng.integers(k, size=(draws, k))
    numerator = np.zeros(draws); denominator = np.zeros(draws)
    for j, values in enumerate(groups):
        rows, _ = np.where(chosen == j)
        samples = values[rng.integers(len(values), size=(len(rows), len(values)))].mean(axis=1)
        weight = 1 if weighting == 'equal_study' else len(values)
        np.add.at(numerator, rows, samples * weight)
        np.add.at(denominator, rows, weight)
    estimate = means.mean() if weighting == 'equal_study' else np.concatenate(groups).mean()
    values = np.r_[estimate, np.quantile(numerator / denominator, [.025, .975])]
    if correlation:
        values = np.tanh(values)
    result = dict(n_patients=sum(map(len, groups)), n_studies=k, estimate=values[0],
                  ci_low=values[1], ci_high=values[2], positive_studies=int((means > 0).sum()),
                  negative_studies=int((means < 0).sum()), weighting=weighting,
                  interval='pointwise hierarchical study/patient bootstrap')
    if test:
        assert k <= 12 and weighting == 'equal_study'
        signs = np.array(list(itertools.product([-1., 1.], repeat=k)))
        result['p'] = float(np.mean(np.abs(signs @ means / k) >= abs(estimate)-1e-12))
    return result


def patient_ranks(frame, columns):
    values = np.empty((len(frame), len(columns)))
    for _, group in frame.groupby(['study_id', 'donor_id'], sort=True):
        values[group.index] = (stats.rankdata(group[columns].to_numpy(), axis=0)-.5)/len(group)-.5
    return values


def h5_field(file, key, rows=None):
    """Read public Atlas metadata without importing a script that writes historical outputs."""
    import h5py
    obj = file[key]
    if isinstance(obj, h5py.Group):
        codes = obj['codes'][:]
        if rows is not None:
            codes = codes[rows]
        categories = obj['categories'].asstr()[:]
        return np.asarray(pd.Categorical.from_codes(codes, categories))
    values = obj.asstr()[:] if obj.dtype.kind in 'OS' else obj[:]
    return values if rows is None else values[rows]
