#!/usr/bin/env python3
"""Re-read deposited UMI matrices for the frozen, patient-level RNA replication."""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests

from workflow_paths import ROOT, CODE_ROOT
OUT = ROOT / 'results/expanded/replication'
REPORT = ROOT / 'logs/expanded'
DEFINITIONS = ROOT / 'results/expanded/rna/gene_definitions.json'
COHORTS = {
    'GSE132465': ('data/expression_cache/GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz',
                  'data/metadata_cache/GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz', '\t'),
    'GSE200997': ('data/external_validation/gse200997/GSE200997_GEO_processed_CRC_10X_raw_UMI_count_matrix.csv.gz',
                  'data/external_validation/gse200997/GSE200997_GEO_processed_CRC_10X_cell_annotation.csv.gz', ','),
}
GATES = {
    'myeloid': ['LYZ', 'LST1', 'TYROBP', 'FCER1G'],
    'macrophage': ['CD68', 'CD163', 'MERTK', 'MS4A7'],
    'T': ['CD3D', 'CD3E', 'TRAC'], 'B': ['MS4A1', 'CD79A', 'CD79B'],
    'epithelial': ['EPCAM', 'KRT8', 'KRT18'], 'fibroblast': ['COL1A1', 'COL1A2', 'DCN'],
    'endothelial': ['PECAM1', 'VWF', 'CLDN5'], 'mast': ['TPSAB1', 'TPSB2', 'CPA3'],
    'granulocyte': ['FCGR3B', 'CSF3R', 'MPO'], 'dendritic': ['CD1C', 'FCER1A', 'CLEC10A'],
}
ALIASES = {'SEPP1': 'SELENOP'}


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda: f.read(1048576), b''):
            h.update(b)
    return h.hexdigest()


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding='utf-8')


def extract(cohort, defs):
    matrix, annotation, sep = COHORTS[cohort]
    wanted = set(defs['depth_exclusion_genes']) | set(sum(GATES.values(), []))
    found, mapping, all_genes = {}, [], set()
    with gzip.open(ROOT / matrix, 'rt', encoding='utf-8') as f:
        cells = next(csv.reader([f.readline()], delimiter=sep))[1:]
        assert len(cells) == len(set(cells)), 'duplicate matrix cell IDs'
        library = np.zeros(len(cells), dtype=np.int64)
        detected = np.zeros(len(cells), dtype=np.int32)
        for i, line in enumerate(f, 1):
            gene, values = line.rstrip('\n').split(sep, 1)
            gene = gene.strip('"')
            assert gene not in all_genes, f'duplicate feature {gene}'
            all_genes.add(gene)
            x = np.fromstring(values, sep=sep, dtype=np.float64)
            assert len(x) == len(cells), f'row width {gene}'
            assert np.isfinite(x).all() and (x >= 0).all() and (x == np.floor(x)).all(), gene
            library += x.astype(np.int64)
            detected += x > 0
            canonical = ALIASES.get(gene, gene)
            if canonical in wanted:
                assert canonical not in found, f'ambiguous canonical feature {canonical}'
                found[canonical] = x.astype(np.int32)
            mapping.append((gene, canonical, canonical in wanted))
            if i % 5000 == 0:
                print(cohort, 'gene rows scanned', i, flush=True)
    ann = pd.read_csv(ROOT / annotation, sep=sep).rename(columns=lambda x: 'cell_id' if x in ['Index', 'Unnamed: 0'] else x)
    assert ann.cell_id.is_unique
    assert set(cells) == set(ann.cell_id), 'annotation/matrix cells differ'
    ann = ann.set_index('cell_id').loc[cells].copy()
    if cohort == 'GSE132465':
        ann['patient'] = ann.Patient
        ann['sample'] = ann.Sample
        ann['tissue'] = ann.Class
    else:
        assert ann.samples.str.match(r'^[BT]_cac\d+$').all()
        ann['patient'] = ann.samples.str.replace(r'^[BT]_', '', regex=True)
        ann['sample'] = ann.samples
        ann['tissue'] = ann.Condition
    assert ann.loc[ann.tissue.eq('Tumor')].groupby('patient')['sample'].nunique().max() == 1
    ann['library_umi'] = library
    ann['detected_genes'] = detected
    genes = sorted(found)
    counts = np.column_stack([found[g] for g in genes])
    assert (library >= counts.sum(axis=1)).all() and (library > 0).all()
    np.savez_compressed(OUT / f'{cohort}_raw_counts.npz', counts=counts, genes=np.array(genes), cells=np.array(cells))
    ann.to_csv(OUT / f'{cohort}_cells.csv.gz', encoding='utf-8')
    pd.DataFrame(mapping, columns=['source_feature', 'canonical_gene', 'extracted']).to_csv(OUT / f'{cohort}_feature_mapping.tsv', sep='\t', index=False)
    meta = {'cohort': cohort, 'matrix': matrix, 'annotation': annotation, 'matrix_sha256': sha(ROOT / matrix),
            'annotation_sha256': sha(ROOT / annotation), 'definitions_sha256': sha(DEFINITIONS),
            'cells': len(cells), 'feature_rows': len(all_genes), 'extracted_features': len(genes),
            'all_rows_nonnegative_integer': True, 'complete_annotation_match': True,
            'source_aliases': [(g, c) for g, c, _ in mapping if g != c],
            'total_umi': int(library.sum()), 'missing_requested': sorted(wanted-set(genes))}
    write_json(OUT / f'{cohort}_extraction.json', meta)
    print(cohort, 'extraction complete', meta['cells'], meta['feature_rows'], flush=True)


def partial(frame, program, endpoint, controls):
    x, y = frame[program].to_numpy(), frame[endpoint].to_numpy()
    constant = [c for c in controls if frame[c].nunique() <= 1]
    keep = [c for c in controls if c not in constant]
    design = np.column_stack([np.ones(len(frame)), rankdata(frame[keep].to_numpy(), axis=0)])
    rank = np.linalg.matrix_rank(design)
    df = len(frame) - rank - 1
    info = {'constant_covariates': ';'.join(constant), 'design_rank': int(rank), 'effective_df': int(df)}
    if np.ptp(x) == 0 or np.ptp(y) == 0:
        return {**info, 'rho': np.nan, 'reason': 'constant_program_or_endpoint'}
    if df < 10:
        return {**info, 'rho': np.nan, 'reason': 'effective_df_below_10'}
    xy = rankdata(np.column_stack([x, y]), axis=0)
    residuals = xy - design @ np.linalg.lstsq(design, xy, rcond=None)[0]
    if (np.linalg.norm(residuals, axis=0) < 1e-9).any():
        return {**info, 'rho': np.nan, 'reason': 'zero_residual_variation'}
    rho = np.corrcoef(residuals, rowvar=False)[0, 1]
    return {**info, 'rho': float(rho), 'reason': 'estimated'}


def summarize(values, seed):
    values = np.asarray(values, dtype=float)
    z = np.arctanh(np.clip(values, -1 + 1e-12, 1 - 1e-12))
    n = len(z)
    if n < 2:
        return {'n_patients': n, 'rho': np.nan, 'ci_low': np.nan, 'ci_high': np.nan,
                'p_value': 1., 'p_method': 'not_estimable', 'n_positive': int((values > 0).sum())}
    rng = np.random.default_rng(seed)
    boot = z[rng.integers(0, n, size=(20000, n))].mean(axis=1)
    if n <= 16:
        signs = 2 * ((np.arange(2**n)[:, None] >> np.arange(n)) & 1) - 1
        null = (signs @ z) / n
        p = float((np.abs(null) >= abs(z.mean()) - 1e-12).mean())
        method = 'exact_sign_flip'
    else:
        signs = rng.choice([-1, 1], size=(99999, n))
        null = (signs @ z) / n
        p = float((1 + (np.abs(null) >= abs(z.mean()) - 1e-12).sum()) / 100000)
        method = 'monte_carlo_sign_flip_99999_plus1'
    lo, hi = np.tanh(np.quantile(boot, [.025, .975]))
    return {'n_patients': n, 'rho': float(np.tanh(z.mean())), 'ci_low': float(lo), 'ci_high': float(hi),
            'p_value': p, 'p_method': method, 'n_positive': int((values > 0).sum())}


def analyze(cohort, defs, tissue='Tumor'):
    meta = json.loads((OUT / f'{cohort}_extraction.json').read_text(encoding='utf-8'))
    assert meta['definitions_sha256'] == sha(DEFINITIONS)
    data = np.load(OUT / f'{cohort}_raw_counts.npz')
    raw = pd.DataFrame(data['counts'], index=data['cells'], columns=data['genes'])
    ann = pd.read_csv(OUT / f'{cohort}_cells.csv.gz', index_col=0)
    assert list(ann.index) == list(raw.index)
    gate_genes = set(sum(GATES.values(), []))
    assert gate_genes.issubset(raw.columns), f'missing identity markers {gate_genes-set(raw.columns)}'
    gates = pd.DataFrame({k: (raw[gs] > 0).sum(axis=1) >= 2 for k, gs in GATES.items()})
    nonmyeloid = gates[['T','B','epithelial','fibroblast','endothelial','mast']].any(axis=1)
    strict = gates.myeloid & gates.macrophage & ~nonmyeloid & ~gates.granulocyte & ~gates.dendritic
    broad = ann.Cell_type.eq('Myeloids') if cohort == 'GSE132465' else gates.myeloid & ~nonmyeloid
    ann['strict'] = strict
    ann['broad'] = broad
    ann['eligible_umi'] = ann.library_umi >= defs['minimum_umi']
    ann['strict_eligible'] = ann.strict & ann.eligible_umi
    ann['broad_eligible'] = ann.broad & ann.eligible_umi
    ann['all_cells'] = 1
    coverage = ann.groupby(['patient','tissue'])[['all_cells','eligible_umi','strict','strict_eligible','broad','broad_eligible']].sum().reset_index()
    coverage.insert(0, 'cohort', cohort)
    coverage.to_csv(OUT / f'{cohort}_cell_coverage.tsv', sep='\t', index=False)
    if cohort == 'GSE132465':
        pd.crosstab(ann.Cell_type, ann.strict).to_csv(OUT / f'{cohort}_strict_gate_by_published_lineage.tsv', sep='\t')
    ann[['patient','sample','tissue','library_umi','detected_genes','strict','broad','eligible_umi']].to_csv(OUT / f'{cohort}_cell_inclusion.csv.gz', encoding='utf-8')
    expr = np.log1p(raw.div(ann.library_umi, axis=0) * 10000)
    scores = pd.DataFrame(index=raw.index)
    gene_coverage = []
    for role in ['programs', 'endpoints', 'controls']:
        for name, genes in defs[role].items():
            mapped = [g for g in genes if g in raw]
            gene_coverage.append({'cohort':cohort,'role':role,'name':name,'defined':len(genes),'mapped':len(mapped),
                                  'missing':';'.join(sorted(set(genes)-set(mapped)))})
            measurable = len(mapped)/len(genes) >= .8 if name == 'IFNG_response' else len(mapped)==len(genes)
            scores[name] = expr[mapped].mean(axis=1) if measurable else np.nan
    pd.DataFrame(gene_coverage).to_csv(OUT / f'{cohort}_gene_coverage.tsv', sep='\t', index=False)
    for g in ['SPP1','CXCL9']:
        assert g in raw
        scores[g] = expr[g]
    scores['depth'] = ann.library_umi - raw[[g for g in defs['depth_exclusion_genes'] if g in raw]].sum(axis=1)
    assert (scores.depth >= 0).all()
    rows = []
    for definition in ['strict','broad']:
        eligible = ann.tissue.eq(tissue) & ann[definition] & ann.eligible_umi
        for patient in sorted(ann.loc[ann.tissue.eq(tissue),'patient'].unique()):
            sub = scores.loc[eligible & ann.patient.eq(patient)]
            for program in defs['programs']:
                other = next(p for p in defs['programs'] if p != program)
                for endpoint in defs['endpoints']:
                    for model in ['base','expanded']:
                        controls = ['SPP1','CXCL9','depth']
                        if model == 'expanded':
                            controls += ['C1Q','monocyte_associated','IFNG_response',other]
                        result = {'rho':np.nan, 'reason':'fewer_than_20_cells'}
                        if len(sub) >= defs['minimum_cells']:
                            if sub[[program,endpoint]+controls].isna().any().any():
                                result = {'rho':np.nan, 'reason':'insufficient_gene_coverage'}
                            else:
                                result = partial(sub, program, endpoint, controls)
                        rows.append({'cohort':cohort,'definition':definition,'patient':patient,'tissue':tissue,'n_cells':len(sub),
                                     'program':program,'endpoint':endpoint,'model':model,**result})
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--extract-only', action='store_true')
    parser.add_argument('--reuse-extraction', action='store_true')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    REPORT.mkdir(parents=True, exist_ok=True)
    defs = json.loads(DEFINITIONS.read_text(encoding='utf-8'))
    write_json(OUT / 'frozen_identity_rules.json', {'gates':GATES,'positive_count_threshold':2,'aliases':ALIASES,
        'minimum_effective_df':10,'minimum_ifng_mapping_fraction':.8,'definitions_sha256':sha(DEFINITIONS),
        'script_sha256':sha(Path(__file__))})
    if not args.reuse_extraction:
        for cohort in COHORTS:
            extract(cohort, defs)
    if args.extract_only:
        return
    patients = pd.DataFrame([r for cohort in COHORTS for r in analyze(cohort, defs)])
    patients.to_csv(OUT / 'patient_associations.tsv', sep='\t', index=False)
    summaries = []
    group_cols = ['cohort','definition','program','endpoint','model']
    for i, (keys, sub) in enumerate(patients.groupby(group_cols, sort=True)):
        values = sub.rho.dropna()
        summaries.append({**dict(zip(group_cols,keys)),**summarize(values,defs['seed']+i),
                          'n_cells':int(sub.loc[sub.rho.notna(),'n_cells'].sum())})
    summary = pd.DataFrame(summaries)
    main_mask = summary.definition.eq('strict') & summary.model.eq('expanded')
    assert main_mask.sum() == 8
    summary['holm_p_primary_family'] = np.nan
    summary.loc[main_mask,'holm_p_primary_family'] = multipletests(summary.loc[main_mask,'p_value'],method='holm')[1]
    summary.to_csv(OUT / 'cohort_associations.tsv', sep='\t', index=False)
    primary = summary.loc[main_mask].copy()
    primary.to_csv(OUT / 'primary_eight_comparisons.tsv', sep='\t', index=False)
    provenance_path = ROOT/'results/atlas/state_cell_metrics.tsv.gz'
    provenance = pd.read_csv(provenance_path,sep='\t')[['study_id','donor_id']].drop_duplicates()
    core_studies = sorted(provenance.study_id.unique())
    assert len(provenance) == 51
    assert not any('Lee_2020' in s or 'Khaliq_2022' in s for s in core_studies)
    write_json(OUT/'atlas_source_comparison.json', {'core_source_file':str(provenance_path.relative_to(ROOT)),
        'core_columns':provenance.columns.tolist(), 'source_values':{c:sorted(provenance[c].dropna().astype(str).unique()) for c in provenance.columns if 'study' in c or 'source' in c},
        'replication_source_families':['Lee_2020/GSE132465','Khaliq_2022/GSE200997'],
        'core_patients':len(provenance), 'source_families_disjoint_from_core51':True,
        'interpretation':'Previously used discovery resources, independently processed; no claim of independently verified cross-resource patient identity.'})
    text = ['# 原始 UMI 条件关系复现结果', '', '按冻结方案重新读取两队列全基因原始 UMI；主要分析为不使用终点或主要程序基因的巨噬细胞标记门控。', '',
            '| 队列 | 程序 | 终点 | 患者数 | 细胞数 | 偏ρ [95%区间] | Holm P |',
            '|---|---|---|---:|---:|---|---:|']
    labels = {'resident_associated':'FOLR2/LYVE1/SELENOP','inflammatory':'IL1B/S100A8/S100A9'}
    for r in primary.itertuples():
        text.append(f'| {r.cohort} | {labels[r.program]} | {r.endpoint} | {r.n_patients} | {r.n_cells} | {r.rho:.3f} [{r.ci_low:.3f}, {r.ci_high:.3f}] | {r.holm_p_primary_family:.4g} |')
    text += ['', '表中为扩展模型：SPP1、CXCL9、目标排除深度、C1Q、单核细胞相关程序、IFNγ反应及另一主要程序。原基本模型及较宽细胞定义保存在 cohort_associations.tsv，逐患者估计与排除原因在 patient_associations.tsv。', '',
             '两资源已用于发现及其他项目分析，本结果是原始计数独立处理复现，不是从未使用患者的外部验证。严格门控定义与原Atlas巨噬细胞注释也不完全相同。所有八项主比较共同Holm校正；不可测项P=1占据检验家族。']
    (REPORT/'replication_results.md').write_text('\n'.join(text)+'\n',encoding='utf-8')
    print(primary.to_string(index=False),flush=True)


if __name__ == '__main__':
    main()
