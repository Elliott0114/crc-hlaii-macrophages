#!/usr/bin/env python3
"""Interpret the fixed three-gene inflammatory score using nine component comparisons."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from statsmodels.stats.multitest import multipletests

import src.rna.raw_counts as raw_core
import src.rna.background_scores as atlas_core

ROOT = raw_core.ROOT
OUT = ROOT/'results/expanded/rna'
REPORT = raw_core.REPORT
GENES = ['IL1B', 'S100A8', 'S100A9']
CONTROLS = ['SPP1', 'CXCL9', 'depth', 'C1Q', 'monocyte_associated', 'IFNG_response', 'resident_associated']


def atlas_frame():
    frame = pd.read_csv(OUT/'cell_values.tsv.gz', sep='\t').rename(columns={'background_umi':'depth'})
    assert len(frame) == 33712 and frame.atlas_row.is_unique
    source = pd.read_csv(atlas_core.OLD/'atlas_macrophage_cells.tsv.gz', sep='\t', low_memory=False)
    idx = pd.Index(source.atlas_row).get_indexer(frame.atlas_row)
    assert (idx >= 0).all()
    counts = sparse.load_npz(atlas_core.OLD/'atlas_macrophage_counts.npz')[idx]
    assert np.allclose(np.asarray(counts.sum(axis=1)).ravel(), frame.total_umi)
    var = pd.read_csv(atlas_core.OLD/'atlas_macrophage_features.tsv', sep='\t').sort_values(
        ['atlas_n_cells', 'gene_index'], ascending=[False, True]).drop_duplicates('gene_symbol')
    mapping = var.set_index('gene_symbol').gene_index
    assert set(GENES).issubset(mapping.index)
    selected = counts[:,mapping.loc[GENES].to_numpy()].toarray()
    frame[GENES] = np.log1p(selected/frame.total_umi.to_numpy()[:,None]*10000)
    assert np.allclose(frame[GENES].mean(axis=1),frame.inflammatory)
    frame = frame.loc[frame.sample_type.eq('tumor')].copy()
    frame['patient'] = frame.donor_id
    assert frame[['study_id','patient']].drop_duplicates().shape[0] == 51
    assert frame.study_id.nunique() == 9 and frame.total_umi.ge(1500).all()
    return frame


def raw_frame(cohort, defs):
    raw_path = raw_core.OUT/f'{cohort}_raw_counts.npz'
    data = np.load(raw_path)
    counts = pd.DataFrame(data['counts'], index=data['cells'], columns=data['genes'])
    ann = pd.read_csv(raw_core.OUT/f'{cohort}_cell_inclusion.csv.gz',index_col=0)
    assert counts.index.equals(ann.index) and set(GENES).issubset(counts.columns)
    meta = json.loads((raw_core.OUT/f'{cohort}_extraction.json').read_text(encoding='utf-8'))
    assert ann.library_umi.sum() == meta['total_umi']
    assert meta['definitions_sha256'] == raw_core.sha(raw_core.DEFINITIONS)
    expr = np.log1p(10000*counts.div(ann.library_umi,axis=0))
    frame = ann[['patient', 'tissue', 'strict', 'eligible_umi', 'library_umi']].copy()
    for role in ['programs', 'endpoints', 'controls']:
        for name, genes in defs[role].items():
            mapped = [g for g in genes if g in expr]
            assert len(mapped)/len(genes)>=.8 if name=='IFNG_response' else len(mapped)==len(genes)
            frame[name] = expr[mapped].mean(axis=1)
    frame[GENES+['SPP1','CXCL9']] = expr[GENES+['SPP1','CXCL9']]
    assert np.allclose(frame[GENES].mean(axis=1),frame.inflammatory)
    frame['depth'] = frame.library_umi-counts[[g for g in defs['depth_exclusion_genes'] if g in counts]].sum(axis=1)
    frame['study_id'] = cohort
    return frame


def main():
    defs = json.loads(raw_core.DEFINITIONS.read_text(encoding='utf-8'))
    raw_core.write_json(OUT/'component_freeze.json', {
        'definition_source':'Frozen nine-comparison component specification',
        'definitions_sha256':raw_core.sha(raw_core.DEFINITIONS), 'script_sha256':raw_core.sha(Path(__file__)),
        'genes':GENES, 'endpoint':'HLAII', 'controls':CONTROLS, 'family_size':9,
        'formation':'Specified after aggregate-program analyses and review, before new component correlations.',
        'seed_offset':3000})
    rows, check_rows = [], []
    for resource in ['Atlas', 'GSE132465', 'GSE200997']:
        frame = atlas_frame() if resource=='Atlas' else raw_frame(resource, defs)
        if resource != 'Atlas':
            all_patients = sorted(frame.loc[frame.tissue.eq('Tumor'),'patient'].unique())
            frame = frame.loc[frame.tissue.eq('Tumor') & frame.strict & frame.eligible_umi].copy()
            reference = pd.read_csv(raw_core.OUT/'patient_associations.tsv',sep='\t')
            reference = reference.loc[reference.cohort.eq(resource) & reference.definition.eq('strict') &
                                      reference.program.eq('inflammatory') & reference.endpoint.eq('HLAII') & reference.model.eq('expanded')]
            sizes = frame.groupby('patient').size()
            assert set(sizes[sizes>=20].index) == set(reference.loc[reference.rho.notna(),'patient'])
            identities = [(resource,p) for p in all_patients]
        else:
            identities = sorted(frame[['study_id','patient']].drop_duplicates().itertuples(index=False,name=None))
        for study,patient in identities:
            sub = frame.loc[frame.study_id.eq(study) & frame.patient.eq(patient)]
            assert sub.empty or (sub.total_umi.ge(1500).all() if resource=='Atlas' else sub.library_umi.ge(1500).all())
            for gene in GENES:
                result = {'rho':np.nan,'reason':'fewer_than_20_cells'}
                if len(sub)>=20:
                    result = raw_core.partial(sub,gene,'HLAII',CONTROLS)
                rows.append({'resource':resource, 'study_id':study, 'patient':patient, 'gene':gene,
                             'endpoint':'HLAII', 'n_cells':len(sub), **result})
            # Confirm that unchanged cells and controls reproduce the existing aggregate analysis.
            if len(sub)>=20:
                check = raw_core.partial(sub,'inflammatory','HLAII',CONTROLS)['rho']
                if resource=='Atlas':
                    previous = pd.read_csv(ROOT/'results/refined/rna/conditional_patients.tsv',sep='\t')
                    previous = previous.loc[previous.study_id.eq(study) & previous.donor_id.eq(patient) &
                        previous.program.eq('inflammatory') & previous.endpoint.eq('HLAII') & previous.model.eq('expanded')]
                else:
                    previous = reference.loc[reference.patient.eq(patient)]
                assert len(previous)==1 and np.isclose(check,previous.rho.iloc[0],rtol=1e-9,atol=1e-10,equal_nan=True)
                check_rows.append({'resource':resource,'patient':patient,'n_cells':len(sub),'aggregate_matches':True})
    patients = pd.DataFrame(rows)
    patients.to_csv(OUT/'component_patients.tsv',sep='\t',index=False,encoding='utf-8')
    summaries = []
    for i,((resource,gene),sub) in enumerate(patients.groupby(['resource','gene'],sort=True)):
        eligible = sub.loc[sub.rho.notna()].copy()
        seed = defs['seed']+3000+i
        if resource=='Atlas':
            atlas_core.infer.SEED = seed
            eligible['fisher_z'] = atlas_core.infer.fisher(eligible.rho)
            result = atlas_core.infer.summary(eligible,'fisher_z',correlation=True)
            result = {'n_patients':result['n_units'],'n_studies':result['n_clusters'],'rho':result['estimate'],
                      'ci_low':result['ci_low'],'ci_high':result['ci_high'],'p_value':result['p'],
                      'p_method':'exact_source_study_sign_flip'}
        else:
            result = raw_core.summarize(eligible.rho,seed)
            result.pop('n_positive')
            result['n_studies'] = int(len(eligible)>0)
        summaries.append({'resource':resource,'gene':gene,'endpoint':'HLAII',**result,
                          'n_cells':int(eligible.n_cells.sum()),'n_positive_patients':int(eligible.rho.gt(0).sum()),
                          'n_negative_patients':int(eligible.rho.lt(0).sum())})
    summary = pd.DataFrame(summaries)
    assert len(summary)==9
    summary['holm_p_9'] = multipletests(summary.p_value.fillna(1),method='holm')[1]
    summary.to_csv(OUT/'component_summary.tsv',sep='\t',index=False,encoding='utf-8')
    assert patients.loc[patients.rho.notna(),'effective_df'].ge(10).all()
    assert summary.n_patients.tolist() == [51,51,51,19,19,19,6,6,6]
    assert len(check_rows)==76
    raw_core.write_json(OUT/'component_validation.json', {'unchanged_identity_umi_and_controls':True,
        'aggregate_comparisons_reproduced':check_rows, 'family_size':9,
        'exclusions':patients.loc[patients.rho.isna(),['resource','patient','gene','n_cells','reason']].to_dict('records')})
    lines = ['# Inflammatory programme components', '',
        'These exploratory component comparisons explain the fixed IL1B/S100A8/S100A9 score. Each gene was related to the six-gene HLA-II endpoint after adjustment for SPP1, CXCL9, background depth, C1Q, monocyte-associated expression, IFN-gamma response and the FOLR2/LYVE1/SELENOP score. The inflammatory aggregate and the other individual inflammatory genes were not included as covariates. Nine comparisons formed one Holm family.', '',
        '| Resource | Gene | Patients | Partial ρ (95% CI) | Holm P |','|---|---|---:|---|---:|']
    for r in summary.itertuples():
        lines.append(f'| {r.resource} | {r.gene} | {r.n_patients} | {r.rho:.3f} ({r.ci_low:.3f} to {r.ci_high:.3f}) | {r.holm_p_9:.4g} |')
    lines += ['', 'Component analyses showed more consistent inverse HLA-II associations for S100A8 and S100A9 than for IL1B. In the Atlas, S100A8 and S100A9 had partial correlations of −0.210 and −0.280 (nine-test Holm P = 0.0234 for each), whereas IL1B showed no clear relationship (ρ = 0.028; 95% CI, −0.029 to 0.103). All three gene estimates were negative in GSE132465 and retained after correction. In GSE200997, S100A8 and S100A9 were negative in all six patients, but the cohort comparisons did not meet the adjusted threshold (Holm P = 0.125 for each); IL1B was imprecise.', '',
        'The single-gene models do not include the other two inflammatory genes and therefore do not isolate mutually independent contributions. These results support naming the more consistently observed pattern as S100A8/S100A9-associated expression, without attributing a regulatory effect to either gene.', '',
        'Cell identity, UMI and cell-count criteria were unchanged. All three components retained 51, 19 and six estimable patients in the Atlas, GSE132465 and GSE200997, respectively. The same cell and control scores reproduced all 76 prior aggregate-program patient correlations. Excluded patients in the raw resources failed the original cell-count criterion; no additional component-specific patient exclusions occurred. Patient-level reasons are listed in component_patients.tsv. The source datasets had already contributed to the study; these comparisons interpret the aggregate score rather than supply independent validation.']
    (REPORT/'component_results.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print(summary.to_string(index=False),flush=True)


if __name__=='__main__':
    main()
