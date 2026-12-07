"""Fixed identity/eligibility sensitivities; 2026-11-30; seed 42, 20000 bootstrap draws.

Independent markers are frozen before these results. No P-value-based selection.
Versions: provenance/environment.json. All confidence intervals are pointwise.
"""
from common import ROOT, RUN, CFG, DEFS, IDENTITY, BASE, KNOWN, ENDPOINTS, partial, fisher, summary, save, write_json
import numpy as np
import pandas as pd

KEYS = ['study_id', 'donor_id']
TARGETS = ['resident_associated', 'inflammatory', 'IL1B', 'S100A8', 'S100A9']


def fit_population(frame, population):
    records = []
    for (study, donor), group in frame.groupby(KEYS, sort=True):
        for target in TARGETS:
            other = 'inflammatory' if target == 'resident_associated' else 'resident_associated'
            models = {'base': BASE, 'C1Q_adjusted': BASE + ['C1Q'], 'expanded': BASE + KNOWN + [other]}
            for endpoint in ENDPOINTS:
                for model, covariates in models.items():
                    result = partial(group, target, endpoint, covariates)
                    records.append(dict(population=population, study_id=study, donor_id=donor,
                                        target=target, endpoint=endpoint, model=model,
                                        covariates=';'.join(covariates), **result))
    result = pd.DataFrame(records)
    result['effect'] = fisher(result.rho)
    result['common_estimable'] = result.groupby(KEYS + ['target', 'endpoint']).rho.transform(lambda x: x.notna().all())
    return result


def aggregate(table, extras=None, weighting='equal_study'):
    keys = ['population', 'target', 'endpoint', 'model']
    return [dict(zip(keys, key), **(extras or {}), **summary(g, correlation=True, weighting=weighting))
            for key, g in table.loc[table.common_estimable].groupby(keys, sort=True)]


def main():
    frame = pd.read_csv(RUN / 'results/rna/main_cells.csv.gz', float_precision='round_trip', low_memory=False)
    identity_genes = set(sum(IDENTITY['gates'].values(), [])) | set(CFG['monocyte_markers'])
    targets = set(sum(DEFS['programs'].values(), [])) | set(sum(DEFS['endpoints'].values(), [])) | set(DEFS['controls']['C1Q']) | {'SPP1', 'CXCL9'}
    assert not (identity_genes & targets), identity_genes & targets
    definitions = {
        'all': np.ones(len(frame), dtype=bool),
        'strict_macrophage': frame.strict_macrophage,
        'strict_monocyte_marker_low': frame.strict_macrophage & ~frame.identity_monocyte,
        'strict_monocyte_marker_high': frame.strict_macrophage & frame.identity_monocyte,
        'atlas_monocyte_marker_low': ~frame.identity_monocyte,
        'atlas_monocyte_marker_high': frame.identity_monocyte,
        'exclude_DC_granulocyte_markers': ~frame.identity_dendritic & ~frame.identity_granulocyte,
    }
    tables = []
    coverages = []
    for name, mask in definitions.items():
        subset = frame.loc[mask]
        tables.append(fit_population(subset, name))
        coverage = frame[KEYS].copy()
        coverage['included'] = np.asarray(mask, dtype=int)
        coverage = coverage.groupby(KEYS).agg(n_original=('included', 'size'), n_subset=('included', 'sum')).reset_index()
        coverage['population'] = name
        coverages.append(coverage)
        print('Independent identity sensitivity fitted:', name, len(subset), 'cells', flush=True)
    identity = pd.concat(tables, ignore_index=True)
    save(identity, 'results/rna/identity_patients.csv')
    save(pd.concat(coverages, ignore_index=True), 'results/rna/identity_cell_coverage.csv')
    save(pd.DataFrame(aggregate(identity)), 'results/rna/identity_summary.csv')
    reference = identity.loc[identity.population.eq('all') & identity.common_estimable]
    matches = []; deltas = []
    for (population, target, endpoint, model), group in identity.loc[identity.common_estimable].groupby(['population', 'target', 'endpoint', 'model']):
        ref = reference.loc[reference.target.eq(target) & reference.endpoint.eq(endpoint) & reference.model.eq(model)]
        paired = group.merge(ref[KEYS + ['effect', 'rho']], on=KEYS, suffixes=('_subset', '_all'), validate='one_to_one')
        paired['effect'] = paired.effect_all
        matches.append(dict(population=population, target=target, endpoint=endpoint, model=model,
                            **summary(paired, correlation=True)))
        paired['effect'] = paired.effect_subset - paired.effect_all
        deltas.append(dict(population=population, target=target, endpoint=endpoint, model=model,
                           metric='paired_difference_in_Fisher_z', **summary(paired)))
    save(pd.DataFrame(matches), 'results/rna/identity_same_patients_reference.csv')
    save(pd.DataFrame(deltas), 'results/rna/identity_paired_differences.csv')
    failures = identity.groupby(['population', 'target', 'endpoint', 'model', 'reason'], dropna=False).size().reset_index(name='n_patients')
    save(failures, 'results/rna/identity_estimability.csv')

    # Annotation/QC summaries retain missing labels explicitly; no retrospective reannotation.
    for field in ['cell_type_original_study', 'cell_type_predicted_scANVI', 'SOLO_doublet_status']:
        save(frame.groupby(['study_id', field], dropna=False).size().reset_index(name='n_cells'),
             'results/rna/annotation_' + field + '.csv')
    marker_columns = [x for x in frame if x.startswith('identity_')]
    save(frame.groupby(KEYS)[marker_columns].mean().reset_index(), 'results/rna/identity_marker_profiles.csv')

    weighting = aggregate(reference, dict(sensitivity='equal_patient'), weighting='equal_patient')
    counts = frame[KEYS].drop_duplicates().groupby('study_id').size()
    singletons = counts.index[counts.eq(1)].tolist()
    weighting += aggregate(reference.loc[~reference.study_id.isin(singletons)], dict(sensitivity='exclude_single_patient_studies'))
    save(pd.DataFrame(weighting), 'results/rna/weighting_sensitivity_summary.csv')
    loso = []
    for study in counts.index:
        loso += aggregate(reference.loc[~reference.study_id.eq(study)], dict(excluded_study=study))
    save(pd.DataFrame(loso), 'results/rna/leave_one_study_out_summary.csv')
    study_rows = []
    for (study, target, endpoint, model), group in reference.groupby(['study_id', 'target', 'endpoint', 'model']):
        study_rows.append(dict(study_id=study, target=target, endpoint=endpoint, model=model,
                               n_patients=len(group), rho=float(np.tanh(group.effect.mean())),
                               minimum_patient_rho=group.rho.min(), maximum_patient_rho=group.rho.max()))
    save(pd.DataFrame(study_rows), 'results/rna/sensitivity_study_estimates.csv')

    tumor = pd.read_csv(RUN / 'results/rna/tumor_only_candidate_cells.csv.gz', float_precision='round_trip', low_memory=False)
    populations = {'tumor_only_original_77_frame': tumor.within_original_77_pairs & tumor.depth_eligible,
                   'tumor_only_external_studies': tumor.depth_eligible}
    tumor_tables = []
    for population, mask in populations.items():
        result = fit_population(tumor.loc[mask], population)
        tumor_tables.append(result)
        print('Tumour-only eligibility fitted:', population, flush=True)
    tumor_results = pd.concat(tumor_tables, ignore_index=True)
    save(tumor_results, 'results/rna/tumor_only_patients.csv')
    save(pd.DataFrame(aggregate(tumor_results)), 'results/rna/tumor_only_summary.csv')
    save(pd.DataFrame(aggregate(tumor_results, weighting='equal_patient')), 'results/rna/tumor_only_equal_patient_summary.csv')
    coverage = pd.read_csv(RUN / 'results/rna/tumor_only_patient_coverage.csv')
    original = pd.read_csv(ROOT / 'results/manuscript_tables/crc_atlas_external_paired_patient_deltas.csv.gz')
    patients = original.loc[original.specification.eq('external_naive_all_myeloid_min20'),
                            ['study', 'donor', 'n_cells_normal', 'n_cells_tumor']].drop_duplicates()
    patients = patients.rename(columns={'study': 'study_id', 'donor': 'donor_id',
                                       'n_cells_normal': 'paired_all_myeloid_normal', 'n_cells_tumor': 'paired_all_myeloid_tumor'})
    assert len(patients) == 77
    patients = patients.merge(coverage, on=KEYS, how='left', validate='one_to_one')
    main_keys = set(map(tuple, frame[KEYS].drop_duplicates().to_numpy()))
    patients['retained_primary_51'] = [tuple(x) in main_keys for x in patients[KEYS].to_numpy()]
    assert patients.retained_primary_51.sum() == 51
    for field in ['age', 'sex', 'tumor_stage']:
        available = tumor.groupby(KEYS)[field].agg(lambda x: ';'.join(sorted(set(str(y) for y in x.dropna())))).rename(field).reset_index()
        patients = patients.merge(available, on=KEYS, how='left', validate='one_to_one')
    save(patients, 'results/rna/retained_excluded_77_patients.csv')
    descriptors = []
    for retained, group in patients.groupby('retained_primary_51'):
        for field in ['paired_all_myeloid_normal', 'paired_all_myeloid_tumor', 'n_cells', 'n_depth_eligible', 'median_umi', 'median_detected']:
            values = group[field].dropna()
            descriptors.append(dict(retained_primary_51=retained, measurement=field, patients=len(group),
                                    n_available=len(values), median=values.median(), q25=values.quantile(.25), q75=values.quantile(.75)))
    save(pd.DataFrame(descriptors), 'results/rna/retained_excluded_summary.csv')
    write_json('results/rna/identity_checks.json', dict(identity_genes_independent_of_targets=True,
        identity_genes=sorted(identity_genes), marker_positive_rule='at least two detected genes; marker-low is not proof of absence',
        original_patient_count=51, original_study_count=9, all_original_cells_SOLO_singlet=bool(frame.SOLO_doublet_status.eq('singlet').all()),
        excluded_single_patient_studies=singletons, original_77_specification='external_naive_all_myeloid_min20',
        all_models_fixed=True, new_p_values_generated=False, expanded_cohort_is_independent_replication=False,
        eligible_pairs_canceled_only_for_tumor_sensitivity=True, no_new_ambient_RNA_correction=True,
        unavailable_77_patient_covariates_not_imputed=True))
    print('Identity, weighting, leave-study-out and tumour-only analyses complete.', flush=True)


if __name__ == '__main__':
    main()
