"""HLA subtype, lineage and homogeneous-treatment analyses at the patient level."""
from src.common.context import *
from scipy import stats
from statsmodels.stats.multitest import multipletests

base = module_from_script('clinical_base', 'src/clinical/longitudinal.py')

def infer(frame, features, y_column, adjusted=False, seed=SEED):
    x, y = frame[features].to_numpy(float), frame[y_column].to_numpy(float)
    n, k = x.shape
    if n < 8:
        return pd.DataFrame()
    z = np.column_stack([np.ones(n), frame[['dmmr', 'combination_chemotherapy']].to_numpy(float)]) if adjusted else None
    strata = [np.asarray(v) for v in frame.groupby(['dmmr', 'combination_chemotherapy']).indices.values()] if adjusted else None
    observed = base.rank_effect(x, y, z)
    projection = np.eye(n) if z is None else np.eye(n) - z @ np.linalg.pinv(z)
    xr, yr = projection @ stats.rankdata(x, axis=0), projection @ stats.rankdata(y)
    rng = np.random.default_rng(seed)
    exceed = np.zeros(k)
    for start in range(0, 99999, 2000):
        b = min(2000, 99999-start)
        ix = base.permutation_indices(rng, n, b, strata)
        null = base.correlation_columns(np.broadcast_to(xr, (b, n, k)), yr[ix])
        exceed += (np.abs(null) >= np.abs(observed) - 1e-12).sum(axis=0)
    p = (exceed + 1) / 100000
    ix = base.bootstrap_indices(rng, n, 20000, strata)
    bx, by = stats.rankdata(x[ix], axis=1), stats.rankdata(y[ix], axis=1)
    if adjusted:
        # Stratified index positions retain the design matrix rows.
        bx = np.einsum('ij,bjk->bik', projection, bx)
        by = by @ projection.T
    boot = base.correlation_columns(bx, by)
    ci = np.nanquantile(boot, [.025, .975], axis=0)
    valid = np.isfinite(boot).mean(axis=0)
    finite = np.isfinite(observed)
    p[~finite] = np.nan
    holm = np.full(k, np.nan)
    holm[finite] = multipletests(p[finite], method='holm')[1]
    return pd.DataFrame(dict(endpoint=features, outcome=y_column, n_patients=n, adjusted=adjusted,
        rho=observed, ci_low=ci[0], ci_high=ci[1], permutation_p=p, holm_p=holm, family_size=k,
        bootstrap_valid_fraction=valid))

def main():
    tables = ROOT / 'results/source_tables'
    machinery = pd.read_csv(tables / 'gse236581_antigen_machinery_patient_stage.csv')
    legacy = pd.read_csv(tables / 'gse236581_decomposition_patient_stage_expression.csv')
    keys = ['patient_id', 'treatment_stage', 'compartment']
    stage = machinery.merge(legacy[keys + ['n_cells', 'full_library_sum', 'gene_SPP1', 'program_apc_mhcii']],
        on=keys, validate='one_to_one', suffixes=('', '_legacy'))
    assert (stage.n_cells == stage.n_cells_legacy).all()
    assert np.allclose(stage.full_library_sum, stage.full_library_sum_legacy)
    assert np.allclose(stage.program_apc_mhcii, stage.legacy_program_apc_mhcii)
    definitions = {'SPP1': ['SPP1'], **MODULES}
    for key, genes in definitions.items():
        stage[key] = stage[['gene_' + g for g in genes]].mean(axis=1)
    for m in ['legacy_HLAII', 'heterodimer']:
        for g in MODULES[m]:
            name = m + '_without_' + g
            definitions[name] = [v for v in MODULES[m] if v != g]
            stage[name] = stage[['gene_' + v for v in definitions[name]]].mean(axis=1)
    gene_names = sorted(set(sum(MODULES.values(), [])))
    for gene in gene_names:
        stage[gene] = stage['gene_' + gene]
    endpoints = list(definitions) + gene_names
    clinical = pd.read_csv(tables / 'gse236581_response_clinical_metadata.csv')
    clinical = clinical[clinical.crc_only].set_index('patient_id')
    clinical[['dmmr', 'combination_chemotherapy']] = clinical[['dmmr', 'combination_chemotherapy']].astype(bool)
    patients, results, joint, coverage = [], [], [], []
    families = {'modules': ['SPP1'] + list(MODULES), 'individual_genes': gene_names,
                'gene_omission': [k for k in definitions if '_without_' in k]}
    for compartment, subset in stage.groupby('compartment'):
        pre = subset[subset.treatment_stage == 'Pre'].set_index('patient_id').reindex(clinical.index)
        post = subset[subset.treatment_stage == 'Post'].set_index('patient_id').reindex(clinical.index)
        frame = clinical[['dmmr', 'combination_chemotherapy', 'tumor_regression_ratio']].copy()
        frame['pre_cells'], frame['post_cells'] = pre.n_cells, post.n_cells
        for ep in endpoints:
            frame['delta_' + ep] = post[ep] - pre[ep]
        frame['both_ge20'] = (frame[['pre_cells', 'post_cells']] >= 20).all(axis=1)
        frame = frame.reset_index()
        frame['compartment'] = compartment
        patients.append(frame)
        for label, sub, adjust in [
            ('CRC_all_available', frame, False),
            ('CRC_MMR_regimen_adjusted', frame, True),
            ('CRC_min20', frame[frame.both_ge20], False),
            ('dMMR_monotherapy', frame[frame.dmmr & ~frame.combination_chemotherapy], False),
            ('dMMR_monotherapy_min20', frame[frame.dmmr & ~frame.combination_chemotherapy & frame.both_ge20], False),
        ]:
            coverage.append(dict(compartment=compartment, analysis=label, n_patients=len(sub),
                patients=';'.join(sub.patient_id), sufficient_for_inference=len(sub) >= 8))
            for family, eps in families.items():
                if family != 'modules' and label != 'CRC_all_available':
                    continue
                r = infer(sub, ['delta_' + ep for ep in eps], 'tumor_regression_ratio', adjust)
                if len(r):
                    results.append(r.assign(compartment=compartment, analysis=label, family=family))
            r = infer(sub, ['delta_' + ep for ep in ['legacy_HLAII', 'heterodimer', 'DR', 'DP', 'DQ']], 'delta_SPP1', adjust)
            if len(r):
                joint.append(r.assign(compartment=compartment, analysis=label))
    patient_frame = pd.concat(patients, ignore_index=True)
    save(patient_frame, 'clinical_lineage_patient_deltas.tsv')
    save(pd.concat(results, ignore_index=True), 'clinical_alignment_associations.tsv')
    save(pd.concat(joint, ignore_index=True), 'clinical_direct_delta_correlations.tsv')
    save(pd.DataFrame(coverage), 'clinical_analysis_coverage.tsv')
    composition = pd.read_csv(tables / 'gse236581_decomposition_patient_stage_composition.csv')
    composition = composition[composition.patient_id.isin(clinical.index)].copy()
    lineages = ['monocyte_macrophage', 'spp1_macrophage', 'apc_dendritic', 'neutrophil']
    for name in lineages:
        composition['fraction_' + name] = composition[name] / composition.n_eligible_myeloid_cells
    save(composition, 'clinical_myeloid_composition.tsv')
    pre = composition[composition.treatment_stage == 'Pre'].set_index('patient_id').reindex(clinical.index)
    post = composition[composition.treatment_stage == 'Post'].set_index('patient_id').reindex(clinical.index)
    frame = clinical[['dmmr', 'combination_chemotherapy', 'tumor_regression_ratio']].copy()
    for name in lineages:
        frame['delta_fraction_' + name] = post['fraction_' + name] - pre['fraction_' + name]
    save(infer(frame, ['delta_fraction_' + name for name in lineages], 'tumor_regression_ratio'), 'clinical_composition_associations.tsv')
    # Recover the old patient frame to verify the new endpoint construction independently.
    old = pd.read_csv(ROOT / 'results/longitudinal/clinical_patient_frame.tsv', sep='\t')
    match = patient_frame[patient_frame.compartment == 'eligible_myeloid'].merge(old, on='patient_id')
    assert np.allclose(match.delta_SPP1, match.delta_spp1_gene)
    assert np.allclose(match.delta_legacy_HLAII, match.delta_legacy_apc)
    assert np.allclose(match.delta_heterodimer, match.delta_surface_mhcii_heterodimers)
    r = pd.concat(results)
    print(r[(r.family == 'modules') & (r.endpoint.isin(['delta_SPP1','delta_heterodimer','delta_DR','delta_DQ']))].to_string(index=False), flush=True)
    print('Clinical alignment complete', flush=True)

if __name__ == '__main__':
    main()
