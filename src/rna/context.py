"""Align HLA endpoints and separate within-patient, between-patient and tissue effects."""
from src.common.context import *
from scipy import sparse, stats
from statsmodels.stats.multitest import multipletests

legacy = module_from_script('state_base', 'src/rna/states.py')
CONTEXT = {
    'interferon_response': ['ISG15', 'IFIT1', 'IFIT3', 'MX1', 'ISG20'],
    'resident_associated': ['FOLR2', 'LYVE1', 'SELENOP'],
    'inflammatory': ['IL1B', 'S100A8', 'S100A9'],
    'lysosomal': ['LAMP1', 'LAMP2', 'CTSD', 'PSAP', 'GPNMB'],
}

def summarize(frame, column):
    r = legacy.multilevel_summary(frame, column, SEED)
    if r:
        r.update(rho=np.tanh(r['estimate']), rho_ci_low=np.tanh(r['ci_low']), rho_ci_high=np.tanh(r['ci_high']))
    return r

def main():
    obs = pd.read_csv(OLD / 'state_cell_metrics.tsv.gz', sep='\t', low_memory=False)
    rawobs = pd.read_csv(OLD / 'atlas_macrophage_cells.tsv.gz', sep='\t', low_memory=False)
    indices = pd.Index(rawobs.atlas_row).get_indexer(obs.atlas_row)
    assert min(indices) >= 0 and obs.atlas_row.is_unique
    x = sparse.load_npz(OLD / 'atlas_macrophage_counts.npz')[indices]
    var = pd.read_csv(OLD / 'atlas_macrophage_features.tsv', sep='\t').sort_values(
        ['atlas_n_cells', 'gene_index'], ascending=[False, True]).drop_duplicates('gene_symbol')
    mapping = var.set_index('gene_symbol').gene_index
    genes = sorted(set(['SPP1', 'CXCL9'] + sum(MODULES.values(), []) + sum(CONTEXT.values(), [])))
    assert set(genes) <= set(mapping.index)
    counts = x[:, mapping.loc[genes].to_numpy()].toarray()
    total = obs.available_feature_umi.to_numpy(float)
    count = pd.DataFrame(counts, columns=genes)
    norm = pd.DataFrame(np.log1p(counts / total[:, None] * 1e4), columns=genes)
    measured = pd.DataFrame({g: legacy.rarefied(total, count[g].to_numpy()) for g in genes})
    excluded = ['SPP1', 'CXCL9'] + sorted(set(sum(MODULES.values(), []) + sum(CONTEXT.values(), [])))
    background = total - count[excluded].sum(axis=1).to_numpy()
    assert (background > 0).all()
    endpoints = {**MODULES, **{g: [g] for g in sorted(set(sum(MODULES.values(), [])))}}
    for m in ['legacy_HLAII', 'heterodimer']:
        endpoints.update({m + '_without_' + g: [v for v in MODULES[m] if v != g] for g in MODULES[m]})
    for key, gs in {**endpoints, **CONTEXT}.items():
        norm[key] = norm[gs].mean(axis=1)
        measured[key] = measured[gs].mean(axis=1)
    for gene in ['SPP1', 'CXCL9']:
        assert np.allclose(norm[gene], obs[gene + '_lognorm'])
    save(pd.DataFrame([dict(endpoint=k, genes=';'.join(v)) for k, v in {**endpoints, **CONTEXT}.items()]), 'rna_endpoint_definitions.tsv')
    correlations, sparsity, means, contexts = [], [], [], []
    for (study, donor, tissue), g in obs.groupby(['study_id', 'donor_id', 'sample_type'], sort=True):
        idx = g.index.to_numpy()
        base = dict(study_id=study, donor_id=donor, sample_type=tissue, n_cells=len(idx))
        cov = stats.rankdata(background[idx])[:, None]
        sparsity.append(dict(**base, spp1_positive=int(count.loc[idx, 'SPP1'].gt(0).sum()),
            cxcl9_positive=int(count.loc[idx, 'CXCL9'].gt(0).sum())))
        for ep in endpoints:
            means.append(dict(**base, endpoint=ep, hla_mean=norm.loc[idx, ep].mean(),
                hla_expected1500=measured.loc[idx, ep].mean(), spp1_mean=norm.loc[idx, 'SPP1'].mean(),
                cxcl9_mean=norm.loc[idx, 'CXCL9'].mean(), background_mean=background[idx].mean()))
            for target in ['SPP1', 'CXCL9']:
                rho = legacy.partial_rho(norm.loc[idx, target].to_numpy(), norm.loc[idx, ep].to_numpy(), cov)
                correlations.append(dict(**base, endpoint=ep, target=target, rho=rho, fisher_z=fisher(rho)))
        if tissue == 'tumor':
            # These four descriptive programs were fixed before their expression was inspected.
            z = np.column_stack([cov, stats.rankdata(norm.loc[idx, ['SPP1', 'CXCL9']].to_numpy(), axis=0)])
            for program in CONTEXT:
                for ep in ['legacy_HLAII', 'DR']:
                    rho = legacy.partial_rho(norm.loc[idx, program].to_numpy(), norm.loc[idx, ep].to_numpy(), z)
                    contexts.append(dict(**base, program=program, endpoint=ep, rho=rho, fisher_z=fisher(rho)))
    corr, means, sp = pd.DataFrame(correlations), pd.DataFrame(means), pd.DataFrame(sparsity)
    save(corr, 'rna_within_patient.tsv'); save(means, 'rna_patient_means.tsv'); save(sp, 'rna_expression_eligibility.tsv')
    rows = []
    for keys, g in corr.groupby(['sample_type', 'endpoint', 'target']):
        rows.append(dict(sample_type=keys[0], endpoint=keys[1], target=keys[2], **summarize(g, 'fisher_z')))
    summary = pd.DataFrame(rows)
    for key, g in summary.groupby(['sample_type', 'target']):
        ids = g[g.endpoint.isin(MODULES)].index
        summary.loc[ids, 'holm_p_7_modules'] = multipletests(summary.loc[ids, 'study_signflip_p'], method='holm')[1]
    save(summary, 'rna_within_summary.tsv')
    paired = corr.pivot(index=['study_id', 'donor_id', 'endpoint', 'target'], columns='sample_type', values='fisher_z').dropna().reset_index()
    paired['tumor_minus_normal_z'] = paired.tumor - paired.normal
    rows = []
    for keys, g in paired.groupby(['endpoint', 'target']):
        r = dict(endpoint=keys[0], target=keys[1], **legacy.multilevel_summary(g, 'tumor_minus_normal_z'))
        for tissue in ['normal', 'tumor']:
            r[tissue + '_matched_rho'] = np.tanh(legacy.multilevel_summary(g, tissue)['estimate'])
        rows.append(r)
    save(paired, 'rna_tissue_matched_patients.tsv'); save(pd.DataFrame(rows), 'rna_tissue_matched_summary.tsv')
    # Between-patient effects require at least five patients per study, and are re-ranked within study.
    rows, between = [], []
    rng = np.random.default_rng(SEED)
    for (tissue, ep), g in means[means.endpoint.isin(MODULES)].groupby(['sample_type', 'endpoint']):
        groups = [sub for _, sub in g.groupby('study_id') if len(sub) >= 5 and sub.spp1_mean.nunique() >= 4 and sub.hla_mean.nunique() >= 4]
        if not groups:
            continue
        observed, distributions = [], []
        for sub in groups:
            a, b = sub.spp1_mean.to_numpy(), sub.hla_mean.to_numpy()
            rho = stats.spearmanr(a, b).statistic
            between.append(dict(sample_type=tissue, endpoint=ep, study_id=sub.study_id.iloc[0], n_patients=len(sub), rho=rho))
            observed.append(fisher(rho))
            ix = rng.integers(0, len(a), (20000, len(a)))
            ra, rb = stats.rankdata(a[ix], axis=1), stats.rankdata(b[ix], axis=1)
            ra -= ra.mean(axis=1, keepdims=True); rb -= rb.mean(axis=1, keepdims=True)
            with np.errstate(divide='ignore', invalid='ignore'):
                draws = fisher((ra * rb).sum(axis=1) / np.sqrt((ra * ra).sum(axis=1) * (rb * rb).sum(axis=1)))
            good = draws[np.isfinite(draws)]
            distributions.append(rng.choice(good, size=20000))
        chosen = rng.integers(0, len(groups), (20000, len(groups)))
        draw_indices = rng.integers(0, 20000, chosen.shape)
        bvals = np.array(distributions)[chosen, draw_indices].mean(axis=1)
        low, high = np.tanh(np.quantile(bvals, [.025, .975]))
        rows.append(dict(sample_type=tissue, endpoint=ep, n_patients=sum(map(len, groups)), n_studies=len(groups),
            rho=np.tanh(np.mean(observed)), ci_low=low, ci_high=high, estimator='equal-study Fisher-z; nested patient/study bootstrap'))
    save(pd.DataFrame(between), 'rna_between_studies.tsv'); save(pd.DataFrame(rows), 'rna_between_summary.tsv')
    context = pd.DataFrame(contexts); save(context, 'rna_context_patients.tsv')
    rows = [dict(program=k[0], endpoint=k[1], **summarize(g, 'fisher_z')) for k, g in context.groupby(['program', 'endpoint'])]
    context_summary = pd.DataFrame(rows)
    context_summary['holm_p_8_context_tests'] = multipletests(context_summary.study_signflip_p, method='holm')[1]
    save(context_summary, 'rna_context_summary.tsv')
    # Common-state selection and unsupported cell descriptors.
    support = pd.read_csv(OLD / 'state_common_support.tsv', sep='\t').query('k == 4 and mincell == 5')
    merged = obs.merge(support[['study_id', 'donor_id', 'eligible']], on=['study_id', 'donor_id'], validate='many_to_one')
    selection, unsupported = [], []
    for (study, donor), g in merged.groupby(['study_id', 'donor_id']):
        n = g.groupby(['state_k4', 'sample_type']).size().unstack(fill_value=0)
        common = n.index[(n.normal >= 5) & (n.tumor >= 5)]
        for tissue, sub in g.groupby('sample_type'):
            selection.append(dict(study_id=study, donor_id=donor, sample_type=tissue, selected=bool(sub.eligible.iloc[0]),
                cells=len(sub), spp1=sub.SPP1_lognorm.mean(), hlaii=sub.HLAII_lognorm.mean(),
                mmr=str(sub.mismatch_repair_deficiency_status.iloc[0]), site=str(sub.tissue.iloc[0])))
            for flag, block in sub.groupby(sub.state_k4.isin(common)):
                unsupported.append(dict(study_id=study, donor_id=donor, sample_type=tissue, selected=bool(sub.eligible.iloc[0]),
                    supported=bool(flag), cells=len(block), fraction=len(block)/len(sub), spp1=block.SPP1_lognorm.mean(), hlaii=block.HLAII_lognorm.mean()))
    save(pd.DataFrame(selection), 'state_selection_patients.tsv'); save(pd.DataFrame(unsupported), 'state_unsupported_cells.tsv')
    dec = pd.read_csv(OLD / 'state_patient_decomposition.tsv', sep='\t').query('k == 4 and mincell == 5')
    loo = []
    for ep in ['SPP1', 'HLAII', 'CXCL9']:
        g = dec[dec.endpoint == ep]
        for study in g.study_id.unique():
            loo.append(dict(endpoint=ep, omitted_study=study, **legacy.multilevel_summary(g[g.study_id != study], 'within')))
    save(pd.DataFrame(loo), 'state_leave_study_out.tsv')
    save(norm[['SPP1', 'CXCL9'] + list(MODULES) + list(CONTEXT)].join(obs[['atlas_row', 'study_id', 'donor_id', 'sample_type']]), 'rna_selected_cell_values.tsv.gz')
    print(summary.query("sample_type == 'tumor' and endpoint in @MODULES").to_string(index=False), flush=True)
    print(context_summary.to_string(index=False), flush=True)
    print('RNA extension complete', flush=True)

if __name__ == '__main__':
    main()
