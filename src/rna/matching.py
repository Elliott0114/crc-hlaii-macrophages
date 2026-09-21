"""Within-patient SPP1 range and outcome-blind expression matching."""
from src.common.matching import *
from scipy import sparse
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist

def match_groups(values, low, high, positive):
    li, hi = np.flatnonzero(low), np.flatnonzero(high)
    if not len(li) or not len(hi): return np.array([], int), np.array([], int)
    distance = cdist(values[hi], values[li])
    allowed = np.max(np.abs(values[hi, None, :] - values[None, li, :]), axis=2) <= .2 + 1e-12
    allowed &= (positive[hi, None, :] == positive[None, li, :]).all(axis=2)
    # Dummy assignments make matching cardinality dominate any finite distance sum.
    penalty = (min(len(li), len(hi)) + 1) * 2.
    cost = np.full((len(hi), len(li) + len(hi)), penalty)
    cost[:, :len(li)] = np.where(allowed, distance, penalty * 2)
    rows, cols = linear_sum_assignment(cost)
    keep = cols < len(li)
    rows, cols = rows[keep], cols[keep]
    assert allowed[rows, cols].all()
    return li[cols], hi[rows]

def main():
    d = pd.read_csv(V5/'rna_selected_cell_values.tsv.gz', sep='\t')
    metadata = pd.read_csv(OLD/'state_cell_metrics.tsv.gz', sep='\t')
    rawmeta = pd.read_csv(OLD/'atlas_macrophage_cells.tsv.gz', sep='\t')
    assert d.atlas_row.is_unique and metadata.atlas_row.is_unique
    m = metadata.set_index('atlas_row').loc[d.atlas_row]
    ix = pd.Index(rawmeta.atlas_row).get_indexer(d.atlas_row); assert (ix >= 0).all()
    x = sparse.load_npz(OLD/'atlas_macrophage_counts.npz')[ix]
    var = pd.read_csv(OLD/'atlas_macrophage_features.tsv', sep='\t').sort_values(
        ['atlas_n_cells','gene_index'], ascending=[False,True]).drop_duplicates('gene_symbol')
    mapping = var.set_index('gene_symbol').gene_index
    definitions = pd.read_csv(V5/'rna_endpoint_definitions.tsv', sep='\t')
    # Union reproduces the v5 common depth covariate exactly.
    genes = sorted({'SPP1','CXCL9'} | set(';'.join(definitions.genes).split(';')))
    d['background'] = m.available_feature_umi.to_numpy() - np.asarray(x[:, mapping.loc[genes]].sum(axis=1)).ravel()
    assert (d.background > 0).all()
    d = d[d.sample_type.eq('tumor')].sort_values('atlas_row').reset_index(drop=True)
    save(d, 'rna_analysis_cells.tsv.gz')
    effects, coverage, pairs, balance, constants = [], [], [], [], []
    for (study, donor), g in d.groupby(['study_id','donor_id'], sort=True):
        base = dict(study_id=study, donor_id=donor)
        g = g.reset_index(drop=True)
        rawcov = g[['SPP1','CXCL9','background']].to_numpy()
        ranks = rank_columns(rawcov)
        sd = ranks.std(axis=0)
        values = (ranks-ranks.mean(axis=0))/np.where(sd > 0, sd, 1)
        constants.append(dict(**base,n_cells=len(g),constant_spp1=sd[0]==0,constant_cxcl9=sd[1]==0,
                              constant_depth=sd[2]==0))
        positive = rawcov[:,:2] > 0
        cutoff = g.loc[g.SPP1.gt(0),'SPP1'].median()
        high_spp1 = g.SPP1.gt(0) & g.SPP1.ge(cutoff)
        for program in PROGRAMS:
            covbase = dict(**base, program=program, n_cells=len(g), spp1_positive=int(positive[:,0].sum()))
            coverage.append(dict(**covbase,analysis='high_spp1',cutoff_low=cutoff,cutoff_high=cutoff,
                                 retained_cells=int(high_spp1.sum()),n_pairs=0,eligible=int(high_spp1.sum())>=20))
            if high_spp1.sum() >= 20:
                for ep in ENDPOINTS:
                    r = partial(g.loc[high_spp1,program],g.loc[high_spp1,ep],rank_columns(rawcov[high_spp1]))
                    effects.append(dict(**base,program=program,endpoint=ep,analysis='high_spp1',
                                        n_cells=int(high_spp1.sum()),n_pairs=0,effect=fisher(r),reported_effect=r))
            qlo,qhi = g[program].quantile([1/3,2/3])
            low,high = g[program].le(qlo).to_numpy(),g[program].ge(qhi).to_numpy()
            overlap = low & high; low &= ~overlap; high &= ~overlap
            li,hi = match_groups(values,low,high,positive)
            eligible = len(li)>=10
            coverage.append(dict(**covbase,analysis='matched',cutoff_low=qlo,cutoff_high=qhi,
                                 retained_cells=2*len(li),n_pairs=len(li),eligible=eligible,
                                 lower_candidates=int(low.sum()),upper_candidates=int(high.sum()),
                                 overlapping_ties_excluded=int(overlap.sum())))
            for j,name in enumerate(['SPP1','CXCL9','background']):
                pre = values[high,j].mean()-values[low,j].mean() if high.any() and low.any() else np.nan
                post = (values[hi,j]-values[li,j]).mean() if len(li) else np.nan
                balance.append(dict(**base,program=program,covariate=name,eligible=eligible,n_pairs=len(li),
                                    before_standardized_rank_difference=pre,after_standardized_rank_difference=post,
                                    largest_pair_difference=np.max(abs(values[hi,j]-values[li,j])) if len(li) else np.nan))
            if len(li):
                for lo,h in zip(li,hi):
                    pairs.append(dict(**base,program=program,eligible=eligible,low_atlas_row=int(g.at[lo,'atlas_row']),
                                      high_atlas_row=int(g.at[h,'atlas_row']),
                                      spp1_rank_difference=values[h,0]-values[lo,0],
                                      cxcl9_rank_difference=values[h,1]-values[lo,1],
                                      depth_rank_difference=values[h,2]-values[lo,2]))
            if eligible:
                assert len(set(li))==len(li) and len(set(hi))==len(hi) and not set(li)&set(hi)
                assert (positive[li]==positive[hi]).all()
                for ep in ENDPOINTS:
                    erank = stats.rankdata(g[ep]) / (len(g)+1)
                    delta = float(np.mean(erank[hi]-erank[li]))
                    effects.append(dict(**base,program=program,endpoint=ep,analysis='matched',
                                        n_cells=2*len(li),n_pairs=len(li),effect=delta,reported_effect=delta))
        print('RNA completed',donor,flush=True)
    effects = pd.DataFrame(effects)
    rows=[]
    for analysis in ['high_spp1','matched']:
        for program in PROGRAMS:
            for ep in ENDPOINTS:
                sub=effects[(effects.analysis==analysis)&(effects.program==program)&(effects.endpoint==ep)]
                rows.append(dict(analysis=analysis,program=program,endpoint=ep,
                                 **summary(sub,correlation=analysis=='high_spp1')))
    result=holm(pd.DataFrame(rows),8)
    save(effects,'rna_patient_effects.tsv'); save(result,'rna_summary.tsv')
    save(pd.DataFrame(coverage),'rna_coverage.tsv'); save(pd.DataFrame(pairs),'rna_matched_pairs.tsv.gz')
    save(pd.DataFrame(balance),'rna_matching_balance.tsv'); save(pd.DataFrame(constants),'rna_constant_covariates.tsv')
    save(effects.groupby(['analysis','program','endpoint','study_id']).agg(n_patients=('effect','count'),
         mean_effect=('effect','mean')).reset_index(),'rna_study_effects.tsv')
    print(result.to_string(index=False),flush=True)

if __name__=='__main__': main()
