"""Patient-held-out macrophage classification and actual spatial neighborhood tests."""
from src.common.context import *
import json
import anndata as ad
from scipy import stats
from scipy.spatial import cKDTree
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests

base = module_from_script('protein_base', 'src/protein/definitions.py')
rna = module_from_script('rna_base', 'src/rna/states.py')

def main():
    a = ad.read_h5ad(base.H5AD)
    colon = a.obs['sample'].astype(str).eq('Colon').to_numpy()
    obs = a.obs.loc[colon].reset_index(drop=True).rename(columns={'cell_type': 'author_cell_type'}).copy()
    x = np.asarray(a.X[colon], dtype=np.float64)
    markers = list(map(str, a.var_names))
    obs['region'] = obs.region_num.astype(str).map(base.normalize_region)
    meta = pd.read_csv(base.REGION_META)
    meta = meta[meta.tissue.str.lower() == 'colon'].copy()
    meta['region'] = meta.reg.map(base.normalize_region)
    obs['patient_id'] = obs.region.map(meta.set_index('region').patient_number.astype('Int64').astype(str))
    obs['is_tumor'] = obs.region.map(meta.set_index('region')['type']).str.upper().isin(['CT', 'IF'])
    bg_indices = [i for i, m in enumerate(markers) if m not in base.TARGETS]
    background = x[:, bg_indices]
    scaled, _ = base.target_excluded_robust_scale(background, obs.region.to_numpy(str), [markers[i] for i in bg_indices])
    classes = obs.author_cell_type.astype(str).map(base.anchor_class)
    labels, anchors = classes.fillna('').to_numpy(str), classes.notna().to_numpy()
    regions = obs.region.to_numpy(str)
    training = base.balanced_training_indices(regions, labels, anchors, base.stable_seed('full_target_excluded', base.SEED_CLASSIFIER))
    pred = np.full(len(obs), '', dtype=object); prob = np.zeros(len(obs)); cv = []
    for patient in sorted(obs.patient_id.unique()):
        holdout = obs.patient_id.eq(patient).to_numpy()
        train = training[~holdout[training]]
        model = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, solver='lbfgs', max_iter=1000,
            class_weight='balanced', random_state=base.SEED_CLASSIFIER))
        model.fit(scaled[train], labels[train])
        probabilities = model.predict_proba(scaled[holdout])
        pred[holdout] = model.classes_[probabilities.argmax(axis=1)]
        prob[holdout] = probabilities.max(axis=1)
        evaluated = holdout & anchors
        cv.append(dict(patient_id=patient, anchor_cells=int(evaluated.sum()),
            balanced_accuracy_macro=balanced_accuracy_score(labels[evaluated]=='Macrophage', pred[evaluated]=='Macrophage'),
            assignment_fraction=float((prob[holdout] >= .7).mean())))
        print('Cross-fitted patient', patient, flush=True)
    obs['predicted'] = pred; obs['probability'] = prob
    obs['assigned'] = np.where(prob >= .7, pred, 'Unassigned')
    save(pd.DataFrame(cv), 'protein_patient_holdout_cv.tsv')
    withheld = obs[obs.is_tumor & obs.author_cell_type.eq('SPP1_MACs')]
    recall = withheld.groupby(['patient_id', 'assigned'], observed=True).size().unstack(fill_value=0)
    recall['total'] = recall.sum(axis=1)
    for name in ['Macrophage', 'Unassigned', 'Epithelial', 'Fibroblast', 'Other']:
        if name not in recall: recall[name] = 0
        recall['fraction_' + name] = recall[name] / recall.total
    save(recall.reset_index(), 'protein_withheld_spp1_recall.tsv')
    save(obs[obs.is_tumor].groupby(['author_cell_type','assigned'], observed=True).size().reset_index(name='cells'), 'protein_label_agreement.tsv')
    values = {m: x[:, markers.index(m)] for m in markers}
    marker_macro = np.zeros(len(obs), dtype=bool)
    effects, marker_thresholds, spatial, display = [], [], [], []
    for region, sub in obs[obs.is_tumor].groupby('region'):
        ids = sub.index.to_numpy(); n = len(ids)
        ranks = stats.rankdata(x[ids], axis=0) / (n+1)
        r = {m: ranks[:, markers.index(m)] for m in markers}
        gate = ((r['CD68'] >= .8) | (r['CD163'] >= .8)) & (r['PanCK'] < .5) & (r['EpCAM'] < .5) & (r['CD3'] < .75)
        marker_macro[ids] = gate
        marker_thresholds.append(dict(region=region, patient_id=sub.patient_id.iloc[0], n_cells=n, gate_cells=int(gate.sum()),
            rule='CD68 or CD163 top 20%; PanCK/EpCAM below median; CD3 below top quartile; region-relative sensitivity definition'))
        xy = sub[['x', 'y']].to_numpy(float)
        assert np.isfinite(xy).all()
        _, nearest = cKDTree(xy).query(xy, k=32, workers=2)
        neighbors = np.array([row[row != i][:30] for i, row in enumerate(nearest)])
        assert neighbors.shape == (n, 30) and not np.any(neighbors == np.arange(n)[:, None])
        epithelial = sub.author_cell_type.isin(base.EPI_ANCHORS).to_numpy()
        tcell = sub.author_cell_type.isin(['CD4T', 'CD8T', 'Treg']).to_numpy()
        masks = {'patient_crossfit': (pred[ids]=='Macrophage') & (prob[ids] >= .7),
                 'author_macrophage': sub.author_cell_type.isin(base.AUTHOR_BROAD_MACRO).to_numpy(),
                 'marker_gate': gate}
        for definition, mask in masks.items():
            if mask.sum() < 50: continue
            target = x[ids[mask]][:, [markers.index(m) for m in base.TARGETS]]
            bg = background[ids[mask]]
            bgload = stats.rankdata(bg, axis=0).mean(axis=1) / (len(bg)+1)
            sr = stats.rankdata(target[:, 0]) / (len(bg)+1)
            for adjustment in ['none', 'linear', 'quadratic']:
                cov = np.empty((len(bg), 0)) if adjustment == 'none' else bgload[:, None]
                if adjustment == 'quadratic': cov = np.column_stack([bgload, bgload**2])
                rho = rna.partial_rho(target[:, 0], target[:, 1], cov)
                effects.append(dict(region=region, patient_id=sub.patient_id.iloc[0], definition=definition,
                    adjustment=adjustment, n_cells=int(mask.sum()), rho=rho, fisher_z=fisher(rho)))
            for k in [10, 20, 30]:
                proportions = {'epithelial': epithelial[neighbors[:, :k]].mean(axis=1), 'T_cell': tcell[neighbors[:, :k]].mean(axis=1)}
                for neighborhood, fraction in proportions.items():
                    other = proportions['T_cell' if neighborhood == 'epithelial' else 'epithelial']
                    for adjustment in ['SPP1', 'SPP1_background', 'SPP1_other_neighborhood']:
                        cov = sr[:, None]
                        if adjustment == 'SPP1_background': cov = np.column_stack([cov, bgload, bgload**2])
                        if adjustment == 'SPP1_other_neighborhood': cov = np.column_stack([cov, stats.rankdata(other[mask])])
                        rho = rna.partial_rho(fraction[mask], target[:, 1], cov)
                        spatial.append(dict(region=region, patient_id=sub.patient_id.iloc[0], definition=definition,
                            adjustment=adjustment, k=k, neighborhood=neighborhood, n_cells=int(mask.sum()), rho=rho, fisher_z=fisher(rho)))
            if definition == 'patient_crossfit':
                block = sub.loc[mask, ['region','patient_id','x','y','author_cell_type']].copy()
                block['SPP1'] = target[:, 0]; block['HLADR'] = target[:, 1]
                block['SPP1_rank'] = sr; block['HLADR_rank'] = stats.rankdata(target[:, 1]) / (len(bg)+1)
                block['epithelial_fraction20'] = epithelial[neighbors[:, :20]].mean(axis=1)[mask]
                block['T_cell_fraction20'] = tcell[neighbors[:, :20]].mean(axis=1)[mask]
                block['background_rank'] = bgload
                display.append(block)
        print('Neighborhoods', region, n, flush=True)
    save(pd.DataFrame(marker_thresholds), 'protein_marker_gate_definition.tsv')
    save(pd.DataFrame(effects), 'protein_correlation_regions.tsv')
    save(pd.DataFrame(spatial), 'protein_neighborhood_regions.tsv')
    save(pd.concat(display), 'protein_macrophage_spatial_values.tsv.gz')
    save(obs[['region','patient_id','is_tumor','author_cell_type','assigned','probability','x','y']].assign(marker_gate=marker_macro), 'protein_cell_classification.tsv.gz')
    for name, frame, grouping in [('correlation',pd.DataFrame(effects),['definition','adjustment']),
            ('neighborhood',pd.DataFrame(spatial),['definition','adjustment','k','neighborhood'])]:
        patient = frame.groupby(grouping + ['patient_id'], observed=True).agg(
            patient_effect=('fisher_z','mean'), n_regions=('region','nunique'), n_cells=('n_cells','sum')).reset_index()
        save(patient, 'protein_' + name + '_patients.tsv')
        rows = []
        for keys, g in patient.groupby(grouping):
            result = base.infer_patient_effects(g, '_'.join(map(str, keys)), 'fisher_z')
            rows.append(dict(zip(grouping, keys)) | result)
        summary = pd.DataFrame(rows)
        if name == 'neighborhood':
            primary = (summary.definition=='patient_crossfit') & (summary.adjustment=='SPP1') & (summary.k==20)
            summary.loc[primary, 'holm_p_two_neighborhoods'] = multipletests(summary.loc[primary, 'signflip_p'], method='holm')[1]
        save(summary, 'protein_' + name + '_summary.tsv')
        print(summary.head(12).to_string(index=False), flush=True)
    print('Protein context complete', flush=True)

if __name__ == '__main__':
    main()
