"""RNA and CODEX reference estimates using seeds 20260910 and 20260920."""
from common import ROOT, RUN, BASE, KNOWN, PROGRAMS, ENDPOINTS, partial, fisher, summary, patient_ranks, save, write_json, sha
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from statsmodels.stats.multitest import multipletests


def rna(frame):
    rows = []
    for (study, patient), group in frame.groupby(['study_id','donor_id'], sort=True):
        for programme in PROGRAMS:
            other = next(x for x in PROGRAMS if x != programme)
            models = {'base': BASE, 'C1Q_adjusted': BASE+KNOWN[:1], 'C1Q_monocyte_adjusted': BASE+KNOWN[:2],
                      'known_contexts': BASE+KNOWN, 'expanded': BASE+KNOWN+[other]}
            for model, covariates in models.items():
                for endpoint in ENDPOINTS:
                    result = partial(group, programme, endpoint, covariates)
                    rows.append(dict(study_id=study, donor_id=patient, program=programme, endpoint=endpoint,
                                     model=model, **result, effect=fisher(result['rho'])))
    patients = pd.DataFrame(rows)
    old = pd.read_csv(ROOT/'results/refined/rna/conditional_patients.tsv', sep='\t')
    keys = ['study_id','donor_id','program','endpoint','model']
    check = patients.merge(old[keys+['rho']], on=keys, validate='one_to_one', suffixes=('','_archived'))
    delta = np.nanmax(np.abs(check.rho-check.rho_archived))
    assert len(check) == 1020 and delta < 1e-9, delta
    pooled = pd.DataFrame([dict(program=p, endpoint=e, model=m,
        **summary(g,correlation=True,seed=20260920,test=True)) for (p,e,m),g in patients.groupby(['program','endpoint','model'])])
    full = pooled.model.eq('expanded'); assert full.sum() == 4
    pooled.loc[full,'holm_p_original_family_4'] = multipletests(pooled.loc[full,'p'], method='holm')[1]
    save(patients, 'results/reproduction/expanded_rna_patients.csv')
    save(pooled, 'results/reproduction/expanded_rna_summary.csv')
    base_rows = []
    for (study,patient), group in frame.groupby(['study_id','donor_id'],sort=True):
        for programme in PROGRAMS+['interferon_response','lysosomal']:
            for endpoint in ENDPOINTS:
                result = partial(group,programme,endpoint,['SPP1','CXCL9','background_original'])
                base_rows.append(dict(study_id=study,donor_id=patient,program=programme,endpoint=endpoint,
                                      **result,effect=fisher(result['rho'])))
    original = pd.DataFrame(base_rows)
    original_summary = pd.DataFrame([dict(program=p,endpoint=e,**summary(g,correlation=True,seed=20260910,test=True))
        for (p,e),g in original.groupby(['program','endpoint'])])
    assert len(original_summary) == 8
    original_summary['holm_p_original_family_8'] = multipletests(original_summary.p,method='holm')[1]
    archived = pd.read_csv(ROOT/'results/context/rna_context_summary.tsv',sep='\t').replace({'endpoint':{'legacy_HLAII':'HLAII'}})
    comparisons = original_summary.merge(archived,on=['program','endpoint'],suffixes=('','_archived'))
    base_error = float(np.max(np.abs(comparisons.estimate-comparisons.rho)))
    assert base_error < 1e-9, base_error
    assert np.max(np.abs(comparisons.ci_low-comparisons.rho_ci_low)) < 1e-9
    save(original,'results/reproduction/original_rna_patients.csv')
    save(original_summary,'results/reproduction/original_rna_summary.csv')
    write_json('results/reproduction/rna_checks.json',dict(n_tumor_cells=len(frame),n_patients=51,n_studies=9,
        conditional_max_abs_error=float(delta), original_base_max_abs_error=base_error,
        original_depth_vs_expanded_depth_separately_reproduced=True,expanded_test_family=4,original_test_family=8))
    print('RNA original/base and Figure S2 model values reproduced.',flush=True)


def cv(frame):
    columns = BASE+KNOWN+PROGRAMS+ENDPOINTS
    ranked = pd.DataFrame(patient_ranks(frame,columns),columns=columns)
    models = {'M0':BASE,'M1':BASE+KNOWN,'M2':BASE+KNOWN+PROGRAMS}
    rows, folds, coefficients = [], [], []
    for held in sorted(frame.study_id.unique()):
        train = frame.study_id.ne(held); test = ~train; meta = frame.loc[train]
        weights = 1/8/meta.groupby('study_id').donor_id.transform('nunique').to_numpy()/meta.groupby(['study_id','donor_id']).atlas_row.transform('size').to_numpy()
        assert np.isclose(weights.sum(),1)
        folds.append(dict(held_out_study=held, training_studies=8, training_cells=int(train.sum()),
                          test_cells=int(test.sum()), test_patients=frame.loc[test,'donor_id'].nunique(),patient_overlap=0))
        for model, features in models.items():
            x = np.column_stack([np.ones(train.sum()),ranked.loc[train,features]])
            xt = np.column_stack([np.ones(test.sum()),ranked.loc[test,features]])
            for endpoint in ENDPOINTS:
                beta = np.linalg.lstsq(x*np.sqrt(weights[:,None]),ranked.loc[train,endpoint]*np.sqrt(weights),rcond=None)[0]
                prediction = pd.Series(xt@beta,index=frame.index[test])
                coefficients.extend(dict(held_out_study=held,model=model,endpoint=endpoint,feature=f,coefficient=b)
                                    for f,b in zip(['intercept']+features,beta))
                for (study,patient),group in frame[test].groupby(['study_id','donor_id']):
                    y = ranked.loc[group.index,endpoint].to_numpy(); pred = prediction.loc[group.index].to_numpy()
                    sst = np.sum(y*y); sse = np.sum((y-pred)**2)
                    rows.append(dict(study_id=study,donor_id=patient,model=model,endpoint=endpoint,n_cells=len(group),r2=1-sse/sst,sst=sst,sse=sse))
    performance = pd.DataFrame(rows)
    archived = pd.read_csv(ROOT/'results/refined/rna/held_out_performance.tsv',sep='\t')
    merged = performance.merge(archived,on=['study_id','donor_id','model','endpoint'],suffixes=('','_archived'),validate='one_to_one')
    delta = float(np.max(np.abs(merged.r2-merged.r2_archived)))
    assert len(merged)==306 and delta < 1e-9, delta
    study = performance.groupby(['study_id','endpoint','model']).r2.mean().reset_index()
    pooled = study.groupby(['endpoint','model']).r2.mean().unstack().reset_index()
    pooled['M1_minus_M0'] = pooled.M1-pooled.M0; pooled['M2_minus_M1'] = pooled.M2-pooled.M1
    save(performance,'results/reproduction/held_out_patients.csv'); save(study,'results/reproduction/held_out_studies.csv')
    save(pooled,'results/reproduction/held_out_summary.csv');save(pd.DataFrame(folds),'results/reproduction/held_out_folds.csv')
    save(pd.DataFrame(coefficients),'results/reproduction/held_out_coefficients.csv')
    write_json('results/reproduction/held_out_checks.json',dict(max_abs_patient_r2_error=delta,n_folds=9,patient_leakage=False))
    print(pooled.to_string(index=False),flush=True)


def spatial():
    source = ROOT/'results/refined/protein/spatial_cells.tsv.gz'
    cells = pd.read_csv(source,sep='\t',dtype={'patient_id':str},float_precision='round_trip')
    assert len(cells)==307382 and cells.patient_id.nunique()==14 and cells.region.nunique()==21
    rows, checks, protein = [], [], []
    for (patient,region),group in cells.groupby(['patient_id','region'],sort=True):
        xy = group[['x','y']].to_numpy()
        _,nearest = cKDTree(xy).query(xy,k=32,workers=2)
        neighbors = np.array([ids[ids!=i][:20] for i,ids in enumerate(nearest)])
        fraction = group.author_cell_type.isin(['CD4T','CD8T','Treg']).to_numpy()[neighbors].mean(axis=1)
        error = float(np.max(np.abs(fraction-group.totalT.to_numpy())))
        assert error < 1e-12 and not (neighbors==np.arange(len(group))[:,None]).any()
        checks.append(dict(patient_id=patient,region=region,n_cells=len(group),max_neighbor_fraction_error=error,k=20))
        sub = group[group.patient_crossfit].copy()
        lower,upper = sub.HLADR.quantile([.25,.75])
        low = sub.HLADR.le(lower); high = sub.HLADR.ge(upper); ties = low&high; low &= ~ties; high &= ~ties
        assert len(sub)>=50 and low.sum()>=10 and high.sum()>=10
        rows.append(dict(patient_id=patient,region=region,n_macrophages=len(sub),n_low=int(low.sum()),n_high=int(high.sum()),
                         removed_shared_ties=int(ties.sum()),low_fraction=sub.loc[low,'totalT'].mean(),
                         high_fraction=sub.loc[high,'totalT'].mean(),effect=100*(sub.loc[high,'totalT'].mean()-sub.loc[low,'totalT'].mean())))
        for definition in ['marker_gate','folr2_excluded_crossfit','retained_anchor_classifier','author_macrophage']:
            subset = group[group[definition]]
            if len(subset)>=50:
                result = partial(subset,'FOLR2','HLADR',['SPP1'])
                protein.append(dict(patient_id=patient,region=region,definition=definition,**result,effect=fisher(result['rho'])))
    regions = pd.DataFrame(rows)
    patients = regions.groupby('patient_id').agg(effect=('effect','mean'),n_regions=('region','size'),low_fraction=('low_fraction','mean'),high_fraction=('high_fraction','mean')).reset_index()
    result = summary(patients,study='patient_id',seed=20260920)
    previous = pd.read_csv(ROOT/'results/refined/protein/quartile_patients.tsv',sep='\t',dtype={'patient_id':str})
    match = patients.merge(previous,on='patient_id',suffixes=('','_archived'))
    assert np.max(np.abs(match.effect-match.effect_archived)) < 1e-10
    prior = pd.read_csv(ROOT/'results/refined/protein/quartile_summary.tsv',sep='\t').iloc[0]
    assert max(abs(result[k]-prior[k]) for k in ['estimate','ci_low','ci_high']) < 1e-10
    save(regions,'results/reproduction/codex_quartile_regions.csv');save(patients,'results/reproduction/codex_quartile_patients.csv')
    save(pd.DataFrame([result]),'results/reproduction/codex_quartile_summary.csv');save(pd.DataFrame(checks),'results/reproduction/codex_neighbor_checks.csv')
    pro = pd.DataFrame(protein); pats = pro.groupby(['definition','patient_id']).agg(effect=('effect','mean'),n_regions=('region','size')).reset_index()
    ps = pd.DataFrame([dict(definition=d,**summary(g,study='patient_id',correlation=True,seed=20260920)) for d,g in pats.groupby('definition')])
    save(pro,'results/reproduction/codex_folr2_regions.csv');save(pats,'results/reproduction/codex_folr2_patients.csv');save(ps,'results/reproduction/codex_folr2_summary.csv')
    write_json('results/reproduction/spatial_checks.json',dict(cells=len(cells),patients=14,regions=21,
        definition='main patient-held-out classifier',k=20,self_excluded=True,region_then_patient_equal_weight=True,
        estimate=result['estimate'],ci_low=result['ci_low'],ci_high=result['ci_high'],source_sha256=sha(source),
        classifier_refitted_this_stage=False,classification_reproduction_scope='frozen patient-held-out assignments; full refit is second-batch work',
        coordinates_calibrated=False,epithelial_labels_are_malignancy=False))
    print('Original CODEX contrast',result,flush=True)


if __name__ == '__main__':
    frame = pd.read_csv(RUN/'results/rna/main_cells.csv.gz',float_precision='round_trip',low_memory=False)
    rna(frame); cv(frame); spatial()
