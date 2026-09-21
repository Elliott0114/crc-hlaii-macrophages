"""Fixed macrophage-identity diagnostics and descriptive neighbourhood magnitude."""
from src.common.refined import *
import importlib.util
import argparse
import anndata as ad
from scipy.spatial import cKDTree
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import balanced_accuracy_score
from threadpoolctl import threadpool_limits

spec=importlib.util.spec_from_file_location('protein_source',CODE_ROOT / 'src/protein/definitions.py')
source=importlib.util.module_from_spec(spec);spec.loader.exec_module(source)
DEFINITIONS=['marker_gate','patient_crossfit','folr2_excluded_crossfit','author_macrophage']
MARKERS=['CD68','CD163','LYVE1','PanCK','EpCAM','CD3']

def classification(obs,x,markers):
    features=[m for m in markers if m not in ['FOLR2','SPP1','HLADR']]
    scaled,_=source.target_excluded_robust_scale(x[:,[markers.index(m) for m in features]],obs.region.to_numpy(str),features)
    phenotype=obs.author_cell_type.isin(['FOLR2_MACs','SPP1_MACs'])
    assignments=[];cv=[]
    for variant in ['remove_phenotype_anchors','retain_phenotype_anchors']:
        classes=obs.author_cell_type.map(source.anchor_class)
        classes.loc[phenotype]='Macrophage' if variant=='retain_phenotype_anchors' else None
        labels=classes.fillna('').to_numpy(str);anchors=classes.notna().to_numpy()
        training=source.balanced_training_indices(obs.region.to_numpy(str),labels,anchors,source.stable_seed('full_target_excluded',source.SEED_CLASSIFIER))
        pred=np.full(len(obs),'',dtype=object);prob=np.zeros(len(obs))
        for patient in sorted(obs.patient_id.unique()):
            hold=obs.patient_id.eq(patient).to_numpy();train=training[~hold[training]]
            assert not hold[train].any()
            model=make_pipeline(StandardScaler(),LogisticRegression(C=1.,solver='lbfgs',max_iter=1000,
                class_weight='balanced',random_state=source.SEED_CLASSIFIER))
            with threadpool_limits(limits=2):
                model.fit(scaled[train],labels[train]);p=model.predict_proba(scaled[hold])
            pred[hold]=model.classes_[p.argmax(axis=1)];prob[hold]=p.max(axis=1)
            evaluation=hold&anchors
            common_evaluation=evaluation&~phenotype.to_numpy()
            cv.append(dict(variant=variant,patient_id=patient,n_training=len(train),n_anchor_test=int(evaluation.sum()),
                balanced_accuracy=balanced_accuracy_score(labels[evaluation]=='Macrophage',pred[evaluation]=='Macrophage'),
                common_anchor_balanced_accuracy=balanced_accuracy_score(labels[common_evaluation]=='Macrophage',pred[common_evaluation]=='Macrophage'),
                withheld_patient_training_cells=0,phenotype_training_cells=int(phenotype.iloc[train].sum()),
                maximum_iterations=int(model[-1].n_iter_.max())))
            print('Classifier',variant,patient,flush=True)
        block=obs[['cell_row','patient_id','region','is_tumor','author_cell_type']].copy()
        block['variant']=variant;block['probability']=prob
        block['raw_prediction']=pred
        block['assigned']=np.where(prob>=.7,pred,'Unassigned')
        assignments.append(block)
    assigned=pd.concat(assignments,ignore_index=True)
    save(assigned,'protein/anchor_diagnostic_assignments.tsv.gz');save(pd.DataFrame(cv),'protein/anchor_diagnostic_cv.tsv')
    withheld=assigned[assigned.is_tumor&assigned.author_cell_type.isin(['FOLR2_MACs','SPP1_MACs'])].copy()
    withheld['assignment_group']=np.where(withheld.assigned.eq('Macrophage'),'Macrophage',np.where(withheld.assigned.eq('Unassigned'),'Unassigned','Other lineage'))
    counts=withheld.groupby(['variant','patient_id','author_cell_type','assignment_group'],observed=True).size().reset_index(name='n_cells')
    counts['total']=counts.groupby(['variant','patient_id','author_cell_type'],observed=True).n_cells.transform('sum')
    counts['fraction']=counts.n_cells/counts.total
    save(counts,'protein/anchor_diagnostic_phenotypes.tsv')
    return assigned

def identity(spatial,obs,x,markers,assigned):
    rows=spatial.cell_row.to_numpy(int)
    assert np.array_equal(spatial.region,obs.loc[rows,'region'])
    assert np.allclose(spatial[['x','y']],obs.loc[rows,['x','y']])
    for marker in MARKERS:
        spatial[marker]=x[rows,markers.index(marker)]
        spatial[marker+'_regional_rank']=spatial.groupby('region')[marker].rank(method='average',pct=True)
    coverage=[];overlap=[];distribution=[]
    for patient,g in spatial.groupby('patient_id'):
        for definition in DEFINITIONS:
            selected=g[definition].astype(bool)
            coverage.append(dict(patient_id=patient,definition=definition,n_selected=int(selected.sum()),
                                 n_total=len(g),n_regions=g.region.nunique()))
        for a,b in itertools.combinations(DEFINITIONS,2):
            aa=g[a].to_numpy(bool);bb=g[b].to_numpy(bool)
            intersection=int((aa&bb).sum());union=int((aa|bb).sum())
            overlap.append(dict(patient_id=patient,definition_a=a,definition_b=b,intersection=intersection,union=union,
                jaccard=intersection/union if union else np.nan,fraction_a_in_b=intersection/aa.sum() if aa.sum() else np.nan,
                fraction_b_in_a=intersection/bb.sum() if bb.sum() else np.nan))
        for phenotype in ['FOLR2_MACs','SPP1_MACs']:
            for definition in DEFINITIONS:
                for retained in [False,True]:
                    sub=g[g.author_cell_type.eq(phenotype)&g[definition].eq(retained)]
                    for marker in MARKERS:
                        values=sub[marker+'_regional_rank']
                        distribution.append(dict(patient_id=patient,phenotype=phenotype,definition=definition,retained=retained,
                            marker=marker,n_cells=len(sub),median_regional_rank=values.median(),
                            q25=values.quantile(.25),q75=values.quantile(.75)))
    for frame,name in [(pd.DataFrame(coverage),'definition_coverage.tsv'),(pd.DataFrame(overlap),'definition_overlap.tsv'),
                       (pd.DataFrame(distribution),'selected_excluded_marker_profiles.tsv')]:save(frame,'protein/'+name)
    primary=pd.read_csv(REVIEW/'protein_cell_classification.tsv.gz',sep='\t')
    assert len(primary)==len(obs) and np.array_equal(primary.region,obs.region)
    assert np.allclose(primary[['x','y']],obs[['x','y']])
    phenotype_rows=[]
    diagnostic=assigned[assigned.variant.eq('remove_phenotype_anchors')].set_index('cell_row')
    for (patient,phenotype),g in spatial[spatial.author_cell_type.isin(['FOLR2_MACs','SPP1_MACs'])].groupby(['patient_id','author_cell_type'],observed=True):
        for definition in DEFINITIONS:
            if definition=='patient_crossfit':
                labels=primary.loc[g.cell_row,'assigned'].to_numpy()
            elif definition=='folr2_excluded_crossfit':
                labels=diagnostic.loc[g.cell_row,'assigned'].to_numpy()
            else:
                labels=np.where(g[definition],'Macrophage','Outside definition')
            grouped=np.where(labels=='Macrophage','Macrophage',np.where(labels=='Unassigned','Unassigned',np.where(labels=='Outside definition','Outside definition','Other lineage')))
            assert np.array_equal(grouped=='Macrophage',g[definition].to_numpy(bool))
            for assignment,n in pd.Series(grouped).value_counts().items():
                phenotype_rows.append(dict(patient_id=patient,author_cell_type=phenotype,definition=definition,assignment_group=assignment,n_cells=int(n),total=len(g),fraction=n/len(g)))
    save(pd.DataFrame(phenotype_rows),'protein/definition_phenotype_assignment.tsv')
    removed=assigned[assigned.variant.eq('remove_phenotype_anchors')].set_index('cell_row')
    expected=removed.loc[rows,'assigned'].eq('Macrophage').to_numpy()
    assert np.array_equal(expected,spatial.folr2_excluded_crossfit.to_numpy(bool))
    retained=assigned[assigned.variant.eq('retain_phenotype_anchors')].set_index('cell_row')
    spatial['retained_anchor_classifier']=retained.loc[rows,'assigned'].eq('Macrophage').to_numpy()
    save(spatial,'protein/spatial_cells.tsv.gz')
    # A diagnostic estimate for both anchor choices; it never replaces the fixed primary gate.
    effects=[]
    for (patient,region),g in spatial.groupby(['patient_id','region']):
        for definition in ['folr2_excluded_crossfit','retained_anchor_classifier']:
            sub=g[g[definition]]
            if len(sub)<50:continue
            r=partial(sub,'FOLR2','HLADR',['SPP1'])
            effects.append(dict(patient_id=patient,region=region,definition=definition,rho=r['rho'],effect=fisher(r['rho']),n_cells=len(sub)))
    effects=pd.DataFrame(effects)
    pats=effects.groupby(['definition','patient_id']).agg(effect=('effect','mean'),n_regions=('region','count')).reset_index()
    pats['rho']=np.tanh(pats.effect)
    summaries=pd.DataFrame([dict(definition=d,**summarize(g,study='patient_id',correlation=True)) for d,g in pats.groupby('definition')])
    summaries=summaries.drop(columns=['p','positive_clusters','negative_clusters'])
    save(effects,'protein/anchor_diagnostic_region_effects.tsv');save(pats,'protein/anchor_diagnostic_patient_effects.tsv')
    save(summaries,'protein/anchor_diagnostic_summary.tsv')

def spatial_magnitude(spatial):
    rows=[];neighbor_checks=[]
    for (patient,region),allcells in spatial.groupby(['patient_id','region']):
        xy=allcells[['x','y']].to_numpy()
        _,nearest=cKDTree(xy).query(xy,k=32,workers=2)
        neighbors=np.array([v[v!=i][:20] for i,v in enumerate(nearest)])
        t=allcells.author_cell_type.isin(['CD4T','CD8T','Treg']).to_numpy()
        fraction=t[neighbors].sum(axis=1)/20
        error=float(np.max(np.abs(fraction-allcells.totalT.to_numpy())))
        assert error<1e-12
        neighbor_checks.append(dict(region=region,patient_id=patient,n_cells=len(allcells),max_fraction_difference=error,
                                    no_self_neighbors=bool(not (neighbors==np.arange(len(allcells))[:,None]).any())))
        sub=allcells[allcells.patient_crossfit]
        if len(sub)<50:continue
        low,high=sub.HLADR.quantile([.25,.75])
        lower=sub.HLADR.le(low);upper=sub.HLADR.ge(high)
        tied=lower&upper;lower=lower&~tied;upper=upper&~tied
        eligible=lower.sum()>=10 and upper.sum()>=10
        rows.append(dict(patient_id=patient,region=region,n_macrophages=len(sub),lower_cut=low,upper_cut=high,
            n_low=int(lower.sum()),n_high=int(upper.sum()),overlap_ties_removed=int(tied.sum()),eligible=bool(eligible),
            low_T_fraction=sub.loc[lower,'totalT'].mean(),high_T_fraction=sub.loc[upper,'totalT'].mean(),
            effect=100*(sub.loc[upper,'totalT'].mean()-sub.loc[lower,'totalT'].mean()) if eligible else np.nan))
    regions=pd.DataFrame(rows)
    patients=regions[regions.eligible].groupby('patient_id').agg(effect=('effect','mean'),n_regions=('region','count'),
        n_macrophages=('n_macrophages','sum'),low_T_fraction=('low_T_fraction','mean'),high_T_fraction=('high_T_fraction','mean')).reset_index()
    result=summarize(patients,study='patient_id')
    result.pop('p');result.pop('positive_clusters');result.pop('negative_clusters')
    for frame,name in [(regions,'quartile_regions.tsv'),(patients,'quartile_patients.tsv'),(pd.DataFrame([result]),'quartile_summary.tsv'),
                      (pd.DataFrame(neighbor_checks),'neighbor_recomputation.tsv')]:save(frame,'protein/'+name)
    return result

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--from-derived',action='store_true',help='Recompute identity summaries and spatial effects from bundled cells/assignments; do not refit classifiers.')
    args=parser.parse_args()
    write_json(OUT/'protein/analysis_specification.json',dict(seed=SEED,classifier_seed=source.SEED_CLASSIFIER,
        probability_threshold=.7,feature_exclusions=['FOLR2','SPP1','HLADR'],
        variants=['remove_phenotype_anchors','retain_phenotype_anchors'],
        primary_definition_unchanged='marker_gate for FOLR2; existing patient-held-out classifier for HLA-DR/local T',
        spatial_quantiles=[.25,.75],minimum_macrophages_per_region=50,minimum_per_quartile=10,k_neighbors=20,
        inferential_unit='patient',anchor_comparison='descriptive training-coverage diagnostic; source labels are not independent truth'))
    if args.from_derived:
        spatial=pd.read_csv(OUT/'protein/spatial_cells.tsv.gz',sep='\t',dtype={'patient_id':str},float_precision='round_trip')
        obs=pd.read_csv(REVIEW/'protein_cell_classification.tsv.gz',sep='\t',dtype={'patient_id':str})
        obs['cell_row']=np.arange(len(obs));markers=MARKERS
        x=np.full((len(obs),len(markers)),np.nan)
        x[spatial.cell_row.to_numpy(int)]=spatial[markers].to_numpy()
        assigned=pd.read_csv(OUT/'protein/anchor_diagnostic_assignments.tsv.gz',sep='\t',dtype={'patient_id':str})
    else:
        a=ad.read_h5ad(source.H5AD)
        colon=a.obs['sample'].astype(str).eq('Colon').to_numpy()
        obs=a.obs.loc[colon].reset_index(drop=True).rename(columns={'cell_type':'author_cell_type'}).copy()
        x=np.asarray(a.X[colon],dtype=float);markers=list(a.var_names)
        obs['cell_row']=np.arange(len(obs));obs['region']=obs.region_num.map(source.normalize_region)
        meta=pd.read_csv(source.REGION_META);meta=meta[meta.tissue.str.lower().eq('colon')].copy()
        meta['region']=meta.reg.map(source.normalize_region)
        obs['patient_id']=obs.region.map(meta.set_index('region').patient_number.astype('Int64').astype(str))
        obs['is_tumor']=obs.region.map(meta.set_index('region')['type']).str.upper().isin(['CT','IF'])
        spatial=pd.read_csv(FOCUSED/'protein_spatial_cells.tsv.gz',sep='\t',dtype={'patient_id':str})
        assigned=classification(obs,x,markers)
    assert len(spatial)==307382 and spatial.patient_id.nunique()==14 and spatial.region.nunique()==21
    identity(spatial,obs,x,markers,assigned)
    magnitude=spatial_magnitude(spatial)
    write_json(OUT/'protein/validation.json',dict(n_colon_cells=len(obs),n_tumor_cells=len(spatial),n_patients=14,n_regions=21,
        classifiers_refitted_in_this_run=not args.from_derived,
        original_excluded_classifier_assignments_reproduced=True,all_patient_holdouts_disjoint=True,
        neighborhood_fractions_recomputed=True,quartile_effect=magnitude))
    print('Spatial magnitude',magnitude,flush=True)

if __name__=='__main__':main()
