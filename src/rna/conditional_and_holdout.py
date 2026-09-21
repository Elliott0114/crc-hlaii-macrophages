"""Recheck context models and estimate the pre-specified revision comparisons."""
from src.common.refined import *
from scipy import sparse
import argparse

BASE=['SPP1','CXCL9','background_umi']
KNOWN=['C1Q','monocyte_associated','IFNG_response']
PROGRAMS=['resident_associated','inflammatory']
ENDPOINTS=['HLAII','DR']

def load_cells():
    cells=pd.read_csv(RNA_OLD/'cell_values.tsv.gz',sep='\t')
    old=ROOT/'results/atlas'
    obs=pd.read_csv(old/'atlas_macrophage_cells.tsv.gz',sep='\t',low_memory=False)
    index=pd.Index(obs.atlas_row).get_indexer(cells.atlas_row)
    assert cells.atlas_row.is_unique and obs.atlas_row.is_unique and (index>=0).all()
    counts=sparse.load_npz(old/'atlas_macrophage_counts.npz')[index]
    assert np.allclose(np.asarray(counts.sum(axis=1)).ravel(),cells.total_umi)
    var=pd.read_csv(old/'atlas_macrophage_features.tsv',sep='\t').sort_values(
        ['atlas_n_cells','gene_index'],ascending=[False,True]).drop_duplicates('gene_symbol').set_index('gene_symbol')
    genes=['FOLR2','LYVE1','SELENOP','IL1B','S100A8','S100A9']
    selected=counts[:,var.loc[genes,'gene_index'].to_numpy()].toarray()
    cells[genes]=np.log1p(selected/cells.total_umi.to_numpy()[:,None]*10000)
    assert np.allclose(cells[genes[:3]].mean(axis=1),cells.resident_associated)
    assert np.allclose(cells[genes[3:]].mean(axis=1),cells.inflammatory)
    config=json.loads((RNA_OLD/'gene_definitions.json').read_text(encoding='utf-8'))
    for name,members in {**config['endpoints'],**config['controls']}.items():
        mapped=[g for g in members if g in var.index]
        assert len(mapped)>=.8*len(members),(name,'insufficient source gene coverage')
        raw=counts[:,var.loc[mapped,'gene_index'].to_numpy()].toarray()
        expected=np.log1p(raw/cells.total_umi.to_numpy()[:,None]*10000).mean(axis=1)
        assert np.allclose(expected,cells[name],rtol=1e-10,atol=1e-10),(name,'source-count score disagreement')
    depth_genes=[g for g in config['depth_exclusion_genes'] if g in var.index]
    expected_depth=cells.total_umi.to_numpy()-np.asarray(counts[:,var.loc[depth_genes,'gene_index'].to_numpy()].sum(axis=1)).ravel()
    assert np.allclose(expected_depth,cells.background_umi,rtol=0,atol=1e-9)
    cells=cells.loc[cells.sample_type.eq('tumor')].reset_index(drop=True)
    assert len(cells)==26110 and cells[['study_id','donor_id']].drop_duplicates().shape[0]==51
    assert cells.study_id.nunique()==9 and cells.total_umi.ge(1500).all()
    save(cells,'rna/cell_values.tsv.gz')
    return cells

def conditional(cells):
    rows=[]
    for (study,donor),g in cells.groupby(['study_id','donor_id'],sort=True):
        for program in PROGRAMS:
            other=next(p for p in PROGRAMS if p!=program)
            models={'base':BASE,'C1Q_adjusted':BASE+KNOWN[:1],
                    'C1Q_monocyte_adjusted':BASE+KNOWN[:2],'known_contexts':BASE+KNOWN,
                    'expanded':BASE+KNOWN+[other]}
            for model,cov in models.items():
                for endpoint in ENDPOINTS:
                    result=partial(g,program,endpoint,cov)
                    rows.append(dict(study_id=study,donor_id=donor,program=program,endpoint=endpoint,
                                     model=model,**result,effect=fisher(result['rho'])))
    patients=pd.DataFrame(rows)
    save(patients,'rna/conditional_patients.tsv')
    delta = None  # External reference comparison is performed by validate.
    summary=pd.DataFrame([dict(program=p,endpoint=e,model=m,**summarize(g,correlation=True))
        for (p,e,m),g in patients.groupby(['program','endpoint','model'])])
    mask=summary.model.eq('expanded')
    summary.loc[mask,'holm_p']=holm(summary.loc[mask]).holm_p
    save(summary,'rna/conditional_summary.tsv')
    studies=patients.groupby(['program','endpoint','model','study_id']).agg(effect=('effect','mean'),n_patients=('rho','count')).reset_index()
    studies['rho']=np.tanh(studies.effect)
    save(studies,'rna/conditional_studies.tsv')
    return delta

def components(cells):
    cov=BASE+['FOLR2']+KNOWN
    rows=[]
    for (study,donor),g in cells.groupby(['study_id','donor_id']):
        for gene in ['LYVE1','SELENOP']:
            for endpoint in ENDPOINTS:
                result=partial(g,gene,endpoint,cov)
                rows.append(dict(study_id=study,donor_id=donor,gene=gene,endpoint=endpoint,
                                 **result,effect=fisher(result['rho'])))
    patients=pd.DataFrame(rows)
    summary=holm(pd.DataFrame([dict(gene=g,endpoint=e,**summarize(d,correlation=True))
        for (g,e),d in patients.groupby(['gene','endpoint'])]))
    assert len(summary)==4
    save(patients,'rna/component_patients.tsv')
    save(summary,'rna/component_summary.tsv')
    return summary

def cross_validation(cells):
    columns=BASE+KNOWN+PROGRAMS+ENDPOINTS
    ranked=cells[columns].copy()
    for _,g in cells.groupby(['study_id','donor_id']):
        ranked.loc[g.index,columns]=(stats.rankdata(g[columns].to_numpy(),axis=0)-.5)/len(g)-.5
    models={'M0':BASE,'M1':BASE+KNOWN,'M2':BASE+KNOWN+PROGRAMS}
    predictions=[]; coefficients=[]; folds=[]
    studies=sorted(cells.study_id.unique())
    for held in studies:
        test=cells.study_id.eq(held).to_numpy(); train=~test; metadata=cells[train]
        weights=1/(len(studies)-1)/metadata.groupby('study_id').donor_id.transform('nunique').to_numpy()/metadata.groupby(['study_id','donor_id']).atlas_row.transform('size').to_numpy()
        assert np.isclose(weights.sum(),1)
        assert not set(map(tuple,cells.loc[train,['study_id','donor_id']].to_numpy())) & set(map(tuple,cells.loc[test,['study_id','donor_id']].to_numpy()))
        folds.append(dict(held_out_study=held,n_training_cells=int(train.sum()),n_test_cells=int(test.sum()),
                          n_training_studies=8,n_test_patients=cells.loc[test,'donor_id'].nunique(),patient_overlap=0))
        for model,features in models.items():
            x=np.column_stack([np.ones(train.sum()),ranked.loc[train,features]])
            xt=np.column_stack([np.ones(test.sum()),ranked.loc[test,features]])
            for endpoint in ENDPOINTS:
                y=ranked.loc[train,endpoint].to_numpy()
                beta=np.linalg.lstsq(x*np.sqrt(weights[:,None]),y*np.sqrt(weights),rcond=None)[0]
                values=cells.loc[test,['atlas_row','study_id','donor_id']].copy()
                values['endpoint']=endpoint;values['model']=model
                values['observed_rank']=ranked.loc[test,endpoint].to_numpy()
                values['predicted_rank']=xt@beta
                predictions.append(values)
                coefficients.extend(dict(held_out_study=held,model=model,endpoint=endpoint,feature=f,coefficient=b)
                    for f,b in zip(['intercept']+features,beta))
    predictions=pd.concat(predictions,ignore_index=True)
    assert not predictions.duplicated(['atlas_row','endpoint','model']).any()
    rows=[]
    for (study,donor,endpoint,model),g in predictions.groupby(['study_id','donor_id','endpoint','model']):
        sst=np.sum(g.observed_rank**2);sse=np.sum((g.observed_rank-g.predicted_rank)**2)
        rows.append(dict(study_id=study,donor_id=donor,endpoint=endpoint,model=model,n_cells=len(g),sst=sst,sse=sse,r2=1-sse/sst))
    performance=pd.DataFrame(rows)
    difference = None  # External reference comparison is performed by validate.
    patient=performance.pivot(index=['study_id','donor_id','endpoint'],columns='model',values='r2').reset_index()
    patient['M1_minus_M0']=patient.M1-patient.M0;patient['M2_minus_M1']=patient.M2-patient.M1
    study=patient.groupby(['study_id','endpoint'])[['M0','M1','M2','M1_minus_M0','M2_minus_M1']].mean().reset_index()
    combined=study.groupby('endpoint')[['M0','M1','M2','M1_minus_M0','M2_minus_M1']].mean().reset_index()
    for frame,name in [(predictions,'held_out_predictions.tsv.gz'),(pd.DataFrame(coefficients),'held_out_coefficients.tsv'),
                       (pd.DataFrame(folds),'held_out_folds.tsv'),(performance,'held_out_performance.tsv'),
                       (patient,'held_out_patients.tsv'),(study,'held_out_studies.tsv'),(combined,'held_out_summary.tsv')]:
        save(frame,'rna/'+name)
    return difference,combined

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--from-derived',action='store_true',help='Reuse cell scores previously generated in this output directory.')
    args=parser.parse_args()
    config=json.loads((RNA_OLD/'gene_definitions.json').read_text(encoding='utf-8'))
    write_json(OUT/'rna/analysis_specification.json',dict(seed=SEED,bootstrap_draws=BOOT,formation='Approved revision plan, after existing results; exploratory',
        existing_definitions=config,component_genes=['LYVE1','SELENOP'],component_endpoints=ENDPOINTS,
        component_covariates=BASE+['FOLR2']+KNOWN,component_holm_family=4,
        models={'M0':BASE,'M1':BASE+KNOWN,'M2':BASE+KNOWN+PROGRAMS},cv_inference='Descriptive held-out rank R2; no fixed-fold CI or P values'))
    cells=pd.read_csv(OUT/'rna/cell_values.tsv.gz',sep='\t',float_precision='round_trip') if args.from_derived else load_cells()
    print('RNA cells loaded',len(cells),flush=True)
    check=conditional(cells);print('Conditional estimates computed',flush=True)
    component=components(cells);cv_check,cv=cross_validation(cells)
    write_json(OUT/'rna/validation.json',dict(n_tumor_cells=len(cells),n_patients=51,n_studies=9,
        all_program_endpoint_reference_scores_and_expanded_depth_checked_against_sparse_counts=not args.from_derived,
        reproduction_input='previously computed cell scores' if args.from_derived else 'source-derived sparse counts and cell scores',
        conditional_max_abs_difference=check,held_out_max_abs_difference=cv_check,component_family_size=4,
        source_held_out_without_patient_overlap=True,cv_report_excludes_inferential_ci_p=True))
    print(component.to_string(index=False));print(cv.to_string(index=False))

if __name__=='__main__':main()
