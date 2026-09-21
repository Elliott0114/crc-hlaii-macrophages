"""T-cell identities, fixed spatial blocks and same-tissue FOLR2 relationships."""
from src.common.matching import *
import importlib.util
import anndata as ad
from scipy.spatial import cKDTree
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import balanced_accuracy_score

spec=importlib.util.spec_from_file_location('codex_base',CODE_ROOT / 'src/protein/definitions.py')
base=importlib.util.module_from_spec(spec);spec.loader.exec_module(base)
RELATIONS={
    'HLADR_totalT':('HLADR','totalT',['SPP1']),
    'HLADR_CD4T':('HLADR','CD4T',['SPP1']),
    'HLADR_CD8T':('HLADR','CD8T',['SPP1']),
    'HLADR_Treg':('HLADR','Treg',['SPP1']),
    'FOLR2_HLADR':('FOLR2','HLADR',['SPP1']),
    'FOLR2_totalT':('FOLR2','totalT',['SPP1']),
    'HLADR_totalT_FOLR2':('HLADR','totalT',['SPP1','FOLR2']),
}

def main():
    a=ad.read_h5ad(base.H5AD)
    take=a.obs['sample'].astype(str).eq('Colon').to_numpy()
    obs=a.obs.loc[take].reset_index(drop=True).rename(columns={'cell_type':'author_cell_type'})
    x=np.asarray(a.X[take],dtype=float);markers=list(a.var_names)
    obs['region']=obs.region_num.astype(str).map(base.normalize_region)
    meta=pd.read_csv(base.REGION_META).query("tissue == 'colon'").copy()
    meta['region']=meta.reg.map(base.normalize_region)
    obs['patient_id']=obs.region.map(meta.set_index('region').patient_number.astype('Int64').astype(str))
    obs['site']=obs.region.map(meta.set_index('region')['type']).str.upper()
    obs['is_tumor']=obs.site.isin(['CT','IF'])
    prior=pd.read_csv(V5/'protein_cell_classification.tsv.gz',sep='\t')
    assert len(prior)==len(obs) and np.array_equal(prior.region,obs.region)
    assert np.array_equal(prior.author_cell_type,obs.author_cell_type)
    assert np.allclose(prior[['x','y']],obs[['x','y']])
    obs['v5_macro']=prior.assigned.eq('Macrophage').to_numpy()
    values={m:x[:,markers.index(m)] for m in markers}
    quality=[]
    for region,g in obs[obs.is_tumor].groupby('region'):
        f=values['FOLR2'][g.index]
        quality.append(dict(region=region,patient_id=g.patient_id.iloc[0],site=g.site.iloc[0],
                            n_cells=len(g),finite=int(np.isfinite(f).sum()),unique=len(np.unique(f)),
                            minimum=f.min(),q25=np.quantile(f,.25),median=np.median(f),q75=np.quantile(f,.75),maximum=f.max()))
    save(pd.DataFrame(quality),'protein_folr2_measurement_quality.tsv')
    assert np.isfinite(x).all()
    # New classifier never sees FOLR2, SPP1 or HLA-DR, or either named phenotype as a training anchor.
    features=[m for m in markers if m not in ['FOLR2','SPP1','HLADR']]
    scaled,_=base.target_excluded_robust_scale(x[:,[markers.index(m) for m in features]],obs.region.to_numpy(str),features)
    classes=obs.author_cell_type.map(base.anchor_class)
    withheld=obs.author_cell_type.isin(['SPP1_MACs','FOLR2_MACs'])
    classes.loc[withheld]=None
    labels=classes.fillna('').to_numpy(str);anchors=classes.notna().to_numpy()
    train_indices=base.balanced_training_indices(obs.region.to_numpy(str),labels,anchors,base.stable_seed('full_target_excluded',base.SEED_CLASSIFIER))
    assert not withheld.iloc[train_indices].any()
    pred=np.full(len(obs),'',dtype=object);prob=np.zeros(len(obs));cv=[]
    for patient in sorted(obs.patient_id.unique()):
        hold=obs.patient_id.eq(patient).to_numpy(); train=train_indices[~hold[train_indices]]
        assert not hold[train].any()
        model=make_pipeline(StandardScaler(),LogisticRegression(C=1.,solver='lbfgs',max_iter=1000,
            class_weight='balanced',random_state=base.SEED_CLASSIFIER))
        model.fit(scaled[train],labels[train]);p=model.predict_proba(scaled[hold])
        pred[hold]=model.classes_[p.argmax(axis=1)];prob[hold]=p.max(axis=1)
        test=hold&anchors
        cv.append(dict(patient_id=patient,n_training=len(train),n_anchor_test=int(test.sum()),
                       balanced_accuracy=balanced_accuracy_score(labels[test]=='Macrophage',pred[test]=='Macrophage'),
                       heldout_phenotypes_in_training=0,heldout_patient_in_training=0))
        print('FOLR2-excluded classifier',patient,flush=True)
    obs['new_assigned']=np.where(prob>=.7,pred,'Unassigned');obs['new_probability']=prob
    obs['new_macro']=obs.new_assigned.eq('Macrophage')
    save(pd.DataFrame(cv),'protein_classifier_cv.tsv')
    save(obs[obs.is_tumor&withheld].groupby(['patient_id','author_cell_type','new_assigned'],observed=True).size().reset_index(name='n_cells'),
         'protein_withheld_phenotype_assignment.tsv')
    rows,cover,display,labelq=[],[],[],[]
    for region,g in obs[obs.is_tumor].groupby('region'):
        ids=g.index.to_numpy(); n=len(g)
        ranks=rank_columns(x[ids])/(n+1);r={m:ranks[:,markers.index(m)] for m in markers}
        gate=((r['CD68']>=.8)|(r['CD163']>=.8))&(r['PanCK']<.5)&(r['EpCAM']<.5)&(r['CD3']<.75)
        masks={'patient_crossfit':g.v5_macro.to_numpy(),'marker_gate':gate,
               'folr2_excluded_crossfit':g.new_macro.to_numpy(),'author_macrophage':g.author_cell_type.isin(base.AUTHOR_BROAD_MACRO).to_numpy()}
        xy=g[['x','y']].to_numpy();assert np.isfinite(xy).all()
        _,ix=cKDTree(xy).query(xy,k=32,workers=2)
        neighbors=np.array([v[v!=i][:20] for i,v in enumerate(ix)])
        assert neighbors.shape==(n,20) and not (neighbors==np.arange(n)[:,None]).any()
        vals={m:values[m][ids] for m in ['FOLR2','SPP1','HLADR']}
        for label in ['CD4T','CD8T','Treg']:
            member=g.author_cell_type.eq(label).to_numpy()
            vals[label]=member[neighbors].mean(axis=1)
            for marker in ['CD3','CD4','CD8','FoxP3']:
                labelq.append(dict(region=region,label=label,marker=marker,n_cells=int(member.sum()),
                                   mean_marker_rank=np.mean(r[marker][member]) if member.any() else np.nan))
        # Count the union directly: summing floating proportions can split exact rank ties.
        vals['totalT']=g.author_cell_type.isin(['CD4T','CD8T','Treg']).to_numpy()[neighbors].mean(axis=1)
        assert np.allclose(vals['totalT'],vals['CD4T']+vals['CD8T']+vals['Treg'])
        normalized=(xy-xy.min(axis=0))/np.where(np.ptp(xy,axis=0)>0,np.ptp(xy,axis=0),1)
        for definition,mask in masks.items():
            info=dict(region=region,patient_id=g.patient_id.iloc[0],site=g.site.iloc[0],definition=definition)
            cover.append(dict(**info,grid=0,n_before=int(mask.sum()),n_after=int(mask.sum()),n_blocks=1))
            if mask.sum()<50:continue
            def add(relation,adjustment,selected,extra=None):
                aa,bb,cc=RELATIONS[relation]
                cov=rank_columns(np.column_stack([vals[c][selected] for c in cc]))
                if extra is not None:cov=np.column_stack([cov,extra])
                rho=partial(vals[aa][selected],vals[bb][selected],cov)
                rows.append(dict(**info,relation=relation,adjustment=adjustment,n_cells=int(selected.sum()),rho=rho,effect=fisher(rho)))
            for relation in RELATIONS:add(relation,'SPP1',mask)
            for relation in ['HLADR_CD4T','HLADR_CD8T','HLADR_Treg']:
                add(relation,'SPP1_totalT',mask,stats.rankdata(vals['totalT'][mask])[:,None])
            for grid in [3,4,5]:
                gridxy=np.minimum((normalized*grid).astype(int),grid-1)
                blocks=gridxy[:,0]*grid+gridxy[:,1]
                counts=np.bincount(blocks[mask],minlength=grid*grid)
                selected=mask&(counts[blocks]>=10)
                cover.append(dict(**info,grid=grid,n_before=int(mask.sum()),n_after=int(selected.sum()),n_blocks=int((counts>=10).sum())))
                if selected.sum()<50:continue
                dummy=pd.get_dummies(blocks[selected],drop_first=True,dtype=float).to_numpy()
                for relation in RELATIONS:
                    add(relation,f'grid{grid}_same_frame',selected)
                    add(relation,f'grid{grid}',selected,dummy)
        block=g[['region','patient_id','site','author_cell_type','x','y']].copy()
        for key,value in vals.items():block[key]=value
        for key,value in masks.items():block[key]=value
        block['cell_row']=ids
        display.append(block)
        print('Spatial region complete',region,flush=True)
    effects=pd.DataFrame(rows)
    save(effects,'protein_region_effects.tsv');save(pd.DataFrame(cover),'protein_spatial_coverage.tsv')
    save(pd.DataFrame(labelq),'protein_tcell_label_markers.tsv')
    save(pd.concat(display,ignore_index=True),'protein_spatial_cells.tsv.gz')
    patientrows,summaryrows=[],[]
    for site in ['all','CT','IF']:
        frame=effects if site=='all' else effects[effects.site==site]
        for key,sub in frame.groupby(['definition','relation','adjustment']):
            pats=sub.groupby('patient_id',as_index=False).agg(effect=('effect','mean'),n_regions=('rho','count'),n_cells=('n_cells','sum'))
            pats=pats[pats.effect.notna()].copy()
            info=dict(definition=key[0],relation=key[1],adjustment=key[2],site=site)
            pats['rho']=np.tanh(pats.effect)
            patientrows.append(pats.assign(**info))
            result=summary(pats,study='patient_id',correlation=True)
            summaryrows.append(dict(**info,**result))
    final=pd.DataFrame(summaryrows)
    family=((final.definition.eq('patient_crossfit')&final.relation.isin(['HLADR_CD4T','HLADR_CD8T','HLADR_Treg']))|
            (final.definition.eq('marker_gate')&final.relation.isin(['FOLR2_HLADR','FOLR2_totalT','HLADR_totalT_FOLR2'])))
    family &= final.adjustment.eq('SPP1')&final.site.eq('all')
    assert family.sum()==6
    final.loc[family,'holm_p']=multipletests(final.loc[family,'p'],method='holm')[1]
    final['new_six_test_family']=family
    save(pd.concat(patientrows,ignore_index=True),'protein_patient_effects.tsv')
    save(final,'protein_summary.tsv')
    print(final[family].to_string(index=False),flush=True)

if __name__=='__main__':main()
