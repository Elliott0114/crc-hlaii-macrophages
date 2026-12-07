"""Post-treatment composition sensitivity. Fixed 13 patients, original gate and two pre-existing identity panels."""
from paths import *
from scipy.io import mmread
from scipy.stats import rankdata,spearmanr
from importlib.util import spec_from_file_location, module_from_spec
import gzip
spec=spec_from_file_location('historical205',ROOT/'original/picc_markers.py')
old=module_from_spec(spec);spec.loader.exec_module(old)
tab=ROOT/'results/manuscript_tables'
data=read(tab/'gse205506_antigen_machinery_sample_features.csv')
data=data[data.sampling_stage.eq('post_treatment_tumor')&data.qc_scenario.eq('primary_robust_mito')&data.n_myeloid_cells.ge(20)].merge(read(tab/'gse205506_ici_sample_inventory.csv')[['sample_id','matrix_file','features_file']],on='sample_id',validate='one_to_one')
assert len(data)==13 and data.patient_id.is_unique
panels={'macrophage_markers':['CD68','CD163','MERTK','MS4A7'],'monocyte_markers':['FCN1','VCAN','S100A12']}
end=['CD40','CD80','CD86']; rows=[]
for r in data.itertuples():
    with gzip.open(ROOT/r.matrix_file,'rb') as fh:m=mmread(fh).tocsc()
    features=old.read_features(ROOT/r.features_file);names=features.gene_symbol;RNA=features.feature_type.eq('Gene Expression')
    total=np.asarray(m.sum(0)).ravel();ng=np.diff(m.indptr)
    mito=np.asarray(m[np.flatnonzero(RNA & names.str.upper().str.startswith('MT-'))].sum(0)).ravel()/np.maximum(1,total)
    raw={}
    for gene in set(end).union(*panels.values(),*old.BROAD_MARKERS.values()):
        ix=np.flatnonzero(RNA & names.eq(gene));assert len(ix)
        raw[gene]=np.asarray(m[ix].sum(0)).ravel()
    score=np.stack([np.mean([np.log1p(raw[c]*1e4/np.maximum(1,total)) for c in gs],axis=0) for gs in old.BROAD_MARKERS.values()])
    my=list(old.BROAD_MARKERS).index('myeloid')
    mask=(ng>=500)&(ng<=5000)&(total>=400)&(total<=25000)&(np.argmax(score,axis=0)==my)&(score[my]>.05)&(np.sum([raw[c]>0 for c in old.PROGRAMS['myeloid']],axis=0)>=2)
    keep=mask&(mito<=old.robust_mito_threshold(mito[mask]));n=keep.sum();library=total[keep].sum()
    assert n==r.n_myeloid_cells and library==r.myeloid_library_sum
    cnt=np.array([raw[c][keep].sum() for c in end])
    assert np.array_equal(cnt,[getattr(r,'raw_gene_'+c) for c in end])
    costim=np.log1p(cnt*1e6/library).mean(); assert np.isclose(costim,r.module_costimulation)
    counts={k:(np.sum([raw[c][keep]>0 for c in genes],axis=0)>=2).sum() for k,genes in panels.items()}
    rows.append(dict(patient=r.patient_id,sample=r.sample_id,regimen=r.regimen_class,pCR=int(r.pcr),cells=n,library=library,costimulation=costim,
        **{k:int(v) for k,v in counts.items()},**{k+'_fraction':v/n for k,v in counts.items()}))
f=pd.DataFrame(rows).sort_values('patient');write(f,'results/posttreatment_composition_patients.csv')
def cliff_res(d,k):
    y=rankdata(d.costimulation); z=np.c_[np.ones(len(d)),d.regimen.eq('anti_pd1').to_numpy(),rankdata(d[k])]
    assert np.linalg.matrix_rank(z)==3
    y-=z@np.linalg.lstsq(z,y,rcond=None)[0];p=d.pCR.eq(1).to_numpy()
    return np.sign(y[p,None]-y[~p]).mean()
out=[]
for key in panels:
    k=key+'_fraction';point=cliff_res(f,k);v=[cliff_res(f.drop(ix),k) for ix in f.index]
    out.append(dict(marker_fraction=k,patients=len(f),cells=f.cells.sum(),median_fraction=f[k].median(),min_fraction=f[k].min(),max_fraction=f[k].max(),
         spearman_costimulation=spearmanr(f.costimulation,f[k]).statistic,regimen_plus_fraction_residual_rank_cliff=point,loo_min=min(v),loo_max=max(v)))
write(out,'results/posttreatment_composition_summary.csv');print(pd.DataFrame(out).to_string(index=False))
