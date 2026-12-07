"""Independent SVD rank residuals and synchronized patient/study inference from cell data."""
from paths import *
from scipy import sparse, stats
from itertools import product
from statsmodels.stats.multitest import multipletests
K=['study_id','donor_id']
defs=readjson(OLD/'inputs/gene_definitions.json')
base=['SPP1','CXCL9','background_umi']
known=['C1Q','monocyte_associated','IFNG_response']
resident='resident_associated'
infl='inflammatory'

def rho(g,target,end,cov,state=False):
    if len(g)<20:return np.nan
    v=stats.rankdata(g[[target,end]+cov].to_numpy(float),axis=0)
    x=v[:,2:];x=x-x.mean(0);x=x[:,np.ptp(x,axis=0)>0]
    if state:
        d=pd.get_dummies(g.state,dtype=float,drop_first=True).to_numpy()
        x=np.column_stack([x,d-d.mean(0)])
    u,s,_=np.linalg.svd(x,full_matrices=False)
    r=(s>np.finfo(float).eps*max(x.shape)*(s[0] if len(s) else 1)).sum()
    if len(g)-r-2<10:return np.nan
    y=v[:,:2]-v[:,:2].mean(0)
    residual=y-u[:,:r]@(u[:,:r].T@y)
    if residual.std(0).min()<=1e-9:return np.nan
    return float(np.corrcoef(residual.T)[0,1])

def distribution(g,cols,seed=42,draws=20000,correlation=True):
    mats=[h[cols].to_numpy() for _,h in g.groupby('study_id',sort=True)]
    k=len(mats);rng=np.random.default_rng(seed);sel=rng.integers(k,size=(draws,k))
    out=np.zeros((draws,len(cols)))
    for i,m in enumerate(mats):
        idx=np.where(sel==i)[0];sample=rng.integers(len(m),size=(len(idx),len(m)))
        np.add.at(out,idx,m[sample].mean(1)/k)
    point=np.stack([v.mean(0) for v in mats]).mean(0)
    if correlation:return np.tanh(point),np.tanh(out)
    return point,out

def pool(g,keys):
    rows=[]
    for key,b in g.groupby(keys,sort=True):
        b=b.loc[b.rho.notna()].copy()
        if b.empty:continue
        b['z']=np.arctanh(np.clip(b.rho,-.99999,.99999))
        point,boot=distribution(b,['z'])
        rows.append(dict(zip(keys,key),n_patients=len(b),n_studies=b.study_id.nunique(),estimate=point[0],lo=np.quantile(boot,.025),hi=np.quantile(boot,.975)))
    return pd.DataFrame(rows)

def counts():
    f=read(oldrna/'main_cells.csv.gz',low_memory=False)
    src=ROOT/'results/atlas'
    meta=read(src/'atlas_macrophage_cells.tsv.gz',usecols=['atlas_row'])
    features=read(src/'atlas_macrophage_features.tsv')
    ix=pd.Index(meta.atlas_row).get_indexer(f.atlas_row)
    assert min(ix)>=0 and f.atlas_row.is_unique
    x=sparse.load_npz(src/'atlas_macrophage_counts.npz')[ix]
    total=np.asarray(x.sum(axis=1)).ravel();assert np.array_equal(total,f.total_umi)
    canonical=features.sort_values(['atlas_n_cells','gene_index'],ascending=[False,True]).drop_duplicates('gene_symbol').set_index('gene_symbol')
    core=sorted(set(defs['depth_exclusion_genes'])&set(canonical.index))
    raw=x[:,canonical.loc[core,'gene_index']].toarray()
    assert np.array_equal(total-raw.sum(1),f.background_umi)
    log=pd.DataFrame(np.log1p(raw/total[:,None]*1e4),columns=core)
    rows=[]
    for group,genes in {**defs['programs'],**defs['controls'],**defs['endpoints']}.items():
        found=[gene for gene in genes if gene in log]
        error=max(np.abs(log[found].mean(1)-f[group]))
        assert error<1e-12
        rows.append(dict(measure=group,genes=';'.join(found),n_defined=len(genes),n_mapped=len(found),max_abs_error=error))
    write(rows,'results/count_score_verification.csv')
    return f

def models(f):
    values=[]
    for pop,frame in [('original',f),('strict_low',f[f.strict_macrophage&~f.identity_monocyte])]:
        for (study,donor),g in frame.groupby(K):
            for target in [resident,infl]+defs['programs'][resident]+defs['programs'][infl]:
                other=infl if target in [resident]+defs['programs'][resident] else resident
                for model,cov in [('base',base),('C1Q',base+['C1Q']),('full',base+known+[other])]:
                    for end in ['HLAII','DR']:
                        values.append(dict(population=pop,study_id=study,donor_id=donor,n_cells=len(g),target=target,endpoint=end,model=model,rho=rho(g,target,end,cov)))
    v=pd.DataFrame(values);write(v,'results/independent_rna_patients.csv')
    out=pool(v,['population','target','endpoint','model'])
    write(out,'results/independent_rna_summary.csv')
    ref=read(OLD/'results/reproduction/expanded_rna_patients.csv').rename(columns={'program':'target'})
    ref['model']=ref.model.replace({'C1Q_adjusted':'C1Q','expanded':'full'})
    check=ref.merge(v[v.population.eq('original')],on=K+['target','endpoint','model'],validate='one_to_one',suffixes=('_old','_new'))
    assert len(check)==612 and np.allclose(check.rho_new,check.rho_old,equal_nan=True,atol=1e-11)
    return v

def states(f):
    labels=read(STATE/'results/cell_states.csv.gz',usecols=['cell_id','state'])
    existing=read(STATE/'results/patient_effects_all.csv')
    result=[];summary=[];deltas=[]
    for source,path in [('Atlas',None),('GSE294300',DEC/'results/GSE294300_cells.csv.gz'),('GSE302903',DEC/'results/external_rna_cells.csv.gz')]:
        obs=f.copy() if path is None else read(path);obs['cell_id']=('atlas:'+obs.atlas_row.astype(str) if path is None else obs.sample_id+':'+obs.barcode)
        obs=obs.merge(labels,on='cell_id',validate='one_to_one')
        if path is not None:obs['strict_macrophage']=True
        pops={'original' if path is None else 'strict_macrophage':obs,'strict_monocyte_marker_low':obs[obs.strict_macrophage&~obs.identity_monocyte]}
        for pop,b in pops.items():
            for (study,donor),g in b.groupby(K):
                sizes=g.state.value_counts();eligible=sizes.index[sizes>=20]
                h=g[g.state.isin(eligible)]
                for target in [infl,'S100A9']:
                    for end in ['HLAII','DR']:
                        cov=base+known+[resident]
                        result.append(dict(source=source,population=pop,study_id=study,donor_id=donor,target=target,endpoint=end,n_cells_A=len(g),n_cells_BC=len(h),n_states=len(eligible),A=rho(g,target,end,cov),B=rho(h,target,end,cov),C=rho(h,target,end,cov,True)))
    df=pd.DataFrame(result);write(df,'results/independent_state_patients.csv')
    long=df.melt(id_vars=['source','population']+K+['target','endpoint'],value_vars=['A','B','C'],var_name='model',value_name='value')
    long['model']=long.model.map({'A':'a_original','B':'b_supported','C':'c_state_adjusted'})
    q=long.merge(existing,on=['source','population']+K+['target','endpoint','model'],validate='one_to_one')
    assert len(q)==len(existing) and np.allclose(q.value,q.rho,atol=1e-11,equal_nan=True)
    for group,b in df.groupby(['source','population','target','endpoint']):
        source,pop,target,end=group
        for frame in (['GEO_all','clinical_concordant'] if source=='GSE302903' else ['all']):
            v=b if frame!='clinical_concordant' else b[b.donor_id!='T3']
            for spec in ['all_supported','multiple_supported']:
                if spec=='multiple_supported' and (target,end)!=(infl,'HLAII'):continue
                shared=v.dropna(subset=['A','B','C'])
                if spec=='multiple_supported':shared=shared[shared.n_states>=2]
                ident=dict(source=source,population=pop,target=target,endpoint=end,analysis_set=frame,support=spec)
                for lab,sb,cols in [('all_eligible',v.dropna(subset=['A']),['A']),('common',shared,['A','B','C'])]:
                    sb=sb.copy()
                    for c in cols:sb[c+'_z']=np.arctanh(np.clip(sb[c],-.99999,.99999))
                    zz=[c+'_z' for c in cols]
                    descriptive=spec=='multiple_supported' and lab=='common' and len(sb)<10
                    if descriptive:
                        point=np.tanh(sb.groupby('study_id')[zz].mean().mean().to_numpy());lo=hi=np.full(len(cols),np.nan)
                    else:
                        point,draws=distribution(sb,zz);lo,hi=np.quantile(draws,[.025,.975],axis=0)
                    for i,c in enumerate(cols):
                        summary.append(dict(**ident,patients=sb.donor_id.size,studies=sb.study_id.nunique(),cells=sb['n_cells_A' if c=='A' else 'n_cells_BC'].sum(),stage=lab+'_'+c,estimate=point[i],lo=lo[i],hi=hi[i]))
                    if lab=='common':
                        low,high=(np.nan,np.nan) if descriptive else np.quantile(draws[:,2]-draws[:,1],[.025,.975])
                        deltas.append(dict(**ident,patients=len(sb),studies=sb.study_id.nunique(),cells=sb.n_cells_BC.sum(),C_minus_B=point[2]-point[1],lo=low,hi=high))
    write(summary,'results/state_four_stages.csv');write(deltas,'results/state_paired_differences.csv')

def main():
    f=counts();models(f);states(f)
    print('Counts, 6 individual genes, 2 scores, 2 endpoints and same-cell state comparisons checked.')
if __name__=='__main__':main()
