"""Independent subset effects, Holm family, matching balance, shared-tissue support and T-cell log ratios."""
from paths import *
from independent_rna import K,rho,distribution
from scipy.stats import rankdata
from itertools import product
from sklearn.metrics import adjusted_rand_score
from statsmodels.stats.multitest import multipletests
A=ROOT/'results/focused'
src=ROOT/'results/atlas'
def family():
    cells=read(A/'rna_analysis_cells.tsv.gz'); pairs=read(A/'rna_matched_pairs.tsv.gz')
    rows=[]
    for key,g in cells.groupby(K):
        sub=pairs[pairs.donor_id.eq(key[1]) & pairs.study_id.eq(key[0]) & pairs.eligible]
        hi=g[g.SPP1.gt(0) & g.SPP1.ge(g.loc[g.SPP1.gt(0),'SPP1'].median())]
        for target in ['resident_associated','inflammatory']:
            pp=sub[sub.program.eq(target)]
            if len(pp):
                assert pp.low_atlas_row.is_unique and pp.high_atlas_row.is_unique and not set(pp.low_atlas_row)&set(pp.high_atlas_row)
            for e in ['legacy_HLAII','DR']:
                base=dict(zip(K,key),program=target,endpoint=e)
                r=rho(hi,target,e,['SPP1','CXCL9','background'])
                if np.isfinite(r): rows.append(dict(**base,analysis='high_spp1',n_cells=len(hi),value=np.arctanh(np.clip(r,-.999999,.999999))))
                if len(pp):
                    rank=pd.Series(rankdata(g[e])/(len(g)+1),index=g.atlas_row)
                    delta=np.mean(rank.loc[pp.high_atlas_row].values-rank.loc[pp.low_atlas_row].values)
                    rows.append(dict(**base,analysis='matched',n_cells=2*len(pp),value=delta))
    d=pd.DataFrame(rows);write(d,'results/original_matching_patients.csv');results=[]
    for key,g in d.groupby(['analysis','program','endpoint']):
        m=g.groupby('study_id').value.mean().to_numpy()
        p=np.mean(np.abs(np.asarray(list(product([-1,1],repeat=len(m))))@m)>=abs(sum(m))-1e-12)
        v,b=distribution(g,['value'],seed=20260910,correlation=key[0]=='high_spp1')
        results.append(dict(zip(['analysis','program','endpoint'],key),n=len(g),studies=len(m),estimate=v[0],lo=np.quantile(b,.025),hi=np.quantile(b,.975),p=p))
    rr=pd.DataFrame(results);rr['holm_p']=multipletests(rr.p,method='holm')[1]
    old=read(A/'rna_summary.tsv');chk=rr.merge(old,on=['analysis','program','endpoint'],suffixes=('','_old'))
    assert len(chk)==8 and np.allclose(chk[['estimate','p','holm_p']],chk[['estimate_old','p_old','holm_p_old']])
    write(rr,'results/original_matching_Holm8.csv')
    m=read(STAGE/'stage2/c1q_matching_patients.csv'); m=m[m.eligible & m.endpoint.eq('HLAII')]
    out=[]
    for tar,g in m.groupby('target'):
        both=g.groupby(K).size();idx=both[both.eq(2)].index
        for pop,fg in [('eligible',g),('same_patients',g[g.set_index(K).index.isin(idx)])]:
            for k,h in fg.groupby('model'):
                v,b=distribution(h,['effect'],correlation=False)
                out.append(dict(target=tar,population=pop,model=k,patients=len(h),studies=h.study_id.nunique(),pairs=h.n_pairs.sum(),effect=v[0],lo=np.quantile(b,.025),hi=np.quantile(b,.975),
                    **{f'median_abs_rank_difference_{c}':h['mean_rank_difference_'+c].abs().median() for c in ['SPP1','CXCL9','depth','C1Q']}))
    write(out,'results/matching_common_support_balance.csv')
def states():
    d=read(src/'state_cell_metrics.tsv.gz');old=read(src/'state_patient_decomposition.tsv');rows=[];eff=[]
    endpoints=list(old.endpoint.unique())
    for k,mc in [(4,5),(3,5),(6,5),(4,10)]:
        lab='state_k'+str(k)
        for key,g in d.groupby(K):
            cell=g.groupby([lab,'sample_type']).size().unstack(fill_value=0)
            keep=cell.min(axis=1)>=mc
            share=cell[keep].sum()/cell.sum()
            eligible=bool(keep.any() and share.min()>=.70)
            base=dict(zip(K,key),k=k,mincell=mc)
            rows.append(dict(**base,eligible=eligible,n_common=keep.sum(),normal_share=share.normal,tumor_share=share.tumor,n_normal=cell.normal.sum(),n_tumor=cell.tumor.sum()))
            if not eligible:continue
            cg=g[g[lab].isin(cell.index[keep])]
            weights=cell.loc[keep].div(cell.loc[keep].sum())
            a=cg.groupby([lab,'sample_type'])[endpoints].mean().unstack()
            mu=[a.xs(t,axis=1,level=1) for t in ['normal','tumor']]
            within=(mu[1]-mu[0]).mul(weights.mean(axis=1),axis=0).sum()
            mix=((mu[1]+mu[0])/2).mul(weights.tumor-weights.normal,axis=0).sum()
            total=cg.groupby('sample_type')[endpoints].mean().diff().iloc[-1]
            full=g.groupby('sample_type')[endpoints].mean().diff().iloc[-1]
            for e in endpoints:eff.append(dict(**base,endpoint=e,within=within[e],composition=mix[e],total=total[e],full_difference=full[e]))
    ef=pd.DataFrame(eff);fields=['within','composition','total','full_difference'];o=old.merge(ef,on=K+['k','mincell','endpoint'],suffixes=('','_new'),validate='one_to_one')
    assert len(o)==len(old)==len(ef) and np.allclose(o[fields],o[[c+'_new' for c in fields]],atol=1e-10) and np.allclose(ef.within+ef.composition,ef.total)
    q=pd.DataFrame(rows);q['common_all_specs']=q[K].apply(tuple,axis=1).isin(q.groupby(K).eligible.all().loc[lambda x:x].index)
    assert q.query('k==4 and mincell==5').eligible.sum()==16 and q.common_all_specs.sum()==20
    write(q,'results/tissue_state_support_patients.csv');write(ef,'results/tissue_state_decomposition_patients.csv')
    meta=read(STAGE/'results/rna/retained_excluded_77_patients.csv');primary=q.query('k==4 and mincell==5').merge(meta,on=K,validate='one_to_one')
    out=[]
    for name,sel in [('retained16',primary.eligible),('other35',~primary.eligible),('common5',primary.common_all_specs)]:
        t=primary[sel];out.append(dict(group=name,patients=len(t),studies=t.study_id.nunique(),normal_cells=int(t.n_normal.sum()),tumour_cells=int(t.n_tumor.sum()),median_normal_share=t.normal_share.median(),median_tumour_share=t.tumor_share.median(),
              age_available=t.age.notna().sum(),stage_available=t.tumor_stage.notna().sum(),sex_available=t.sex.notna().sum(),study_names='; '.join(sorted(t.study_id.unique()))))
    write(out,'results/tissue_state_representativeness.csv')
    ari=[]
    for study,g in d.groupby('study_id'):
        for a,b in [(3,4),(4,6),(3,6)]:ari.append(dict(study=study,k1=a,k2=b,cells=len(g),adjusted_rand=adjusted_rand_score(g[f'state_k{a}'],g[f'state_k{b}'])))
    write(ari,'results/tissue_state_stability.csv')
def tcell():
    d=read(STAGE/'stage2/codex_subtype_regions.csv')
    assert set(d.subtype)=={'CD4T','CD8T','Treg'}
    aa=[];excluded=[]
    for (pid,reg),g in d.groupby(['patient','region']):
        g=g.set_index('subtype'); coords={}
        for mode in ['high','low']:
            counts=g[mode+'_fraction']*g[mode+'_T']
            assert np.allclose(counts,counts.round()) and abs(counts.sum()-g[mode+'_T'].iloc[0])<1e-6
            if (counts<=0).any():break
            cd4,cd8,treg=counts[['CD4T','CD8T','Treg']]
            coords[mode]=np.array([np.log(cd8/cd4)/np.sqrt(2),np.sqrt(2/3)*np.log(treg/np.sqrt(cd4*cd8))])
        if len(coords)==2:
            dv=coords['high']-coords['low'];aa.append(dict(patient=pid,region=reg,cd8_vs_cd4=dv[0],treg_vs_conventional=dv[1]))
        else:excluded.append(str(pid)+'/'+reg)
    out=[];dd=pd.DataFrame(aa);write(dd,'results/T_composition_region_balances.csv')
    ps=dd.groupby('patient')[['cd8_vs_cd4','treg_vs_conventional']].mean()
    r=np.random.default_rng(42);bs=ps.to_numpy()[r.integers(len(ps),size=(20000,len(ps)))].mean(axis=1)
    for i,c in enumerate(ps):
        lo,hi=np.quantile(bs[:,i],[.025,.975]);out.append(dict(balance=c,regions=len(dd),patients=len(ps),excluded='; '.join(excluded),effect=ps[c].mean(),lo=lo,hi=hi,unit='ILR log-ratio, high minus low; descriptive pointwise interval'))
    write(out,'results/T_composition_summary.csv')
if __name__=='__main__':family();states();tcell();print('Verified original eight-test family, state decomposition and T-cell compositions.')
