"""Independent count-to-rank reconstruction of the original Figure 2b/c gene-omission and representation checks."""
from paths import *
from scipy import sparse,special
from independent_rna import K,rho,pool
f=read(STAGE/'results/rna/main_cells.csv.gz',low_memory=False)
var=read(STAGE/'results/rna/canonical_features.csv'); x=sparse.load_npz(STAGE/'results/rna/main_canonical_counts.npz')
histor=ROOT/'results/context'
gene=read(histor/'rna_endpoint_definitions.tsv').set_index('endpoint').genes.str.split(';').to_dict()
initial=['resident_associated','inflammatory','interferon_response','lysosomal']
assert all(c in gene for c in initial)
keep=sorted(set().union(*gene.values(),['SPP1','CXCL9']))
raw=x[:,var.reset_index().set_index('gene_symbol').loc[keep,'index']].toarray().astype(float)
N=f.total_umi.to_numpy(float);bg=N-raw.sum(1)
orig=read(ROOT/'results/focused/rna_analysis_cells.tsv.gz').set_index('atlas_row')
assert np.array_equal(bg,orig.loc[f.atlas_row,'background'])
tags={k:gene[k] for k in initial}
for t in initial[:2]:
    for c in tags[t]:tags[t+'_without_'+c]=[v for v in tags[t] if v!=c]; tags[c]=[c]
n=N[:,None];remaining=n-raw;cap=1500
logprob=special.gammaln(remaining+1)-special.gammaln(remaining-cap+1)-special.gammaln(n+1)+special.gammaln(n-cap+1)
ev=np.clip(-np.expm1(np.minimum(logprob,0)),0,1);ev[remaining<cap]=1;ev[raw==0]=0
res=[]
for key,mat in [('lognorm',np.log1p(raw/n*1e4)),('excluded_denominator',np.log1p(raw/bg[:,None]*1e4)),('logcount',np.log1p(raw)),('expected1500',ev)]:
    v=pd.DataFrame(mat,columns=keep); z=v[['SPP1','CXCL9']].copy();z['depth']=bg;z[K]=f[K]
    for e in ['DR','legacy_HLAII']:z[e]=v[gene[e]].mean(1)
    tests=tags if key=='lognorm' else {t:tags[t] for t in initial}
    for t,gg in tests.items():z['score_'+t]=v[gg].mean(1)
    for (study,pid),g in z.groupby(K):
        for t in tests:
            for e in ['legacy_HLAII','DR']:res.append(dict(study_id=study,donor_id=pid,representation=key,program=t,endpoint=e,rho=rho(g,'score_'+t,e,['SPP1','CXCL9','depth'])))
r=pd.DataFrame(res);old=read(histor/'rna_context_sensitivity_patients.tsv')
j=r.merge(old,on=K+['representation','program','endpoint'],validate='one_to_one')
assert len(j)==len(r)==len(old) and np.allclose(j.rho_x,j.rho_y,atol=1e-10,equal_nan=True)
write(r,'results/original_score_omission_patients.csv');write(pool(r,['representation','program','endpoint']),'results/original_score_omission_summary.csv')
print(len(j),'independently rebuilt patient-level Figure 2 sensitivities')
