"""Transport the published external anatomy definition and the fixed local exchange rule."""
from pathlib import Path
import ast,hashlib
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
out=Path(__file__).resolve().parents[1];base=out.parent;proj=out.parents[2]
old=base/'ambient_and_spatial'
# Load the two pure functions without executing the earlier script's file-writing entry point.
source=ast.parse((old/'scripts/spatial_exchange.py').read_text(encoding='utf-8'))
funcs=[x for x in source.body if isinstance(x,ast.FunctionDef) and x.name in ['neighbours','joins']]
assert len(funcs)==2
exec(compile(ast.Module(body=funcs,type_ignores=[]),'<verified earlier geometric helpers>','exec'),globals())
def local(xy,ids,strata,mark,t):
    graph=[set() for i in ids]
    for i,nn in enumerate(neighbours(xy,ids,4)):
        for j in nn:graph[i].add(j);graph[j].add(i)
    edges=np.array([(i,j) for i,nn in enumerate(graph) for j in nn if i<j])
    orig=joins(mark,edges);candidates=[];supported=[];weighted=[];weights=[]
    for s in np.unique(strata):
        ind=np.flatnonzero(strata==s);high=mark[ind].astype(bool);a,b=high.sum(),(~high).sum()
        if min(a,b)<3:continue
        supported.extend(ind);weighted.append((t[ind[high]].mean()-t[ind[~high]].mean())*100);weights.append(2*a*b/(a+b))
        near={i:ind[j[0]] for i,j in zip(ind,neighbours(xy[ind],ids[ind],1))}
        for i,j in near.items():
            if near[j]==i and ids[i]<ids[j]:
                candidates.append((((xy[i]-xy[j])**2).sum(),ids[i],ids[j],i,j))
    eligible=set();swapped=[];blocked=set();separated=0
    for _,_,_,i,j in sorted(candidates):
        if i in blocked or j in blocked:continue
        separated+=1;blocked.update(graph[i]|graph[j]|{i,j})
        fi,fj=graph[i]-{j},graph[j]-{i}
        if mark[i]==mark[j] or len(fi)!=len(fj):continue
        if sum(mark[list(fi)])!=sum(mark[list(fj)]):continue
        h,l=(i,j) if mark[i] else (j,i);swapped.append((h,l))
    for z in range(32):
        changed=mark.copy()
        for i,j in swapped:
            if checks_rng.integers(2):changed[i],changed[j]=changed[j],changed[i]
        assert np.array_equal(joins(changed,edges),orig) and np.array_equal(np.bincount(strata,weights=changed),np.bincount(strata,weights=mark))
    if not supported:return None,[]
    ind=np.array(supported);hi=mark[ind].astype(bool)
    result=dict(high=int(hi.sum()),low=int((~hi).sum()),unadjusted_pp=100*(t[ind[hi]].mean()-t[ind[~hi]].mean()),conditional_pp=np.average(weighted,weights=weights),geometry_candidates=len(candidates),separated=separated,swappable=len(swapped))
    return result,[(ids[h],ids[l],100*(t[h]-t[l])) for h,l in swapped]
def grid(xy):
    span=np.ptp(xy,axis=0);g=np.minimum(3,np.floor(4*(xy-xy.min(axis=0))/np.where(span,span,1)).astype(int))
    return g[:,0]*4+g[:,1]
def quartet(h,sel):
    lo,hi=np.quantile(h[sel],[.25,.75])
    return sel&(h>=hi)&(h>lo),sel&(h<=lo)&(h<hi)
checks_rng=np.random.default_rng(5893)
raw=proj/'results/refined/protein/spatial_cells.tsv.gz'
orig=pd.read_csv(raw,sep='\t',usecols=['region','patient_id','x','y','patient_crossfit','totalT','cell_row','HLADR','author_cell_type'])
expect=pd.read_csv(old/'results/spatial_exchange_pairs.csv')
for (patient,region),g in orig.groupby(['patient_id','region']):
    xy=g[['x','y']].to_numpy();sel=g.patient_crossfit.to_numpy(bool);hi,lo=quartet(g.HLADR.to_numpy(),sel);inc=hi|lo
    dist=cKDTree(xy[g.author_cell_type.isin(['Epi','CA9_Epi'])]).query(xy)[0];bin=np.searchsorted(np.quantile(dist[sel],[1/3,2/3]),dist,'right')
    stat,pair=local(xy[inc],g.cell_row.to_numpy()[inc],(3*grid(xy)+bin)[inc],hi[inc].astype(int),g.totalT.to_numpy()[inc])
    ref=expect[expect.region.eq(region)]
    assert {(a,b) for a,b,_ in pair}==set(zip(ref.high_cell_row,ref.low_cell_row))
    lookup={(a,b):c for a,b,c in pair}
    for row in ref.itertuples():assert abs(lookup[row.high_cell_row,row.low_cell_row]-row.difference_pp)<1e-11
print('All 181 original pairs and differences reproduced.',flush=True)
src=proj/'reports/external_rna/downloads/schurch_raw.csv'
with src.open('rb') as fi:assert hashlib.file_digest(fi,'sha256').hexdigest()=='416cc3926a7a900ce3b22a33be699535ca35ae85fca4585a8ba5dad6d7f3c677'
m={'HLA-DR - MHC-II:Cyc_5_ch_2':'hla','CD163 - macrophages:Cyc_17_ch_3':'cd163','CD68 - macrophages:Cyc_18_ch_4':'cd68','CD3 - T cells:Cyc_16_ch_4':'cd3','Cytokeratin - epithelia:Cyc_10_ch_2':'ck','X:X':'x','Y:Y':'y','File Name':'core','ClusterName':'cell','patients':'patient'}
d=pd.read_csv(src,usecols=[*m,'CellID']).rename(columns=m).sort_values('CellID')
assert len(d.groupby('core'))==140 and d.patient.nunique()==35 and d.CellID.is_unique
d=d[d.cell.ne('dirt') & np.isfinite(d[['x','y','hla','cd163','cd68','cd3','ck']]).all(axis=1)]
t_labels=['CD8+ T cells','CD4+ T cells CD45RO+','Tregs','CD4+ T cells','CD3+ T cells','CD4+ T cells GATA3+']
rows=[];pairs=[];flow=[]
for core,g in d.groupby('core'):
    xy=g[['x','y']].to_numpy();pid=int(g.patient.iloc[0]);lab=g.cell.eq('tumor cells').to_numpy()
    def rank(g):return g.rank(method='average')/(len(g)+1)
    sel=((np.maximum(rank(g.cd68),rank(g.cd163))>=.8)&(rank(g.ck)<.5)&(rank(g.cd3)<.75)).to_numpy()
    reason='eligible'
    if sel.sum()<50:reason='fewer_than_50_macrophages'
    elif not lab.any():reason='no_source_tumor_label'
    else:
        hi,lo=quartet(g.hla.to_numpy(),sel)
        if min(hi.sum(),lo.sum())<10:reason='quartile_cell_requirement'
    if reason=='eligible':
        _,inds=cKDTree(xy).query(xy,k=32)
        nn=np.stack([j[j!=i][:20] for i,j in enumerate(inds)])
        t=g.cell.isin(t_labels).to_numpy()[nn].mean(axis=1)
        dist=cKDTree(xy[lab]).query(xy)[0]
        bins=np.searchsorted(np.quantile(dist,[1/3,2/3]),dist,'right');inc=hi|lo
        stat,p=local(xy[inc],g.CellID.to_numpy()[inc],(3*grid(xy)+bins)[inc],hi[inc].astype(int),t[inc])
        if stat is None:reason='no_stratum_with_three_high_and_low'
        else:
            rows.append(dict(patient=pid,core=core,**stat))
            pairs.extend(dict(patient=pid,core=core,high=a,low=b,difference_pp=c) for a,b,c in p)
    flow.append(dict(patient=pid,core=core,support=reason))
r=pd.DataFrame(rows);p=pd.DataFrame(pairs)
reference=pd.read_csv(base/'replay/schurch/bern_core_results.csv').query("definition=='marker_gate' & method=='grid_tumour_proxy'")
chk=r.merge(reference,on=['patient','core'],validate='one_to_one',suffixes=('','_archived'))
assert len(chk)==len(r)==len(reference)==107
for f in ['high','low','unadjusted_pp','conditional_pp']:np.testing.assert_allclose(chk[f],chk[f+'_archived'],atol=1e-10,rtol=0)
pd.DataFrame(flow).to_csv(out/'results/external_spatial_flow.csv',index=False);r.to_csv(out/'results/external_spatial_cores.csv',index=False);p.to_csv(out/'results/external_spatial_pairs.csv',index=False)
def avg(a):
    ix=np.random.default_rng(42).integers(len(a),size=(20000,len(a)));return a.mean(),*np.quantile(a[ix].mean(axis=1),[.025,.975])
summary=[]
for frame,rr in [('all_common',r),('contributing_cores',r[r.swappable.gt(0)])]:
    if rr.empty:continue
    for metric in ['unadjusted_pp','conditional_pp']:
        e,l,h=avg(rr.groupby('patient')[metric].mean().to_numpy())
        summary.append(dict(frame=frame,metric=metric,patients=rr.patient.nunique(),cores=len(rr),cells=rr.high.sum()+rr.low.sum(),pairs=None,estimate=e,lo=l,hi=h,permutation_p=None))
if len(p):
    v=p.groupby(['patient','core']).difference_pp.mean().groupby('patient').mean().to_numpy();n=len(v)
    e,l,h=avg(v) if n>=5 else (v.mean(),None,None);pv=None
    if len(p)>=100 and n>=10:
        ncore=p.groupby('patient').core.transform('nunique');npair=p.groupby(['patient','core']).core.transform('size')
        c=p.difference_pp.to_numpy()/(n*ncore*npair).to_numpy();assert abs(c.sum()-e)<1e-12
        rng=np.random.default_rng(42);exceed=0
        for j in range(0,19999,500):
            sim=(2*rng.integers(2,size=(min(500,19999-j),len(c)))-1)@c
            exceed+=int(np.count_nonzero(abs(sim)>=abs(e)-1e-12))
        pv=(1+exceed)/20000
    summary.append(dict(frame='local_pairs',metric='paired_difference_pp',patients=n,cores=p.core.nunique(),cells=2*len(p),pairs=len(p),estimate=e,lo=l,hi=h,permutation_p=pv))
pd.DataFrame(summary).to_csv(out/'results/external_spatial_summary.csv',index=False)
print(pd.DataFrame(summary).to_string(index=False))
