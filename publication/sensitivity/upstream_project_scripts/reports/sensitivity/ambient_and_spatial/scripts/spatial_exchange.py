"""Restricted local high/low exchanges under a fixed four-neighbour graph. See frozen spec."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
out=Path(__file__).resolve().parents[1]
project=out.parents[2]
src=project/'results/refined/protein/spatial_cells.tsv.gz'
col=['patient_id','region','cell_row','x','y','totalT','HLADR','patient_crossfit','author_cell_type']
allcells=pd.read_csv(src,sep='\t',usecols=col)
diagnostics=[];observed=[];centroids=[]
rng=np.random.default_rng(5893)
def neighbours(xy,uid,k):
    tree=cKDTree(xy)
    rad=tree.query(xy,k=k+1)[0][:,-1]
    ans=[]
    for i,other in enumerate(tree.query_ball_point(xy,rad+1e-7)):
        j=np.asarray([w for w in other if w!=i])
        dist=((xy[j]-xy[i])**2).sum(axis=1)
        ans.append(j[np.lexsort((uid[j],dist))[:k]])
    return ans
def joins(mark,edges):
    return np.bincount(mark[edges].sum(axis=1),minlength=3)
for (pid,reg),b in allcells.groupby(['patient_id','region'],sort=True):
    xy=b[['x','y']].to_numpy()
    nn=cKDTree(xy).query(xy,k=2)[0][:,1]
    centroids.append(dict(region=reg,patient=pid,cells=len(b),distinct_cell_rows=b.cell_row.nunique(),duplicated_coordinate_cells=int(b.duplicated(['x','y'],keep=False).sum()),zero_nearest=int((nn==0).sum()),median_nearest_in_source_units=np.median(nn),x_min=xy[:,0].min(),x_max=xy[:,0].max(),y_min=xy[:,1].min(),y_max=xy[:,1].max()))
    sel=b.patient_crossfit.to_numpy(dtype=bool); h=b.HLADR.to_numpy()
    q1,q3=np.quantile(h[sel],[.25,.75])
    upper=sel&(h>=q3)&(h>q1);lower=sel&(h<=q1)&(h<q3)
    assert min(upper.sum(),lower.sum())>=10
    d=cKDTree(xy[b.author_cell_type.isin(['Epi','CA9_Epi'])]).query(xy)[0]
    bins=np.searchsorted(np.quantile(d[sel],[1/3,2/3]),d,side='right')
    span=np.ptp(xy,axis=0)
    grid=np.minimum(3,np.floor(4*(xy-xy.min(axis=0))/np.where(span,span,1)).astype(int))
    loc=np.flatnonzero(upper|lower)
    strata=((grid[:,0]*4+grid[:,1])*3+bins)[loc]
    mark=upper[loc].astype(int);anchor=xy[loc]; uid=b.cell_row.to_numpy()[loc];t=b.totalT.to_numpy()[loc]
    graph=[set() for _ in loc]
    for i,nn in enumerate(neighbours(anchor,uid,4)):
        for j in nn:graph[i].add(j);graph[j].add(i)
    edges=np.array([(i,j) for i,a in enumerate(graph) for j in a if i<j])
    candidates=[];n_support=0
    for s in np.unique(strata):
        ind=np.flatnonzero(strata==s)
        hi=sum(mark[ind])
        if min(hi,len(ind)-hi)<3:continue
        n_support+=len(ind)
        nearest=[ind[k[0]] for k in neighbours(anchor[ind],uid[ind],1)]
        near=dict(zip(ind,nearest))
        for i,j in near.items():
            if near[j]==i and uid[i]<uid[j]:
                distance=((anchor[i]-anchor[j])**2).sum()
                candidates.append((distance,uid[i],uid[j],i,j))
    blocked=set();separate=[];swap=[]
    for _,_,_,i,j in sorted(candidates):
        if i in blocked or j in blocked:continue
        separate.append((i,j))
        blocked.update(graph[i]|graph[j]|{i,j})
        fi=graph[i]-{j};fj=graph[j]-{i}
        if mark[i]==mark[j] or len(fi)!=len(fj):continue
        if sum(mark[list(fi)])!=sum(mark[list(fj)]):continue
        high,low=(i,j) if mark[i] else (j,i)
        swap.append((high,low))
        observed.append(dict(patient=pid,region=reg,high_cell_row=uid[high],low_cell_row=uid[low],difference_pp=100*(t[high]-t[low])))
    original=joins(mark,edges)
    for trial in range(32):
        trial_marks=mark.copy()
        for i,j in swap:
            if rng.integers(2):trial_marks[i],trial_marks[j]=trial_marks[j],trial_marks[i]
        assert np.array_equal(joins(trial_marks,edges),original)
        assert np.array_equal(np.bincount(strata,weights=mark),np.bincount(strata,weights=trial_marks))
    diagnostics.append(dict(patient=pid,region=reg,anchors=len(loc),supported=n_support,geometry_candidates=len(candidates),separated_pairs=len(separate),swappable_pairs=len(swap),n_edges=len(edges),LL=original[0],LH=original[1],HH=original[2],verified_flips=32))
df=pd.DataFrame(diagnostics);df.to_csv(out/'results/spatial_exchange_support.csv',index=False)
pd.DataFrame(centroids).to_csv(out/'results/centroid_qc.csv',index=False)
pairs=pd.DataFrame(observed,columns=['patient','region','high_cell_row','low_cell_row','difference_pp'])
pairs.to_csv(out/'results/spatial_exchange_pairs.csv',index=False)
assert df.supported.sum()==9297 and df.anchors.sum()==11722 and len(allcells)==307382
n=pairs.patient.nunique()
est=lo=hi=p=np.nan
if n:
    r=pairs.groupby(['patient','region']).difference_pp.mean()
    pat=r.groupby(level='patient').mean().to_numpy()
    est=pat.mean()
    if n>=5:lo,hi=np.quantile(pat[np.random.default_rng(42).integers(n,size=(20000,n))].mean(axis=1),[.025,.975])
    if n>=10 and len(pairs)>=100:
        nr=pairs.groupby('patient').region.transform('nunique')
        npe=pairs.groupby(['patient','region']).region.transform('size')
        contributions=pairs.difference_pp.to_numpy()/(n*nr*npe).to_numpy()
        assert abs(contributions.sum()-est)<1e-10
        random=np.random.default_rng(42)
        perms=np.vstack([random.integers(2,size=(min(500,19999-i),len(pairs)))*2-1 for i in range(0,19999,500)])@contributions
        p=(1+(abs(perms)>=abs(est)-1e-12).sum())/20000
summary=dict(patients=n,all_patients=14,regions=pairs.region.nunique(),all_regions=21,swappable_pairs=len(pairs),common_support_cells=int(df.supported.sum()),estimate_pp=est,patient_boot_low=lo,patient_boot_high=hi,conditional_randomization_p=p,meets_frozen_test_support=bool(n>=10 and len(pairs)>=100))
pd.DataFrame([summary]).to_csv(out/'results/spatial_exchange_summary.csv',index=False)
print(summary)
