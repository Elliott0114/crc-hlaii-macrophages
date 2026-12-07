"""Calibrate the original coordinates from deposited CRC distances and compare fixed-k with a geometry-only fixed radius."""
from pathlib import Path
import json
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
out=Path(__file__).resolve().parents[1];proj=out.parents[2]
src=out/'public_sources';res=out/'results'
s=pd.read_csv(out/'work/source_cell_centres_complete.csv');s=s[s['sample'].eq('Colon')]
dist=pd.read_csv(src/'source_CRC_distance.csv');verify=[]
for reg,g in dist.groupby('region'):
    cells=s[s.region.eq(reg)]
    coords=cells.loc[cells.cell_type.isin(['Epi','CA9_Epi']),['x','y']]
    recovered=cKDTree(coords).query(g[['x','y']])[0]
    verify.append(dict(region=reg,n=len(g),max_error=float(np.max(np.abs(g.dist-recovered)))))
v=pd.DataFrame(verify);v.to_csv(res/'source_CRC_distance_replay.csv',index=False)
assert v.query('region==20').shape[0]==1 and v.max_error.max()<1e-8
code=(src/'source_distance_plot.R').read_text(encoding='utf-8')
assert code.count('CRC_dist$um_dist = sapply(CRC_dist$dist, function(x) x*0.37744)')==2
scale=.37744
d=pd.read_csv(proj/'results/refined/protein/spatial_cells.tsv.gz',sep='\t')
regions=[];pieces=[]
for (pid,reg),g in d.groupby(['patient_id','region']):
    xy=g[['x','y']].to_numpy();sel=g.patient_crossfit.to_numpy(bool);tree=cKDTree(xy)
    # k=21 has the same 20th non-self distance even for duplicated/equidistant coordinates.
    k20=tree.query(xy[sel],k=21)[0][:,-1]
    regions.append(dict(patient=pid,region=reg,cells=int(sel.sum()),median_20th_px=float(np.median(k20))))
    pieces.append((pid,reg,g,xy,sel,tree))
regions=pd.DataFrame(regions)
patientgeom=regions.groupby('patient').median_20th_px.mean();radius=float(patientgeom.median())
regions['median_20th_um']=regions.median_20th_px*scale;regions.to_csv(res/'physical_geometry_regions.csv',index=False)
patientgeom.rename('mean_region_median_px').to_frame().assign(mean_region_median_um=patientgeom*scale).to_csv(res/'physical_geometry_patients.csv')
rows=[];flow=[]
for pid,reg,g,xy,sel,tree in pieces:
    h=g.HLADR.to_numpy();lc,uc=np.quantile(h[sel],[.25,.75])
    high=sel&(h>=uc)&(h>lc);low=sel&(h<=lc)&(h<uc);idx=np.where(high|low)[0]
    t=g.author_cell_type.isin(['CD4T','CD8T','Treg']).to_numpy()
    cnt=tree.query_ball_point(xy[idx],radius,return_length=True)-1
    nc=cKDTree(xy[t]).query_ball_point(xy[idx],radius,return_length=True)-t[idx]
    assert np.all(cnt>=nc) and np.all(nc>=0)
    fixed=np.divide(nc,cnt,out=np.full(len(idx),np.nan),where=cnt>0)
    orig=g.totalT.to_numpy()[idx];marks=high[idx]
    span=np.ptp(xy,axis=0);loc=np.minimum(3,np.floor(4*(xy-xy.min(axis=0))/np.where(span,span,1)).astype(int))
    ep=g.author_cell_type.isin(['Epi','CA9_Epi']).to_numpy()
    de=cKDTree(xy[ep]).query(xy)[0];bins=np.searchsorted(np.quantile(de[sel],[1/3,2/3]),de,side='right');strata=((loc[:,0]*4+loc[:,1])*3+bins)[idx]
    for frame,st in [('all',np.zeros_like(strata)),('anatomical',strata)]:
        good=np.isfinite(fixed);groups=[];weights=[];numeric=[];counts=[]
        for sid in np.unique(st):
            a=np.flatnonzero((st==sid)&good);hi=marks[a];n1=hi.sum();n0=len(a)-n1
            if min(n1,n0)<(10 if frame=='all' else 3):continue
            groups.append(a);weights.append(2*n1*n0/(n1+n0));counts.append((int(n1),int(n0)))
            numeric.append([100*(f[a[hi]].mean()-f[a[~hi]].mean()) for f in [orig,fixed]])
        if not groups:continue
        keep=np.concatenate(groups);mh=marks[keep];count=cnt[keep]
        vals=np.average(numeric,weights=weights,axis=0)
        raw=[100*(f[keep[mh]].mean()-f[keep[~mh]].mean()) for f in [orig,fixed]]
        rows.append(dict(patient=pid,region=reg,frame=frame,n_high=sum(x[0] for x in counts),n_low=sum(x[1] for x in counts),original20_raw=raw[0],radius_raw=raw[1],original20_adjusted=vals[0],radius_adjusted=vals[1]))
        flow.append(dict(patient=pid,region=reg,frame=frame,available_quartile_anchors=len(idx),no_neighbours=sum(cnt==0),included=len(keep),neighbours_q25=np.quantile(count,.25),neighbours_median=np.median(count),neighbours_q75=np.quantile(count,.75)))
rows=pd.DataFrame(rows);rows.to_csv(res/'physical_radius_regions.csv',index=False);pd.DataFrame(flow).to_csv(res/'physical_radius_support.csv',index=False)
sums=[]
for frame,g in rows.groupby('frame'):
    x=g.groupby('patient')[['original20_raw','radius_raw','original20_adjusted','radius_adjusted']].mean()
    x['radius_minus_original20_raw']=x.radius_raw-x.original20_raw;x['radius_minus_original20_adjusted']=x.radius_adjusted-x.original20_adjusted
    ix=np.random.default_rng(42).integers(len(x),size=(20000,len(x)))
    for term in x:
        arr=x[term].to_numpy();ci=np.quantile(arr[ix].mean(axis=1),[.025,.975])
        sums.append(dict(frame=frame,metric=term,patients=len(arr),regions=len(g),anchors=g[['n_high','n_low']].sum().sum(),effect_pp=arr.mean(),lo=ci[0],hi=ci[1]))
sf=pd.DataFrame(sums);sf.to_csv(res/'physical_radius_summary.csv',index=False)
ref=pd.read_csv(out.parent/'replay/stage2/codex_anatomy_regions.csv')
for frame,label in [('all','original'),('anatomical','grid_and_epi_tertile')]:
    test=rows.query('frame==@frame').merge(ref.query('method==@label'),on=['patient','region'],validate='one_to_one',suffixes=('','_archived'))
    assert len(test)==21
    common=(test.n_high==test.n_high_archived)&(test.n_low==test.n_low_archived)
    assert np.allclose(test.loc[common,'original20_adjusted'],test.loc[common,'conditioned_pp'])
    print(frame,'unchanged regions',int(common.sum()),'of',len(test))
stats=dict(verified_source_distances=len(dist),source_regions=len(v),displayed_region_distance_rows=int(v.loc[v.region==20,'n'].iloc[0]),max_pixel_error=float(v.max_error.max()),source_um_per_pixel=scale,fixed_radius_px=radius,fixed_radius_um=radius*scale,patient_20th_um_q25_q75=np.quantile(patientgeom*scale,[.25,.75]).tolist(),geometry_patients=len(patientgeom),geometry_regions=len(regions),geometry_anchors=int(regions.cells.sum()),tissue_edges='observed cells inside the imaged fields; no tissue mask correction')
(res/'physical_scale_and_radius.json').write_text(json.dumps(stats,indent=2)+'\n',encoding='utf-8');print(stats);print(sf.to_string(index=False))
