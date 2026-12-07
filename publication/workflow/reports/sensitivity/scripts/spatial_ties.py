"""Bound the effect of equally distant neighbours on the two fixed anatomical contrasts."""
from paths import *
from scipy.spatial import cKDTree
def tally(xy,T,ix):
    tree=cKDTree(xy);ds,ids=tree.query(xy[ix],k=32)
    vals=[];ties=0
    for n,(j,dist,idx) in enumerate(zip(ix,ds,ids)):
        dist=dist[idx!=j];idx=idx[idx!=j];radius=dist[19];eps=1e-11*max(1,radius)
        near=idx[dist<radius-eps];edge=idx[np.abs(dist-radius)<=eps]
        if dist[-1]<=radius+eps:
            allidx=np.array(tree.query_ball_point(xy[j],radius+eps));allidx=allidx[allidx!=j]
            dt=np.linalg.norm(xy[allidx]-xy[j],axis=1);near=allidx[dt<radius-eps];edge=allidx[np.abs(dt-radius)<=eps]
        slots=20-len(near);assert 0<slots<=len(edge)
        nt=T[near].sum();yes=T[edge].sum();no=len(edge)-yes
        vals.append([(nt+max(0,slots-no))/20,(nt+T[np.sort(edge)[:slots]].sum())/20,(nt+min(slots,yes))/20])
        ties+=int(len(edge)>slots)
    return np.array(vals),ties
def evaluate(kind):
    if kind=='Matusiak':
        d=read(STAGE/'stage3/original_spatial.tsv.gz',usecols=['patient_id','region','x','y','HLADR','patient_crossfit','author_cell_type']).rename(columns={'patient_id':'patient','region':'core','HLADR':'hla','author_cell_type':'cell'})
        tnames={'CD4T','CD8T','Treg'}
    else:
        rename={'CellID':'id','patients':'patient','File Name':'core','ClusterName':'cell','HLA-DR - MHC-II:Cyc_5_ch_2':'hla','CD163 - macrophages:Cyc_17_ch_3':'CD163','CD68 - macrophages:Cyc_18_ch_4':'CD68','CD3 - T cells:Cyc_16_ch_4':'CD3','Cytokeratin - epithelia:Cyc_10_ch_2':'ck','X:X':'x','Y:Y':'y'}
        d=read(STAGE/'schurch/bern.csv',usecols=list(rename)).rename(columns=rename).sort_values('id')
        d=d[d.cell.ne('dirt') & np.isfinite(d[['x','y','hla','CD163','CD68','CD3','ck']]).all(1)]
        tnames={'CD8+ T cells','CD4+ T cells CD45RO+','Tregs','CD4+ T cells','CD3+ T cells','CD4+ T cells GATA3+'}
    out=[]
    for (p,core),g in d.groupby(['patient','core']):
        xy=g[['x','y']].to_numpy();T=g.cell.isin(tnames).to_numpy()
        if kind=='Matusiak':
            gate=g.patient_crossfit.to_numpy();epi=g.cell.isin(['Epi','CA9_Epi']).to_numpy()
        else:
            ranks=g[['CD163','CD68','ck','CD3']].rank()/(len(g)+1);gate=((ranks[['CD163','CD68']].max(axis=1)>=.8)&(ranks.ck<.5)&(ranks.CD3<.75)).to_numpy()
            if gate.sum()<50:continue
            epi=g.cell.eq('tumor cells').to_numpy()
        if not epi.any():continue
        hla=g.hla.to_numpy();lo,hi=np.quantile(hla[gate],[.25,.75]);high=hla>=hi;low=hla<=lo;ix=np.flatnonzero(gate & (high^low))
        if kind=='Schurch' and min(high[ix].sum(),low[ix].sum())<10:continue
        point=cKDTree(xy[epi]).query(xy)[0]
        tertiles=np.quantile(point[gate] if kind=='Matusiak' else point,[1/3,2/3])
        uv=np.minimum(3,np.floor(4*(xy-xy.min(0))/np.ptp(xy,axis=0)).astype(int));st=(uv[:,0]*4+uv[:,1])*3+np.searchsorted(tertiles,point,'right')
        keep=pd.Series(st[ix]).groupby(st[ix]).transform('size').to_numpy()>=6;ix=ix[keep]
        if len(ix)==0:continue
        values,ties=tally(xy,T,ix);weights=[];effects=[]
        for label in np.unique(st[ix]):
            a=(st[ix]==label)&high[ix];b=(st[ix]==label)&low[ix];na,nb=a.sum(),b.sum()
            if min(na,nb)<3:continue
            weights.append(2*na*nb/(na+nb));effects.append(values[a].mean(0)-values[b].mean(0)[::-1])
        if weights:
            z=100*np.average(effects,axis=0,weights=weights);out.append(dict(source=kind,patient=p,field=core,candidates=len(ix),tied_candidates=ties,minimum=z[0],stable_order=z[1],maximum=z[2]))
    return out
if __name__=='__main__':
    d=pd.DataFrame(evaluate('Matusiak')+evaluate('Schurch'));write(d,'results/spatial_cutoff_tie_fields.csv')
    out=d.groupby(['source','patient'])[['minimum','stable_order','maximum']].mean().groupby('source').mean().reset_index()
    for f in ['candidates','tied_candidates']:out[f]=out.source.map(d.groupby('source')[f].sum())
    write(out,'results/spatial_cutoff_tie_bounds.csv');print(out.to_string(index=False))
