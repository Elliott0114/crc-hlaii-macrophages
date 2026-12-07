"""Hold-out coordinate and intensity checks on the image-only instance labels."""
from pathlib import Path
import json,numpy as np,pandas as pd
from scipy import ndimage as nd
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import min_weight_full_bipartite_matching
from scipy.stats import spearmanr
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.collections import LineCollection
base=Path(__file__).resolve().parents[1]; prior=base.parent/'additional_checks'
proj=base.parents[2];res=base/'results';work=base/'work'
markers=['FOLR2','HLADR','CD68']
a=pd.read_csv(proj/'results/refined/protein/spatial_cells.tsv.gz',sep='\t',usecols=['region','x','y',*markers])
a=a.query("region=='reg020'").reset_index(drop=True);xy=a[['x','y']].to_numpy(int)
assert len(a)==14856 and not a.duplicated(['x','y']).any()
z=np.load(res/'reg020_reconstructed_labels.npz'); nuc=z['nuclear'];grown=z['territory'];height,width=nuc.shape
ids=np.arange(1,1+int(nuc.max()))
centers=np.array(nd.center_of_mass(np.ones(nuc.shape,dtype=np.uint8),nuc,ids))[:,::-1]
assert np.isfinite(centers).all()
def assign(xy,r):
    candidate=cKDTree(xy).sparse_distance_matrix(cKDTree(centers),r,output_type='coo_matrix')
    size=len(xy);ix=np.arange(size)
    cost=coo_matrix((np.r_[candidate.data+1,np.full(size,(r+2)*(size+1))],
                     (np.r_[candidate.row,ix],np.r_[candidate.col,len(ids)+ix])),shape=(size,len(ids)+size)).tocsr()
    si,di=min_weight_full_bipartite_matching(cost);keep=di<len(ids)
    si=si[keep];di=di[keep];d=np.linalg.norm(xy[si]-centers[di],axis=1)
    assert len(set(di))==len(di) and (d<=r+1e-7).all()
    return si,di,d
rows=[];protein=[];occupancy=[]
meta=json.loads((prior/'results/reg020_native_channel_metadata.json').read_text(encoding='utf-8'))
for convention in [0,1]:
    pos=xy-convention
    for r in [3,5,8]:
        si,di,d=assign(pos,r)
        rows.append(dict(origin=convention,radius_px=r,deposited=len(a),detected=len(ids),matched=len(si),unmatched_deposited=len(a)-len(si),unmatched_reconstructed=len(ids)-len(si),fraction_of_deposited=len(si)/len(a),fraction_of_reconstructed=len(si)/len(ids),median_distance_px=np.median(d)))
        if convention!=0 or r!=5:continue
        links=pd.DataFrame(dict(deposited_row=si+1,x=xy[si,0],y=xy[si,1],new_nucleus_id=ids[di],distance_px=d))
        links.to_csv(work/'reg020_local_matches.csv.gz',index=False)
        for marker in markers:
            raw=np.memmap(prior/'work/reg020_verified.tif',dtype='>u2',shape=(height,width),mode='r',offset=meta[marker]['offset'])
            av=nd.mean(raw,grown,ids)
            rho=spearmanr(av[di],a.iloc[si][marker]).statistic
            protein.append(dict(marker=marker,n_matched=len(si),rho_source_intensity_vs_reconstructed_mean=rho))
    valid=(pos[:,0]>=0)&(pos[:,0]<width)&(pos[:,1]>=0)&(pos[:,1]<height)
    for name,mask in [('nucleus',nuc),('grown_territory',grown)]:
        val=mask[pos[valid,1],pos[valid,0]];tot=np.bincount(val,minlength=len(ids)+1)[1:]
        occupancy.append(dict(origin=convention,region_kind=name,centres_total=len(pos),out_of_field=int((~valid).sum()),centres_in_any_label=int((val>0).sum()),labels_zero_centres=int((tot==0).sum()),labels_one_centre=int((tot==1).sum()),labels_multiple_centres=int((tot>1).sum())))
pd.DataFrame(rows).to_csv(res/'reg020_match_summary.csv',index=False)
pd.DataFrame(protein).to_csv(res/'reg020_intensity_ranks.csv',index=False)
pd.DataFrame(occupancy).to_csv(res/'reg020_occupancy.csv',index=False)
img=np.load(prior/'work/reg020_Hoechst1_native.npy',mmap_mode='r')
crops=pd.read_csv(prior/'results/reg020_selected_crops.csv')
plt.rcParams.update({'font.family':'Arial','pdf.fonttype':42,'font.size':9})
fig,ax=plt.subplots(2,2,figsize=(6.5,6.15),layout='constrained')
for i,rec in enumerate(crops.itertuples()):
    xc=(rec.x0+rec.x1)//2;yc=(rec.y0+rec.y1)//2;x0,x1,y0,y1=xc-90,xc+90,yc-90,yc+90
    roi=np.s_[y0:y1,x0:x1];segment=grown[roi]
    borders=(segment>0)&((segment!=np.roll(segment,1,0))|(segment!=np.roll(segment,-1,0))|(segment!=np.roll(segment,1,1))|(segment!=np.roll(segment,-1,1)))
    borders[[0,-1],:]=False;borders[:,[0,-1]]=False
    coords=xy[(xy[:,0]>=x0)&(xy[:,0]<x1)&(xy[:,1]>=y0)&(xy[:,1]<y1)]-[x0,y0]
    for j in range(2):
        q=ax[i,j]; q.imshow(np.sqrt(img[roi].astype(float)),cmap='gray',vmin=0,vmax=np.sqrt(np.percentile(img[::4,::4],99.5)),interpolation='nearest')
        if j==1:
            rgba=np.zeros((*borders.shape,4));rgba[:,:,:3]=[0.17,0.84,0.9];rgba[:,:,3]=borders*.9
            q.imshow(rgba,interpolation='nearest');q.scatter(coords[:,0],coords[:,1],s=7,facecolors='none',edgecolors='#ffce62',linewidths=.8)
        q.plot([8,8+10/.37744],[170,170],lw=2,color='white');q.text(8,164,'10 µm',color='white',fontsize=8)
        q.set_xticks([]);q.set_yticks([]);q.set_xlim(-.5,179.5);q.set_ylim(179.5,-.5)
    ax[i,0].set_ylabel(('High-density' if i==0 else 'Median-density')+' window')
ax[0,0].set_title('Hoechst fluorescence');ax[0,1].set_title('New boundaries and published centres')
fig.legend(handles=[Line2D([0],[0],color='#168996',linewidth=1.4,label='New nucleus-derived territory'),
                    Line2D([0],[0],color='#9a6800',marker='o',linestyle='',markerfacecolor='none',label='Published cell centre')],
           loc='outside lower center',ncol=2,frameon=False)
fig.savefig(base/'author/Reg020_new_boundaries_author_inspection.pdf',dpi=230);plt.close(fig)
# Show the deposited centres and new territories in the reconstruction using vector geometry alone.
fig,axes=plt.subplots(1,2,figsize=(5.5,2.25))
fig.subplots_adjust(left=.045,right=.955,bottom=.10,top=.87,wspace=.11)
for ax,rec,title in zip(axes,crops.itertuples(),['High-density window','Median-density window']):
    xc=(rec.x0+rec.x1)//2;yc=(rec.y0+rec.y1)//2
    x0=xc-90;y0=yc-90
    labels=grown[y0:y0+180,x0:x0+180]
    hy,hx=np.nonzero(labels[:-1,:]!=labels[1:,:])
    vy,vx=np.nonzero(labels[:,:-1]!=labels[:,1:])
    horizontal=np.stack((np.c_[hx-.5,hy+.5],np.c_[hx+.5,hy+.5]),axis=1)
    vertical=np.stack((np.c_[vx+.5,vy-.5],np.c_[vx+.5,vy+.5]),axis=1)
    ax.add_collection(LineCollection(np.concatenate([horizontal,vertical]),colors='#167076',linewidths=.55))
    centers_in_window=xy[(xy[:,0]>=x0)&(xy[:,0]<x0+180)&(xy[:,1]>=y0)&(xy[:,1]<y0+180)]-[x0,y0]
    ax.scatter(*centers_in_window.T,s=6,marker='o',c='#59351F',edgecolors='none')
    ax.plot([6,6+10/.37744],[171,171],color='#1C2424',lw=1.6)
    ax.text(6,165,'10 µm',fontsize=8,color='#1C2424',bbox=dict(facecolor='white',edgecolor='none',pad=.3))
    ax.set(xlim=(-.5,179.5),ylim=(179.5,-.5),aspect='equal',xticks=[],yticks=[])
    for spine in ax.spines.values():spine.set(edgecolor='#B3BEC0',linewidth=.5)
    ax.set_title(title,fontsize=9,fontweight='normal',pad=4)
fig.savefig(base/'author/Reg020_reconstructed_territories.pdf')
fig.savefig(work/'reg020_geometry.png',dpi=350)
plt.close(fig)
print(pd.DataFrame(rows).round(4).to_string(index=False),pd.DataFrame(protein).round(4).to_string(index=False),pd.DataFrame(occupancy).to_string(index=False),sep='\n')
