"""Check source centroids against the exact field, using predeclared native-pixel measurements."""
import argparse, json, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out=Path(__file__).resolve().parents[1];project=out.parents[2]
ap=argparse.ArgumentParser();ap.add_argument('stage',choices=['nuclear','proteins']);stage=ap.parse_args().stage
names=['FOLR2','HLADR','CD68']
table=pd.read_csv(project/'results/refined/protein/spatial_cells.tsv.gz',sep='\t',usecols=['region','x','y',*names])
cells=table.loc[table.region.eq('reg020')].reset_index(drop=True)
assert len(cells)==14856 and not cells.duplicated(['x','y']).any()
for k in ('x','y'):assert (cells[k]==cells[k].astype(int)).all()
x=cells.x.to_numpy(int);y=cells.y.to_numpy(int)
nuc=np.load(out/'work/reg020_Hoechst1_native.npy',mmap_mode='r',allow_pickle=False);height,width=nuc.shape
def offsets(a,b):
    return [(dy,dx) for dy in range(-b,b+1) for dx in range(-b,b+1) if a*a<=dx*dx+dy*dy<=b*b]
def signal(im,xx,yy,delta):
    z=np.zeros(len(xx),dtype=np.float64)
    for dy,dx in delta:z+=im[yy+dy,xx+dx]
    return z/len(delta)
def mask(xx,yy,pad):
    return (xx>=pad)&(xx<width-pad)&(yy>=pad)&(yy<height-pad)
contrasts=[];windows=[];protein=[];channels={}
if stage=='proteins':
    path=out/'work/reg020_verified.tif'
    sf=json.loads((out/'results/reg020_verified_member.json').read_text(encoding='utf-8'))
    assert sf['verified'] and sf['raw_TIFF_bytes']==path.stat().st_size
    order=(out/'public_sources/reg020_channelnames.txt').read_text(encoding='utf-8').splitlines()
    im=Image.open(path);assert len(order)==76 and im.n_frames==76
    metadata={}
    for name in ['Hoechst1',*names]:
        plane=order.index(name);im.seek(plane);t=im.tag_v2
        assert im.size==(width,height) and t.get(259,1)==1 and len(t[273])==1 and len(t[279])==1 and t[279][0]==width*height*2
        assert t[258] in [(16,),16] and im.mode=='I;16B'
        stack=np.memmap(path,dtype='>u2',mode='r',shape=(height,width),offset=t[273][0])
        if name=='Hoechst1':assert np.array_equal(nuc,stack)
        else:channels[name]=stack
        metadata[name]=dict(plane_one_based=plane+1,width=width,height=height,offset=t[273][0],bytes=t[279][0],bits=16,physical_tags={str(k):str(t.get(k)) for k in (282,283,296)},orientation=str(t.get(274)))
    (out/'results/reg020_native_channel_metadata.json').write_text(json.dumps(metadata,indent=2)+'\n',encoding='utf-8')
inner=offsets(0,2);outer=offsets(8,12);disc=offsets(0,5)
for origin in (0,1):
    for axis in ['source_xy','mirror_x','mirror_y','mirror_xy']:
        xx=x-origin;yy=y-origin
        if axis in ('mirror_x','mirror_xy'):xx=width-1-xx
        if axis in ('mirror_y','mirror_xy'):yy=height-1-yy
        for frame in ['all_interior','common_shift_interior']:
            keep=mask(xx,yy,12 if frame=='all_interior' else 60)
            for dx,dy in ([(0,0)] if frame=='all_interior' else [(0,0),(48,0),(-48,0),(0,48),(0,-48)]):
                xc=xx[keep]+dx;yc=yy[keep]+dy
                meta=dict(origin=origin,axis=axis,frame=frame,shift_x=dx,shift_y=dy,n=len(xc))
                if stage=='nuclear':
                    inside=signal(nuc,xc,yc,inner);ring=signal(nuc,xc,yc,outer)
                    diff=inside-ring
                    contrasts.append({**meta,'in_bounds_full':int(mask(xx,yy,0).sum()),'median_centre':np.median(inside),'median_annulus':np.median(ring),'median_difference':np.median(diff),'fraction_positive':np.mean(diff>0)})
                    if frame=='all_interior':
                        for j in range(4):
                            for i in range(4):
                                tile=(4*xc//width==i)&(4*yc//height==j)
                                if tile.any():windows.append({**meta,'col':i,'row':j,'n':int(tile.sum()),'median_difference':np.median(diff[tile]),'fraction_positive':np.mean(diff[tile]>0)})
                else:
                    for name in names:
                        img=signal(channels[name],xc,yc,disc)
                        protein.append({**meta,'marker':name,'spearman':spearmanr(img,cells.loc[keep,name]).statistic})
if stage=='nuclear':
    pd.DataFrame(contrasts).to_csv(out/'results/reg020_nuclear_conventions.csv',index=False)
    pd.DataFrame(windows).to_csv(out/'results/reg020_nuclear_windows.csv',index=False)
else:pd.DataFrame(protein).to_csv(out/'results/reg020_protein_conventions.csv',index=False)

# Crop selection is based only on cell counts in the specified 8 by 6 grid.
tiles=[]
for j in range(6):
    for i in range(8):
        x0=(i*width+7)//8;x1=((i+1)*width+7)//8;y0=(j*height+5)//6;y1=((j+1)*height+5)//6
        take=(x>=x0)&(x<x1)&(y>=y0)&(y<y1)
        tiles.append((int(take.sum()),j,i,x0,x1,y0,y1))
ordered=sorted(t for t in tiles if t[0])
chosen=[ordered[-1],ordered[(len(ordered)-1)//2]]
npd=pd.DataFrame(chosen,columns=['cells','row','col','x0','x1','y0','y1'])
npd.insert(0,'crop',['most populated','median populated']);npd.to_csv(out/'results/reg020_selected_crops.csv',index=False)
plt.rcParams.update({'font.family':'Arial','font.size':9,'pdf.fonttype':42})
def gray(im):return np.percentile(im[::8,::8],[2,99.3])
def stretch(im,lim):return np.clip((np.asarray(im,dtype=float)-lim[0])/max(1,lim[1]-lim[0]),0,1)
ncols=2 if stage=='nuclear' else 3
fig,axes=plt.subplots(2,ncols,figsize=(3.4*ncols,6.6),layout='constrained')
nlim=gray(nuc);limits={k:gray(a) for k,a in channels.items()}
for r,((count,j,i,x0,x1,y0,y1),desc) in enumerate(zip(chosen,['Most populated window','Median populated window'])):
    cut=np.s_[y0:y1,x0:x1];sub=nuc[cut];take=(x>=x0)&(x<x1)&(y>=y0)&(y<y1)
    for cc in range(ncols):
        ax=axes[r,cc]
        if cc<2:ax.imshow(sub,cmap='gray',vmin=nlim[0],vmax=nlim[1],interpolation='nearest')
        else:
            # Muted three-channel overlay, same source-pixel area and channel limits across windows.
            rgb=np.stack([stretch(channels['FOLR2'][cut],limits['FOLR2']),stretch(channels['HLADR'][cut],limits['HLADR']),stretch(channels['CD68'][cut],limits['CD68'])],axis=2)
            ax.imshow(rgb,interpolation='nearest')
        if cc==1:ax.scatter(x[take]-x0,y[take]-y0,s=4,facecolors='none',edgecolors='#00ffff',linewidths=.4)
        if r==0:ax.set_title(['Hoechst','Hoechst and deposited centroids','FOLR2 / HLA-DR / CD68 (R/G/B)'][cc])
        if cc==0:ax.set_ylabel(f'{desc}\n{count:,} centroids')
        ax.set_xticks([]);ax.set_yticks([])
fig.suptitle('Displayed colorectal field · native fluorescence',fontsize=13)
fig.savefig(out/'author'/('Reg020_'+stage+'_centroid_check.pdf'),dpi=200);plt.close(fig)
print(stage,'checked',len(cells),'centroids')
