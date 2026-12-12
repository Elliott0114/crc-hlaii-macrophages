"""Rebuild the quantitative figures from the distributed numerical tables.
See plots/README.md for the input key, archived panel labels and data provenance.
"""
import argparse, csv, json, math, sys, warnings
from io import BytesIO
from PIL import Image
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Polygon
from matplotlib.ticker import FuncFormatter
from matplotlib.text import Text
parser=argparse.ArgumentParser()
parser.add_argument('--data',type=Path,default=Path(__file__).resolve().parent.parent/'figures')
parser.add_argument('--out',type=Path,default=Path('display_output'))
figures = ['1','2','3','4','5','6','S1','S2','S3','S4','S5','S6','S7','S8']
parser.add_argument('--select',nargs='+',choices=figures,default=figures)
parser.add_argument('--dpi',type=int,default=600)
parser.add_argument('--preview',action='store_true')
args=parser.parse_args()
data = {'studies': []}
if set(args.select) - {'3', 'S1', 'S4'}:
 data = json.loads((args.data/'display_data.json').read_text())
def val(k):return data['values'][str(k)]
def seq(i,n):return list(range(i,i+n))
dest=args.out;dest.mkdir(parents=True,exist_ok=True)
ink='#1C3443';mut='#4C6472';line='#B5C5CC';faint='#EFF4F6'
teal='#007E80';rust='#B14A28';blue='#335D9A';ochre='#95610F';grey='#526D7F'
mpl.rcParams.update({'pdf.compression':9,'font.family':'DejaVu Sans','font.size':7.25,'axes.linewidth':.55,'axes.edgecolor':mut,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'xtick.major.size':2.0,'ytick.major.size':2.0,'xtick.major.width':.5,'ytick.major.width':.5,'pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'xtick.labelsize':6.9,'ytick.labelsize':7.0,'axes.unicode_minus':True,'savefig.facecolor':'white','axes.labelsize':7.3})
def new(name,h):
 global F,W,H,fig_id,ts,limits
 W=170;H=h;fig_id=str(name);ts=[];limits=[]
 F=plt.figure(figsize=(W/25.4,H/25.4),dpi=144)
def txt(x,y,s,sz=7.35,c=ink,b=False,ha='left',**kw):
 tt=F.text(x/W,1-y/H,str(s),fontsize=sz,ha=ha,va='center',weight='bold' if b else 'normal',color=c,**kw);ts.append(tt);return tt
def rule(x,y,dx,c=line,lw=.55):
 F.add_artist(Line2D([x/W,(x+dx)/W],[1-y/H]*2,lw=lw,c=c,transform=F.transFigure,zorder=0))
def rect(x,y,w,h,col,edge='none'):
 F.add_artist(Rectangle((x/W,1-(y+h)/H),w/W,h/H,fc=col,ec=edge,lw=.5,transform=F.transFigure,zorder=-1))
def symbol(x,y,mark,col,opened=False,size=4.2):
 F.add_artist(Line2D([x/W],[1-y/H],marker=mark,ms=size,mfc='white' if opened else col,markeredgewidth=.8,mec=col,ls='none',transform=F.transFigure))
def key(x,y,label,col=blue,m='o',op=False,sz=7.15):
 symbol(x,y,m,col,op,3.7);txt(x+2.65,y,label,sz)
def header(x,y,ID,s,sz=8.55):
 txt(x,y,ID,10.4,ink,True);txt(x+6.4,y,s,sz,ink,True)
def ax(x,y,w,h):return F.add_axes((x/W,1-(y+h)/H,w/W,h/H))
def clean(x):
 return ('%g'%(0 if abs(x)<1e-7 else round(x,5))).replace('-','−')
def signed(z,d=3,plus=False):
 return (('%+.*f' if plus else '%.*f')%(d,z)).replace('-','−')
def CI(v,d=3,plus=False):
 a,b,c=v;return f'{signed(a,d,plus)}  [{signed(b,d)}, {signed(c,d)}]'
def grid(x,y,w,h,labels,xlim,ticks,xlabel='Partial correlation',fs=7.2,band=False):
 a=ax(x,y,w,h)
 a.set(xlim=xlim,ylim=(len(labels)-.5,-.5),xticks=ticks,yticks=range(len(labels)))
 a.set_yticklabels(labels,fontsize=fs);a.xaxis.set_major_formatter(FuncFormatter(lambda xx,pos:clean(xx)))
 a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0,pad=3);a.tick_params(axis='x',pad=1.8)
 if band:
  for i in range(0,len(labels),2):a.axhspan(i-.49,i+.49,fc='#F3F6F8',ec='none',zorder=-1)
 if xlim[0]<0<xlim[1]:a.axvline(0,c='#8BA0AC',lw=.65,ls=(0,(2,2)),zorder=0)
 if xlabel:a.set_xlabel(xlabel,labelpad=2.0)
 return a
def point(a,yy,v,c=teal,m='o',op=False,sz=3.85):
 mid,lo,hi=v
 if lo<a.get_xlim()[0] or hi>a.get_xlim()[1]:limits.append((fig_id,round(lo,3),round(hi,3),a.get_xlim()))
 a.plot([lo,hi],[yy,yy],lw=1.05,c=c,solid_capstyle='round',zorder=2)
 a.plot(mid,yy,marker=m,ms=sz,mec=c,mfc='white' if op else c,mew=.86,ls='none',zorder=3)
def series(a,ids,col=teal,mark='o',op=False,dy=0,mul=1):
 for i,k in enumerate(ids):
  if k is not None:point(a,i+dy,np.array(val(k))*mul,col[i]if isinstance(col,list)else col,mark,op)
def find_fonts():
 for face in ('Arial','Liberation Sans','DejaVu Sans'):
  try:
   files=[str(fm.findfont(fm.FontProperties(family=face,weight=w),fallback_to_default=False))
          for w in ('normal','bold')]
  except ValueError:
   continue
  if face!='Arial':
   warnings.warn(f'Arial unavailable. Using {face}. Glyph widths and line breaks may differ.')
  return face,files
 raise RuntimeError('No suitable plotting font found')

family,fonts=find_fonts()

def set_type(t,k,f):
 value=t.get_text().strip()
 size=t.get_fontsize()
 bold=t.get_weight() in ('bold',700)
 newsize=8
 if bold and size>10 and len(value)==1 and value in 'ABCDEFG':
  newsize=11
 elif k=='1' and t in f.texts and (1-t.get_position()[1])*H<110 and value!='Study design and cohort selection':
  newsize=8.5 if size==7.65 else 7.35 if size in (6.70,6.65) else size
 elif (k=='3' and size==8.5) or (k!='3' and bold and size>=7.7):
  newsize=8.5
  bold=False
 if k=='S8' and t in f.axes[0].texts:newsize=7.2
 if k=='S8' and t.get_rotation()!=0:newsize=7.55
 if k=='S2' and t in f.axes[1].texts:newsize=7.5
 if k=='S3' and '\n' in value:newsize=7.45
 if k=='S6' and value in ('Six chains, all (20)','Adjusted (20)','≥20 cells (16)','SPP1, all (20)'):newsize=7.55
 if k=='6' and value in ('All myeloid (20)','MMR / regimen (20)','dMMR monotherapy (14)','Myeloid ≥20 (16)','Mono./mac. (20)','Mono./mac. ≥20 (10)'):newsize=7.65
 # Compensate for scaling of the standalone plots in the typeset supplement.
 if k in ('S1','S4'):newsize=size/.94846
 elif k.startswith('S'):newsize/=1.06928
 # DejaVu Sans has wider glyphs than the two metrically compatible faces.
 if family=='DejaVu Sans' and len(value)>4:newsize*=.88
 t.set_fontproperties(fm.FontProperties(family=family,fname=fonts[int(bold)],
                                        weight='bold' if bold else 'normal',size=newsize))

def export(f,k):
 f.set_dpi(288)
 f.canvas.draw()
 for t in f.findobj(Text):
  if t.get_visible() and t.get_text().strip():set_type(t,k,f)
 f.canvas.draw()
 renderer=f.canvas.get_renderer()
 outside=[]
 for t in f.findobj(Text):
  if not t.get_visible() or not t.get_text().strip():continue
  b=t.get_window_extent(renderer)
  if min(b.x0,b.y0)<-1 or b.x1>f.bbox.x1+1 or b.y1>f.bbox.y1+1:outside.append(t.get_text())
 if outside:warnings.warn(f'Figure {k}: labels outside plotting area {outside}')
 if args.preview:
  f.savefig(dest/f'fig{k}.png',dpi=146)
 else:
  f.savefig(dest/f'Figure_{k}.pdf',dpi=args.dpi,metadata={'Creator':None,'CreationDate':None,'Producer':None})
  if not k.startswith('S'):
   with BytesIO() as buf:
    f.savefig(buf,format='tiff',dpi=args.dpi)
    buf.seek(0)
    with Image.open(buf) as im:
     im.convert('RGB').save(dest/f'{int(k)+2:02d}_Figure_{k}.tiff',dpi=(args.dpi,args.dpi),compression='tiff_lzw')
 plt.close(f)
 print('Figure',k,family,flush=True)

def finish():
 if limits:raise ValueError(f'Clipped confidence intervals: {limits}')
 export(F,fig_id)

S=data['studies'];studynames=['Huang','Joanito','Liu','Innsbruck','Pelka','Qi','Qian','Uhlitz','Zheng']
assert all(a.casefold() in b[0].casefold()for a,b in zip(studynames,S))
studylabels=[f'{k} ({v[1]})'for k,v in zip(studynames,S)]
delta=660*25.4/600
def figure1_estimates():
 header(1,90+delta,'B','Tumour–normal SPP1 detection',8.15);header(87,90+delta,'C','Depth comparison in 73 pairs',8.15)
 for x,l,ids in [(25,['Discovery (22)','Atlas (77)'],[2,3]),(112,['Observed','1,500 UMIs'],[4,5])]:
  a=grid(x,95+delta,55,17,l,(-3,50),[0,10,20,30,40,50],'Difference (percentage points)',7.05);series(a,ids,[teal,blue],'D',mul=100)
 header(1,129+delta,'D','HLA-II expression within tumour macrophages')
 key(105,129+delta,'SPP1 (51)',rust);key(137,129+delta,'CXCL9 (50)',blue,'s')
 a=grid(32,134+delta,133,25,['Six-gene HLA-II','DR','DP','DQ'],(-.47,.26),np.arange(-.4,.26,.1),band=True)
 series(a,[6,8,10,12],rust,dy=-.12);series(a,[7,9,11,13],blue,'s',dy=.12)
def divider(x0,y0,x1,y1,col='#B7C8CF',lw=.52,z=1,style='-'):
 l=Line2D([x0/W,x1/W],[1-y0/H,1-y1/H],lw=lw,c=col,ls=style,solid_capstyle='butt',transform=F.transFigure,zorder=z)
 F.add_artist(l);return l
def arr(x0,y0,x1,y1,c='#587383',lw=.83,size=1.45):
 dx=x1-x0;dy=y1-y0;nn=math.hypot(dx,dy);dx/=nn;dy/=nn
 tip=(x1,y1);base=(x1-dx*size,y1-dy*size)
 a=(base[0]+dy*.52*size,base[1]-dx*.52*size);b=(base[0]-dy*.52*size,base[1]+dx*.52*size)
 divider(x0,y0,base[0]+dx*.18,base[1]+dy*.18,c,lw,2)
 F.add_artist(Polygon([(x/W,1-y/H)for x,y in (tip,a,b)],closed=True,lw=0,fc=c,transform=F.transFigure,zorder=2))
def label(x,y,s,sz=7.0,c=ink,em=False,**kwargs):
 return txt(x,y,s,sz,c,em,'center',**kwargs)
def cohort_flow():
 # Each row is (cells, patients, studies) from cohort_flow_verified.csv.
 initial,mac,depth,paired,tumour=data['flow']
 atlas=initial[1]
 ext=data['external']
 # Only the paired Atlas cohort is expanded below the vignettes.
 header(1,4.1,'A','Study design and cohort selection')
 GL='#C2CED2';quiet='#526976';mint='#125D60';slate='#365976'
 cx=[22,64,106,148]
 heads=['Paired tissues','Additional RNA cohorts','Proteins and T cells','Treatment response']
 for x,s,tone in zip(cx,heads,['#126D70','#126D70','#365D86','#964729']):label(x,11.65,s,7.65,tone,True)
 for x in (43,85,127):divider(x,9.3,x,49.4,'#D3DDDF',.45)
 # Place the four intact illustrations and their original legends at native 600 dpi.
 with Image.open(Path(__file__).with_name('figure1_symbols.png')) as im:
  pixels=np.asarray(im)
 px=25.4/600
 u=0
 for w,h,centre,top in [(868,404,22,19.84),(654,404,64,16.69),(760,417,106,16.4),(779,455,148,18.8)]:
  area=pixels[:h,u:u+w]
  u+=w
  left=round(centre/px-w/2)*px;top=round(top/px)*px
  a=F.add_axes([left/W,1-(top+h*px)/H,w*px/W,h*px/H])
  a.set_axis_off();a.imshow(area,interpolation='none',origin='upper',aspect='auto',resample=False)

 label(64,35.62,'Other Atlas studies: 14 patients',6.65,quiet)
 label(106,35.62,'Adjusted CODEX comparisons',6.70,quiet)
 for x,s,t in zip(cx,
     ['Discovery: 22 pairs, 3 studies',ext['GSE294300'],'14 patients, 21 regions','GSE236581: 20 pairs'],
     ['',ext['GSE302903'],'Invasive front: 34/35 patients','PICC: 8 pairs, 13 post-treatment']):
  label(x,42.5,s,6.7,ink)
  if x != 22:label(x,47.0,t,6.7,ink)
 # The only incoming arrow starts in the CRC Atlas row, not at the other vignettes.
 label(22,47.35,f'CRC Atlas: {atlas} pairs',8.25,teal,True)
 divider(44.5,53.05,169,53.05,GL,.52)
 arr(22,50.05,22,55.25,c=teal,lw=.95,size=1.6)
 # One source, two branches. The right branch uses macrophages only.
 label(22,58.72,'Paired comparison (B)',8.35,teal,True)
 label(106,58.72,f'Macrophage selection ({mac[2]} studies)',8.45,teal,True)
 divider(45.7,58.72,79.5,58.72,'#89B4B3',.68)
 divider(132.5,58.72,166.3,58.72,'#89B4B3',.68)
 label(22,65.20,f'Myeloid cells ({initial[2]} studies)',8,ink)
 label(22,71.3,f'{atlas} pairs',9.30,ink,True)
 label(22,76.85,f'{initial[0]:,} cells',8,ink)
 for x,stage,n,cells in zip(cx[1:],['≥20 macrophages/tissue','≥1,500 UMIs per cell','≥20 per tissue after filtering'],[f'{e[1]} pairs' for e in (mac,depth,paired)],[f'{e[0]:,} cells' for e in (mac,depth,paired)]):
  label(x,65.2,stage,8.0,ink)
  label(x,71.3,n,9.3,ink,True)
  label(x,76.85,cells,8,ink)
 for x in [43,85,127]:arr(x-6.95,71.3,x+6.95,71.3,c='#51707D',lw=.84,size=1.66)
 for x in [43,85,127]:divider(x,71.46,x,81.55,'#9AADB6',.49)
 label(43,84.45,f'{atlas-mac[1]} pairs excluded',8,mut)
 label(85,84.45,f'{mac[0]-depth[0]:,} cells excluded',8,mut)
 label(127,84.45,f'{depth[1]-paired[1]} pairs ({depth[0]-paired[0]:,} cells) excluded',8,mut)
 arr(22,80.35,22,92.15,c=blue,lw=.9,size=1.56)
 arr(148,80.35,148,92.15,c=teal,lw=.9,size=1.56)
 rect(1,93.05,52,15.05,'#EFF4F8')
 rect(55,93.05,114,15.05,'#EDF5F4')
 label(27,97.63,'Myeloid depth comparison (C)',8,slate,True)
 label(27,103.43,'73 pairs from 9 studies',8,ink)
 label(112,97.63,f'Tumour macrophage analysis (D) · {tumour[1]} patients',8,mint,True)
 label(112,103.43,f'{tumour[0]:,} tumour macrophages analysed ({paired[0]-tumour[0]:,} from normal tissue excluded)',8,ink)
 divider(1,delta+84,169,delta+84,GL,.65)

def fig1():
 new(1,170+delta)
 cohort_flow()
 figure1_estimates()
 finish()

def fig2():
 new(2,197)
 header(1,4,'A','Two expression scores in the same 26,110 tumour macrophages')
 txt(1,11,'51 patients across nine studies',7.15,mut)
 key(69,11,'Inflammatory score',rust,'o');key(116,11,'FOLR2-related score',teal,'s')
 a=grid(36,16,128,30,['Base','Base + C1Q','Full model'],(-.45,.57),[-.4,-.2,0,.2,.4],'Partial correlation with six-gene HLA-II',band=True)
 series(a,[25,26,27],rust,'o',dy=-.16);series(a,[22,23,24],teal,'s',dy=.16)
 header(1,62,'B','Individual genes, base model',8.0)
 header(87,62,'C','Score and gene correlations with HLA-II',8.0)
 a=grid(23,73,57,36,['FOLR2','LYVE1 (49)','SELENOP','IL1B','S100A8','S100A9'],(-.53,.54),[-.4,-.2,0,.2,.4],'Partial correlation',7.05)
 series(a,seq(64,6),[teal]*3+[rust]*3)
 key(94,68,'Atlas (51)',ink);key(124,68,'Strict gate (50)',rust,'s',True)
 a=grid(109,73,56,36,['3-gene score','IL1B','S100A8','S100A9'],(-.43,.38),[-.4,-.2,0,.2],'Partial correlation',7.05)
 series(a,['score_original',*seq(70,3)],ink,'o',dy=-.13);series(a,['score_strict','IG61','IG73','IG79'],rust,'s',True,dy=.13)
 header(1,125,'D','Change in held-out R² after adding each score separately')
 txt(1,132,'Study (patients)',7.05,mut,True);key(50,132,'Inflammatory score',rust,'o');key(103,132,'FOLR2-related score',teal,'s')
 a=grid(32,136,133,49,studylabels+['Mean (95% CI)'],(-.034,.080),[-.02,0,.02,.04,.06,.08],'Change in R² for within-patient HLA-II expression ranks',7.1,True)
 for j,row in enumerate(S):
  for delta,off,col,mk in zip(row[2:4],[-.13,.13],[rust,teal],['o','s']):
   a.plot(delta,j+off,mk,ms=3.75,color=col,mew=0)
 a.axhline(8.5,lw=.6,c=line)
 point(a,8.82,val('hold18'),rust,'D',False,3.7);point(a,9.19,val('hold16'),teal,'D',False,3.7)
 finish()

def fig3():
 from figure3 import PROGRAMS, ENDPOINTS, read_effects, swarm_positions
 effects,summaries=read_effects(args.data/'source_rows.csv')
 labels=['FOLR2-related','Inflammatory']
 colors={'resident_associated':teal,'inflammatory':rust,'SPP1':rust}
 def legend(x,y,marker,first,second,dx=31):
  key(x,y,first,ink,marker,False,8)
  key(x+dx,y,second,ink,marker,True,8)
 def interval(panel,axis,y,p,ep,marker,opened,cohort=''):
  values=summaries[panel,p,ep,cohort]
  point(axis,y,values,colors[p],marker,opened)
  return values

 new(3,180)
 F.set_dpi(288)
 header(1,4,'A','Matched cells with high versus low scores',8.5)
 txt(31,11.2,'Individual patients',8,mut,True)
 txt(103,11.2,'Equal-study summaries',8,mut,True)
 legend(104,4,'D','Six-gene HLA-II','DR')
 lim=(-.4,.4)
 ticks=[-.4,-.2,0,.2,.4]
 names=[f'{z} ({len(effects[p])})' for z,p in zip(labels,PROGRAMS)]
 left=grid(31,16,61,31,names,lim,ticks,'Six-gene HLA-II rank difference',8,True)
 right=grid(103,16,61,31,['',''],lim,ticks,'Rank difference',8,True)
 for j,p in enumerate(PROGRAMS):
  vals=effects[p]
  assert np.all((lim[0]<=vals)&(vals<=lim[1]))
  left.scatter(vals,swarm_positions(left,vals,j),s=9.7,edgecolor='none',facecolor=colors[p],alpha=.74,zorder=3,lw=0)
  for k,ep in enumerate(ENDPOINTS):
   interval('A',right,j+(-.14,.14)[k],p,ep,'D',bool(k))

 header(1,62,'B','Higher-SPP1 range (41 patients)',8.5)
 header(87,62,'C','Additional Atlas studies (14 patients)',8.5)
 for x in (5,91):legend(x,69,'o','Six-gene HLA-II','DR')
 lim=(-.6,.6)
 ticks=[-.6,-.4,-.2,0,.2,.4,.6]
 b=grid(25,74,55,29,labels,lim,ticks,'Partial correlation',8,True)
 c=grid(111,74,55,29,['SPP1',*labels],lim,ticks,'Partial correlation',8,True)
 for panel,axis,scores,offset in [('B',b,PROGRAMS,.14),('C',c,('SPP1',*PROGRAMS),.16)]:
  for j,p in enumerate(scores):
   for k,ep in enumerate(ENDPOINTS):
    interval(panel,axis,j+(-offset,offset)[k],p,ep,'o',bool(k))

 header(1,118,'D','Fully adjusted associations in two reprocessed discovery cohorts',8.5)
 legend(5,125,'s','GSE132465 (19 patients)','GSE200997 (6 patients)',47)
 txt(143.6,125,'Partial ρ [95% CI]',8,mut,True,'center')
 lab=[f'{z}, {ep}' for z in labels for ep in ('HLA-II','DR')]
 d=grid(35,130,82,39,lab,lim,ticks,'Partial correlation',8,True)
 for j,p in enumerate(PROGRAMS):
  for k,ep in enumerate(('HLAII','DR')):
   for h,cohort in enumerate(('GSE132465','GSE200997')):
    y=j*2+k+(-.217,.217)[h]
    v=interval('D',d,y,p,ep,'s',bool(h),cohort)
    txt(143.6,130+(y+.5)*39/4,CI(v),8,ink,False,'center')
 finish()

def fig4():
 new(4,157)
 Z=np.load(args.data/'field.npz')['centres'];assert Z.shape==(14856,5)
 X,Y=Z[:,0],Z[:,1];cells=Z[:,3]>0;tc=Z[:,2]>0
 assert cells.sum()==802
 x0,x1,y0,y1=X.min(),X.max(),Y.min(),Y.max()
 win=[x0+.325*(x1-x0),x0+.675*(x1-x0),y0+.325*(y1-y0),y0+.675*(y1-y0)]
 cm=LinearSegmentedColormap.from_list('rank',['#E4EFED',teal,'#123E46'])
 for j,marker in enumerate(['HLA-DR','FOLR2']):
  header(1+j*85,4,'AB'[j],marker)
  for k in [0,1]:
   a=ax(1+j*85+k*42,9,40,31)
   sub=(X>=win[0])&(X<=win[1])&(Y>=win[2])&(Y<=win[3])if k else np.ones(len(X),bool)
   a.scatter(X[sub],Y[sub],c='#D1DADF',s=.65 if k else .2,lw=0,alpha=.6)
   ix=sub&tc;a.scatter(X[ix],Y[ix],s=5 if k else 1.7,edgecolors=blue,facecolors='none',lw=.4 if k else .27,alpha=.62)
   ix=sub&cells;pts=a.scatter(X[ix],Y[ix],s=14 if k else 3.5,c=Z[ix,3+j],cmap=cm,vmin=0,vmax=1,lw=0)
   a.set(xlim=win[:2]if k else [x0,x1],ylim=win[2:]if k else [y0,y1],xticks=[],yticks=[]);a.set_aspect('equal')
   a.spines[['left','bottom']].set_visible(False)
   if not k:a.add_patch(Rectangle((win[0],win[2]),win[1]-win[0],win[3]-win[2],fc='none',ec=ink,lw=.65))
   txt(21+j*85+k*42,43.25,'Central 35% window'if k else'Full region',7.15,ink,False,'center')
 cb=F.colorbar(pts,cax=ax(3,50,41,2.15),orientation='horizontal',ticks=[0,.5,1]);cb.ax.tick_params(pad=1)
 txt(51,50.4,'Protein rank among 802 lineage-gated macrophages in reg020',7.25,mut)
 txt(51,55.7,'Centroid maps',7.25,mut);key(84,55.7,'T cells',blue,'o',True)
 rule(1,61,168)
 header(1,67,'C','FOLR2 and HLA-DR across macrophage definitions')
 key(42,75,'SPP1-adjusted',teal);key(87,75,'SPP1 + panel',teal,'s',True)
 labels=['Lineage gate','Anchors withheld','Anchors retained','Author labels']
 a=grid(41,79,75,25,labels,(-.2,.31),[-.2,-.1,0,.1,.2,.3],'Partial correlation',7.3,True)
 cols=['marker_gate','folr2_excluded_crossfit','retained_anchor_classifier','author_macrophage']
 for suf,off,op in [('SPP1',-.17,False),('panel',.17,True)]:series(a,[k+'_'+suf for k in cols],teal,'s'if op else 'o',op,off)
 txt(144,75,'Panel-adjusted ρ [95% CI]',6.75,mut,True,'center')
 for i,k in enumerate(cols):txt(144,79+(i+.5)*25/4,CI(val(k+'_panel')),6.75,ink,False,'center')
 header(1,119,'D','SPP1 and HLA-DR',8.05);header(90,119,'E','Local T-cell proportion',8.05)
 key(5,126,'Unadjusted',rust);key(44,126,'Panel-adjusted',rust,'s',True)
 txt(96,126,'Lineage-gated macrophages',7.05,mut)
 a=grid(29,130,51,16,['Main classifier','Author labels','Lineage gate'],(-.26,.36),[-.2,0,.2])
 series(a,[201,203,205],rust,'o',dy=-.15);series(a,[202,204,206],rust,'s',True,.15)
 a=grid(111,130,54,16,['FOLR2','HLA-DR'],(-.04,.24),[0,.1,.2])
 series(a,[207,208],[teal,blue])
 finish()
def fig5():
 new(5,166)
 header(1,4,'A','Neighbourhood T-cell fraction in 14 patients')
 a=ax(15,13,50,30)
 for q in seq(209,14):
  l,h,_=val(q);a.plot([0,1],[100*l,100*h],'-o',ms=2.75,lw=.8,c='#7A96AC',alpha=.82,mew=0)
 a.set(xlim=(-.18,1.18),ylim=(0,34),yticks=[0,10,20,30],xticks=[0,1],xticklabels=['Low HLA-DR','High HLA-DR'],ylabel='T cells (%)')
 txt(79,12,'High minus low, by patient',7.45,mut,True)
 a=grid(84,17,80,23,['14 patients','Mean'],(-3.6,16),[-2,0,5,10,15],'Difference (percentage points)',7.05)
 pts=sorted(val(i)[2]for i in seq(209,14))
 for i,v in enumerate(pts):a.plot(v,(i%4-1.5)*.165,'o',ms=3.6,mew=0,c=blue)
 point(a,1,val(237),blue,'D',False,4.5)
 txt(124,34.3,'+2.56 [0.93, 4.69]',7.05,ink,True)
 for j,(title,names,keys)in enumerate([
  ('Adjustment for local anatomy',['Matusiak, before (14)','Matusiak, after (14)','Schürch, adjusted (34)'],[0,1,2]),
  ('Local matching',['Matusiak (14, 181 pairs)','Schürch (30, 180 pairs)'],[3,4])]):
  yy=57 if not j else 95
  header(1,yy,'BC'[j],title);txt(143,yy,'Difference [95% CI]',7.3,mut,True,'center')
  a=grid(45,yy+4,69,6*len(names),names,(-1.55,4.75),[-1,0,1,2,3,4],'Difference (percentage points)',7.3,True)
  for i,ix in enumerate(keys):
   v=val('space'+str(ix));point(a,i,v,teal if ix in (2,4)else blue,'s' if ix in(2,4)else'o')
   txt(143,yy+7+i*6,CI(v,2,True),7.2,ink,j==1,'center')
 header(1,127,'D','HLA-DR and total T cells',8.25);header(88,127,'E','T-cell subtypes',8.25)
 txt(1,134,'Adjustment within the original cohort',7.0,mut)
 key(91,134,'SPP1',blue);key(115,134,'SPP1 + total T cells',blue,'s',True)
 a=grid(29,138,51,17,['Primary cells','Grid, before','Grid, after','+ FOLR2'],(-.015,.175),[0,.05,.1,.15],fs=7.0)
 for i in range(4):point(a,i,val(238+i),blue,'s'if i==2 else 'o',i==2)
 a=grid(105,138,59,17,['CD4','CD8','Treg'],(-.085,.165),[-.05,0,.05,.1,.15])
 series(a,[242,244,246],blue,'o',dy=-.15);series(a,[243,245,247],blue,'s',True,.15)
 finish()
features=['SPP1','APOE / LGALS3 / TREM2','Six-gene HLA-II expression score','HLA-II transcription factors','Processing and loading','Six-chain HLA-II transcript score','Co-stimulation']
def fig6():
 new(6,205)
 header(1,4,'A','Changes in whole-myeloid expression and radiographic shrinkage')
 a=grid(61,10,103,34,features,(-1,1),[-1,-.5,0,.5,1],'Correlation with shrinkage',7.25,True)
 series(a,seq(251,7),[rust,grey,blue,grey,grey,teal,grey])
 labels=['All myeloid (20)','MMR / regimen (20)','dMMR monotherapy (14)','Myeloid ≥20 (16)','Mono./mac. (20)','Mono./mac. ≥20 (10)']
 for j in range(2):
  header(1+86*j,60,'BC'[j],['SPP1 change','Six-chain score change'][j],8.35)
  a=grid(32+86*j,66,47,28,labels,(-1,1),[-1,-.5,0,.5,1],'Correlation with shrinkage',6.85)
  for i,k in enumerate(seq(258+j*6,6)):point(a,i,val(k),[rust,teal][j],'s'if i>=4 else'o',i>=4,3.65)
 header(1,110,'D','Six-chain HLA-II transcript score change by treatment and MMR status')
 key(4,117,'dMMR, monotherapy (14)',teal,'o',sz=6.95);key(59,117,'pMMR, monotherapy (2)',blue,'s',sz=6.95);key(112,117,'pMMR, combination (4)',rust,'^',sz=6.95)
 for j,ct in enumerate(['eligible_myeloid','macrophage_lineage']):
  txt(48+83*j,124,['Whole myeloid','Monocytes/macrophages'][j],7.55,ink,True,'center')
  a=ax(15+82*j,129,66,27.5)
  for k in seq(270,40):
   comp,d,c,v,y=val(k)
   if comp!=ct:continue
   g=0 if d else 2 if c else 1
   a.plot(v,y*100,['o','s','^'][g],color=[teal,blue,rust][g],mec='white',mew=.42,ms=[4.6,5,5.5][g])
  a.axvline(0,lw=.55,ls='--',c=line,zorder=-1);a.set(xlim=(-1.6,1.8),ylim=(-9,105),xticks=[-1,0,1],yticks=[0,25,50,75,100])
  if not j:a.set_ylabel('Shrinkage (%)')
  a.set_xlabel('Six-chain score change [log(1 + CPM)]',labelpad=2.3)
 header(1,172,'E','Whole-myeloid minus monocyte/macrophage correlations',8.15)
 txt(144,172,'Difference [97.5% CI]',7.05,mut,True,'center')
 a=grid(45,177,70,17,['Six-chain score (20)','Six-chain score (10)','SPP1 (20)'],(-.68,1.05),[-.5,0,.5,1],'Difference in correlation',7.15,True)
 for i,k in enumerate([311,'clin10',310]):
  v=val(k);point(a,i,v,rust if i==2 else teal,'s'if i==1 else 'o',i==1);txt(144,177+(i+.5)*17/3,CI(v,3,True),6.95,ink,False,'center')
 finish()

def figS2():
 new('S2',180)
 header(1,4,'A','Four scores under the base model',7.9)
 a=grid(34,14,44,34,['FOLR2-related','Inflammatory','IFN, five genes','Lysosomal'],(-.5,.65),[-.4,0,.4],fs=7.0)
 series(a,[14,16,18,20],ink,dy=-.14);series(a,[15,17,19,21],ink,'s',True,.14)
 key(14,64,'Six-gene HLA-II',ink);key(55,64,'DR',ink,'s',True)
 header(86,4,'B','Six-gene HLA-II by study',8)
 a=ax(113,16,51,39)
 cm=LinearSegmentedColormap.from_list('study',[rust,'#FAFBFC',teal])
 v=np.array(data['study_rho'])
 a.imshow(v,cmap=cm,vmin=-1,vmax=1,aspect='auto');a.set_yticks(range(9),studylabels,fontsize=6.9)
 a.set_xticks(range(4),['Base','Full','Base','Full']);a.tick_params(length=0,pad=2.3)
 for i in range(9):
  for j in range(4):a.text(j,i,signed(v[i,j],2),va='center',ha='center',color='white'if abs(v[i,j])>.6 else ink,fontsize=6.8)
 txt(119,12,'FOLR2-related',6.6,teal,True,'center');txt(151,12,'Inflammatory',6.6,rust,True,'center')
 header(1,76,'C','Inflammatory genes in raw counts',7.75)
 a=grid(23,85,55,19,['IL1B','S100A8','S100A9'],(-.65,.35),[-.5,0,.3],fs=7.1)
 series(a,[456,458,460],rust,dy=-.14);series(a,[457,459,461],rust,'s',True,.14)
 key(12,120,'GSE132465',rust);key(50,120,'GSE200997',rust,'s',True)
 header(86,76,'D','SPP1 within and between patients',7.7)
 a=grid(107,85,57,19,['HLA-II','DR'],(-1.03,1.03),[-1,-.5,0,.5,1],xlabel='Correlation',fs=7.1)
 series(a,[462,464],blue,dy=-.14);series(a,[463,465],blue,'s',True,.14)
 key(95,120,'Within (51)',blue);key(131,120,'Between (38)',blue,'s',True)
 header(1,133,'E','Omission of individual genes',7.9);header(86,133,'F','RNA measurement',7.9)
 a=grid(23,141,55,26,['FOLR2','LYVE1','SELENOP','IL1B','S100A8','S100A9'],(-.55,.58),[-.4,0,.4],fs=7.0)
 series(a,seq(442,6),[teal]*3+[rust]*3)
 a=grid(119,141,45,26,['Log-normalised','Target-excluded','Log-counts','Expected detection'],(-.55,.58),[-.4,0,.4],fs=6.9)
 series(a,[448,450,452,454],teal,dy=-.12);series(a,[449,451,453,455],rust,'s',dy=.12)
 finish()
def figS3():
 new('S3',176)
 with (args.data/'source_rows.csv').open(encoding='utf-8-sig',newline='') as f:
  rows=list(csv.DictReader(f))
 def group(name):return [v for v in rows if v['Figure panel']=='Figure_S3'+name]
 header(1,4,'A','Covariate balance within patients',8.2)
 key(104,4,'Before',grey);key(134,4,'After',teal,'s',True)
 for j,prog in enumerate(['resident_associated','inflammatory']):
  x=1+j*86
  txt(x+47,14,['FOLR2-related','Inflammatory'][j],7.8,ink,True,'center')
  ax0=grid(x+24,20,53,24,['SPP1','CXCL9','Depth'],(-1.6,1.6),[-1.5,-.75,0,.75,1.5],'Standardised rank difference',7.1,True)
  for i,k in enumerate(['SPP1','CXCL9','background']):
   pts=[v for v in group('A') if v['program']==prog and v['covariate']==k]
   assert len(pts)==[43,46][j]
   for ii,col in enumerate(['before','after']):
    raw=np.array([float(v[col+'_standardized_rank_difference'])for v in pts]); assert abs(raw).max()<=1.6
    ax0.scatter(raw,i+(ii-.5)*.33+np.linspace(-.079,.079,len(pts)),s=5,marker=['o','s'][ii],color=[grey,teal][ii],linewidths=0,alpha=.52)
 for i,k in enumerate(['C','D']):
  head=['Six-gene HLA-II','DR'][i]
  header(1+86*i,66,'BC'[i],head+' in held-out studies',7.9)
  a=ax(16+86*i,75,60,36);g=group(k)
  assert len(g)==10
  for j,row in enumerate(g):
   v=[float(row[c])for c in ['M0','M1','M2']]
   a.plot(range(3),v,color=teal if j==9 else '#A3B4BD',marker='D' if j==9 else 'o',ms=4 if j==9 else 2.5,lw=1.3 if j==9 else .62,zorder=2 if j==9 else 1)
   if j==9:
    for t,z in enumerate(v):a.text(t,z+.039,f'{z:.3f}',fontsize=6.6,color=ink,ha='center',bbox=dict(fc='white',ec='none',pad=.3,alpha=.85))
  a.set(xticks=[0,1,2],xticklabels=['M0','M1','M2'],xlim=(-.28,2.28),ylim=(-.13,.81),ylabel='Held-out R²',yticks=[0,.2,.4,.6,.8])
 header(1,126,'D','Change in held-out R² after adding both scores',7.75)
 key(103,126,'Six-gene HLA-II',teal);key(147,126,'DR',blue,'s',True)
 a=ax(16,134,148,28)
 a.axhline(0,c=line,ls='--',lw=.7)
 for i,ep in enumerate(['HLAII','DR']):
  g=[v for v in group('E') if v['endpoint']==ep]
  assert [v['study_id']for v in g]==[r[0]for r in S]
  y=[float(v['M2_minus_M1'])for v in g]
  assert np.allclose(y,[float(z['M2'])-float(z['M1']) for z in group('CD'[i])[:9]])
  a.scatter(np.arange(9)+(i-.5)*.18,y,facecolors='white' if i else teal,edgecolors=blue if i else teal,marker='s' if i else 'o',lw=.85,s=16)
 a.set(xticks=np.arange(9),xticklabels=[k+'\n(n = '+str(r[1])+')'for k,r in zip(studynames,S)],xlim=(-.5,8.5),ylabel='ΔR²',ylim=(-.023,.087));a.tick_params(axis='x',labelsize=6.7)
 finish()
def figS5():
 new('S5',150)
 header(1,4,'A','HLA-DR and T-cell proportion within spatial blocks',8.05)
 key(98,4,'Before',blue);key(132,4,'After',blue,'s',True)
 a=grid(34,11,130,24,['3 × 3 blocks','4 × 4 blocks','5 × 5 blocks'],(-.03,.2),[0,.05,.1,.15,.2],band=True)
 series(a,[1042,1044,1046],blue,dy=-.16);series(a,[1043,1045,1047],blue,'s',True,.16)
 header(1,51,'B','Tumour centre and invasive front',7.7);header(88,51,'C','Neighbourhood size',7.9)
 a=grid(23,57,55,19,['Centre (7)','Front (10)'],(-.08,.24),[-.05,0,.1,.2])
 series(a,[1048,1050],blue,dy=-.14);series(a,[1049,1051],blue,'s',True,.14)
 a=grid(115,57,49,19,['10 neighbours','20 neighbours','30 neighbours'],(-.02,.2),[0,.05,.1,.15,.2]);series(a,[1052,1053,1054],blue)
 header(1,92,'D','Neighbouring cells',7.9)
 key(14,101,'T cells',blue);key(40,101,'Epithelial cells',grey,'s',True)
 a=grid(30,109,48,26,['Main classifier','Author labels','Lineage gate'],(-.19,.23),[-.1,0,.1,.2],fs=7.0)
 series(a,[1069,1071,1073],blue,dy=-.15);series(a,[1070,1072,1074],grey,'s',True,.15)
 header(88,92,'E','T-cell labelling and CD3 signal',7.7)
 a=grid(125,109,39,26,['CD3-gated T cells','High SPP1 subset','Mean CD3 signal'],(-.09,.2),[-.05,0,.1,.2],'Partial correlation',6.85,True)
 series(a,[248,249,250],blue)
 finish()
def figS6():
 new('S6',160)
 header(1,4,'A','HLA-II chain-pair changes',7.95)
 key(10,14,'Whole myeloid',teal,sz=6.9);key(48,14,'Mono./mac.',teal,'s',True,6.9)
 a=grid(19,20,59,26,['DR','DP','DQ'],(-1,1),[-1,-.5,0,.5,1],'Correlation with shrinkage')
 series(a,[1082,1084,1086],teal,dy=-.13);series(a,[1083,1085,1087],teal,'s',True,.13)
 header(86,4,'B','Myeloid composition changes',7.9)
 a=grid(119,18,44,28,['Mono./mac.','SPP1 macrophage','Dendritic','Neutrophil'],(-1,1),[-1,0,1],'Correlation with shrinkage',6.9)
 series(a,seq(1088,4),blue)
 header(1,69,'C','Paired molecular contrasts',7.9);header(86,69,'D','Post-treatment co-stimulation',7.9)
 a=grid(31,78,47,31,['SPP1, all (20)','Adjusted (20)','≥20 cells (16)','Six chains, all (20)','Adjusted (20)','≥20 cells (16)'],(-.6,1.66),[-.5,0,.5,1,1.5],'Difference in correlation',6.75)
 series(a,seq(1102,6),[rust]*3+[teal]*3);a.axhline(2.5,c=line,lw=.55)
 a=ax(105,78,58,31)
 for i,y0 in enumerate([1,0]):
  yy=np.array([val(k)[1]for k in seq(1108,13)if val(k)[0]==y0]);assert len(yy)==[9,4][i]
  a.scatter(i+np.linspace(-.135,.135,len(yy)),yy,s=13,c=[teal,grey][i],ec='white',lw=.35);a.plot([i-.21,i+.21],[np.median(yy)]*2,c=ink,lw=1.1)
 a.set(xlim=(-.48,1.48),xticks=[0,1],xticklabels=['pCR (9)','Non-pCR (4)'],ylabel='Score [log(1 + CPM)]')
 header(1,124,'E','Adjustment for baseline expression',7.95)
 key(99,124,'Before',blue);key(131,124,'After',blue,'s',True)
 a=grid(50,131,113,15,['SPP1, whole myeloid','SPP1, mono./mac.','Six chains, whole myeloid','Six chains, mono./mac.'],(-.8,.81),[-.75,-.5,-.25,0,.25,.5,.75],'Correlation with shrinkage',6.7)
 for i,k in enumerate(seq(312,4)):
  b,c=val(k);a.plot([b,c],[i-.16,i+.16],lw=.8,c=blue);a.plot(b,i-.16,'o',c=blue,ms=3.35);a.plot(c,i+.16,'s',ms=3.4,mec=blue,mfc='white',mew=.8)
 finish()
def figS7():
 new('S7',165)
 for letter,y,head,rows,names in [
  ('A',4,'Inflammatory score after strict gating in the Atlas',['stage34','stage35','stage36','stage37'],['All eligible (50, 16,457)','Common patients (49, 16,436)','Supported cells (49, 16,224)','Same cells + state (49, 16,224)']),
  ('B',56,'Inflammatory score after adjustment for state',['state'+str(i) for i in range(5)],['Atlas, original (51)','Atlas, strict gate (49)','GSE294300 (13)','GSE302903 (11)','GSE302903, clinical table (10)'])]:
  header(1,y,letter,head,8.1);txt(145,y,'Partial ρ [95% CI]',7.15,mut,True,'center')
  a=grid(48,y+7,72,len(names)*7.2,names,(-.34,.08),[-.3,-.2,-.1,0],'Partial correlation with six-gene HLA-II',6.95,True)
  for j,k in enumerate(rows):
   point(a,j,val(k),rust,'s'if j==0 and letter=='A'else 'o');txt(145,y+7+(j+.5)*7.2,CI(val(k)),7.0,ink,False,'center')
 header(1,115,'C','Strictly gated Atlas macrophages in 50 patients',8.1)
 key(90,122,'Six-gene HLA-II',blue);key(137,122,'DR',grey,'s',True)
 a=grid(42,128,122,25,['Inflammatory score','S100A8','S100A9','FOLR2-related score'],(-.4,.25),[-.4,-.3,-.2,-.1,0,.1,.2],'Fully adjusted partial correlation',7.1,True)
 series(a,['IG91','IG73','IG79','IG97'],blue,dy=-.17);series(a,['IG88','IG70','IG76','IG94'],grey,'s',True,.17)
 finish()
def figS8():
 new('S8',95)
 with (args.data/'Figure_S8_values.csv').open(encoding='utf-8-sig')as h:rows=list(csv.DictReader(h))
 genes=list(dict.fromkeys(q['gene']for q in rows));gr=['Atlas-labelled','Marker gate','Low monocyte']
 V=np.array([[np.mean([float(row['percent_detected'])for row in rows if row['gene']==g and row['group']==group])for g in genes]for group in gr])
 assert len(genes)==17 and np.isfinite(V).all()
 txt(1,6,'Identity-marker detection across macrophage definitions',9.0,ink,True)
 a=ax(33,25,133,33);m=a.imshow(V,aspect='auto',vmin=0,vmax=100,cmap='Blues')
 a.set_yticks(range(3),['Atlas (26,110)','Marker gate (17,584)','Low monocyte (16,471)'],fontsize=7.0);a.set_xticks(range(len(genes)),genes,rotation=52,ha='right',fontsize=7.0)
 for i,j,lab in [(0,4,'Myeloid'),(4,8,'Macrophage'),(8,11,'Monocyte'),(11,14,'Dendritic'),(14,17,'Granulocyte')]:
  x=33+i*133/17;dx=133*(j-i)/17;rule(x+.4,23,dx-.8,blue,.7);txt(x+dx/2,19,lab,6.9,mut,True,'center')
  if i:a.axvline(i-.5,c='white',lw=1.2)
 a.spines[['bottom','left']].set_visible(False);a.tick_params(length=0,pad=3)
 for i in range(3):
  for j in range(17):a.text(j,i,f'{V[i,j]:.1f}',ha='center',va='center',fontsize=5.8,color='white' if V[i,j]>57 else ink)
 F.colorbar(m,cax=ax(65,81,71,3),orientation='horizontal',ticks=[0,25,50,75,100])
 txt(60,82.5,'Cells with detectable RNA (%)',7.05,mut,False,'right')
 finish()

def source_figure(code):
 # The original analysis and the archive reader share the same S1 and S4 panels.
 root=Path(__file__).resolve().parents[1]
 parent=str(root if (root/'src').is_dir() else root.parent)
 if parent not in sys.path:sys.path.insert(0,parent)
 from src.reporting.figures import archived_supplement
 export(archived_supplement(code,args.data/'source_rows.csv',family),code)

for code in dict.fromkeys(args.select):
 with mpl.rc_context():
  if code in ('S1','S4'):
   source_figure(code)
  else:
   if code=='3':
    mpl.rcParams.update({'font.family':family,'font.size':8,'axes.labelsize':8,
                         'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8})
   globals()['fig'+code]()
