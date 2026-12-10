"""Rebuild the quantitative figures from the distributed numerical tables.
See plots/README.md for the input key, archived panel labels and data provenance.
"""
import argparse, csv, json
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.ticker import FuncFormatter
from matplotlib.text import Text
parser=argparse.ArgumentParser()
parser.add_argument('--data',type=Path,default=Path(__file__).resolve().parent.parent/'figures')
parser.add_argument('--out',type=Path,default=Path('display_output'))
figures = ['1','2','3','4','5','6','S2','S3','S5','S6','S7','S8']
parser.add_argument('--select',nargs='+',choices=figures,default=figures)
parser.add_argument('--dpi',type=int,default=600)
parser.add_argument('--preview',action='store_true')
args=parser.parse_args()
data = {'studies': []}
if set(args.select) != {'3'}:
 data = json.loads((args.data/'display_data.json').read_text())
def val(k):return data['values'][str(k)]
def seq(i,n):return list(range(i,i+n))
dest=args.out;dest.mkdir(parents=True,exist_ok=True)
ink='#1C3443';mut='#4C6472';line='#B5C5CC';faint='#EFF4F6'
teal='#007E80';rust='#B14A28';blue='#335D9A';ochre='#95610F';grey='#526D7F'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':7.25,'axes.linewidth':.55,'axes.edgecolor':mut,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'xtick.major.size':2.0,'ytick.major.size':2.0,'xtick.major.width':.5,'ytick.major.width':.5,'pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'xtick.labelsize':6.9,'ytick.labelsize':7.0,'axes.unicode_minus':True,'savefig.facecolor':'white','axes.labelsize':7.3})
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
def finish():
 F.canvas.draw();r=F.canvas.get_renderer()
 out=[]
 for obj in F.findobj(Text):
  if not obj.get_visible() or not obj.get_text().strip():continue
  bb=obj.get_window_extent(r)
  if min(bb.x0,bb.y0)<-1 or bb.x1>F.bbox.x1+1 or bb.y1>F.bbox.y1+1:out.append(obj.get_text()[:32])
 print('Figure',fig_id,'outside',out,'CI clipping',limits,flush=True)
 if args.preview:F.savefig(dest/f'fig{fig_id}.png',dpi=146)
 else:
  if not fig_id.startswith('S'):
   from PIL import Image
   from io import BytesIO
   buf=BytesIO()
   F.savefig(buf,format='tiff',dpi=args.dpi)
   buf.seek(0)
   Image.open(buf).convert('RGB').save(dest/f'{int(fig_id)+2:02d}_Figure_{fig_id}.tiff',dpi=(args.dpi,args.dpi),compression='tiff_lzw')
  F.savefig(dest/f'Figure_{fig_id}.pdf',metadata={'Creator':None,'CreationDate':None,'Producer':None})
 plt.close(F)
S=data['studies'];studynames=['Huang','Joanito','Liu','Innsbruck','Pelka','Qi','Qian','Uhlitz','Zheng']
assert all(a.casefold() in b[0].casefold()for a,b in zip(studynames,S))
studylabels=[f'{k} ({v[1]})'for k,v in zip(studynames,S)]
def fig1():
 new(1,170)
 header(1,4,'A','Cohorts and cell selection')
 def node(x,y,w,head,d1,d2,c=teal):
  rect(x,y,w,17.5,'#EFF6F5'if c==teal else '#F0F4F8')
  rule(x,y,w,c,1);txt(x+2,y+3.55,head,7.3,c,True);txt(x+2,y+9.0,d1,7.0);txt(x+2,y+13.9,d2,6.95)
 def arrow(x,y,u,v):
  F.add_artist(FancyArrowPatch((x/W,1-y/H),(u/W,1-v/H),lw=.8,arrowstyle='-|>',mutation_scale=7.2,fc=mut,ec=mut,shrinkA=0,shrinkB=0,transform=F.transFigure))
 node(1,10,49,'Paired myeloid cells','77 pairs, 10 Atlas studies','71,744 cells')
 node(61,10,47,'Paired macrophages','57 pairs, 9 studies','38,612 macrophages')
 node(119,10,50,'After depth filtering','57 pairs, ≥1,500 UMIs','34,806 macrophages')
 arrow(51,18.5,59.6,18.5);arrow(109,18.5,117.5,18.5)
 arrow(25,28,25,38);arrow(145,28,145,38)
 node(1,39,49,'Myeloid depth analysis','73 pairs, 9 studies','Both tissues at depth',blue)
 node(119,39,50,'Eligible pairs','51 pairs, 9 studies','33,712 macrophages')
 node(61,39,47,'Tumour macrophages','51 patients, 26,110 cells','7,602 normal cells set aside')
 arrow(118,47.5,109.3,47.5)
 txt(57,31.9,'20 pairs below the cell minimum',6.6,mut,False,'center')
 txt(131,31.9,'3,806 cells below depth',6.55,mut,False,'right')
 txt(141,36,'6 pairs below minimum',6.55,mut,False,'right')
 txt(149,36,'−1,094 cells',6.55,mut)
 txt(1,61,'Macrophage minimum: 20 cells per tissue. The myeloid depth and macrophage analyses use separate eligibility rules.',6.9,mut)
 rule(1,65,168)
 for x,head,tx1,tx2 in [(1,'Other RNA series','Discovery: 22 pairs','Additional Atlas: 14 patients'),(45,'External tumour RNA','GSE294300: 13 of 18','GSE302903: 11 of 12'),(88,'Spatial protein','Original: 14 patients','Invasive front: 34 adjusted'),(132,'Treatment','20 paired patients','PICC: 8 paired, 13 post')]:
  txt(x,70,head,7.15,blue,True);txt(x,75,tx1,6.95);txt(x,79.6,tx2,6.95)
 rule(1,84,168)
 header(1,90,'B','Tumour–normal SPP1 detection',8.15);header(87,90,'C','Depth comparison in 73 pairs',8.15)
 for x,l,ids in [(25,['Discovery (22)','Atlas (77)'],[2,3]),(112,['Observed','1,500 UMIs'],[4,5])]:
  a=grid(x,95,55,17,l,(-3,50),[0,10,20,30,40,50],'Difference (percentage points)',7.05);series(a,ids,[teal,blue],'D',mul=100)
 header(1,129,'D','HLA-II expression within tumour macrophages')
 key(105,129,'SPP1 (51)',rust);key(137,129,'CXCL9 (50)',blue,'s')
 a=grid(32,134,133,25,['Six-gene HLA-II','DR','DP','DQ'],(-.47,.26),np.arange(-.4,.26,.1),band=True)
 series(a,[6,8,10,12],rust,dy=-.12);series(a,[7,9,11,13],blue,'s',dy=.12)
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
 labels=['All myeloid (20)','MMR / regimen (20)','dMMR mono. (14)','Myeloid ≥20 (16)','Mono./mac. (20)','Mono./mac. ≥20 (10)']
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


def fig3():
 from figure3 import draw_figure3
 draw_figure3(args.data/'source_rows.csv', dest, args.dpi, args.preview)

for code in args.select:
 globals()['fig'+code]()
