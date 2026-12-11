"""Redraw six main and six supporting figures from frozen, existing results."""
from pathlib import Path
import argparse, hashlib, json, shutil, textwrap
import numpy as np
import pandas as pd
from scipy.stats import rankdata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.text import Text
from src.reporting.labels import MODEL_LABELS, SCORE_LABELS, BASELINE_ROWS

from workflow_paths import ROOT, CODE_ROOT
REPORT = ROOT / 'publication'
R5 = 'results/context/'
R6 = 'results/matching_spatial/'
RN = 'results/refined/'
RS = 'results/expanded/'
OR = 'results/figure_inputs/'
HLA, SPP, T, INK, GREY = '#287F8E', '#B45B41', '#5074A5', '#25323B', '#626E76'
PROGRAMS = ['resident_associated', 'inflammatory']
DEFS = ['marker_gate', 'folr2_excluded_crossfit', 'author_macrophage']
DLAB = ['Lineage gate', 'Anchors withheld', 'Author labels']
FEATURES = {'spp1_gene':'SPP1', 'spp1_excluded_program':'APOE / LGALS3 / TREM2',
 'legacy_apc':'Six-gene HLA-II', 'mhcii_transcription':'HLA-II transcription factors',
 'endosomal_processing_loading':'Processing / loading', 'surface_mhcii_heterodimers':'HLA-II heterodimer', 'costimulation':'Costimulation'}
CACHE = {}; SOURCES = {}; RECORDS = []; PANELS = []; FIGURES = []; CURRENT = ''; CURRENT_FIG = ''
FIGURE_STYLE = {'font.family':'DejaVu Sans', 'font.size':8, 'axes.labelsize':8,
 'axes.titlesize':8.5, 'xtick.labelsize':8, 'ytick.labelsize':8, 'legend.fontsize':8,
 'pdf.fonttype':42, 'svg.fonttype':'none', 'axes.linewidth':.55,
 'axes.spines.top':False, 'axes.spines.right':False, 'axes.edgecolor':GREY,
 'text.color':INK, 'axes.labelcolor':INK, 'xtick.color':INK, 'ytick.color':INK,
 'savefig.dpi':300, 'svg.hashsalt':'human-genomics-6plus6'}
plt.rcParams.update(FIGURE_STYLE)

def js(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, default=lambda x:x.item() if hasattr(x,'item') else str(x))+'\n', encoding='utf-8')

def sha(path):
    with path.open('rb') as stream:return hashlib.file_digest(stream, 'sha256').hexdigest()

def frozen(rel):
    path = ROOT / rel
    if not path.is_file():
        raise FileNotFoundError(f"Missing analysis output: {rel}; run its analysis stage first")
    SOURCES[rel] = {'sha256': sha(path), 'bytes': path.stat().st_size}
    return path

def data(rel):
    if rel not in CACHE:
        CACHE[rel] = pd.read_csv(frozen(rel), sep='\t'); CACHE[rel].attrs['source'] = rel
    return CACHE[rel].copy()

def subset(frame, **criteria):
    out = frame
    for k,v in criteria.items():out = out[out[k].eq(v)]
    return out

def record(frame, description='source rows'):
    RECORDS.append({'panel':CURRENT, 'source':frame.attrs.get('source','derived from listed source rows'),
       'description':description, 'rows':json.loads(frame.to_json(orient='records',double_precision=15))})
    return frame

def one(frame, **criteria):
    out = subset(frame, **criteria)
    assert len(out)==1, (CURRENT,criteria,len(out))
    record(out, str(criteria)); return out.iloc[0]

def normalized(frame):
    d = frame.copy()
    if 'backtransformed_estimate' in d:
        d['estimate']=d.backtransformed_estimate;d['ci_low']=d.backtransformed_ci95_lower;d['ci_high']=d.backtransformed_ci95_upper
    elif 'rho' in d:
        d['estimate']=d.rho
        if 'rho_ci_low' in d:d['ci_low']=d.rho_ci_low;d['ci_high']=d.rho_ci_high
    return d

def short(s):
    s=s.strip()
    if s.startswith('MUI'):return 'Innsbruck'
    parts=s.split('_');return ' '.join(parts[:2]) if len(parts)>1 else s

def figure(n, height):
    global CURRENT_FIG
    CURRENT_FIG='Figure_'+str(n)
    f=plt.figure(figsize=(170/25.4,height/25.4));f._height=height;f._panels=[]
    return f

def panel(f, letter, title, box, left=27, bottom=10, top=10, right=4):
    """A functional panel; box is x, top, width, height in final-print millimetres."""
    global CURRENT
    CURRENT=CURRENT_FIG+letter
    x,y,w,h=box
    f.text((x+1)/170,1-(y+1)/f._height,letter,fontsize=11,fontweight='bold',va='top')
    title=textwrap.fill(title, max(16,int((w-8)/1.48)))
    f.text((x+6)/170,1-(y+1.1)/f._height,title,fontsize=8.5,va='top')
    ax=f.add_axes([(x+left)/170,1-(y+h-bottom)/f._height,(w-left-right)/170,(h-top-bottom)/f._height])
    ax._functional_panel=CURRENT; f._panels.append(CURRENT)
    PANELS.append({'panel':CURRENT,'title':title.replace('\n',' '),'box_mm':box})
    return ax

def forest(ax, labels, limits=(-.5,.65), xlabel='Partial correlation'):
    ax.set(yticks=np.arange(len(labels)),yticklabels=labels,ylim=(len(labels)-.55,-.55),xlim=limits,xlabel=xlabel)
    ax.axvline(0,c='#BBC5CA',lw=.55,ls='--',zorder=0)
    ax.tick_params(axis='y',length=0,pad=3)
    ax.tick_params(axis='x',length=2.5,pad=2)
    ax.spines['left'].set_visible(False)

def point(ax,y,r,c=HLA,open_=False,marker='o',scale=1,cols=('estimate','ci_low','ci_high')):
    v,lo,hi=[float(r[k])*scale for k in cols]
    if np.isfinite(lo) and np.isfinite(hi):ax.plot([lo,hi],[y,y],color=c,lw=.85,zorder=2)
    ax.plot(v,y,marker=marker,ms=3.8,mfc='white' if open_ else c,mec=c,mew=.85,ls='',zorder=3)
    bounds=[a for a in [v,lo,hi] if np.isfinite(a)]
    a,b=ax.get_xlim();ax.set_xlim(min(a,min(bounds)-.02*max(1,scale)),max(b,max(bounds)+.02*max(1,scale)))

def vpoint(ax,x,r,c=HLA,open_=False,marker='o'):
    ax.plot([x,x],[r.ci_low,r.ci_high],c=c,lw=.85)
    ax.plot(x,r.estimate,marker=marker,ms=3.8,mfc='white' if open_ else c,mec=c,ls='')
    lo,hi=ax.get_ylim();ax.set_ylim(min(lo,r.ci_low-.025),max(hi,r.ci_high+.025))

def key(f, items, y=2):
    handles=[Line2D([],[],color=c,marker=m,mfc='white' if op else c,ls='',ms=3.8,label=t) for t,c,m,op in items]
    f.legend(handles=handles,loc='lower center',bbox_to_anchor=(.51,y/f._height),ncol=len(items),frameon=False,handletextpad=.4,columnspacing=1.)

def save(f):
    name=CURRENT_FIG; directory=REPORT/('supplementary_figures' if '_S' in name else 'main_figures');directory.mkdir(parents=True,exist_ok=True)
    f.canvas.draw(); renderer=f.canvas.get_renderer();outside=[];fonts=[]
    undrawn=set()
    for ax in f.axes:
        for axis,limits in [(ax.xaxis,ax.get_xlim()),(ax.yaxis,ax.get_ylim())]:
            lo,hi=sorted(limits)
            for tick in axis.get_major_ticks()+axis.get_minor_ticks():
                if tick.get_loc()<lo-1e-7 or tick.get_loc()>hi+1e-7:undrawn.update([tick.label1,tick.label2])
    for obj in f.findobj(Text):
        if not obj.get_visible() or not obj.get_text() or obj in undrawn:continue
        # Matplotlib creates non-displayed end ticks; assess visible page text in PDF too.
        bb=obj.get_window_extent(renderer);fonts.append(obj.get_fontsize())
        if bb.width>0 and bb.height>0 and (bb.x0<-.5 or bb.x1>f.bbox.width+.5 or bb.y0<-.5 or bb.y1>f.bbox.height+.5):outside.append(obj.get_text())
    clipped=[]
    for ax in f.axes:
        arrays=[]
        for line in ax.lines:
            if line.get_transform()==ax.transData:arrays.append(line.get_xydata())
        for collection in ax.collections:
            if collection.get_offset_transform()==ax.transData:arrays.append(np.asarray(collection.get_offsets()))
        for xy in arrays:
            if len(xy)==0:continue
            for col,lim in enumerate([ax.get_xlim(),ax.get_ylim()]):
                lo,hi=sorted(lim);vals=xy[:,col]
                if np.any(np.isfinite(vals)&((vals<lo-1e-7)|(vals>hi+1e-7))):clipped.append({'panel':getattr(ax,'_functional_panel',name),'axis':'xy'[col],'limits':[lo,hi]})
    assert not clipped,(name,'data clipped',clipped)
    for ext in ['pdf','svg','png']:
        kwargs={'metadata':{'CreationDate':None,'ModDate':None}} if ext=='pdf' else {'metadata':{'Date':None}} if ext=='svg' else {}
        f.savefig(directory/(name+'.'+ext),**kwargs)
    FIGURES.append({'figure':name,'panels':f._panels,'width_mm':170,'height_mm':f._height,'minimum_font_pt':min(fonts),'outside_text_candidates':outside,'clipped_data':clipped})
    plt.close(f);print(name, 'written; outside candidates:',outside,flush=True)

def gene_sets(ax,d,endpoints=('legacy_HLAII','DR'),analysis=None):
    forest(ax,['FOLR2-related','Inflammatory'])
    for i,pr in enumerate(PROGRAMS):
        for ep,off in zip(endpoints,[-.12,.12]):
            kw={'program':pr,'endpoint':ep}
            if analysis:kw['analysis']=analysis
            point(ax,i+off,one(d,**kw),[HLA,SPP][i],open_=ep=='DR')

def study_trajectories(ax,endpoint):
    d=record(subset(data(RN+'rna/held_out_studies.tsv'),endpoint=endpoint))
    for r in d.sort_values('study_id').itertuples():ax.plot([0,1,2],[r.M0,r.M1,r.M2],color='#89979F',lw=.7,marker='o',ms=2.5,alpha=.9)
    mean=one(data(RN+'rna/held_out_summary.tsv'),endpoint=endpoint)
    vals=[mean.M0,mean.M1,mean.M2]
    ax.plot([0,1,2],vals,color=HLA,lw=1.5,marker='D',ms=4.5)
    for i,v in enumerate(vals):ax.annotate(f'{v:.3f}',(i,v),xytext=(5,6),textcoords='offset points',fontsize=8,color=HLA)
    ax.axhline(0,c='#BBC5CA',lw=.5,ls='--');ax.set(xticks=[0,1,2],xticklabels=MODEL_LABELS,ylabel='Expression-rank R²',xlim=(-.12,2.3))
    ax.margins(y=.20)

def figure2():
    f=figure(2,160)
    ax=panel(f,'A','Four expression scores',(1,0,82,59),left=28)
    d=normalized(data(R5+'rna_context_summary.tsv'));forest(ax,['FOLR2-related','Inflammatory','Interferon, 5 genes','Lysosomal'])
    for i,pr in enumerate(PROGRAMS+['interferon_response','lysosomal']):
        for ep,off in [('legacy_HLAII',-.13),('DR',.13)]:point(ax,i+off,one(d,program=pr,endpoint=ep),[HLA,SPP,GREY,GREY][i],open_=ep=='DR')
    ax=panel(f,'B','Background-adjusted HLA-II',(86,0,83,59),left=31)
    d=data(RN+'rna/conditional_summary.tsv');forest(ax,['','Base','+ C1Q','Fully adjusted','','Base','+ C1Q','Fully adjusted'])
    for i,pr in enumerate(PROGRAMS):
        ax.text(-.60,4*i,SCORE_LABELS[i],transform=ax.get_yaxis_transform(),va='center',fontsize=8,fontweight='bold',color=[HLA,SPP][i])
        for j,model in enumerate(['base','C1Q_adjusted','expanded']):point(ax,4*i+j+1,one(d,program=pr,endpoint='HLAII',model=model),[HLA,SPP][i],marker=['o','s','D'][j])
    ax=panel(f,'C','Nine source studies',(1,62,82,89),left=29,bottom=19)
    d=subset(data(RN+'rna/conditional_studies.tsv'),endpoint='HLAII');studies=sorted(d.study_id.unique())
    vals=np.empty((9,4));ns=[]
    for i,study in enumerate(studies):
        for j,(pr,model) in enumerate([(p,m) for p in PROGRAMS for m in ['base','expanded']]):
            r=one(d,study_id=study,program=pr,model=model);vals[i,j]=r.rho
        ns.append(int(r.n_patients))
    cmap=LinearSegmentedColormap.from_list('conditional',[SPP,'#FAFAF8',HLA]);im=ax.imshow(vals,cmap=cmap,vmin=-1,vmax=1,aspect='auto')
    ax.set(yticks=range(9),yticklabels=[f'{short(s)} ({n})' for s,n in zip(studies,ns)],xticks=range(4),xticklabels=['Base','Full','Base','Full'])
    ax.tick_params(length=0,pad=2)
    for i in range(9):
        for j in range(4):ax.text(j,i,f'{vals[i,j]:.2f}',ha='center',va='center',fontsize=8,color='white' if abs(vals[i,j])>.65 else INK)
    ax.text(.25,-.15,'FOLR2-related',transform=ax.transAxes,ha='center',fontsize=8)
    ax.text(.80,-.15,'Inflammatory',transform=ax.transAxes,ha='center',fontsize=8)
    cbax=f.add_axes([31/170,14/160,47/170,2/160]);cb=f.colorbar(im,cax=cbax,orientation='horizontal',ticks=[-1,0,1]);cb.ax.tick_params(length=2,pad=1)
    ax=panel(f,'D','Individual genes: base model',(86,62,83,51),left=23)
    genes=['FOLR2','LYVE1','SELENOP','IL1B','S100A8','S100A9'];forest(ax,[g+' (49)' if g=='LYVE1' else g for g in genes])
    d=normalized(data(R5+'rna_context_sensitivity_summary.tsv'))
    for i,g in enumerate(genes):point(ax,i,one(d,representation='lognorm',program=g,endpoint='legacy_HLAII'),HLA if i<3 else SPP)
    ax=panel(f,'E','Inflammatory genes: full model',(86,116,83,35),left=23)
    forest(ax,['IL1B','S100A8','S100A9'],(-.4,.2));d=normalized(data(RS+'rna/component_summary.tsv'))
    for i,g in enumerate(['IL1B','S100A8','S100A9']):point(ax,i,one(d,resource='Atlas',gene=g),SPP)
    key(f,[('Six-gene HLA-II (A)',INK,'o',False),('DR (A)',INK,'o',True)],y=0)
    save(f)

def figure3():
    f=figure(3,164);d=data(R6+'rna_summary.tsv')
    ax=panel(f,'A','Matched cells: patient differences',(1,0,82,51),left=17,bottom=12, right=29)
    p=record(subset(data(R6+'rna_patient_effects.tsv'),analysis='matched',endpoint='legacy_HLAII'))
    ax.axhline(0,c='#BBC5CA',lw=.55,ls='--');ax.set(xticks=[0,1],xticklabels=['FOLR2-related\n(43)','Inflam.\n(46)'],ylabel='HLA-II rank difference',xlim=(-.4,1.4))
    for i,pr in enumerate(PROGRAMS):
        g=p[p.program.eq(pr)].sort_values(['study_id','donor_id']);x=i+np.random.default_rng(20260910).uniform(-.13,.13,len(g));ax.scatter(x,g.effect,s=9,c=[HLA,SPP][i],alpha=.6,lw=0)

    bx=f.add_axes([57/170,1-38/164,23/170,23/164]);bx.axhline(0,c='#BBC5CA',lw=.5,ls='--');bx.set(xticks=[0,1],xticklabels=['FOLR2-\nrelated','Inflam.'],xlim=(-.5,1.5));bx.tick_params(axis='x',labelsize=8)
    f.text(57/170,1-6/164,'Equal-study\nsummary',fontsize=8,va='top')
    f.text(57/170,1-49/164,'◆ HLA-II   ◇ DR',fontsize=8,va='top')
    for i,pr in enumerate(PROGRAMS):
        for ep,off in [('legacy_HLAII',-.12),('DR',.12)]:vpoint(bx,i+off,one(d,analysis='matched',program=pr,endpoint=ep),[HLA,SPP][i],open_=ep=='DR',marker='D')
    lo=min(ax.get_ylim()[0],bx.get_ylim()[0]);hi=max(ax.get_ylim()[1],bx.get_ylim()[1]);ax.set_ylim(lo,hi);bx.set_ylim(lo,hi);bx.set_yticks([-.2,0,.2],labels=['−0.2','0','0.2']);bx.yaxis.tick_right();bx.tick_params(axis='y',pad=2)
    ax=panel(f,'B','Higher-SPP1 range · 41 patients',(86,0,83,51),left=30,bottom=12);gene_sets(ax,d,analysis='high_spp1')
    ax=panel(f,'C','Additional Atlas · 14 patients',(1,54,82,53),left=29,bottom=12)
    forest(ax,['SPP1','FOLR2-related','Inflammatory'],(-.6,.65));s=normalized(data(R5+'additional_source_relationship_summary.tsv'))
    for i,target in enumerate(['SPP1']+PROGRAMS):
        for ep,off in [('legacy_HLAII',-.12),('DR',.12)]:point(ax,i+off,one(s,target=target,endpoint=ep),[SPP,HLA,SPP][i],open_=ep=='DR')
    ax=panel(f,'D','Reprocessed resources: fully adjusted associations',(86,54,83,53),left=42,bottom=15,top=13)
    forest(ax,['FOLR2-related: HLA-II','FOLR2-related: DR','Inflam.: HLA-II','Inflam.: DR'],(-.5,.6));s=normalized(data(RS+'replication/primary_eight_comparisons.tsv'))
    for i,(pr,ep) in enumerate([(p,e) for p in PROGRAMS for e in ['HLAII','DR']]):
        for cohort,off,op in [('GSE132465',-.13,False),('GSE200997',.13,True)]:point(ax,i+off,one(s,cohort=cohort,program=pr,endpoint=ep),HLA if i<2 else SPP,open_=op,marker='s')
    f.text(130/170,1-105/164,'■ GSE132465   □ GSE200997',fontsize=8,ha='center')
    ax=panel(f,'E','HLA-II information across held-out studies',(1,111,168,45),left=22,bottom=11);study_trajectories(ax,'HLAII')
    key(f,[('Six-gene HLA-II (B–C)',INK,'o',False),('DR (B–C)',INK,'o',True),('Equal-study mean (E)',HLA,'D',False)],y=0)
    save(f)

def figure5():
    f=figure(5,155);d=data(RN+'protein/quartile_patients.tsv').sort_values('patient_id');sm=data(RN+'protein/quartile_summary.tsv')
    ax=panel(f,'A','Local T cells in low / high groups',(1,0,82,59),left=17,bottom=12)
    record(d)
    for r in d.itertuples():ax.plot([0,1],np.array([r.low_T_fraction,r.high_T_fraction])*100,c='#A8B7C2',lw=.7,marker='o',ms=2.5)
    ax.plot([0,1],d[['low_T_fraction','high_T_fraction']].mean().to_numpy()*100,c=T,lw=1.6,marker='D',ms=5)
    ax.set(xticks=[0,1],xticklabels=['Low HLA-DR','High HLA-DR'],ylabel='Local T cells (%)',xlim=(-.25,1.25));ax.margins(y=.12)
    ax=panel(f,'B','High − low: patient differences',(86,0,83,59),left=17,bottom=12)
    record(d);ax.axvline(0,c='#BBC5CA',lw=.55,ls='--');y=np.random.default_rng(20260921).uniform(0,13,len(d));ax.scatter(d.effect,y,c=T,s=16,alpha=.75)
    r=one(sm);point(ax,16,r,T,marker='D');ax.set(yticks=[6.5,16],yticklabels=['14 patients','Mean'],ylim=(18,-1),xlabel='T-cell difference (pp)',xlim=(-2.9,15),xticks=[-2.5,0,5,10,15])
    ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False)
    ax.text(.97,.05,'2.56 pp (0.93–4.69)',transform=ax.transAxes,ha='right',fontsize=8)
    ps=data(R6+'protein_summary.tsv')
    ax=panel(f,'C','HLA-DR and total T cells',(1,64,82,44),left=33)
    forest(ax,['Primary cells','Grid cells: before','Grid cells: after','+ FOLR2'],(-.04,.20))
    s=normalized(data(R5+'protein_neighborhood_summary.tsv'));point(ax,0,one(s,definition='patient_crossfit',neighborhood='T_cell',k=20,adjustment='SPP1'),T)
    for y,adj in [(1,'grid4_same_frame'),(2,'grid4')]:point(ax,y,one(ps,definition='patient_crossfit',relation='HLADR_totalT',site='all',adjustment=adj),T,open_=y==2)
    point(ax,3,one(ps,definition='patient_crossfit',relation='HLADR_totalT_FOLR2',site='all',adjustment='SPP1'),T,marker='s')
    ax=panel(f,'D','T-cell subtype composition',(86,64,83,44),left=18)
    forest(ax,['CD4','CD8','Treg'],(-.1,.2))
    for i,rel in enumerate(['HLADR_CD4T','HLADR_CD8T','HLADR_Treg']):
        for adj,off in [('SPP1',-.13),('SPP1_totalT',.13)]:point(ax,i+off,one(ps,definition='patient_crossfit',relation=rel,site='all',adjustment=adj),T,open_=adj=='SPP1_totalT')
    ax=panel(f,'E','T-cell identification and continuous CD3',(1,112,168,31),left=62,bottom=8)
    forest(ax,['CD3-gated T cells','CD3-gated T: higher SPP1','Mean neighbouring CD3'],(-.06,.18));s=normalized(data(R5+'protein_neighborhood_sensitivity_summary.tsv'))
    for i,(sub,exposure) in enumerate([('all','marker_T_fraction'),('SPP1_upper_half','marker_T_fraction'),('all','neighbor_CD3_rank')]):point(ax,i,one(s,subset=sub,exposure=exposure,adjustment='SPP1'),T)
    key(f,[('SPP1 adjustment (D)',T,'o',False),('+ Total T-cell proportion (D)',T,'o',True)],y=0);save(f)

def figure1():
    f=figure(1,150);ax=panel(f,'A','Study framework',(1,0,168,58),left=1,bottom=0,top=8,right=1);ax.axis('off');ax.set(xlim=(0,1),ylim=(0,1))
    for x,w,title,c in [(0,.60,'Single-cell RNA',HLA),(.63,.17,'Spatial protein',T),(.83,.17,'Treatment RNA',SPP)]:
        ax.plot([x,x+w],[.93,.93],color=c,lw=1.2);ax.text(x,.98,title,color=c,fontweight='bold',fontsize=8.5,va='bottom')
    def text(x,y,s,c=INK):ax.text(x,y,s,fontsize=8,va='top',color=c)
    text(0,.82,'Discovery\n22 pairs · 3 studies');text(.23,.82,'External Atlas\n77 pairs · 10 studies')
    ax.annotate('',xy=(.245,.41),xytext=(.245,.60),arrowprops={'arrowstyle':'->','color':HLA,'lw':.9})
    text(.265,.48,'Macrophage subset\n51 pairs · 9 studies\nTumour macrophage associations',HLA)
    text(0,.28,'Paired tumour /\nnon-neoplastic tissue')
    text(.23,.18,'Additional Atlas: 14 patients · 5 studies',HLA)
    text(.63,.82,'CODEX\n14 patients\n21 regions');text(.63,.38,'FOLR2 / HLA-DR\nLocal T cells')
    text(.83,.82,'Exploratory\n20 patients;\npaired pre/post\nsamples',SPP);text(.83,.37,'Myeloid RNA\nTumour regression')
    core=json.loads(frozen('results/atlas/manuscript_core_numbers.json').read_text(encoding='utf-8'))
    ax=panel(f,'B','Paired-tissue SPP1 enrichment',(1,62,82,36),left=29)
    forest(ax,['Discovery (22)','External (77)'],(-3,50),'Detection difference (pp)')
    source_row=pd.DataFrame([core['discovery']]);source_row.attrs['source']='results/atlas/manuscript_core_numbers.json';record(source_row,'Discovery equal-study summary')
    point(ax,0,source_row.iloc[0],INK,marker='D',scale=100)
    r=one(data(OR+'figure1_external_summary.tsv'),feature='SPP1');point(ax,1,r,SPP,marker='D',scale=100,cols=('equal_study_estimate','hierarchical_bootstrap_ci_low','hierarchical_bootstrap_ci_high'))
    ax=panel(f,'C','Common depth · 73 pairs',(86,62,83,36),left=29)
    forest(ax,['Observed','1,500 UMI'],(-3,50),'Detection difference (pp)');d=record(data(OR+'figure1_depth_summary.tsv'))
    for i,r in d.iterrows():point(ax,i,r,SPP,scale=100,cols=('equal_study_estimate','hierarchical_bootstrap_ci_low','hierarchical_bootstrap_ci_high'))
    ax=panel(f,'D','SPP1 and CXCL9 across HLA-II measurements',(1,102,168,40),left=31)
    forest(ax,['Six-gene HLA-II','DR','DP','DQ'],(-.5,.3));d=normalized(data(R5+'rna_within_summary.tsv'))
    for i,ep in enumerate(['legacy_HLAII','DR','DP','DQ']):
        for target,off,c,m in [('SPP1',-.13,SPP,'o'),('CXCL9',.13,T,'^')]:point(ax,i+off,one(d,sample_type='tumor',target=target,endpoint=ep),c,marker=m)
    key(f,[('SPP1 · 51 patients (D)',SPP,'o',False),('CXCL9 · 50 patients (D)',T,'^',False)],y=0);save(f)

def figure4():
    f=figure(4,164);cells=data(R6+'protein_spatial_cells.tsv.gz');s=cells[cells.region.eq('reg020')].copy();m=s[s.marker_gate].copy()
    x0,x1,y0,y1=s.x.min(),s.x.max(),s.y.min(),s.y.max();win=[x0+.325*(x1-x0),x0+.675*(x1-x0),y0+.325*(y1-y0),y0+.675*(y1-y0)]
    cmap=LinearSegmentedColormap.from_list('protein',['#E4EFED',HLA,'#123E46']);maps=[]
    for j,marker in enumerate(['HLADR','FOLR2']):
        letter='AB'[j];ax=panel(f,letter,'HLA-DR' if j==0 else 'FOLR2',(1+j*85,0,83,64),left=1,top=10,bottom=8,right=1)
        ax.remove();rank=rankdata(m[marker],method='average')/(len(m)+1)
        record(s[['region','patient_id','x','y','marker_gate','author_cell_type',marker]],'Region centroids; marker ranks computed within the 802 gated macrophages')
        for k,zoom in enumerate([False,True]):
            ax=f.add_axes([(2+j*85+k*41)/170,1-55/f._height,39/170,43/f._height])
            mask=((s.x>=win[0])&(s.x<=win[1])&(s.y>=win[2])&(s.y<=win[3])) if zoom else np.ones(len(s),bool)
            bg=s[mask];mmask=((m.x>=win[0])&(m.x<=win[1])&(m.y>=win[2])&(m.y<=win[3])) if zoom else np.ones(len(m),bool)
            mm=m[mmask];tt=bg[bg.author_cell_type.isin(['CD4T','CD8T','Treg'])]
            ax.scatter(bg.x,bg.y,s=.65 if zoom else .2,c='#D3DCE1',lw=0,alpha=.55,rasterized=True)
            pts=ax.scatter(mm.x,mm.y,c=rank[mmask],s=14 if zoom else 3.5,vmin=0,vmax=1,cmap=cmap,lw=0,rasterized=True,zorder=4)
            ax.scatter(tt.x,tt.y,facecolors='none',edgecolors=T,marker='o',s=5 if zoom else 1.7,lw=.4 if zoom else .27,alpha=.6,rasterized=True,zorder=3)
            ax.set(xlim=win[:2] if zoom else [x0,x1],ylim=win[2:] if zoom else [y0,y1],xticks=[],yticks=[])
            ax.set_aspect('equal');ax.spines[['left','bottom']].set_visible(False);ax.set_xlabel('Same-window zoom' if zoom else 'Full region',labelpad=3)
            if not zoom:ax.add_patch(Rectangle((win[0],win[2]),win[1]-win[0],win[3]-win[2],fc='none',ec=INK,lw=.7))
        maps.append({'marker':marker,'region':'reg020','patient':'33074','n_cells':len(s),'n_macrophages':len(m),'rank_denominator':len(m)+1,'window':win,'orientation':'deposited x right, y up','window_rule':'central 35% of full coordinate range in each dimension','rank_sha256':hashlib.sha256(rank.tobytes()).hexdigest(),'full_and_zoom_use_identical_ranks':True})
    cax=f.add_axes([53/170,1-65/f._height,64/170,2/f._height]);cb=f.colorbar(pts,cax=cax,orientation='horizontal',ticks=[0,.5,1]);cb.ax.tick_params(length=2,pad=1)
    f.text(.5,1-72/f._height,'Protein percentile rank within the same gated macrophages',ha='center',fontsize=8)
    f.text(.5,1-77/f._height,'reg020 · patient 33074 · Centroid reconstruction · Open circles: T cells',ha='center',fontsize=8)
    ps=data(R6+'protein_summary.tsv');pa=data(R6+'protein_panel_summary.tsv')
    ax=panel(f,'C','FOLR2–HLA-DR across definitions',(1,82,86,66),left=32,bottom=17)
    forest(ax,['Lineage gate','Anchors withheld','Anchors retained','Author labels'],(-.2,.37))
    for i,de in zip([0,1,3],DEFS):
        point(ax,i-.12,one(ps,definition=de,relation='FOLR2_HLADR',adjustment='SPP1',site='all'),HLA)
        point(ax,i+.12,one(pa,definition=de,relation='FOLR2_HLADR'),HLA,open_=True)
    point(ax,2,one(data(RN+'protein/anchor_diagnostic_summary.tsv'),definition='retained_anchor_classifier'),HLA)
    f.text(5/170,1-143/f._height,'FOLR2 phenotype recognition: 22.0% → 76.1%',fontsize=8)
    ax=panel(f,'D','Direct SPP1–HLA-DR',(90,82,79,31),left=31,bottom=7,top=8)
    forest(ax,['Main classifier','Author labels','Lineage gate'],(-.22,.38));d=normalized(data(R5+'protein_correlation_summary.tsv'))
    for i,de in enumerate(['patient_crossfit','author_macrophage','marker_gate']):
        for adj,off in [('none',-.13),('quadratic',.13)]:point(ax,i+off,one(d,definition=de,adjustment=adj),SPP,open_=adj=='quadratic')
    f.text(129/170,1-119/f._height,'● Unadjusted   ○ Panel-adjusted',ha='center',fontsize=8,color=SPP)
    ax=panel(f,'E','Local T cells: lineage gate',(90,124,79,24),left=28,bottom=8,top=7)
    forest(ax,['FOLR2–T','HLA-DR–T'],(-.05,.2))
    for i,rel in enumerate(['FOLR2_totalT','HLADR_totalT_FOLR2']):point(ax,i,one(ps,definition='marker_gate',relation=rel,adjustment='SPP1',site='all'),HLA if i==0 else T)
    key(f,[('SPP1-adjusted (C)',HLA,'o',False),('+ Panel adjustment (C)',HLA,'o',True)],y=0)
    js(REPORT/'map_display_definition.json',maps);save(f)

def clinical_endpoints(ax,analysis):
    d=data(OR+'figure4_clinical_associations.tsv');forest(ax,list(FEATURES.values()),(-1.02,1.02),'Correlation with regression')
    for i,ep in enumerate(FEATURES):point(ax,i,one(d,analysis=analysis,feature=ep),SPP if ep=='spp1_gene' else HLA if ep=='surface_mhcii_heterodimers' else GREY,cols=('rho','ci_low','ci_high'))

def figure6():
    f=figure(6,176);ax=panel(f,'A','Seven treatment-change measurements',(1,0,168,44),left=57,bottom=8,top=7);clinical_endpoints(ax,'crc20_delta')
    specs=[('eligible_myeloid','CRC_all_available','Whole myeloid (20)'),('eligible_myeloid','CRC_MMR_regimen_adjusted','MMR / regimen (20)'),('eligible_myeloid','dMMR_monotherapy','dMMR mono. (14)'),('eligible_myeloid','CRC_min20','Whole ≥20 cells (16)'),('macrophage_lineage','CRC_all_available','Mono/mac. (20)'),('macrophage_lineage','CRC_min20','Mono/mac. ≥20 (10)')]
    d=normalized(data(R5+'clinical_alignment_associations.tsv'))
    for j,ep in enumerate(['delta_SPP1','delta_heterodimer']):
        ax=panel(f,'BC'[j],'SPP1 change' if j==0 else 'HLA-II heterodimer change',(1+85*j,47,83,40),left=39,bottom=9,top=8)
        forest(ax,[s[2] for s in specs],(-1.02,1.02),'Correlation with regression')
        for i,(comp,an,_) in enumerate(specs):point(ax,i,one(d,compartment=comp,analysis=an,endpoint=ep),SPP if j==0 else HLA,open_=comp=='macrophage_lineage')
    ax=panel(f,'D','Heterodimer change and regression in the same 20 patients',(1,90,168,44),left=18,bottom=9,top=9);ax.remove()
    d=data(R5+'clinical_lineage_patient_deltas.tsv');parts=[]
    for comp in ['eligible_myeloid','macrophage_lineage']:parts.append(record(subset(d,compartment=comp)))
    assert len(parts[0])==len(parts[1])==20 and set(parts[0].patient_id)==set(parts[1].patient_id)
    x=pd.concat(parts).delta_heterodimer;y=pd.concat(parts).tumor_regression_ratio*100
    xlim=(x.min()-.10*(x.max()-x.min()),x.max()+.10*(x.max()-x.min()));ylim=(y.min()-9,y.max()+9)
    for j,(g,label,col) in enumerate(zip(parts,['Whole myeloid','Monocyte / macrophage'],[HLA,SPP])):
        ax=f.add_axes([(19+85*j)/170,1-125/176,58/170,26/176]);ax.scatter(g.delta_heterodimer,g.tumor_regression_ratio*100,s=15,c=col,lw=0,alpha=.8)
        ax.axvline(0,c='#C5CDD2',lw=.5);ax.set(xlim=xlim,ylim=ylim,xlabel='Heterodimer Δ [log(1 + CPM)]',ylabel='Regression (%)' if j==0 else '')
        ax.text(0,1.04,label,transform=ax.transAxes,va='bottom',fontsize=8,color=col)
    ax=panel(f,'E','Direct compartment differences',(1,139,83,29),left=26,bottom=11,top=8)
    forest(ax,['SPP1','Heterodimer'],(-.35,1),'Difference in correlation\n97.5% CI');d=data(R5+'clinical_dependent_lineage_contrasts.tsv')
    for i,ep in enumerate(['delta_SPP1','delta_heterodimer']):point(ax,i,one(d,endpoint=ep),[SPP,HLA][i],cols=('rho_difference','bonferroni_ci97_5_low','bonferroni_ci97_5_high'))
    ax=panel(f,'F','Adjustment for baseline expression',(86,139,83,29),left=46,bottom=8,top=8)
    forest(ax,BASELINE_ROWS,(-.85,.85),'Correlation with regression');d=data(RN+'clinical/baseline_sensitivity.tsv')
    for i,(ep,comp) in enumerate([(e,c) for e in ['SPP1','heterodimer'] for c in ['eligible_myeloid','macrophage_lineage']]):
        r=one(d,analysis='all_available',endpoint=ep,compartment=comp);col=SPP if ep=='SPP1' else HLA
        ax.plot([r.change_regression_rho,r.baseline_adjusted_change_regression_rho],[i-.18,i+.18],c=col,lw=.6)
        ax.plot(r.change_regression_rho,i-.18,'o',c=col,ms=3.8);ax.plot(r.baseline_adjusted_change_regression_rho,i+.18,'o',mfc='white',mec=col,ms=3.8)
    key(f,[('Before baseline adjustment (F)',INK,'o',False),('After baseline adjustment (F)',INK,'o',True)],y=0);save(f)


def archived_supplement(code, source, family):
    """Render S1 or S4 from the same rows used by the original workflow."""
    matplotlib.rcdefaults()
    plt.rcParams.update(FIGURE_STYLE)
    plt.rcParams.update({'font.family': family, 'pdf.compression': 9})
    rows = pd.read_csv(source, low_memory=False, float_precision='round_trip')
    panels = {key[-1]: table.dropna(axis=1, how='all') for key, table in
              rows.groupby('Figure panel') if key.startswith('Figure_' + code)}
    counts = {'S1': [15, 18, 6, 51, 4], 'S4': [12, 12, 168]}
    assert [len(panels[k]) for k in sorted(panels)] == counts[code]
    f = {'S1': supplementary1, 'S4': supplementary4}[code](panels)
    # Keep the print tick positions independent of the local font metrics.
    ticks = {'S1': [range(-40, 101, 20), (0, 50, 100), range(-10, 41, 10),
                    range(0, 101, 20), (0, 10, 20)],
             'S4': [(0, .2), (-.1, 0, .1, .2), np.linspace(0, 1, 6)]}
    for ax, positions in zip(f.axes, ticks[code], strict=True):
        ax.set_xticks(positions)
    if code == 'S1':
        f.axes[3].set_yticks([0, 50, 100])
    # Figure coordinates in millimetres, before placement on the supplement page.
    positions = {'S1': [(48.990, 52.485), (75.381, 78.855), (102.555, 105.943)],
                 'S4': [(45.691, 49.088), (75.698, 79.116), (104.917, 108.280)]}
    legend = f.legends[0]
    for line, label, (x, tx) in zip(legend.legend_handles, legend.texts, positions[code], strict=True):
        line.set_markevery(None)
        line.set_data([x / 170], [4.1231 / f._height])
        line.set_transform(f.transFigure)
        f.add_artist(line)
        f.text(tx / 170, 3.0895 / f._height, label.get_text(), fontsize=8)
    legend.remove()
    return f


def supplementary1(panels=None):
    f=figure('S1',179);ax=panel(f,'A','SPP1 enrichment by source study',(1,0,168,65),left=42,bottom=9,top=9)
    if panels is None:
        d = record(data(OR+'figure1_study_effects.tsv'))
        discovery = json.loads(frozen('results/atlas/manuscript_core_numbers.json').read_text(encoding='utf-8'))['discovery']
        atlas = data(OR+'figure1_external_summary.tsv')
    else:
        a = panels['A']
        d = a[a.study.notna()].copy()
        d['n_pairs'] = d.n_pairs.astype(int)
        discovery = one(a, n=22)
        atlas = a[a.equal_study_estimate.notna()]
    labels=[];rows=[]
    for group in ['Discovery','External']:
        for r in d[d.cohort.eq(group)].itertuples():labels.append(f'{short(r.study)} ({r.n_pairs})');rows.append((r.estimate,r.ci_low,r.ci_high,group,False))
        if group=='Discovery':
            v = tuple(discovery[k] for k in ('estimate', 'ci_low', 'ci_high'))
            if panels is None:
                source_row = pd.DataFrame([discovery])
                source_row.attrs['source'] = 'results/atlas/manuscript_core_numbers.json'
                record(source_row, 'Discovery equal-study summary')
        else:r=one(atlas,feature='SPP1');v=(r.equal_study_estimate,r.hierarchical_bootstrap_ci_low,r.hierarchical_bootstrap_ci_high)
        labels.append(('Atlas' if group=='External' else group)+' mean');rows.append((*v,group,True))
    forest(ax,labels,(-40,105),'SPP1 detection difference (pp)')
    for i,(v,l,h,g,pool) in enumerate(rows):point(ax,i,pd.Series({'estimate':v,'ci_low':l,'ci_high':h}),SPP if g=='External' else INK,marker='D' if pool else 'o',scale=100)
    ax=panel(f,'B','Depth standardization by study',(1,69,82,52),left=28,top=10,bottom=9)
    d = panels['B'] if panels is not None else data(OR+'figureS1_depth_studies.tsv')
    studies = sorted(d.study.unique())
    forest(ax, [short(s) for s in studies], (-40, 105), 'SPP1 difference (pp)')
    for i,s in enumerate(studies):
        for met,off in [('observed_detection',-.13),('fixed_depth_detection',.13)]:point(ax,i+off,one(d,study=s,metric=met),SPP,open_=met=='observed_detection',scale=100)
    ax=panel(f,'C','Expression and composition terms',(86,69,83,52),left=28)
    forest(ax,['SPP1: total','Within type','Composition','HLA-II: total','Within type','Composition'],(-10,43),'Detection difference (pp)')
    d = panels['C'] if panels is not None else data(OR+'figure1_lineage_components.tsv')
    for j,ep in enumerate(['SPP1','apc_mhcii']):
        for i,term in enumerate(['total_difference','within_lineage_component','composition_component']):point(ax,3*j+i,one(d,feature=ep,component=term),[SPP,HLA][j],scale=100,cols=('equal_study_estimate','hierarchical_bootstrap_ci_low','hierarchical_bootstrap_ci_high'))
    ax=panel(f,'D','Shared-state coverage · 16 / 51 pairs',(1,125,82,46),left=19,bottom=10)
    support = panels['D'] if panels is not None else data(OR+'figureS2_state_support.tsv')
    d = record(subset(support, k=4, mincell=5))
    if panels is not None:
        assert len(d) == 51 and d.donor_id.nunique() == 51 and d.eligible.sum() == 16
    for flag,c,m in [(False,GREY,'x'),(True,T,'o')]:
        g=d[d.eligible.eq(flag)];ax.scatter(g.normal_coverage*100,g.tumor_coverage*100,c=c,s=14,marker=m,alpha=.7,lw=.7)
    ax.axvline(70,c=GREY,ls='--',lw=.55);ax.axhline(70,c=GREY,ls='--',lw=.55);ax.set(xlabel='Normal coverage (%)',ylabel='Tumour coverage (%)',xlim=(-3,103),ylim=(-3,103))
    ax=panel(f,'E','Within-state SPP1 differences',(86,125,83,46),left=29,top=14)
    f.text((89.709 if panels is not None else 91)/170,1-134/f._height,'Min. cells per state per tissue',fontsize=8)
    forest(ax,['3 states; ≥5','4 states; ≥5','6 states; ≥5','4 states; ≥10'],(-2,24),'Within-state difference (pp)')
    d = panels['E'] if panels is not None else data(OR+'figure2_state_decomposition.tsv')
    for i,(k,n) in enumerate([(3,5),(4,5),(6,5),(4,10)]):point(ax,i,one(d,endpoint='SPP1',component='within',k=k,mincell=n),SPP,scale=100,marker='D' if i==1 else 'o')
    key(f,[('Observed (B)',SPP,'o',True),('1,500 UMI (B)',SPP,'o',False),('Eligible pairs (D)',T,'o',False)],y=0)
    if panels is not None:
        return f
    save(f)

def supplementary2():
    f=figure('S2',188);ax=panel(f,'A','SPP1 and CXCL9 across RNA specifications',(1,0,168,59),left=49,bottom=8,top=10);d=normalized(data(OR+'figureS3_normalization.tsv'))
    specs=[(s,t,m) for s in ['raw_counts','total_umi','target_excluded_umi'] for t,m in [(False,False),(True,False),(False,True),(True,True)]]
    labels=[f'{dict(raw_counts="Counts",total_umi="Total UMI",target_excluded_umi="Excluded UMI")[s]} / '+('state' if t else 'no state')+(' / ≥5+' if m else '') for s,t,m in specs]
    ax.remove();a=f.add_axes([50/170,1-51/f._height,52/170,41/f._height]);b=f.add_axes([113/170,1-51/f._height,53/170,41/f._height])
    for ax,ep,col,lab in [(a,'spp1_z',SPP,'SPP1'),(b,'cxcl9_z',T,'CXCL9')]:
        forest(ax,labels if ax==a else ['']*12,(-.5,.12) if ax==a else (-.1,.32))
        ax.text(.97,.98,lab,transform=ax.transAxes,ha='right',va='top',color=col,fontsize=8)
        for i,(s,t,m) in enumerate(specs):point(ax,i,one(d,scale=s,adjust_states=t,min5=m,endpoint=ep),col)
    ax=panel(f,'B','Individual HLA-II transcripts',(1,62,82,43),left=24,top=9,bottom=8)
    genes=['HLA-DRA','HLA-DRB1','HLA-DPA1','HLA-DPB1','HLA-DQA1','HLA-DQB1','CD74','CIITA'];forest(ax,genes,(-.5,.2));d=normalized(data(R5+'rna_within_summary.tsv'))
    for i,g in enumerate(genes):point(ax,i,one(d,sample_type='tumor',target='SPP1',endpoint=g),SPP)
    ax=panel(f,'C','Gene omissions from fixed scores',(86,62,83,43),left=30,top=9,bottom=8)
    genes=['FOLR2','LYVE1','SELENOP','IL1B','S100A8','S100A9'];forest(ax,['Without '+g for g in genes]);d=normalized(data(R5+'rna_context_sensitivity_summary.tsv'))
    for i,g in enumerate(genes):point(ax,i,one(d,representation='lognorm',program=PROGRAMS[i//3]+'_without_'+g,endpoint='legacy_HLAII'),HLA if i<3 else SPP)
    ax=panel(f,'D','RNA expression representations',(1,110,82,39),left=31,top=9,bottom=9)
    reps=['lognorm','excluded_denominator','logcount','expected1500'];forest(ax,['Log-normalized','Target-excluded','Log-count','Expected detection'])
    for i,rep in enumerate(reps):
        for pr,off,col,mk in [(PROGRAMS[0],-.13,HLA,'o'),(PROGRAMS[1],.13,SPP,'^')]:point(ax,i+off,one(d,representation=rep,program=pr,endpoint='legacy_HLAII'),col,marker=mk)
    ax=panel(f,'E','Raw-count inflammatory components',(86,110,83,39),left=22,top=9,bottom=9)
    forest(ax,['IL1B','S100A8','S100A9'],(-.5,.2));d=normalized(data(RS+'rna/component_summary.tsv'))
    for i,g in enumerate(['IL1B','S100A8','S100A9']):
        for resource,off,op in [('GSE132465',-.13,False),('GSE200997',.13,True)]:point(ax,i+off,one(d,resource=resource,gene=g),SPP,open_=op,marker='s')
    ax=panel(f,'F','Within- and between-patient SPP1 relationships',(1,152,168,23),left=49,top=7,bottom=7)
    forest(ax,['HLA-II: within / between','DR: within / between'],(-1,1),'Correlation coefficient');within=normalized(data(R5+'rna_within_summary.tsv'));between=normalized(data(R5+'rna_between_summary.tsv'))
    for i,ep in enumerate(['legacy_HLAII','DR']):
        point(ax,i-.12,one(within,sample_type='tumor',target='SPP1',endpoint=ep),SPP)
        point(ax,i+.12,one(between,sample_type='tumor',endpoint=ep),GREY,open_=True)
    key(f,[('GSE132465 (E)',SPP,'s',False),('GSE200997 (E)',SPP,'s',True)],y=0);save(f)

def supplementary3():
    f=figure('S3',151);ax=panel(f,'A','Matching covariate balance',(1,0,82,51),left=42,top=10,bottom=11)
    forest(ax,['FOLR2-related: SPP1','FOLR2-related: CXCL9','FOLR2-related: depth','Inflam.: SPP1','Inflam.: CXCL9','Inflam.: depth'],(-1.7,1.7),'Standardized rank difference');d=data(R6+'rna_matching_balance.tsv')
    for i,pr in enumerate(PROGRAMS):
        for j,c in enumerate(['SPP1','CXCL9','background']):
            g=record(subset(d,program=pr,eligible=True,covariate=c));ax.scatter(g.before_standardized_rank_difference,np.full(len(g),3*i+j-.12),s=6,c=GREY,alpha=.4);ax.scatter(g.after_standardized_rank_difference,np.full(len(g),3*i+j+.12),s=6,c=HLA,alpha=.65)
    ax=panel(f,'B','Matched pairs per patient',(86,0,83,51),left=19,top=10,bottom=11);d=data(R6+'rna_coverage.tsv')
    for i,pr in enumerate(PROGRAMS):
        g=record(subset(d,analysis='matched',program=pr,eligible=True));x=i+np.random.default_rng(20260910).uniform(-.1,.1,len(g));ax.scatter(x,g.n_pairs,s=11,c=[HLA,SPP][i],alpha=.65);ax.plot([i-.17,i+.17],[g.n_pairs.median()]*2,c=INK,lw=1.)
    ax.set(xticks=[0,1],xticklabels=['FOLR2-related','Inflammatory'],ylabel='Matched cell pairs',yscale='log',xlim=(-.4,1.4))
    ax=panel(f,'C','DR information across held-out studies',(1,56,168,43),left=23,bottom=10,top=9);study_trajectories(ax,'DR')
    ax=panel(f,'D','Added scores: M2 − M1 in every held-out study',(1,105,168,37),left=18,bottom=14,top=8)
    d=data(RN+'rna/held_out_studies.tsv');studies=sorted(d.study_id.unique());ax.axhline(0,c=GREY,lw=.6,ls='--')
    for j,ep in enumerate(['HLAII','DR']):
        s=record(subset(d,endpoint=ep).sort_values('study_id'));ax.plot(np.arange(9)+(j-.5)*.12,s.M2_minus_M1,marker='o',mfc=HLA if j==0 else 'white',mec=HLA,ls='',ms=4)
    counts=data(RN+'rna/held_out_folds.tsv').set_index('held_out_study').n_test_patients
    ax.set(xticks=range(9),xticklabels=[short(s).replace(' ','\n')+f'\n(n={int(counts[s])})' for s in studies],ylabel='Δ rank R²',xlim=(-.5,8.5));ax.margins(y=.18)
    key(f,[('Before (A)',GREY,'o',False),('After (A)',HLA,'o',False),('HLA-II (D)',HLA,'o',False),('DR (D)',HLA,'o',True)],y=0);save(f)

def supplementary4(panels=None):
    f = figure('S4', 135)
    if panels is None:
        ps = baseline = data(R6+'protein_summary.tsv')
        pa = data(R6+'protein_panel_summary.tsv')
        d = data(RN+'protein/anchor_diagnostic_phenotypes.tsv')
    else:
        ps = panels['A']
        baseline = panels['B'][panels['B'].adjustment.eq('SPP1')]
        pa = panels['B'][panels['B'].adjustment.isna()]
        d = panels['C']
        assert len(baseline) == len(pa) == 6
        group_keys = ['patient_id', 'variant', 'author_cell_type']
        assert not d.duplicated(group_keys + ['assignment_group']).any()
        assert d.groupby(group_keys).n_cells.transform('sum').eq(d.total).all()
    ax=panel(f,'A','FOLR2 after spatial adjustment',(1,0,82,70),left=39,bottom=10,top=10)
    labels=[rel+': '+de for rel in ['HLA-DR','T cells'] for de in ['gate','FOLR2-excluded\nclassifier','author']];forest(ax,labels,(-.16,.38))
    for i,rel in enumerate(['FOLR2_HLADR','FOLR2_totalT']):
        for j,de in enumerate(DEFS):
            for adj,off in [('SPP1',-.13),('grid4',.13)]:point(ax,3*i+j+off,one(ps,definition=de,relation=rel,site='all',adjustment=adj),HLA if i==0 else T,open_=adj=='grid4')
    ax=panel(f,'B','T-cell links after panel adjustment',(86,0,83,70),left=40,bottom=10,top=10)
    labels=[rel+': '+de for rel in ['FOLR2','HLA-DR'] for de in ['gate','FOLR2-excluded\nclassifier','author']];forest(ax,labels,(-.16,.23))
    for i,rel in enumerate(['FOLR2_totalT','HLADR_totalT_FOLR2']):
        for j,de in enumerate(DEFS):
            point(ax,3*i+j-.13,one(baseline,definition=de,relation=rel,site='all',adjustment='SPP1'),HLA if i==0 else T)
            point(ax,3*i+j+.13,one(pa,definition=de,relation=rel),HLA if i==0 else T,open_=True)
    ax=panel(f,'C','Assignment of source macrophage phenotypes',(1,75,168,48),left=51,top=10,bottom=9)
    labels=[]
    for i,(ph,v) in enumerate([(p,v) for p in ['FOLR2_MACs','SPP1_MACs'] for v in ['remove_phenotype_anchors','retain_phenotype_anchors']]):
        labels.append(('FOLR2' if ph=='FOLR2_MACs' else 'SPP1')+': anchors '+('withheld' if v.startswith('remove') else 'retained'))
        g=record(subset(d,variant=v,author_cell_type=ph));counts=g.groupby('assignment_group').n_cells.sum();total=counts.sum();left=0
        for group,c in [('Macrophage',HLA),('Unassigned','#B4BDC3'),('Other lineage',SPP)]:
            fraction=counts.get(group,0)/total;ax.barh(i,fraction,left=left,color=c,height=.56)
            if fraction>.055:ax.text(left+fraction/2,i,f'{fraction:.1%}',ha='center',va='center',fontsize=8,color='white' if c!='#B4BDC3' else INK)
            left+=fraction
    ax.set(yticks=range(4),yticklabels=labels,xlim=(0,1),ylim=(3.6,-.6),xlabel='Cell-weighted assignment fraction');ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False)
    key(f,[('Macrophage (C)',HLA,'s',False),('Unassigned (C)','#B4BDC3','s',False),('Other lineage (C)',SPP,'s',False)],y=0)
    if panels is not None:
        return f
    save(f)

def supplementary5():
    f=figure('S5',151);ps=data(R6+'protein_summary.tsv')
    ax=panel(f,'A','Local spatial adjustment within each retained cell set',(1,0,168,35),left=35,top=9,bottom=9)
    forest(ax,['3 × 3 blocks','4 × 4 blocks','5 × 5 blocks'],(-.025,.19))
    for i,n in enumerate([3,4,5]):
        rows=[]
        for adj,off in [(f'grid{n}_same_frame',-.13),(f'grid{n}',.13)]:
            r=one(ps,site='all',definition='patient_crossfit',relation='HLADR_totalT',adjustment=adj);point(ax,i+off,r,T,open_=off>0);rows.append(r)
        ax.plot([rows[0].estimate,rows[1].estimate],[i-.13,i+.13],c=T,lw=.5,alpha=.6)
    ax=panel(f,'B','Tumour centre and invasive front',(1,40,82,43),left=27,top=10,bottom=10)
    forest(ax,['Centre (7)','Front (10)'],(-.06,.23))
    for i,site in enumerate(['CT','IF']):
        for adj,off in [('SPP1',-.13),('grid4',.13)]:point(ax,i+off,one(ps,site=site,definition='patient_crossfit',relation='HLADR_totalT',adjustment=adj),T,open_=adj=='grid4')
    ax=panel(f,'C','Neighbourhood size',(86,40,83,43),left=30,top=10,bottom=10)
    forest(ax,['10 neighbours','20 neighbours','30 neighbours'],(-.02,.22));d=normalized(data(R5+'protein_neighborhood_summary.tsv'))
    for i,k in enumerate([10,20,30]):point(ax,i,one(d,definition='patient_crossfit',adjustment='SPP1',neighborhood='T_cell',k=k),T)
    ax=panel(f,'D','Leave-one-patient summaries',(1,88,82,52),left=20,top=10,bottom=10)
    d=record(subset(data(R5+'protein_spatial_leave_patient_out.tsv'),neighborhood='T_cell').sort_values('omitted_patient'))
    ax.scatter(range(1,len(d)+1),d.backtransformed_estimate,c=T,s=15);ax.axhline(0,c=GREY,lw=.55,ls='--');ax.set(xlabel='Omitted CODEX patient',ylabel='Pooled partial correlation',ylim=(0,.15),xticks=range(1,15),xlim=(.5,14.5));ax.tick_params(axis='x',length=2,pad=2)
    ax=panel(f,'E','T-cell and epithelial neighbourhoods',(86,88,83,52),left=31,top=10,bottom=10)
    forest(ax,['Main classifier','Author labels','Lineage gate'],(-.18,.24));d=normalized(data(R5+'protein_neighborhood_summary.tsv'))
    for i,de in enumerate(['patient_crossfit','author_macrophage','marker_gate']):
        for neigh,off,col in [('T_cell',-.13,T),('epithelial',.13,GREY)]:point(ax,i+off,one(d,definition=de,neighborhood=neigh,k=20,adjustment='SPP1'),col,open_=neigh=='epithelial')
    key(f,[('Before spatial adjustment (A–B)',T,'o',False),('After spatial adjustment (A–B)',T,'o',True)],y=0);save(f)

def supplementary6():
    f=figure('S6',176);ax=panel(f,'A','Seven baseline measurements',(1,0,87,58),left=49,top=10,bottom=10)
    # Compact, biologically identical endpoint labels for the half-width panel.
    d=data(OR+'figure4_clinical_associations.tsv');labs=['SPP1','APOE / LGALS3 / TREM2','Six-gene HLA-II','Transcription factors','Processing / loading','HLA-II heterodimer','Costimulation']
    forest(ax,labs,(-1.02,1.02),'Correlation with regression')
    for i,ep in enumerate(FEATURES):point(ax,i,one(d,analysis='crc20_baseline_control',feature=ep),SPP if ep=='spp1_gene' else HLA if ep=='surface_mhcii_heterodimers' else GREY,cols=('rho','ci_low','ci_high'))
    ax=panel(f,'B','HLA-II transcript subtypes',(92,0,77,58),left=16,top=10,bottom=10)
    forest(ax,['DR','DP','DQ'],(-.6,1.0),'Correlation with regression');d=normalized(data(R5+'clinical_alignment_associations.tsv'))
    for i,ep in enumerate(['delta_DR','delta_DP','delta_DQ']):
        for comp,off in [('eligible_myeloid',-.13),('macrophage_lineage',.13)]:point(ax,i+off,one(d,compartment=comp,analysis='CRC_all_available',endpoint=ep),HLA,open_=comp=='macrophage_lineage')
    ax=panel(f,'C','Myeloid composition changes',(1,63,82,43),left=32,top=10,bottom=10)
    forest(ax,['Mono/macrophage','SPP1 macrophage','Dendritic','Neutrophil'],(-1,1),'Correlation with regression');d=record(normalized(data(R5+'clinical_composition_associations.tsv')))
    for i,r in d.iterrows():point(ax,i,r,HLA)
    ax=panel(f,'D','Direct ΔSPP1–ΔHLA relationships',(86,63,83,43),left=29,top=10,bottom=10)
    forest(ax,['Six-gene HLA-II','Heterodimer','DR','DP','DQ'],(-1,.6),'Correlation of changes');d=normalized(data(R5+'clinical_direct_delta_correlations.tsv'))
    for i,ep in enumerate(['delta_legacy_HLAII','delta_heterodimer','delta_DR','delta_DP','delta_DQ']):
        for comp,off in [('eligible_myeloid',-.13),('macrophage_lineage',.13)]:point(ax,i+off,one(d,endpoint=ep,analysis='CRC_all_available',compartment=comp),HLA,open_=comp=='macrophage_lineage')
    ax=panel(f,'E','Direct molecular contrasts',(1,111,82,55),left=43,top=9,bottom=12)
    forest(ax,['','','All patients (20)','Covariate-adjusted (20)','Coverage ≥20 cells (16)','','','','All patients (20)','Covariate-adjusted (20)','Coverage ≥20 cells (16)'],(-.65,1.7),'Difference in correlation\nwith regression (97.5% CI)');d=data(OR+'figureS5_direct_contrasts.tsv');ax.set_xticks([-.5,0,.5,1,1.5])
    for y,label in [(0,'SPP1 decline −\nAPOE/LGALS3/TREM2-score decline'),(6,'Heterodimer change −\ncostimulation change')]:ax.text(-1.11,y,label,transform=ax.get_yaxis_transform(),fontsize=8,va='center',fontweight='bold')
    for i,con in enumerate(['spp1_decline_minus_program_decline','heterodimer_minus_costimulation']):
        for j,an in enumerate(['crc20_delta','crc20_delta_adjusted','crc16_min20_delta']):point(ax,6*i+j+2,one(d,analysis=an,contrast=con),[SPP,HLA][i],open_=j>0,cols=('rho_difference','bonferroni_ci97_5_low','bonferroni_ci97_5_high'))
    ax=panel(f,'F','Post-treatment costimulation',(86,111,83,55),left=18,top=10,bottom=10)
    d=record(data(RN+'clinical/costimulation_patients.tsv'))
    for i,(val,col) in enumerate([(1,HLA),(0,GREY)]):
        g=d[d.pcr.eq(val)];x=i+np.random.default_rng(20260910).uniform(-.10,.10,len(g));ax.scatter(x,g.module_costimulation,s=23,c=col,lw=0);ax.plot([i-.18,i+.18],[g.module_costimulation.median()]*2,c=INK,lw=.9)
    ax.set(xticks=[0,1],xticklabels=['pCR (9)','Non-pCR (4)'],ylabel='Score [log(1 + CPM)]',xlim=(-.4,1.4));ax.margins(y=.15)
    key(f,[('Whole myeloid (B, D)',HLA,'o',False),('Monocyte / macrophage (B, D)',HLA,'o',True)],y=0);save(f)


def main():
    global REPORT, CURRENT
    parser=argparse.ArgumentParser();parser.add_argument('--figures',nargs='*');parser.add_argument('--report',type=Path);args=parser.parse_args()
    if args.report:REPORT=args.report.resolve()
    REPORT.mkdir(parents=True,exist_ok=True)
    if args.figures:
        selected={'Figure_'+n for n in args.figures}
        for filename,target,key in [('figure_manifest.json',FIGURES,'figure'),('panel_manifest.json',PANELS,'panel'),('plotted_source_records.json',RECORDS,'panel')]:
            path=REPORT/filename
            if path.exists():target.extend(r for r in json.loads(path.read_text(encoding='utf-8')) if not any(r[key]==n or r[key].startswith(n) and r[key][len(n):].isalpha() for n in selected))
        if (REPORT/'source_manifest.json').exists():SOURCES.update(json.loads((REPORT/'source_manifest.json').read_text(encoding='utf-8')))
    for source in ['results/source_tables/crc_atlas_external_paired_meta_summary.csv', RN+'rna/held_out_folds.tsv', R6+'protein_region_effects.tsv', RN+'gene_depth_definitions.tsv', RS+'rna/gene_definitions.json']:
        frozen(source)
    order=[('2',figure2),('3',figure3),('5',figure5),('4',figure4),('1',figure1),('6',figure6),('S1',supplementary1),('S2',supplementary2),('S3',supplementary3),('S4',supplementary4),('S5',supplementary5),('S6',supplementary6)]
    for name,fn in order:
        if not args.figures or name in args.figures:CURRENT='Figure_'+name;fn()
    FIGURES.sort(key=lambda row:row['figure']);PANELS.sort(key=lambda row:row['panel']);RECORDS.sort(key=lambda row:row['panel'])
    js(REPORT/'figure_manifest.json',FIGURES);js(REPORT/'panel_manifest.json',PANELS);js(REPORT/'plotted_source_records.json',RECORDS);js(REPORT/'source_manifest.json',SOURCES)
    rows=[]
    for record_ in RECORDS:
        for row in record_['rows']:rows.append({'panel':record_['panel'],'source_file':record_['source'],**row})
    pd.DataFrame(rows).to_csv(REPORT/'Figure_source_data.tsv',sep='\t',index=False,encoding='utf-8')
    print('Frozen source files:',len(SOURCES),'functional panels:',len(PANELS),flush=True)
if __name__=='__main__':main()
