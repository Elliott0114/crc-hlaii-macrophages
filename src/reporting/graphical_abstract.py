"""Render the two-cohort graphical abstract from the fixed reported estimates."""
from pathlib import Path
from workflow_paths import ROOT
import pandas as pd

def graphical_abstract(report):
    rna=pd.read_csv(ROOT/'results/context/rna_context_summary.tsv',sep='\t')
    rna=rna[rna.endpoint.eq('legacy_HLAII')].set_index('program')
    protein=pd.read_csv(ROOT/'results/matching_spatial/protein_summary.tsv',sep='\t').query("definition=='marker_gate' and relation=='FOLR2_HLADR' and adjustment=='SPP1' and site=='all'").iloc[0]
    magnitude=pd.read_csv(ROOT/'results/refined/protein/quartile_summary.tsv',sep='\t').iloc[0]
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch
    plt.rcdefaults()
    plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'HG6plus6-polished'})
    dest=report/'graphical_abstract';dest.mkdir(exist_ok=True)
    f=plt.figure(figsize=(9.20000001,3));ax=f.add_axes([0,0,1,1]);ax.axis('off')
    ax.text(.022,.935,'HLA-II expression in colorectal cancer macrophages',fontsize=15,fontweight='bold',color='#25323B')
    for x,w in [(.018,.378),(.418,.562)]:ax.add_patch(FancyBboxPatch((x,.105),w,.748,boxstyle='round,pad=.006',fc='#F2F6F7',ec='#D6E1E5',lw=.8))
    def label(x,y,text,size=9,color='#25323B',weight='normal'):ax.text(x,y,text,fontsize=size,color=color,fontweight=weight,va='top')
    label(.035,.813,'CELLULAR RNA',10.5,'#287F8E','bold');label(.035,.723,'51 patients · 9 studies')
    label(.035,.651,'At similar SPP1, CXCL9 and depth',8.5)
    label(.035,.558,f"FOLR2-related  ρ = {rna.loc['resident_associated','rho']:+.3f}",10.5,'#287F8E','bold');label(.035,.464,f"Inflammatory  ρ = {rna.loc['inflammatory','rho']:+.3f}".replace('-','−'),10.5,'#B45B41','bold')
    label(.035,.352,'FOLR2-related association\noverlaps with C1Q expression',9.2)
    label(.035,.225,'Inverse inflammatory association\npersists after broader adjustment',9.2)
    label(.436,.813,'CODEX: 14 patients, 21 regions',10.5,'#287F8E','bold')
    ax.plot([.698,.698],[.15,.70],color='#D6E1E5',lw=.8)
    label(.436,.680,'SAME-TISSUE PROTEIN',10,'#287F8E','bold');label(.716,.680,'LOCAL T-CELL PROPORTION',10,'#5074A5','bold')
    label(.436,.574,'Lineage-marker-gated\nmacrophages',8.7);label(.716,.574,'Main classifier\n20 neighbours',8.7)
    label(.436,.448,f"FOLR2–HLA-DR  ρ = {protein.estimate:+.3f}",10.2,'#287F8E','bold');label(.716,.448,f"{magnitude.estimate:+.2f} percentage points",10.2,'#5074A5','bold')
    label(.436,.352,f"95% CI {protein.ci_low:.3f}–{protein.ci_high:.3f}",9.3,'#287F8E');label(.716,.352,f"95% CI {magnitude.ci_low:.2f}–{magnitude.ci_high:.2f}",9.3,'#5074A5')
    label(.436,.249,'SPP1-adjusted\nPopulation-dependent association',8.3);label(.716,.249,'Upper − lower HLA-DR quartile\nDescriptive proportion difference',8.3)
    label(.025,.064,'RNA and protein come from different cohorts. Expression and neighbourhood relationships are observational.',8.8,'#626E76')
    ax.set(xlim=(0,1),ylim=(0,1))
    for ext in ['pdf','svg']:f.savefig(dest/f'Graphical_abstract.{ext}')
    f.savefig(dest/'Graphical_abstract.png',dpi=100);plt.close(f)


if __name__ == "__main__":
    graphical_abstract(ROOT/"publication")
