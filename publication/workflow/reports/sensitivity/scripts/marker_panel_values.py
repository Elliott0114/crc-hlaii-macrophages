"""Compute the source rows for the two supplementary RNA panels."""
from paths import *
from scipy import sparse

def main():
    src=read(STAGE/'results/reproduction/expanded_rna_summary.csv').query("endpoint=='HLAII'").rename(columns={'program':'target','ci_low':'lo','ci_high':'hi'})
    src['model']=src.model.replace({'C1Q_adjusted':'C1Q','expanded':'full'})
    s=read(RUN/'results/state_four_stages.csv').query("endpoint=='HLAII' and target=='inflammatory' and support=='all_supported' and stage=='common_C'")
    rows=[]
    for k in ['base','C1Q','full']:
        for t in ['resident_associated','inflammatory']:
            v=src[src.target.eq(t)&src.model.eq(k)].iloc[0]
            rows.append(dict(panel='a',source='Atlas',population='original',group=t,model=k,patients=v.n_patients,estimate=v.estimate,lo=v.lo,hi=v.hi))
    sets=[('Atlas','original','all','Atlas, original'),('Atlas','strict_monocyte_marker_low','all','Atlas, low monocyte'),('GSE294300','strict_monocyte_marker_low','all','GSE294300'),('GSE302903','strict_monocyte_marker_low','GEO_all','GSE302903, GEO'),('GSE302903','strict_monocyte_marker_low','clinical_concordant','GSE302903, clinical table')]
    for co,pop,af,_ in sets:
        v=s[s.source.eq(co)&s.population.eq(pop)&s.analysis_set.eq(af)].iloc[0]
        rows.append(dict(panel='b',source=co,population=pop,group='inflammatory',model='Full + state, '+af,patients=v.patients,estimate=v.estimate,lo=v.lo,hi=v.hi))
    write(rows,'figures/Figure_S7_values.csv')
    f=read(STAGE/'results/rna/main_cells.csv.gz',low_memory=False);feat=read(STAGE/'results/rna/canonical_features.csv').reset_index(drop=True)
    x=sparse.load_npz(STAGE/'results/rna/main_canonical_counts.npz');assert x.shape==(len(f),len(feat))
    genes=['LYZ','LST1','TYROBP','FCER1G','CD68','CD163','MERTK','MS4A7','FCN1','VCAN','S100A12','CD1C','FCER1A','CLEC10A','FCGR3B','CSF3R','MPO']
    pos=feat.reset_index().set_index('gene_symbol').loc[genes,'index'];exp=pd.DataFrame((x[:,pos.to_numpy()]>0).toarray(),columns=genes)
    stages=[('Atlas-labelled',f.index),('Marker gate',f.index[f.strict_macrophage]),('Low monocyte',f.index[f.strict_macrophage&~f.identity_monocyte])]
    output=[]
    for pop,ix in stages:
        g=exp.loc[ix].copy();g[['study_id','donor_id']]=f.loc[ix,['study_id','donor_id']]
        patient=g.groupby(['study_id','donor_id'])[genes].mean();means=patient.groupby('study_id').mean()
        for s,r in means.iterrows():
            for gene in genes:output.append(dict(group=pop,study=s,gene=gene,percent_detected=100*r[gene],patients=patient.loc[s].shape[0],cells=(f.loc[ix,'study_id']==s).sum()))
    write(output,'figures/Figure_S8_values.csv')

if __name__=='__main__':
    main()
