"""Check normalization, gene dependence, sparse SPP1 and spatial label sensitivity."""
from src.common.context import *
from scipy import sparse, stats
from scipy.spatial import cKDTree
import anndata as ad
from statsmodels.stats.multitest import multipletests
rna = module_from_script('rna_sensitivity_base', 'src/rna/states.py')
extension = module_from_script('rna_extension', 'src/rna/context.py')
protein = module_from_script('protein_sensitivity_base', 'src/protein/definitions.py')

def main():
    obs = pd.read_csv(OLD/'state_cell_metrics.tsv.gz',sep='\t',low_memory=False)
    source = pd.read_csv(OLD/'atlas_macrophage_cells.tsv.gz',sep='\t',low_memory=False)
    mapping = pd.read_csv(OLD/'atlas_macrophage_features.tsv',sep='\t').sort_values(
        ['atlas_n_cells','gene_index'],ascending=[False,True]).drop_duplicates('gene_symbol').set_index('gene_symbol').gene_index
    raw = sparse.load_npz(OLD/'atlas_macrophage_counts.npz')[pd.Index(source.atlas_row).get_indexer(obs.atlas_row)]
    programs = extension.CONTEXT
    genes = sorted(set(['SPP1','CXCL9']+sum(MODULES.values(),[])+sum(programs.values(),[])))
    count = raw[:,mapping.loc[genes].to_numpy()].toarray()
    total = obs.available_feature_umi.to_numpy(float)
    background = total - count.sum(axis=1)
    data = {}
    for name, mat in [('lognorm',np.log1p(count/total[:,None]*1e4)),('excluded_denominator',np.log1p(count/background[:,None]*1e4)),
                      ('logcount',np.log1p(count)),('expected1500',np.column_stack([rna.rarefied(total,count[:,j]) for j in range(len(genes))]))]:
        data[name] = pd.DataFrame(mat,columns=genes)
    definitions = dict(programs)
    for program in ['resident_associated','inflammatory']:
        definitions.update({program+'_without_'+gene: [g for g in programs[program] if g!=gene] for gene in programs[program]})
        definitions.update({gene:[gene] for gene in programs[program]})
    rows = []
    for name, vals in data.items():
        for (study,donor), sub in obs[obs.sample_type=='tumor'].groupby(['study_id','donor_id']):
            ix = sub.index
            cov = np.column_stack([stats.rankdata(background[ix]),stats.rankdata(vals.loc[ix,['SPP1','CXCL9']],axis=0)])
            for program, gs in definitions.items():
                if name!='lognorm' and program not in programs: continue
                for endpoint in ['legacy_HLAII','DR']:
                    rho = rna.partial_rho(vals.loc[ix,gs].mean(axis=1).to_numpy(),vals.loc[ix,MODULES[endpoint]].mean(axis=1).to_numpy(),cov)
                    rows.append(dict(study_id=study,donor_id=donor,representation=name,program=program,endpoint=endpoint,rho=rho,fisher_z=fisher(rho)))
    patient = pd.DataFrame(rows); save(patient,'rna_context_sensitivity_patients.tsv')
    rows=[]
    for keys,g in patient.groupby(['representation','program','endpoint']):
        rows.append(dict(representation=keys[0],program=keys[1],endpoint=keys[2],**extension.summarize(g,'fisher_z')))
    save(pd.DataFrame(rows),'rna_context_sensitivity_summary.tsv')
    sparse_frame = pd.read_csv(OUT/'rna_expression_eligibility.tsv',sep='\t')
    corr = pd.read_csv(OUT/'rna_within_patient.tsv',sep='\t')
    corr = corr[(corr.target=='SPP1') & corr.endpoint.isin(MODULES)].merge(sparse_frame,on=['study_id','donor_id','sample_type','n_cells'],validate='many_to_one')
    rows=[]
    for minpos in [1,5,10]:
        eligible = corr[(corr.spp1_positive>=minpos)&((corr.n_cells-corr.spp1_positive)>=5)]
        matched = eligible.pivot(index=['study_id','donor_id','endpoint'],columns='sample_type',values='fisher_z').dropna().reset_index()
        matched['difference'] = matched.tumor-matched.normal
        for ep,g in matched.groupby('endpoint'):
            result = rna.multilevel_summary(g,'difference')
            rows.append(dict(endpoint=ep,min_positive=minpos,normal_rho=np.tanh(rna.multilevel_summary(g,'normal')['estimate']),
                tumor_rho=np.tanh(rna.multilevel_summary(g,'tumor')['estimate']),**result))
    sensitivity = pd.DataFrame(rows)
    for _, g in sensitivity.groupby('min_positive'):
        sensitivity.loc[g.index,'holm_p_7_modules'] = multipletests(g.study_signflip_p,method='holm')[1]
    save(sensitivity,'rna_sparse_normal_sensitivity.tsv')
    print('RNA sensitivity complete',flush=True)

if __name__=='__main__':
    main()
