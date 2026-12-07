"""One frozen, outcome-excluded, study-local three-state fit; seed 42."""
from shared import *
from scipy import sparse
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_mutual_info_score
import anndata as ad
import scanpy as sc
from datetime import datetime, timezone

def main():
    p=protocol(); spec=p['states']
    genes=read(RUN/'inputs/common_allowed_features.csv').gene_symbol
    records=[]; features=[]; markers=[]; assignments=[]
    for source in SOURCES:
        frame=cells(source)
        order=read(RUN/f'cache/{source}_cell_order.csv.gz')
        assert np.array_equal(order.cell_id,frame.cell_id)
        x=sparse.load_npz(RUN/f'cache/{source}_allowed_counts.npz')
        for study, sub in frame.groupby('study_id',sort=True):
            rows=sub.index.to_numpy()
            local=(sparse.diags(10000/sub.total_umi.to_numpy())@x[rows]).tocsr().astype(float)
            local.data=np.log1p(local.data)
            rng=np.random.default_rng(p['seed'])
            global_train=np.concatenate([rng.choice(g.index.to_numpy(),size=min(spec['max_training_cells_per_patient'],len(g)),replace=False)
                for _,g in sub.groupby('donor_id',sort=True)])
            train=np.searchsorted(rows,global_train)
            minimum=min(10,max(2,len(train)//20))
            measurable=np.asarray((local[train]>0).sum(axis=0)).ravel()>=minimum
            a=ad.AnnData(local[train][:,measurable].copy())
            sc.pp.highly_variable_genes(a,flavor=spec['hvg_flavor'],n_top_genes=min(spec['hvg'],a.n_vars))
            selected=np.flatnonzero(measurable)[a.var.highly_variable.to_numpy()]
            mat=local[:,selected].toarray()
            center=mat[train].mean(axis=0);sd=mat[train].std(axis=0);sd[sd<1e-8]=1
            scaled=np.clip((mat-center)/sd,-spec['clip'],spec['clip'])
            n_pc=min(spec['pca_components'],len(train)-1,len(selected)-1)
            pc_model=PCA(n_components=n_pc,svd_solver='randomized',random_state=p['seed']).fit(scaled[train])
            pc=pc_model.transform(scaled)
            model=KMeans(n_clusters=spec['k'],n_init=spec['n_init'],random_state=p['seed'],algorithm='lloyd').fit(pc[train])
            labels=model.predict(pc)
            assert len(np.unique(labels))==spec['k'], 'Report failure rather than choose another k'
            current=sub[['source','cell_id']+KEYS+['sample_id']].copy()
            current['state']=labels;current['training_cell']=np.isin(rows,global_train)
            for j in range(min(2,n_pc)):current[f'PC{j+1}']=pc[:,j]
            assignments.append(current)
            records.append(dict(source=source,study_id=study,n_cells=len(sub),n_patients=sub.donor_id.nunique(),
                n_training_cells=len(train),n_features=len(selected),n_pc=n_pc,
                explained_pc_variance=pc_model.explained_variance_ratio_.sum(),
                ami_donor=adjusted_mutual_info_score(sub.donor_id,labels),
                ami_low_monocyte_gate=adjusted_mutual_info_score(sub.strict_monocyte_marker_low,labels),
                n_states=len(np.unique(labels)),minimum_detected_training_cells=minimum))
            for index in selected:
                features.append(dict(source=source,study_id=study,gene_symbol=genes.iloc[index],common_feature_index=index))
            for state in range(spec['k']):
                group=labels==state
                difference=mat[group].mean(axis=0)-mat[~group].mean(axis=0)
                for j in np.argsort(-difference)[:12]:
                    markers.append(dict(source=source,study_id=study,state=state,gene_symbol=genes.iloc[selected[j]],
                        mean_log_expression_difference=difference[j],n_cells=int(group.sum()),n_donors=sub.loc[group,'donor_id'].nunique()))
            np.savez_compressed(RUN/'models'/f'{study}.npz',gene_indices=selected,center=center,sd=sd,
                pca_mean=pc_model.mean_,pca_components=pc_model.components_,centroids=model.cluster_centers_,
                training_cell_ids=sub.loc[global_train,'cell_id'].to_numpy(str))
            print(study,'cells',len(sub),'training',len(train),'features',len(selected),'states',np.bincount(labels),flush=True)
    save(pd.concat(assignments,ignore_index=True),'results/cell_states.csv.gz')
    save(pd.DataFrame(records),'results/state_fit_diagnostics.csv')
    save(pd.DataFrame(features),'results/state_selected_features.csv')
    save(pd.DataFrame(markers),'results/state_descriptive_features.csv')
    write_json('provenance/state_fit_complete.json',dict(completed_utc=datetime.now(timezone.utc).isoformat(),
        protocol_sha256=sha(RUN/'inputs/frozen_protocol.json'),n_study_models=len(records),
        outcomes_used_for_feature_selection=False,n_state_specs_evaluated=1))

if __name__=='__main__':
    main()
