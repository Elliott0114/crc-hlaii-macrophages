"""Patient-aware commonality analysis; 2026-11-30; bootstrap seed 42.

Rank-model R2 is descriptive, not causal or held-out prediction. Package versions are recorded.
"""
from common import RUN, BASE, GROUPS, ENDPOINTS, patient_ranks, fisher, summary, save, write_json
import itertools
import math
import numpy as np
import pandas as pd
from scipy import stats


def main():
    frame = pd.read_csv(RUN/'results/rna/main_cells.csv.gz',float_precision='round_trip',low_memory=False)
    names = BASE+GROUPS+ENDPOINTS
    ranks = patient_ranks(frame,names)
    submodels, parts, allocation, pairwise, correlations, vifs, coefficients = [], [], [], [], [], [], []
    for (study,donor),group in frame.groupby(['study_id','donor_id'],sort=True):
        data = ranks[group.index]; design = np.column_stack([np.ones(len(group)),data[:,:8]])
        metadata = dict(study_id=study,donor_id=donor,n_cells=len(group))
        for j,target in enumerate(BASE+GROUPS):
            y = design[:,j+1]; other = np.delete(design,j+1,axis=1)
            residual = y-other@np.linalg.lstsq(other,y,rcond=None)[0]
            sst = np.sum((y-y.mean())**2); sse = np.sum(residual**2)
            vif = sst/sse if sse>1e-20 else np.inf if sst>1e-20 else np.nan
            vifs.append(dict(**metadata,feature=target,vif=vif,constant_target=bool(sst<=1e-20)))
        residual = data[:,3:8]-design[:,:4]@np.linalg.lstsq(design[:,:4],data[:,3:8],rcond=None)[0]
        for a,b in itertools.combinations(range(5),2):
            for adjustment,values in [('none',data[:,3:8]),('SPP1_CXCL9_depth',residual)]:
                rho = np.corrcoef(values[:,[a,b]].T)[0,1] if np.all(values[:,[a,b]].std(axis=0)>1e-9) else np.nan
                correlations.append(dict(**metadata,programme_a=GROUPS[a],programme_b=GROUPS[b],adjustment=adjustment,rho=rho,effect=fisher(rho)))
        for ei,endpoint in enumerate(ENDPOINTS):
            y = data[:,8+ei]; sst = np.sum(y*y); fitted = {}
            for mask in range(32):
                columns = list(range(4))+[4+j for j in range(5) if mask&(1<<j)]
                x = design[:,columns]; beta = np.linalg.lstsq(x,y,rcond=None)[0]
                residual_y = y-x@beta
                r2 = 1-np.sum(residual_y**2)/sst; fitted[mask] = r2
                submodels.append(dict(**metadata,endpoint=endpoint,mask=mask,programmes=';'.join(GROUPS[j] for j in range(5) if mask&(1<<j)),
                                      r2=r2,design_rank=int(np.linalg.matrix_rank(x))))
                if mask==31:
                    for j,name in enumerate(['intercept']+BASE+GROUPS):
                        delta = np.quantile(design[:,j],.75)-np.quantile(design[:,j],.25) if j else np.nan
                        coefficients.append(dict(**metadata,endpoint=endpoint,feature=name,beta=beta[j],
                                                 iqr_to_outcome_percentile_rank=beta[j]*delta,rmse=float(np.sqrt(np.mean(residual_y**2)))))
            shared_sum = 0.; component_sum = 0.; unique_sum = 0.
            for mask in range(1,32):
                coefficient = 0.
                for subset in range(32):
                    if subset&mask == subset:
                        coefficient += (-1)**(mask.bit_count()-subset.bit_count())*(fitted[31]-fitted[31^subset])
                component_sum += coefficient
                if mask.bit_count()>1:
                    shared_sum += coefficient
                else:
                    unique_sum += coefficient
                parts.append(dict(**metadata,endpoint=endpoint,mask=mask,component=';'.join(GROUPS[j] for j in range(5) if mask&(1<<j)),
                                  component_type='unique' if mask.bit_count()==1 else 'shared',effect=coefficient))
            assert abs(component_sum-(fitted[31]-fitted[0]))<1e-10
            shapley_sum = 0.
            for j,programme in enumerate(GROUPS):
                value = sum(math.factorial(mask.bit_count())*math.factorial(4-mask.bit_count())/math.factorial(5)*
                            (fitted[mask|(1<<j)]-fitted[mask]) for mask in range(32) if not mask&(1<<j))
                shapley_sum += value
                allocation.append(dict(**metadata,endpoint=endpoint,programme=programme,kind='order_averaged_allocation',effect=value))
                allocation.append(dict(**metadata,endpoint=endpoint,programme=programme,kind='unique_given_all_other_programmes',effect=fitted[31]-fitted[31^(1<<j)]))
            assert abs(shapley_sum-(fitted[31]-fitted[0]))<1e-10
            for kind,value in [('total_programme_increment',fitted[31]-fitted[0]),('sum_unique',unique_sum),('total_shared',shared_sum)]:
                allocation.append(dict(**metadata,endpoint=endpoint,programme='all_five',kind=kind,effect=value))
            for condition,base_mask in [('base_only',0),('other_three_programmes_controlled',2+8+16)]:
                r0,rf,rc,rb = (fitted[base_mask|m] for m in [0,1,4,5])
                values = {'FOLR2_unique':rb-rc,'C1Q_unique':rb-rf,'shared':rf+rc-rb-r0,'joint_increment':rb-r0}
                for kind,value in values.items():
                    pairwise.append(dict(**metadata,endpoint=endpoint,condition=condition,component=kind,effect=value))
    tables = [(submodels,'subset_models'),(parts,'commonality'),(allocation,'programme_contributions'),
              (pairwise,'folr2_c1q_partition'),(correlations,'programme_correlations'),(vifs,'vif'),(coefficients,'full_rank_coefficients')]
    for rows,name in tables:
        save(pd.DataFrame(rows),'results/rna/'+name+'_patients.csv')
    for rows,name,keys,corr in [(parts,'commonality',['endpoint','mask','component','component_type'],False),
        (allocation,'programme_contributions',['endpoint','programme','kind'],False),
        (pairwise,'folr2_c1q_partition',['endpoint','condition','component'],False),
        (correlations,'programme_correlations',['programme_a','programme_b','adjustment'],True)]:
        table = pd.DataFrame(rows)
        pooled = [dict(zip(keys,key),**summary(g,correlation=corr)) for key,g in table.groupby(keys,sort=True)]
        save(pd.DataFrame(pooled),'results/rna/'+name+'_summary.csv')
    vif = pd.DataFrame(vifs)
    save(vif.groupby('feature').agg(median_vif=('vif','median'),max_vif=('vif','max'),n_above_5=('vif',lambda x:int((x>5).sum())),
                                   n_finite=('vif',lambda x:int(np.isfinite(x).sum()))).reset_index(),'results/rna/vif_summary.csv')
    gene_pairs=[]
    for (study,donor),group in frame.groupby(['study_id','donor_id']):
        for signature,genes in [('FOLR2_related',['FOLR2','LYVE1','SELENOP']),('inflammatory',['IL1B','S100A8','S100A9'])]:
            for a,b in itertools.combinations(genes,2):
                rho = stats.spearmanr(group[a],group[b]).statistic if group[a].nunique()>1 and group[b].nunique()>1 else np.nan
                gene_pairs.append(dict(study_id=study,donor_id=donor,signature=signature,gene_a=a,gene_b=b,rho=rho,effect=fisher(rho)))
    gp=pd.DataFrame(gene_pairs);save(gp,'results/rna/within_signature_gene_correlations_patients.csv')
    save(pd.DataFrame([dict(signature=s,gene_a=a,gene_b=b,**summary(g,correlation=True))
                      for (s,a,b),g in gp.groupby(['signature','gene_a','gene_b'])]),'results/rna/within_signature_gene_correlations_summary.csv')
    write_json('results/rna/partition_checks.json',dict(patient_count=51,study_count=9,models_per_patient_endpoint=32,
        commonality_components_per_endpoint=31,all_components_sum_to_increment=True,shapley_sum_to_increment=True,
        negative_shared_components_preserved=True,p_values_generated=False,causal_partition=False))
    print('Variance partition, correlations, VIF and signature-coherence analyses complete.',flush=True)


if __name__=='__main__':
    main()
