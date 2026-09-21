"""Preserve the paired compartment comparisons from the original final checks."""
from src.common.context import OUT, SEED, save
from src.clinical.longitudinal import rank_effect
import numpy as np
import pandas as pd

def main():
    d=pd.read_csv(OUT/'clinical_lineage_patient_deltas.tsv',sep='\t')
    full=d[d.compartment=='eligible_myeloid'].set_index('patient_id').sort_index()
    macro=d[d.compartment=='macrophage_lineage'].set_index('patient_id').reindex(full.index)
    assert len(full)==20 and macro.index.equals(full.index)
    y=full.tumor_regression_ratio.to_numpy()
    ix=np.random.default_rng(SEED).integers(0,len(full),(20000,len(full)))
    contrasts=[]
    for ep in ['delta_SPP1','delta_heterodimer']:
        x=np.column_stack([full[ep],macro[ep]])
        observed=rank_effect(x,y)
        boots=rank_effect(x[ix],y[ix]);delta=boots[:,0]-boots[:,1]
        low,high=np.quantile(delta,[.025,.975]);bl,bh=np.quantile(delta,[.0125,.9875])
        contrasts.append(dict(endpoint=ep,n_patients=len(full),whole_myeloid_rho=observed[0],monomac_rho=observed[1],
            rho_difference=observed[0]-observed[1],ci95_low=low,ci95_high=high,bonferroni_ci97_5_low=bl,bonferroni_ci97_5_high=bh))
    save(pd.DataFrame(contrasts),'clinical_dependent_lineage_contrasts.tsv')

if __name__=='__main__':main()
