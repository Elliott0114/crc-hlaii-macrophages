"""Check all GSE302903 case-ID-listed models using refitted patient-level estimates."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from results_reader import read_results

root=Path(__file__).resolve().parent
def check(patient_file, output):
    mapping=pd.read_csv(root/"sources/GSE302903_metadata_reconciliation.csv")
    listed=mapping.loc[mapping.in_source_clinical_table,"donor_id"]
    values=pd.read_csv(patient_file, float_precision="round_trip")
    values=values[values.common_estimable & values.donor_id.isin(listed) & values.rho.notna()]
    keys=["population","target","endpoint","model"]
    results=[]
    for key, group in values.groupby(keys):
        assert group.study_id.nunique()==1 and group.donor_id.is_unique
        z=np.arctanh(np.clip(group.rho.to_numpy(),-.99999,.99999))
        rng=np.random.default_rng(42)
        # Preserve the archived nested bootstrap, including its single-study draw.
        rng.integers(1,size=(20000,1))
        indices=rng.integers(len(z),size=(20000,len(z)))
        draws=np.tanh(z[indices].mean(axis=1))
        results.append([*key,len(z),1,np.tanh(z.mean()),*np.quantile(draws,[.025,.975])])
    estimate=pd.DataFrame(results,columns=keys+["n_patients","n_studies","estimate","lo","hi"])
    expected=read_results(root,"GSE302903 listed")
    a=estimate.set_index(keys).sort_index()
    b=expected.set_index(keys).sort_index()
    assert len(a)==60 and a.index.equals(b.index)
    np.testing.assert_allclose(a[b.columns],b,rtol=0,atol=1e-10)
    estimate.to_csv(output,index=False)
    print("GSE302903 case-ID-listed sensitivity: 60 overlapping model rows reproduced, including limits",flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public_refit_patient_results",type=Path)
    parser.add_argument("output_csv",type=Path)
    args=parser.parse_args()
    check(args.public_refit_patient_results,args.output_csv)
