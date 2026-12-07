"""Fit both external RNA cohorts from checksummed GEO inputs using the original frozen scripts."""
import argparse, hashlib, os, shutil, subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd
from results_reader import read_results
r=Path(__file__).resolve().parent
args=argparse.ArgumentParser(description=__doc__)
args.add_argument("inputs",type=Path,help="Folder with four files listed in sources/external_inputs.csv")
args.add_argument("out",type=Path,help="New analysis output directory")
q=args.parse_args(); out=q.out.resolve();out.mkdir(parents=True,exist_ok=False)
h="primary";s="external_rna"
for name in [h,s]:
    shutil.copytree(r/"workflow/reports"/name,out/"reports"/name)
ext=out/"reports"/s; dest=ext/"downloads";dest.mkdir()
for row in pd.read_csv(r/"sources/external_inputs.csv").itertuples():
    source=(q.inputs/row.filename).resolve()
    with source.open("rb") as f: assert hashlib.file_digest(f,"sha256").hexdigest()==row.sha256,row.filename
    (dest/row.filename).symlink_to(source)
env=os.environ.copy()
env.update(PYTHONDONTWRITEBYTECODE="1",OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
for name,prefix,sheet in [("external_rna.py","external_rna","GSE302903 GEO"),("external_second_cohort.py","GSE294300","GSE294300")]:
    subprocess.run([sys.executable,"-B",str(ext/"scripts"/name)],env=env,cwd=ext,check=True)
    src=read_results(r,sheet)
    dst=pd.read_csv(ext/"results"/(prefix+"_summary.csv"))
    keys=["population","target","endpoint","model"]
    a,b=src.set_index(keys).sort_index(),dst.set_index(keys).sort_index()
    assert a.index.equals(b.index) and len(a)==60
    cols=["n_patients","n_studies","estimate","ci_low","ci_high"]
    assert np.allclose(a[cols],b[cols],rtol=0,atol=1e-10,equal_nan=True)
    print(sheet, len(a),"rows reproduced, including limits",flush=True)
from check_listed_subset import check
check(ext/"results/external_rna_patient_results.csv", ext/"results/GSE302903_listed_rebuilt.csv")
