"""Run one official-source correction per library. A technical failure remains in the ledger."""
from pathlib import Path
import subprocess
import pandas as pd
out=Path(__file__).resolve().parents[1]
rows=[]
dirs=sorted((out/'work/ambient').glob('GSM*'))
assert len(dirs)==18 and all((d/'ready').is_file() for d in dirs)
for d in dirs:
    if not (d/'fit.tsv').exists():
        with (d/'SoupX.log').open('w',encoding='utf-8') as log:
            run=subprocess.run(['Rscript',str(out/'scripts/ambient_adjust.R'),str(d)],stdout=log,stderr=subprocess.STDOUT)
        if run.returncode:
            rows.append(dict(sample=d.name,status='unavailable',reason=(d/'SoupX.log').read_text(encoding='utf-8')[-1000:]));continue
    q=pd.read_csv(d/'fit.tsv',sep='\t').iloc[0].to_dict()
    rows.append(dict(**q,status='ok',reason=''))
    print(d.name,'ok',q['rho'],flush=True)
pd.DataFrame(rows).to_csv(out/'results/ambient_fit_diagnostics.csv',index=False)
