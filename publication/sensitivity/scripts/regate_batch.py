from pathlib import Path
import subprocess
out=Path(__file__).resolve().parents[1];prev=out.parent/'ambient_and_spatial'
dirs=sorted((out/'work').glob('GSM*'));assert len(dirs)==18
for d in dirs:
    if (d/'verified').exists():continue
    with (d/'calculation.log').open('w',encoding='utf-8') as f:
        subprocess.run(['Rscript',str(out/'scripts/regate_counts.R'),str(prev/'work/ambient'/d.name),str(d)],check=True,stdout=f,stderr=f)
    print(d.name,'verified',flush=True)
