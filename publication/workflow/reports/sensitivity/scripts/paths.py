"""Paths and I/O restricted to the analysis directory."""
import sys, os, hashlib, json, ctypes, re, zipfile
from pathlib import Path
RUN = Path(__file__).resolve().parents[1]
ROOT = RUN.parents[1]
OLD = ROOT/'reports/primary'
DEC = ROOT/'reports/external_rna'
STATE = ROOT/'reports/cell_states'
oldrna = OLD/'results/rna'
historical = ROOT/'results/refined'
STAGE = RUN/'replay'
os.environ['MPLCONFIGDIR'] = str(RUN/'.runtime/mpl')
os.environ['NUMBA_CACHE_DIR'] = str(RUN/'.runtime/cache')
os.environ['XDG_CACHE_HOME'] = str(RUN/'.runtime/cache')
sys.dont_write_bytecode = True
ctypes.CDLL(str(Path(sys.prefix)/'lib/libstdc++.so.6'),mode=ctypes.RTLD_GLOBAL)
import numpy as np
import pandas as pd

def read(path,**kwargs):
    return pd.read_csv(path,sep='\t' if '.tsv' in str(path) else ',',float_precision='round_trip',**kwargs)

def write(frame,name):
    file=RUN/name
    assert RUN in file.resolve().parents
    file.parent.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(frame).to_csv(file,index=False,encoding='utf-8',float_format='%.17g')

def digest(file):
    with Path(file).open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()

def jsonout(name,data):
    (RUN/name).write_text(json.dumps(data,indent=2,ensure_ascii=False,default=str)+'\n',encoding='utf-8')

def readjson(file):
    return json.loads(Path(file).read_text(encoding='utf-8'))

def norm(text):
    return re.sub(r'\s+', '',text).replace('\u00ad','')
