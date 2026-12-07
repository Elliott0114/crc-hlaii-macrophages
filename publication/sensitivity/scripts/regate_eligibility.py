"""Freeze original eligibility at native feature resolution, independent of post-correction identity."""
from pathlib import Path
import io,gzip,tarfile
import numpy as np,pandas as pd
from scipy.io import mmread
from threadpoolctl import threadpool_limits
out=Path(__file__).resolve().parents[1];prev=out.parent/'ambient_and_spatial'
source=out.parents[2]/'reports/external_rna'
oldgate=pd.read_csv(source/'results/GSE294300_cells.csv.gz',usecols=['barcode','sample_id'])
summary=[]
with threadpool_limits(limits=2),tarfile.open(source/'downloads/GSE294300_RAW.tar') as tar:
    for entry in tar.getmembers():
        if not entry.name.endswith('_matrix.mtx.gz'):continue
        stem=entry.name[:-len('_matrix.mtx.gz')];gsm=stem.split('_',1)[0]
        d=prev/'work/ambient'/gsm
        if not (d/'fit.tsv').is_file():continue
        dest=out/'work'/gsm;dest.mkdir(exist_ok=True)
        cells=pd.read_csv(d/'cells.tsv',sep='\t')
        genes=pd.read_csv(gzip.GzipFile(fileobj=tar.extractfile(stem+'_features.tsv.gz')),sep='\t',header=None,dtype=str,keep_default_na=False)[1]
        codes=pd.read_csv(gzip.GzipFile(fileobj=tar.extractfile(stem+'_barcodes.tsv.gz')),header=None)[0]
        ids=pd.Index(codes).get_indexer(cells.barcode);assert min(ids)>=0 and len(set(ids))==len(ids)
        counts=mmread(io.BytesIO(gzip.decompress(tar.extractfile(entry).read()))).tocsr()[:,ids]
        tot=np.asarray(counts.sum(axis=0)).ravel()
        observed=np.asarray((counts>0).sum(axis=0)).ravel()
        mito=np.asarray(counts[genes.str.startswith('MT-').to_numpy()].sum(axis=0)).ravel()/np.maximum(1,tot)
        ok=(tot>=1500)&(observed>=200)&(observed<=6000)&(mito<=.20)
        assert set(oldgate.loc[oldgate.sample_id.eq(gsm),'barcode'])<=set(cells.loc[ok,'barcode'])
        pd.DataFrame({'barcode':cells.barcode,'eligible':ok.astype(int)}).to_csv(dest/'eligibility.tsv',sep='\t',index=False)
        summary.append(dict(sample=gsm,author_called=len(cells),passed_original_QC=int(ok.sum())))
assert len(summary)==18
pd.DataFrame(summary).to_csv(out/'results/regate_original_qc.csv',index=False)
