"""Build per-sample empirical soup profiles and outcome-independent eight-cluster labels."""
from pathlib import Path
import sys,tarfile,gzip,io
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from sklearn.decomposition import TruncatedSVD
from sklearn.cluster import KMeans
from threadpoolctl import threadpool_limits
out=Path(__file__).resolve().parents[1]
proj=out.parents[2]
previous=proj/'reports/external_rna'
sys.path.insert(0,str(proj/'reports/primary/scripts'))
from common import CFG,DEFS,IDENTITY

def main():
    wanted=sorted(set(DEFS['depth_exclusion_genes'])|set(sum(IDENTITY['gates'].values(),[]))|set(CFG['monocyte_markers']))
    work=out/'work/ambient'
    work.mkdir(parents=True,exist_ok=True)
    (work/'excluded.txt').write_text('\n'.join(wanted)+'\n',encoding='utf-8')
    clinical=pd.read_csv(previous/'inputs/GSE294300_patient_map.csv').query("tissue=='tumour'").set_index('sample_id')
    listed=pd.read_csv(previous/'downloads/GSE294300_cell_batch.tsv.gz',sep='\t')
    frozen=pd.read_csv(previous/'results/GSE294300_cells.csv.gz',usecols=['sample_id','barcode'])
    diag=[]
    with tarfile.open(previous/'downloads/GSE294300_RAW.tar') as t,threadpool_limits(limits=2):
        for member in t.getmembers():
            if not member.name.endswith('_matrix.mtx.gz'):continue
            stem=member.name[:-len('_matrix.mtx.gz')]
            gsm,batch=stem.split('_',1)
            if gsm not in clinical.index:continue
            d=work/gsm;d.mkdir(exist_ok=True)
            genes=pd.read_csv(gzip.GzipFile(fileobj=t.extractfile(stem+'_features.tsv.gz')),sep='\t',header=None,dtype=str)[1].replace(IDENTITY['aliases'])
            barcodes=pd.read_csv(gzip.GzipFile(fileobj=t.extractfile(stem+'_barcodes.tsv.gz')),header=None)[0]
            x=mmread(io.BytesIO(gzip.decompress(t.extractfile(member).read()))).tocsr()
            assert x.shape==(len(genes),len(barcodes))
            src=listed.loc[listed.batch.eq(batch),'Cell']
            seq=barcodes.str.replace(r'-\d+$','',regex=True)
            ids=src.str.replace(r'-\d+$','',regex=True)
            assert seq.is_unique and ids.is_unique and len(ids)>0
            called=seq.isin(set(ids)).to_numpy()
            assert called.sum()==len(ids)
            umi=np.asarray(x.sum(axis=0)).ravel()
            empty=(~called)&(umi>=1)&(umi<=100)
            codes,unique=pd.factorize(genes,sort=False)
            collapse=sparse.csr_matrix((np.ones(len(codes),dtype=int),(codes,np.arange(len(codes)))),shape=(len(unique),len(codes)))
            soup=np.asarray(collapse@np.asarray(x@empty.astype(int)).ravel()).ravel()
            y=(collapse@x[:,called]).tocsc(); y.sort_indices()
            chosen=barcodes[called].reset_index(drop=True)
            assert y.sum()==umi[called].sum() and soup.sum()==umi[empty].sum() and np.all(umi[called]>0)
            norm=y.T.tocsr().astype(float)
            norm.data*=np.repeat(1e4/umi[called],np.diff(norm.indptr))
            norm.data=np.log1p(norm.data)
            variance=np.asarray(norm.power(2).mean(axis=0)).ravel()-np.square(np.asarray(norm.mean(axis=0)).ravel())
            valid=np.flatnonzero((variance>0)&~unique.isin(wanted)&~unique.str.startswith(('MT-','RPL','RPS')))
            feats=valid[np.argsort(-variance[valid],kind='stable')[:1500]]
            pcs=TruncatedSVD(n_components=15,random_state=42).fit_transform(norm[:,feats])
            clusters=KMeans(n_clusters=8,n_init=10,random_state=42).fit_predict(pcs)+1
            keep_id=set(frozen.loc[frozen.sample_id.eq(gsm),'barcode'])
            frozen_cells=chosen.isin(keep_id)
            assert frozen_cells.sum()==len(keep_id)
            for a,path in [(y.indices,'i.bin'),(y.indptr,'p.bin'),(y.data,'x.bin')]:
                assert a.max()<2**31
                np.asarray(a,dtype='<i4').tofile(d/path)
            pd.DataFrame({'gene':unique,'background_UMI':soup}).to_csv(d/'soup.tsv',sep='\t',index=False)
            pd.DataFrame({'barcode':chosen,'cluster':clusters,'frozen':frozen_cells.astype(int)}).to_csv(d/'cells.tsv',sep='\t',index=False)
            (d/'ready').write_text('complete\n',encoding='utf-8')
            q=dict(sample=gsm,called=len(chosen),low_unlisted=int(empty.sum()),soup_umi=int(soup.sum()),frozen=int(frozen_cells.sum()),genes=len(unique),n_clusters=len(set(clusters)))
            diag.append(q); print(q,flush=True)
    assert len(diag)==18
    pd.DataFrame(diag).to_csv(out/'results/ambient_library_inputs.csv',index=False)
if __name__=='__main__':main()
