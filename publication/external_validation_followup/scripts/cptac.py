"""Patient-level rank association on whole primary-tumour proteomics."""
from pathlib import Path
import argparse,hashlib,json,numpy as np,pandas as pd
from scipy.stats import rankdata,spearmanr
base=Path(__file__).resolve().parents[1]; project=base.parents[2]
folder=project/'data/external_validation/cptac_coad_proteomics'; mf=pd.read_csv(folder/'manifest.tsv',sep='\t')
for rec in mf.itertuples():
 assert hashlib.sha256((folder/rec.file_name).read_bytes()).hexdigest()==rec.sha256
meta=pd.read_csv(folder/'COAD_meta.txt',sep='\t').set_index('case_id')
matrix=pd.read_csv(next(folder.glob('*_Tumor.txt')),sep='\t',index_col=0)
genes=['FOLR2','HLA-DRA','CD68','CD163']
annot=pd.read_csv(project/'data/external_validation/gse161277/raw/GSM4904234_Patient0_carcinoma_features.tsv.gz',sep='\t',header=None,names=['id','symbol','type'])
mapping=annot[annot.symbol.isin(genes)].set_index('symbol').loc[genes,'id']
matrix.index=matrix.index.str.split('.').str[0]
assert matrix.index.is_unique
data=matrix.reindex(mapping).T
assert len(data.columns)==4 and data.index.is_unique and set(data.index)<=set(meta.index)
data.columns=genes
parser=argparse.ArgumentParser();parser.add_argument('--profile',choices=['harmonized','portal'],default='harmonized')
profile=parser.parse_args().profile
if profile=='portal':
 series=[]
 for g in genes:
    m=pd.DataFrame(json.loads((base/'sources'/('cBio_'+g+'.json')).read_text(encoding='utf-8')))
    assert m.patientId.is_unique and m.sampleId.is_unique and m.molecularProfileId.eq('coad_cptac_2019_protein_quantification').all()
    series.append(m.set_index('patientId').value.rename(g))
 pub=pd.concat(series,axis=1)
 assert set(pub.index)==set(data.index)
 data=pub
tag='cptac' if profile=='harmonized' else 'cptac_portal'
pd.DataFrame({'symbol':genes,'ensembl':mapping.tolist(),'finite_cases':data.notna().sum().tolist()}).to_csv(base/'results'/(tag+'_marker_coverage.csv'),index=False)
data.to_csv(base/'work'/(tag+'_tissue_cases_local.csv'),index_label='case')
def estimate(val,adjust):
 r=rankdata(val,axis=1);r-=r.mean(axis=1,keepdims=True)
 if adjust:
    for j in [2,3]:
        vec=r[:,:,j].copy()
        norm=(vec*vec).sum(axis=1,keepdims=True)
        coef=(r*vec[:,:,None]).sum(axis=1)/np.where(norm==0,np.inf,norm)
        r-=vec[:,:,None]*coef[:,None,:]
 a,b=r[:,:,0],r[:,:,1]
 return (a*b).sum(1)/np.sqrt((a*a).sum(1)*(b*b).sum(1))
rows=[]; delta=[];rng=np.random.default_rng(42)
for frame,cols in [('available_pair',genes[:2]),('common_quartet',genes)]:
 a=data[cols].dropna().values
 if len(a)<4:continue
 store={f:[] for f in [False,True] if not f or frame=='common_quartet'}
 for k in range(100):
    idx=rng.integers(0,len(a),(200,len(a)))
    for f in store:store[f].extend(estimate(a[idx],f))
 for f in store:
    point=estimate(a[None,:,:],f)[0]
    if not f:assert abs(point-spearmanr(a[:,0],a[:,1]).statistic)<1e-10
    low,hi=np.nanpercentile(store[f],[2.5,97.5])
    rows.append(dict(frame=frame,model='CD68_CD163_adjusted_ranks' if f else 'unadjusted_ranks',measured_tumours=len(data),n=len(a),rho=point,lo=low,hi=hi,draws=20000))
 if len(store)==2:
    low,hi=np.nanpercentile(np.array(store[True])-store[False],[2.5,97.5])
    delta.append(dict(n=len(a),delta=estimate(a[None,:,:],True)[0]-estimate(a[None,:,:],False)[0],lo=low,hi=hi))
pd.DataFrame(rows).to_csv(base/'results'/(tag+'_tissue_sensitivity.csv'),index=False)
pd.DataFrame(delta,columns=['n','delta','lo','hi']).to_csv(base/'results'/(tag+'_tissue_paired_difference.csv'),index=False)
print(data.notna().sum().to_dict(),pd.DataFrame(rows).round(4).to_string(index=False),sep='\n')
