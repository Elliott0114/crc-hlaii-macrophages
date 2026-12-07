"""Resegment the exact field using Hoechst alone. No archived centres or target channels enter this script."""
from pathlib import Path
import sys,os,json,hashlib
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'work/vendor'))
cache=base/'work/cellpose_models';cache.mkdir(exist_ok=True)
weights=base/'sources/cp_nuclei_weights'
model_link=cache/'nucleitorch_0'
if not model_link.exists():model_link.symlink_to(weights)
os.environ['CELLPOSE_LOCAL_MODELS_PATH']=str(cache)
os.environ['MPLCONFIGDIR']=str(base/'work/mpl')
os.environ['NUMBA_NUM_THREADS']='4'
import torch,numpy as np
from scipy import ndimage as nd
from cellpose import models
original=base.parent/'additional_checks/work'
torch.set_num_threads(6);torch.set_num_interop_threads(1)
im=np.load(original/'reg020_Hoechst1_native.npy',mmap_mode='r',allow_pickle=False)
assert im.shape==(3468,4620)
m=models.CellposeModel(gpu=False,model_type='nuclei',device=torch.device('cpu'))
assert m.diam_mean==17. and Path(m.pretrained_model).resolve()==weights
print('Loaded public nuclei weights; calibrated diam_mean',m.diam_mean,flush=True)
nuc,_,_=m.eval(np.asarray(im,dtype=np.uint16),diameter=17.,channels=[0,0],normalize=True,batch_size=8,
              flow_threshold=0.4,cellprob_threshold=0.,min_size=15,do_3D=False,augment=False)
nuc=nuc.astype(np.int32);assert nuc.ndim==2 and 0<nuc.max()<65535
dist,ind=nd.distance_transform_edt(nuc==0,return_indices=True)
grown=nuc.copy(); collar=(dist>0)&(dist<=3)
grown[collar]=nuc[ind[0,collar],ind[1,collar]]
assert np.all(grown[nuc>0]==nuc[nuc>0]) and np.array_equal(np.unique(nuc),np.unique(grown))
outfile=base/'results/reg020_reconstructed_labels.npz'
np.savez_compressed(outfile,nuclear=nuc.astype(np.uint16),territory=grown.astype(np.uint16))
report=dict(engine='Cellpose 3.1.1.1',model='nucleitorch_0',weights_sha256=hashlib.sha256(weights.read_bytes()).hexdigest(),diameter_px=17,flow_threshold=0.4,cellprob_threshold=0.,min_size=15,stage='Hoechst1 only; no deposited centres',shape=list(im.shape),nuclear_objects=int(nuc.max()),growth_px=3,input_sha256=hashlib.sha256((original/'reg020_Hoechst1_native.npy').read_bytes()).hexdigest(),labels_sha256=hashlib.sha256(outfile.read_bytes()).hexdigest())
(base/'results/segmentation_parameters.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(report),flush=True)
