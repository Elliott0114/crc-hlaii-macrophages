import sys, numpy as np, pandas as pd
from openpyxl import load_workbook
from scipy.stats import rankdata,spearmanr
from itertools import combinations,product
s=load_workbook(sys.argv[1],read_only=True)['25_Costimulation']; a=list(s.values); header=a[2]
d=pd.DataFrame(a[3:16],columns=header); assert len(d)==13 and d.pcr.sum()==9 and d['patient id'].nunique()==13
print(d.groupby(['regimen class','pcr']).size())
y=d['module costimulation'].to_numpy(float); p=d.pcr.to_numpy(bool); ranks=rankdata(y); regs=d['regimen class'].to_numpy()
g=[np.flatnonzero(regs==r) for r in np.unique(regs)]
def eff(x,b):return np.sign(x[b][:,None]-x[~b][None,:]).mean()
def score(x,b):return sum((x[j][b[j]].mean()-x[j][~b[j]].mean())*sum(b[j])*sum(~b[j]) for j in g)
choices=[]
for j in g:
 c=int(p[j].sum()); choices.append(list(combinations(j,c)))
perms=[np.isin(np.arange(len(d)),np.concatenate(q)) for q in product(*choices)]
assert len(perms)==210
np.savetxt('costim_group_counts.csv',np.array([[r,v,int(sum((regs==r)&(p==v)))] for r in np.unique(regs) for v in (0,1)],object),fmt='%s',delimiter=',',header='regimen,pcr,n',comments='')
rows=[]
for k in ('module costimulation','gene CD40','gene CD80','gene CD86'):
 x=d[k].to_numpy(float); rr=rankdata(x); v=score(rr,p); null=np.array([score(rr,b) for b in perms])
 rows.append(dict(endpoint=k,adjustment='within regimen exact rank',cliff=eff(x,p),statistic=v,permutation_p=np.mean(np.abs(null)>=abs(v)-1e-9),allocations=len(perms),rho_cells=spearmanr(x,d['n myeloid cells']).statistic,rho_umis=spearmanr(x,d['myeloid library sum']).statistic,min_leave_one_out=min(eff(np.delete(x,i),np.delete(p,i)) for i in range(13)),max_leave_one_out=max(eff(np.delete(x,i),np.delete(p,i)) for i in range(13))))
for nm in ('n myeloid cells','myeloid library sum'):
 z=np.column_stack((np.ones(13),regs==regs[0],rankdata(d[nm])))
 res=ranks-z@np.linalg.lstsq(z,ranks,rcond=None)[0]
 rows.append(dict(endpoint='module costimulation',adjustment='descriptive residual ranks: regimen plus '+nm,cliff=eff(res,p)))
s=pd.DataFrame(rows);s.to_csv('costim_sensitivity.csv',index=False);print(s.to_string(index=False))
d.drop(columns=['patient id','sample id']).to_csv('costim_analysis_values.csv',index=False)
