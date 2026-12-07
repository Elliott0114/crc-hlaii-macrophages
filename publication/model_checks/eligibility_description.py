"""Describe the original 77 patients without treating age bands as exact ages."""
import argparse
import re
from pathlib import Path
import pandas as pd

def build(source,output):
    d=pd.read_csv(source); assert len(d)==77 and not d.duplicated(['study_id','donor_id']).any()
    rows=[]
    for kept,g in d.groupby('retained_primary_51',sort=False):
        label='retained' if kept else 'excluded'
        def record(name,n,value,low='',high=''):
            rows.append([label,len(g),name,n,value,low,high])
        for key in ['n_depth_eligible','median_umi','median_detected','paired_all_myeloid_normal','paired_all_myeloid_tumor']:
            s=g[key].dropna()
            record(key+' (median and quartiles)',len(s),s.median(),s.quantile(.25),s.quantile(.75))
        for field in ['sex','tumor_stage']:
            for value,n in g[field].fillna('missing').value_counts().sort_index().items():
                record(field+' = '+value,len(g),int(n))
        ages=[]
        for value in g.age.dropna():
            m=re.fullmatch(r'(\d+)(?:-(\d+))?',str(value));assert m,value
            ages.append([int(m[1]), int(m[2] or m[1])])
        age=pd.DataFrame(ages,columns=['low','high'])
        record('age missing',len(g),int(g.age.isna().sum()))
        record('age in a band',len(g),int(age.low.ne(age.high).sum()))
        record('possible median age in years among patients with an age entry',len(age),'',age.low.median(),age.high.median())
    pd.DataFrame(rows,columns=['eligibility','patients','measure','denominator','value','lower','upper']).to_csv(output,index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('output',type=Path)
    q=p.parse_args();build(q.source,q.output)
