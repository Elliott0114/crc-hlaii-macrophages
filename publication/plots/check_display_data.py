"""Check plotting values against the archived source rows and estimates."""
from pathlib import Path
from statistics import mean
from collections import defaultdict
import csv, io, json, sys, math

p=Path(__file__).resolve().parents[1]
def csvz(key):
 with (p/key).open(encoding='utf-8-sig',newline='') as q:return list(csv.DictReader(q))
sys.path.insert(0,str(p))
from results_reader import FILES
def parsed(v):
 if v=='':return None
 if v in ('True','False'):return v=='True'
 try:return float(v)
 except ValueError:return v
def ws(s):
 with (p/FILES[s]).open(encoding='utf-8-sig',newline='') as f:return {i:[parsed(v)for v in row]for i,row in enumerate(csv.reader(f),1)}
D={i:{k:parsed(v)for k,v in row.items() if v!=''}for i,row in enumerate(csvz('figures/source_rows.csv'),2)}
def tri(i,keys=('estimate','ci_low','ci_high')):
 return [D[i][k]for k in keys]
P={}
for lo,hi in [(2,2),(6,27),(64,72),(201,208),(237,250),(258,269),(410,465),(1042,1054),(1069,1074),(1082,1101)]:
 for i in range(lo,hi+1):P[i]=tri(i)
for i in [3,4,5]:P[i]=tri(i,('equal_study_estimate','hierarchical_bootstrap_ci_low','hierarchical_bootstrap_ci_high'))
for i in [*range(251,258),*range(1075,1082)]:P[i]=tri(i,('rho','ci_low','ci_high'))
for i in [310,311,*range(1102,1108)]:P[i]=tri(i,('rho_difference','bonferroni_ci97_5_low','bonferroni_ci97_5_high'))
for i in [*range(209,223)]:P[i]=tri(i,('low_T_fraction','high_T_fraction','effect'))
for i in range(270,310):P[i]=tri(i,('compartment','dmmr','combination_chemotherapy','delta_heterodimer','tumor_regression_ratio'))
for i in range(312,316):P[i]=tri(i,('change_regression_rho','baseline_adjusted_change_regression_rho'))
for i in range(1108,1121):P[i]=tri(i,('pcr','module_costimulation'))
for i in range(1055,1069):P[i]=D[i]['estimate']
mat=[[D[i+j]['rho']for j in range(4)]for i in range(28,64,4)]
units=defaultdict(list)
for r in csvz('analysis_units/heldout.csv'):units[r['study'],r['model']].append(float(r['r2']))
go=[]
for i in range(28,64,4):
 st=D[i]['study_id'];base=units[st,'M1'];av=mean(base)
 assert all(len(units[st,k])==len(base) for k in ['M1_I','M1_F','M2'])
 go.append([st,len(base)]+[mean(units[st,k])-av for k in ['M1_I','M1_F','M2']])
assert sum(u[1]for u in go)==51 and all(u[2]>0 for u in go)
assert all(D[28+i*4]['study_id']==row[0]for i,row in enumerate(go))
for i,row in enumerate(go):
 for j in range(4):
  v=D[28+i*4+j]
  assert v['program']==['resident_associated','inflammatory'][j//2] and v['model']==['base','expanded'][j%2]
ind=ws('Individual genes');cl=ws('Clinical correlations');st1=ws('Four state stages');cv=ws('Held-out')
for i in [61,73,79,88,70,76,91,97,94]:P['IG'+str(i)]=ind[i][-3:]
P['clin10']=cl[10][4:5]+cl[10][6:8]
P['clin13']=cl[13][4:5]+cl[13][6:8]
for i in [34,35,36,37]:P['stage'+str(i)]=st1[i][-3:]
for i in [16,18,20]:P['hold'+str(i)]=cv[i][2:5]
for i,row in enumerate(csvz('figures/Figure_5F_values.csv')):P['space'+str(i)]=[float(row[v])for v in ('estimate_pp','low95_pp','high95_pp')]
for i,row in enumerate(csvz('figures/Figure_S7_values.csv')[6:]):P['state'+str(i)]=[float(row[v])for v in ('estimate','lo','hi')]
for row in csvz('replay/stage2/codex_panel_summary.csv'):
 P[row['definition']+'_'+row['spec']]=[float(row[v])for v in ('estimate','lo','hi')]
for i in [*range(2,28),*range(64,73),237,310,311,'clin10','stage35','hold18']:
 est,lo,hi=P[i];assert lo<=est<=hi

def match(a,b):
 if isinstance(a,(tuple,list)):return isinstance(b,(tuple,list))and len(a)==len(b)and all(match(v,w)for v,w in zip(a,b))
 if isinstance(a,(int,float))and isinstance(b,(int,float)):return math.isclose(a,b,rel_tol=1e-13,abs_tol=1e-13)
 return a==b
srows=csvz('figures/heldout_increments.csv')
assert len(srows)==len(go)
for r,v in zip(srows,go):
 assert match([r['study'],int(r['patients']),float(r['inflammatory_added']),float(r['FOLR2_programme_added']),float(r['both_added'])],v)
assert len(srows)==9
assert match([mean(r[i]for r in go)for i in [2,3,4]],[P['hold18'][0],P['hold16'][0],P['hold20'][0]])
for row in csvz('rna/sensitivity.csv'):
 if row['population'] in ('original', 'strict'):
  key='score_'+row['population']
  P[key]=[float(row[k]) for k in ('three','three_lo','three_hi')]
assert math.isclose(P['score_original'][0],P[27][0],abs_tol=1e-12) and all(math.isclose(x,y,abs_tol=1e-12) for x,y in zip(P['score_original'],P[27]))
assert 'score_strict' in P
# The numerator for each external series uses the low-monocyte gate.
stages = ['paired_all_myeloid', 'paired_macrophages_before_depth',
          'depth_filter_before_pair_requalification', 'eligible_pairs_after_depth',
          'primary_tumor_only_measurements']
cohort = csvz('results/cohort_flow_verified.csv')
assert [r['stage'] for r in cohort] == stages
flow = [[int(r[k]) for k in ('cells','patients','studies')] for r in cohort]
assert flow[0][1:] == [D[3]['n_pairs'],D[3]['n_studies']]
assert flow[3][1:] == flow[4][1:] == [51,9] and flow[4][0] == 26110
external = {}
for r in csvz('results/external_rna_flow.csv'):
 if r['population']=='strict_monocyte_marker_low' and r['frame'] in ('primary','GEO'):
  name = r['source']
  assert name not in external
  external[name] = f"{name}: {r['estimable']}/{r['source_patients']} evaluable"
assert set(external)=={'GSE294300','GSE302903'}
raw={'values':{str(k):v for k,v in P.items()},'study_rho':mat,'studies':go,
     'flow':flow,'external':external}
assert len(raw['values'])==len(P)
(p/'figures/display_data.json').write_text(json.dumps(raw,allow_nan=False),encoding='utf-8')
print('OK',len(P),'plot input groups,',len(go),'held-out studies and',len(mat),'study profiles')
