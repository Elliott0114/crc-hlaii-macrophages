"""Link primary pathological measurements to the single-cell trial substudy using published identifiers and verifying clinical fields."""
from pathlib import Path
import re,itertools,json,openpyxl,pymupdf
import numpy as np,pandas as pd
from scipy.stats import spearmanr,rankdata
base=Path(__file__).resolve().parents[1]; s=base/'sources'; work=base/'work'
pdf=pymupdf.open(s/'picc_phase2_supp2.pdf')
def norm(x):return re.sub(r'\s+',' ',str(x or '')).strip()
def tables(pages):
 for k in pages:
    t=pdf[k].find_tables().tables
    assert len(t)==1
    for row in t[0].extract():yield [norm(x) for x in row]
demo={int(r[0]):r for r in tables(range(3,6)) if r[0].isdigit()}
primary=[];last=None
for r in tables(range(6,9)):
 if r[0].isdigit():last=int(r[0])
 elif not (not r[0] and '(ascending colon)' in r[2]):continue
 primary.append(dict(id=last,ctnm=r[2],stage=r[7],percent=float(r[8]),site='rectum' if 'rectum' in r[2] else 'ascending' if 'ascending colon' in r[2] else 'single'))
checks={}
for r in tables(range(9,14)):
 m=re.match(r'^(\d+)(?:\b|$)',r[0])
 if m and r[1] and r[2]=='Pathologist 1':
    site='rectum' if 'rectal' in r[0].lower() else 'ascending' if 'colon' in r[0].lower() else 'single'
    checks[int(m.group(1)),site]=float(r[1])
assert len(demo)==34 and len(primary)==len(checks)==36
assert all(checks[d['id'],d['site']]==d['percent'] for d in primary)
wb=openpyxl.load_workbook(s/'picc_s1.xlsx',read_only=True,data_only=True);link=[]
for r in list(wb.active.values)[3:]:
 if not isinstance(r[1],str) or not re.fullmatch('P[0-9]+',r[1]):continue
 if r[0]:treatment='T + C' if 'celecoxib' in r[0] else 'T'
 number=int(r[1][1:]);d=demo[number];choices=[a for a in primary if a['id']==number];site=r[2].lower().replace(' of colon','')
 a=next(x for x in choices if x['site']=='single' or x['site'] in site)
 flags=dict(sex_match=d[2][0]==r[6],age_match=int(d[3])==r[7],regimen_match=treatment==d[1],site_match=site in d[4].lower(),ctnm_match=a['ctnm'].split('-')[0]==r[5].split('-')[0],response_match=(r[11]=='pCR')==('ypT0N0' in a['stage']))
 if r[8:10]==('Y','Y'):assert all(flags.values()),(number,flags)
 link.append(dict(patient_id=r[1],**flags,sex_age_regimen_ctnm_verified=all(flags.values()),mmr_loss_identical=r[3].replace(' ','')==d[5].replace(' ',''),source_S2_S3_agree=True,multiple_primaries=len(choices)>1,residual_primary_pct=a['percent'],primary_regression_pct=100-a['percent'],tumour_pair=r[8:10]==('Y','Y')))
link=pd.DataFrame(link).set_index('patient_id');assert len(link)==19
link.to_csv(work/'picc_trial_linkage_local.csv')
p=pd.read_csv(work/'picc_patients_local.csv',index_col='patient_id').join(link,validate='one_to_one')
stage=pd.read_csv(work/'picc_stages_local.csv')
wide=stage.pivot(index='patient_id',columns='sampling_stage',values='gene_SPP1')
p['SPP1']=wide.post_treatment_tumor-wide.pre_treatment_tumor;p=p.rename(columns={'change':'six_chain'})
assert p.tumour_pair.all() and len(p)==sum(link.tumour_pair)
p.to_csv(work/'picc_paired_verified_local.csv')
rows=[]
covered=p[(p.pre_cells>=20)&(p.post_cells>=20)]
for frame,a in [('all_eight',p),('at_least20',covered),('all_single_primaries',p[~p.multiple_primaries]),('all_matching_MMR_loss_list',p[p.mmr_loss_identical]),('covered_matching_MMR_loss_list',covered[covered.mmr_loss_identical])]:
 for name in ['six_chain','SPP1']:
    x=a[name].to_numpy();y=a.primary_regression_pct.to_numpy();n=len(y)
    rho=spearmanr(x,y).statistic
    # All permutations of the actually observed tied response ranks; no imputed gradients.
    values=np.array(sorted(set(itertools.permutations(y))))
    rx=rankdata(x);rx-=rx.mean();ry=rankdata(values,axis=1);ry-=ry.mean(axis=1,keepdims=True)
    null=ry@rx/np.sqrt(np.sum(ry*ry,axis=1)*sum(rx*rx))
    exact=np.mean(abs(null)>=abs(rho)-1e-12)
    ix=np.random.default_rng(42).integers(n,size=(20000,n));brx=rankdata(x[ix],axis=1);bry=rankdata(y[ix],axis=1)
    brx-=brx.mean(axis=1,keepdims=True);bry-=bry.mean(axis=1,keepdims=True)
    den=np.sqrt(np.sum(brx*brx,axis=1)*np.sum(bry*bry,axis=1));good=den>0
    q=np.quantile(np.sum(brx[good]*bry[good],axis=1)/den[good],[.025,.975])
    leaves=[(spearmanr(np.delete(x,j),np.delete(y,j)).statistic if np.ptp(np.delete(y,j))>0 else np.nan) for j in range(n)]
    rows.append(dict(frame=frame,endpoint=name,n=n,distinct_outcomes=len(np.unique(y)),rvt_distribution='|'.join(str(k)+':'+str(t) for k,t in zip(*np.unique(100-y,return_counts=True))),rho=rho,exact_two_sided_p=exact,unique_permutations=len(values),max_attainable_abs_rho=max(abs(null)),bootstrap_draws=20000,bootstrap_estimable=int(good.sum()),boot_unestimable_fraction=1-good.mean(),conditional_lo=q[0],conditional_hi=q[1],estimable_leave_one_out=int(np.isfinite(leaves).sum())))
report=pd.DataFrame(rows);report.to_csv(base/'results/picc_continuous_regression.csv',index=False)
summary=dict(matched_trial_numbers=len(link),agreement_sex_age_regimen_site_ctnm_response=int(link.sex_age_regimen_ctnm_verified.sum()),per_field_agreement={c:int(link[c].sum()) for c in flags},mmr_protein_list_identical=int(link.mmr_loss_identical.sum()),paired=len(p),paired_core_fields_all_match=int(p.sex_age_regimen_ctnm_verified.sum()),paired_exact_mmr_loss_list=int(p.mmr_loss_identical.sum()),S2_S3_concordant_lesions=len(primary),trial_participants=len(demo),double_primaries_in_pairs=int(p.multiple_primaries.sum()),paired_double_primary_lesion='rectum in the substudy; both primary tumours had identical zero residual')
(base/'results/picc_source_linkage.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8');print(summary);print(report.round(4).to_string(index=False))
