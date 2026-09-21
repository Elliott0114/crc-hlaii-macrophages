"""Validate generated populations, testing families, figures and workbook cells."""
import argparse
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from openpyxl import load_workbook
from PIL import Image
from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests
from workflow_paths import ROOT, CODE_ROOT

CHECKS=[];DIFFERENCES=[]
def check(name,condition,detail=None):
    CHECKS.append({'check':name,'passed':bool(condition),'detail':detail})
def load(rel):
    p=ROOT/'results'/rel
    return pd.read_csv(p,sep=',' if '.csv' in p.name else '\t',low_memory=False)
def equivalent(a,b):
    if a is None or b is None:return a is None and b is None
    if isinstance(a,(int,float)) and isinstance(b,(int,float)):
        if math.isnan(a) or math.isnan(b):return math.isnan(a) and math.isnan(b)
        return math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-12)
    return type(a)==type(b) and a==b
def compare_tree(a,b,where):
    if isinstance(a,dict) and isinstance(b,dict):
        if set(a)!=set(b):DIFFERENCES.append({'at':where,'kind':'keys','expected':sorted(a),'actual':sorted(b)})
        for k in a.keys()&b.keys():compare_tree(a[k],b[k],where+'/'+str(k))
    elif isinstance(a,list) and isinstance(b,list):
        if len(a)!=len(b):DIFFERENCES.append({'at':where,'kind':'length','expected':len(a),'actual':len(b)})
        for i,(x,y) in enumerate(zip(a,b)):compare_tree(x,y,where+'/'+str(i))
    elif not equivalent(a,b):DIFFERENCES.append({'at':where,'kind':'value','expected':a,'actual':b})

def populations():
    state=load('atlas/state_cell_metrics.tsv.gz')
    check('Atlas macrophage frame',len(state)==33712 and state[['study_id','donor_id']].drop_duplicates().shape[0]==51 and state.study_id.nunique()==9)
    check('Available-feature depth floor',state.available_feature_umi.ge(1500).all())
    check('Atlas rows unique',state.atlas_row.is_unique)
    core=load('refined/rna/cell_values.tsv.gz')
    check('Tumour cell frame',len(core)==26110 and core.sample_type.eq('tumor').all())
    hold=load('refined/rna/held_out_folds.tsv')
    check('Nine held-out studies',len(hold)==9 and hold.held_out_study.is_unique)
    check('Held-out results are descriptive',not any(c.lower() in ['p','p_value','ci_low','ci_high'] for c in load('refined/rna/held_out_summary.tsv')))
    bh=load('source_tables/crc_atlas_external_paired_meta_summary.csv').query("specification=='external_naive_all_myeloid_min20' and feature_type=='target' and metric=='detection'")
    check('Eight-target BH family',len(bh)==8 and bh.n_pairs.eq(77).all() and bh.n_studies.eq(10).all() and np.allclose(bh.family_fdr,multipletests(bh.exact_study_signflip_p,method='fdr_bh')[1],atol=1e-14,rtol=0))
    families=[('Four fully adjusted RNA endpoints','refined/rna/conditional_summary.tsv',"model=='expanded'",'p','holm_p',4),
        ('Four component endpoints','refined/rna/component_summary.tsv',None,'p','holm_p',4),
        ('Eight matched / higher-SPP1 endpoints','matching_spatial/rna_summary.tsv',None,'p','holm_p',8),
        ('Six additional-source endpoints','context/additional_source_relationship_summary.tsv',None,'study_signflip_p','holm_p_six_tests',6),
        ('Eight raw-count endpoints','expanded/replication/primary_eight_comparisons.tsv',None,'p_value','holm_p_primary_family',8),
        ('Nine inflammatory-component endpoints','expanded/rna/component_summary.tsv',None,'p_value','holm_p_9',9),
        ('Six inflammatory-reference endpoints','atlas/ibd_comparison_summary.tsv',None,'exact_permutation_p','holm_p_6',6)]
    for name,path,query,p,adjusted,n in families:
        d=load(path);d=d.query(query) if query else d
        check(name,len(d)==n and np.allclose(d[adjusted],multipletests(d[p].fillna(1),method='holm')[1],atol=1e-14,rtol=0))
    clinical=load('longitudinal/clinical_patient_frame.tsv')
    check('CRC inclusion excludes two gastric patients',len(clinical)==22 and clinical.crc_only.sum()==20)
    check('Negative regression values retained',clinical.loc[clinical.crc_only,'tumor_regression_ratio'].min()<0)
    stage=load('refined/clinical/longitudinal_patients.tsv')
    check('Clinical compartment coverage',stage.groupby('compartment').both_ge20.sum().to_dict()=={'eligible_myeloid':16,'macrophage_lineage':10})
    check('Complete clinical mappings',len(stage)==40 and not stage.duplicated(['patient_id','compartment']).any())
    ps=load('matching_spatial/protein_spatial_cells.tsv.gz')
    check('CODEX population',ps.patient_id.nunique()==14 and ps.region.nunique()==21 and len(ps)==307382)
    for path,cols in [('context/protein_patient_holdout_cv.tsv',['patient_id']),('matching_spatial/protein_classifier_cv.tsv',['heldout_phenotypes_in_training','heldout_patient_in_training'])]:
        d=load(path)
        check(path+' donor count',len(d)==17)
        if 'heldout_patient_in_training' in d:check('No held-out cells in training',d[cols].eq(0).all().all())
    post=load('refined/clinical/costimulation_patients.tsv')
    check('Post-treatment patients',len(post)==13 and post.pcr.sum()==9 and post.patient_id.is_unique)
    rec=load('refined/clinical/post_treatment_recomputation.tsv')
    check('Four-module exact maxT family',len(rec)==4 and np.isclose(rec.set_index('module').loc['costimulation','maxT_p'],8/715,rtol=0,atol=1e-14))

def figures():
    p=ROOT/'publication'
    panels=json.loads((p/'panel_manifest.json').read_text(encoding='utf-8'))
    manifest=json.loads((p/'figure_manifest.json').read_text(encoding='utf-8'))
    check('Exactly 59 distinct panels',len(panels)==59 and len({v['panel'] for v in panels})==59)
    check('Six main and six supplemental figures',len(manifest)==12)
    for f in manifest:check(f['figure']+' layout',not f['clipped_data'] and not f['outside_text_candidates'] and f['minimum_font_pt']>=8)
    for folder,names in [('main_figures',[str(i) for i in range(1,7)]),('supplementary_figures',['S'+str(i) for i in range(1,7)])]:
        for name in names:
            check('Figure '+name+' vector and raster files',all((p/folder/('Figure_'+name+'.'+ext)).is_file() for ext in ['pdf','svg','png']))
    check('Graphical abstract files',all((p/'graphical_abstract'/('Graphical_abstract.'+ext)).is_file() for ext in ['pdf','svg','png']))
    for name,n in [('Additional_file_2.xlsx',4),('Additional_file_3.xlsx',33),('Table_1.xlsx',1)]:
        b=load_workbook(p/name,read_only=True,data_only=True);check(name+' sheet count',len(b.sheetnames)==n)

def compare_reference(reference):
    paths=json.loads((CODE_ROOT/'config/reference_paths.json').read_text(encoding='utf-8'))
    def translated(text):
        for old,new in sorted(paths.items(),key=lambda x:-len(x[0])):text=text.replace(old,new)
        return text
    def source_list(text):
        if isinstance(text,str) and '; ' in text and all(s.startswith('results/') for s in text.split('; ')):
            return '; '.join(sorted(text.split('; ')))
        return text
    def map_tree(v):
        if isinstance(v,str):return translated(v)
        if isinstance(v,list):return [map_tree(x) for x in v]
        if isinstance(v,dict):return {translated(k):map_tree(x) for k,x in v.items()}
        return v
    manifest=json.loads((reference/'source_manifest.json').read_text(encoding='utf-8'))
    for rel in manifest:
        if rel.endswith('Manuscript.md'):continue
        a=reference/'source_data'/rel;b=ROOT/translated(rel)
        if not b.exists():check('Computed figure source '+rel,False,'missing '+str(b));continue
        count=len(DIFFERENCES)
        if rel.endswith('.json'):compare_tree(map_tree(json.loads(a.read_text(encoding='utf-8'))),json.loads(b.read_text(encoding='utf-8')),translated(rel))
        else:
            sep=',' if '.csv' in rel else '\t'
            aa,bb=pd.read_csv(a,sep=sep,low_memory=False),pd.read_csv(b,sep=sep,low_memory=False)
            compare_tree(map_tree(aa.to_dict('split')),bb.to_dict('split'),translated(rel))
        check('Frozen figure input '+translated(rel),len(DIFFERENCES)==count)
    for name in ['plotted_source_records.json','panel_manifest.json','map_display_definition.json']:
        count=len(DIFFERENCES)
        compare_tree(map_tree(json.loads((reference/name).read_text(encoding='utf-8'))),json.loads((ROOT/'publication'/name).read_text(encoding='utf-8')),name)
        check('Figure metadata '+name,len(DIFFERENCES)==count)
    for name in ['Additional_file_2.xlsx','Additional_file_3.xlsx']:
        a=load_workbook(reference/name,read_only=True,data_only=True);b=load_workbook(ROOT/'publication'/name,read_only=True,data_only=True)
        check(name+' sheet names',a.sheetnames==b.sheetnames)
        for sheet in a.sheetnames:
            count=len(DIFFERENCES);aa=list(a[sheet].values);bb=list(b[sheet].values)
            for i in range(max(len(aa),len(bb))):
                x=aa[i] if i<len(aa) else ();y=bb[i] if i<len(bb) else ()
                for j in range(max(len(x),len(y))):
                    expected=x[j] if j<len(x) else None;actual=y[j] if j<len(y) else None
                    if isinstance(expected,str):expected=translated(expected)
                    # Three provenance cells now point to recomputed tables, replacing
                    # the old PDF/workbook extraction. Only these source labels change.
                    if sheet=='17_Analysis_index' and j==7:
                        if str(x[0]).startswith('Fig. 1a / Table 1: nested cohorts'):
                            expected='results/atlas/state_cell_metrics.tsv.gz; results/source_tables/crc_atlas_external_paired_meta_summary.csv'
                        elif str(x[0]).startswith('Table S3: inflammation reference'):
                            expected='results/atlas/ibd_comparison_summary.tsv'
                        elif str(x[0]).startswith('Table S4 / Fig. S6f: post-treatment families'):
                            expected='results/source_tables/gse205506_response_primary_associations.csv; results/source_tables/gse205506_antigen_machinery_core_associations.csv'
                    if sheet=='29_Figure_locations' and j==2:expected,actual=source_list(expected),source_list(actual)
                    if not equivalent(expected,actual):DIFFERENCES.append({'at':f'{name}/{sheet}/{get_column_letter(j+1)}{i+1}',
                        'kind':'workbook_cell','expected':expected,'actual':actual})
            check(name+'/'+sheet+' cells',len(DIFFERENCES)==count)
    table_lines=[line for line in (reference/'Manuscript.md').read_text(encoding='utf-8').splitlines() if line.startswith('|')]
    expected_table=[[v.strip() for v in line.strip().strip('|').split('|')] for line in table_lines]
    expected_table=[r for r in expected_table if not all(set(v)<=set('-: ') for v in r)]
    generated=load_workbook(ROOT/'publication/Table_1.xlsx',read_only=True,data_only=True)
    count=len(DIFFERENCES)
    compare_tree(expected_table,[list(r) for r in generated.active.values],'Table_1.xlsx/cells')
    check('Table 1 cells against manuscript',len(DIFFERENCES)==count)
    for folder in ['main_figures','supplementary_figures','graphical_abstract']:
        for a in sorted((reference/folder).glob('*.png')):
            b=ROOT/'publication'/folder/a.name
            aa,bb=np.array(Image.open(a).convert('RGBA')),np.array(Image.open(b).convert('RGBA'))
            check('PNG pixels '+a.name,aa.shape==bb.shape and np.array_equal(aa,bb),
                {'different_pixels':int(np.any(aa!=bb,axis=2).sum())} if aa.shape==bb.shape else {'expected_shape':aa.shape,'actual_shape':bb.shape})

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--reference-dir',type=Path);args=parser.parse_args()
    populations();figures()
    if args.reference_dir:compare_reference(args.reference_dir)
    report=ROOT/'logs/validation';report.mkdir(parents=True,exist_ok=True)
    result={'checks':CHECKS,'passed':sum(c['passed'] for c in CHECKS),'total':len(CHECKS),
        'comparison_tolerance':{'relative':1e-10,'absolute':1e-12},'reference_supplied':bool(args.reference_dir),'differences':DIFFERENCES}
    (report/'validation.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,default=str)+'\n',encoding='utf-8')
    print(f"Validation: {result['passed']}/{result['total']} passed; {len(DIFFERENCES)} detailed differences. {report}")
    for c in CHECKS:
        if not c['passed']:print('FAIL',c['check'],c['detail'])
    if result['passed']!=result['total']:raise SystemExit(1)

if __name__=='__main__':
    from openpyxl.utils import get_column_letter
    main()
