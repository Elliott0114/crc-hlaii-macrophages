"""Build Table 1 and both complete supplementary workbooks from analysis outputs."""
import json
import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter
from workflow_paths import ROOT, CODE_ROOT
from src.reporting.table_sources import frames, read
from src.reporting.table_labels import readable

OUT=ROOT/'publication'
DISPLAY={'resident_associated':'FOLR2/LYVE1/SELENOP score','inflammatory':'IL1B/S100A8/S100A9 score',
    'HLAII':'Six-gene HLA-II','legacy_HLAII':'Six-gene HLA-II','heterodimer':'HLA-II heterodimer transcripts',
    'marker_gate':'Lineage-marker gate','patient_crossfit':'Main patient-held-out classifier',
    'folr2_excluded_crossfit':'FOLR2-excluded patient-held-out classifier','author_macrophage':'Author macrophage labels',
    'eligible_myeloid':'Whole myeloid','macrophage_lineage':'Monocyte/macrophage union',
    'remove_phenotype_anchors':'Remove FOLR2/SPP1 phenotype anchors','retain_phenotype_anchors':'Retain FOLR2/SPP1 phenotype anchors',
    'base':'Base adjustment','expanded':'Fully adjusted','C1Q_adjusted':'+ C1Q',
    'C1Q_monocyte_adjusted':'+ C1Q and monocyte','known_contexts':'+ C1Q, monocyte and IFN'}

def config(name):return json.loads((CODE_ROOT/'config'/name).read_text(encoding='utf-8'))
def clean(v):
    if isinstance(v,(list,dict)):return str(v)
    if v is None or pd.isna(v):return None
    return v.item() if isinstance(v,np.generic) else v
def put(ws,row,values,header=False):
    for j,v in enumerate(values,1):
        c=ws.cell(row,j,clean(v))
        c.font=Font(name='Calibri',size=10,bold=header,color='FFFFFF' if header else '25323B')
        c.alignment=Alignment(vertical='top',wrap_text=True)
        if header:c.fill=PatternFill('solid',fgColor='287F8E')
        elif isinstance(v,float):c.number_format='0.0000'
def table(ws,row,frame):
    put(ws,row,list(frame.columns),True)
    for i,values in enumerate(frame.itertuples(index=False,name=None),row+1):put(ws,i,values)
    ws.freeze_panes='A'+str(row+1)
def display(frame):
    frame=frame.copy()
    for c in frame.select_dtypes(include='object'):
        frame[c]=frame[c].map(lambda v:DISPLAY.get(v,v) if isinstance(v,str) else v)
    frame.columns=[str(c).replace('_',' ') for c in frame.columns]
    return frame
def finish(book,path):
    for ws in book:
        ws.sheet_view.zoomScale=85
        for j in range(1,ws.max_column+1):ws.column_dimensions[get_column_letter(j)].width=26
    book.save(path)
def interval(value,lo,hi):return f'{value:.3f} ({lo:.3f} to {hi:.3f})'.replace('-','−')

def supplementary_data(raw):
    book=Workbook();book.remove(book.active)
    ws=book.create_sheet('Contents')
    for i,values in config('workbook_contents.json').items():put(ws,int(i),values)
    recipes=config('table_recipes.json')
    for name,sheet in config('workbook_layout.json').items():
        ws=book.create_sheet(name);put(ws,1,[sheet['title']]);put(ws,2,['Back to contents'])
        ws.cell(2,1).hyperlink="#'Contents'!A1"
        for block in sheet['blocks']:
            key=block['id'];frame=raw[key];columns=[]
            assert len(frame)==block['n_rows'],(key,len(frame),block['n_rows'])
            for rule in recipes[key]:
                values=frame[rule['column']].copy()
                if rule.get('transform')=='tanh':values=np.tanh(values)
                if rule.get('transform')=='readable':values=values.map(readable)
                if rule.get('labels'):values=values.map(lambda v:rule['labels'].get(v,v) if isinstance(v,str) else v)
                columns.append(values.reset_index(drop=True))
            rendered=pd.concat(columns,axis=1);rendered.columns=block['headers']
            put(ws,block['title_row'],[block['title']])
            if block['note']:put(ws,block['title_row']+1,[block['note']])
            table(ws,block['header_row'],rendered)
    # Keep the full eight-target BH family, in its original order.
    genes=['CSF1R','MMP9','S100A9','CXCL8','SPP1','PADI4','ARG1','CXCR2']
    bh=read('source_tables/crc_atlas_external_paired_meta_summary.csv').query("specification=='external_naive_all_myeloid_min20' and feature_type=='target' and metric=='detection'").set_index('feature').loc[genes].reset_index()
    cols=['feature','n_pairs','n_studies','equal_study_estimate','hierarchical_bootstrap_ci_low','hierarchical_bootstrap_ci_high','exact_study_signflip_p','family_fdr']
    assert len(bh)==8 and bh.n_pairs.eq(77).all() and bh.n_studies.eq(10).all()
    ws=book['02_Paired_tissue']
    put(ws,48,['External paired myeloid detection: original eight-target Benjamini–Hochberg family'])
    put(ws,49,['Frozen source: results/source_tables/crc_atlas_external_paired_meta_summary.csv; external_naive_all_myeloid_min20; target; detection. No new inference.'])
    d=bh[cols].copy();d.columns=['Gene','Patient pairs','Studies','Tumour−normal detection difference','95% CI, lower','95% CI, upper','Exact study sign-flip P','BH-adjusted P'];table(ws,50,d)
    bh.to_csv(OUT/'bh_family_results.tsv',sep='\t',index=False)
    loo=raw['D40'].query("neighborhood=='T_cell'").sort_values('omitted_patient')
    patient_map=pd.DataFrame({'Display index':range(1,len(loo)+1),'CODEX patient ID':loo.omitted_patient.to_numpy()})
    ws=book['12_Spatial_patients'];put(ws,569,['Figure S5d: omitted CODEX patient index']);table(ws,570,patient_map)
    patient_map.to_csv(OUT/'codex_patient_display_mapping.tsv',sep='\t',index=False)
    table(book.create_sheet('17_Analysis_index'),1,pd.read_csv(CODE_ROOT/'docs/analysis_index.tsv',sep='\t').fillna(''))
    for sheet,blocks in config('workbook_additions.json').items():
        ws=book.create_sheet(sheet)
        for block in blocks:
            put(ws,block['title_row'],[block['title']]);table(ws,block['title_row']+1,display(read(block['path'])))
    records=json.loads((OUT/'plotted_source_records.json').read_text(encoding='utf-8'))
    panels=json.loads((OUT/'panel_manifest.json').read_text(encoding='utf-8'))
    pindex=pd.DataFrame([{**p,'source_files':'; '.join(sorted(set(r['source'] for r in records if r['panel']==p['panel']))) if p['panel']!='Figure_1A' else 'Manuscript Table 1; unchanged source cohort counts',
        'result_records':sum(len(r['rows']) for r in records if r['panel']==p['panel'])} for p in panels]).drop(columns='box_mm')
    small=[{'Figure panel':r['panel'],'Result source':r['source'],**row} for r in records if not r['description'].startswith('Region centroids') for row in r['rows']]
    table(book.create_sheet('29_Figure_locations'),1,pindex)
    table(book.create_sheet('30_Figure_values'),1,pd.DataFrame(small))
    table(book.create_sheet('31_Post_treatment_patients'),1,read('refined/clinical/costimulation_patients.tsv'))
    table(book.create_sheet('32_Baseline_associations'),1,read('refined/clinical/baseline_sensitivity.tsv'))
    pindex.to_csv(OUT/'Panel_source_index.tsv',sep='\t',index=False)
    finish(book,OUT/'Additional_file_3.xlsx')

def supplementary_tables(raw):
    book=Workbook();book.remove(book.active)
    for name,rows in config('supplement_layout.json').items():
        ws=book.create_sheet(name)
        for row,values in rows.items():put(ws,int(row),values)
    gene_def=json.loads((ROOT/'results/expanded/rna/gene_definitions.json').read_text(encoding='utf-8'))
    assert len(gene_def['controls']['IFNG_response'])==book['Table S1'].cell(22,3).value
    clinical=raw['D50'];n=len(clinical)
    count=lambda k:f'{k} ({100*k/n:.0f}%)'
    ages=clinical.Age
    values=[f'{ages.median():g} ({ages.min():g}–{ages.max():g})',
        count(int(clinical.Gender.eq('Male').sum())),count(int(clinical.Gender.eq('Female').sum()))]
    values += [count(int(clinical['Tumor stage'].eq(s).sum())) for s in ['II','III','IV']]
    values += [count(int(clinical.dmmr.eq(v).sum())) for v in [1,0]]
    values += [count(int((clinical.dmmr.eq(d)&clinical.combination_chemotherapy.eq(c)).sum())) for d,c in [(1,0),(0,0),(0,1)]]
    names=[('Age, years','Median (range)'),('Gender','Male'),('Gender','Female'),('Tumour stage','II'),('Tumour stage','III'),('Tumour stage','IV'),
        ('MMR classification','dMMR'),('MMR classification','pMMR'),('Treatment and MMR group','dMMR: anti-PD-1 monotherapy'),('Treatment and MMR group','pMMR: anti-PD-1 monotherapy'),('Treatment and MMR group','pMMR: anti-PD-1 plus CapeOx')]
    for i,(pair,value) in enumerate(zip(names,values),4):put(book['Table S2'],i,[*pair,value])
    cover=read('refined/clinical/longitudinal_patients.tsv')[['patient_id','compartment','pre_cells','post_cells','both_ge20','dmmr','combination_chemotherapy']]
    cover=display(cover);cover.iloc[:,4]=cover.iloc[:,4].map({True:'Yes',False:'No'})
    for i,row in enumerate(cover.itertuples(index=False,name=None),21):put(book['Table S2'],i,row)
    for i,r in enumerate(read('atlas/ibd_comparison_summary.tsv').itertuples(),4):
        put(book['Table S3'],i,[r.condition+' versus HC','Six-gene HLA-II' if r.endpoint=='HLAII' else r.endpoint,
            round(r.control_mean,3),round(r.disease_mean,3),interval(r.difference,r.ci_low,r.ci_high),round(r.exact_permutation_p,4),round(r.holm_p_6,4)])
    labels=['Six-gene HLA-II score','SPP1 expression','Neutrophil gene-set score']
    for i,(r,label) in enumerate(zip(raw['D56'].itertuples(),labels),5):
        put(book['Table S4'],i,[label,round(r.pcr_median,3),round(r.non_pcr_median,3),r.expected_direction,
            interval(r.oriented_cliff_delta,r.oriented_cliff_ci_low,r.oriented_cliff_ci_high),round(r.exact_two_sided_p,4),round(r.exact_maxT_fwer_p,4)])
    labels=['HLA-II transcriptional regulators','Antigen processing and loading','HLA-II heterodimer transcripts','Costimulation']
    for i,(r,label) in enumerate(zip(raw['D57'].query("feature_type=='core_module'").itertuples(),labels),11):
        put(book['Table S4'],i,[label,round(r.pcr_median,3),round(r.non_pcr_median,3),interval(r.oriented_cliff_delta,r.cliff_ci_low,r.cliff_ci_high),None,
            round(r.exact_p_two_sided,4),round(r.westfall_young_max_abs_fwer,4)])
    post=read('refined/clinical/costimulation_patients.tsv')
    for i,row in enumerate(post.itertuples(index=False,name=None),21):put(book['Table S4'],i,row)
    detected=[int(post['raw_gene_'+gene].gt(0).sum()) for gene in ['CD40','CD80','CD86']]
    assert detected==[13,12,13]
    missing=post.loc[post.raw_gene_CD80.eq(0)].iloc[0]
    put(book['Table S4'],38,['Coverage',f'All three genes present in all source feature tables. CD40/CD86 detected in {detected[0]}/{len(post)} pseudobulks; CD80 in {detected[1]}/{len(post)} (zero in pCR patient {missing.patient_id}). Per-cell positivity was not estimated.'])
    finish(book,OUT/'Additional_file_2.xlsx')

def table_one(raw):
    definitions=config('table1_layout.json')
    counts=raw['D01'].included_n.tolist()
    additional=raw['D21'].iloc[0];rna=raw['D27']
    high=rna.query("analysis=='high_spp1'").iloc[0];matched=rna.query("analysis=='matched'")
    protein=read('refined/protein/definition_coverage.tsv')
    post=read('refined/clinical/costimulation_patients.tsv')
    descriptions=[f'{counts[i]} paired patients' for i in range(3)]+[
       f'{counts[3]} paired patients, {len(raw["D02"])} studies',f'{counts[4]} paired patients, {int(raw["D02"].depth_myeloid_pairs.gt(0).sum())} studies',
       f'{counts[5]} paired patients, {int(raw["D02"].depth_macrophage_pairs.gt(0).sum())} studies',
       f'{int(additional.n_patients)} patients, {int(additional.n_studies)} studies',
       f'{int(high.n_units)} patients, {int(high.n_clusters)} studies',
       f'{int(matched.iloc[0].n_units)} / {int(matched.iloc[2].n_units)} patients, {int(matched.n_clusters.max())} studies',
       f'{counts[7]} paired patients, {int(raw["D02"].common_state_pairs.gt(0).sum())} studies',
       f'{protein.patient_id.nunique()} patients, {raw["D28"].region.nunique()} tumour regions',
       f'{counts[9]} CRC patients with paired stages',
       f'{counts[11]} donors: '+', '.join(f'{int(raw["D54"].condition.eq(c).sum())} {c}' for c in ['HC','UC','CD']),
       f'{len(post)} post-treatment patients ({int(post.pcr.sum())} pCR; {int(post.pcr.eq(0).sum())} non-pCR)']
    result=pd.DataFrame(definitions['rows'],columns=definitions['columns'])
    result.iloc[:,1]=descriptions
    result.to_csv(OUT/'Table_1.tsv',sep='\t',index=False)
    (OUT/'Table_1.md').write_text(result.to_markdown(index=False)+'\n',encoding='utf-8')
    book=Workbook();book.active.title='Table 1';table(book.active,1,result);finish(book,OUT/'Table_1.xlsx')

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    raw=frames()
    supplementary_data(raw);supplementary_tables(raw);table_one(raw)
    print('Built Table 1, Tables S1–S4, and all 32 Supplementary Data sheets.',flush=True)

if __name__=='__main__':main()
