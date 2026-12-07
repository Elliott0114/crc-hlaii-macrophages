"""Verify target identity and registration permissions using the three published reagent lists."""
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
import json,hashlib
from openpyxl import load_workbook
from lxml import etree
import pandas as pd
out=Path(__file__).resolve().parents[1];proj=out.parents[2];src=out/'public_sources'
zp=proj/'reports/external_rna/downloads/matusiak_supplements.zip'
with ZipFile(zp) as z:m=z.read('cd-23-1300_table_s2_suppst2.xlsx')
assert len(m)==11652
mrows=list(load_workbook(BytesIO(m),read_only=True,data_only=True).active.values)
assert any(r[0]=='HLADR' and r[1]=='EPR3692' and r[3]=='ab215985' for r in mrows)
w=load_workbook(src/'KEYNOTE_Supplementary_Tables.xlsx',read_only=True,data_only=True)
s=list(w['Supplementary Table 5'].values);t=list(w['Supplementary Table 2'].values)
records=[]
for i,r in enumerate(s,1):
    if r[1] in ['FOLR2','HLA-DR/DP/DQ','CD68','CD74','CD163']:
        records.append(dict(source='Bortolomeazzi',sheet='Supplementary Table 5',row=i,marker=r[1],catalogue=r[5],application=r[8]))
for i,r in enumerate(mrows,1):
    if r[0] in ['HLADR','FOLR2-Biotin','CD68']:records.append(dict(source='Matusiak',sheet='CODEX panel ab used for METHODS',row=i,marker=r[0],cat_clone=r[1],catalogue=r[3]))
assert s[35][1]=='FOLR2' and s[36][1]=='HLA-DR/DP/DQ' and s[36][5]=='ab7856' and 'III' in s[36][8]
pd.DataFrame(records).to_csv(out/'results/CRC_antibody_scope.csv',index=False)
dc=json.loads((src/'independent_imc_datacite.json').read_text(encoding='utf-8'))['data']['attributes']
assert any('restricted' in r['rights'].lower() for r in dc['rightsList']) and any('Single_Cell_Data.csv' in d['description'] for d in dc['descriptions'])
paper=etree.parse(str(src/'KEYNOTE_immunogenomics.xml'));ptext=' '.join(' '.join(p.itertext()) for p in paper.xpath('//p'))
assert 'FOLR2' in ptext and 'CD68' in ptext and 'selected DB-CRCs' in ptext
scope=dict(historical_primary_paper_doi='10.1053/j.gastro.2021.06.064',source_article='https://pmc.ncbi.nlm.nih.gov/articles/PMC8527923/',reagent_table='https://ars.els-cdn.com/content/image/1-s2.0-S0016508521031784-mmc2.xlsx',methods='https://ars.els-cdn.com/content/image/1-s2.0-S0016508521031784-mmc1.pdf',clone_specification='https://www.abcam.com/en-us/products/primary-antibodies/hla-dr-dp-dq-antibody-cr3-43-ab7856',imc_deposit='https://doi.org/10.5281/zenodo.3743253',registry='https://api.datacite.org/dois/10.5281/zenodo.3743253',deposited_rights=dc['rightsList'],deposited_table='Single_Cell_Data.csv',matched_regions_in_extended_panel=17,source_selection='selected durable-benefit tumours for CD74-positive macrophage profiling',primary_assay_target='FOLR2 and HLA-DRA (EPR3692)',independent_assay_target='FOLR2 and HLA-DR/DP/DQ (CR3/43)',external_paired_rho=None,
input_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [src/'KEYNOTE_immunogenomics.xml',src/'KEYNOTE_Supplementary_Tables.xlsx',src/'KEYNOTE_Supplementary_Methods.pdf',src/'independent_imc_datacite.json']})
(out/'results/independent_protein_qualification.json').write_text(json.dumps(scope,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
