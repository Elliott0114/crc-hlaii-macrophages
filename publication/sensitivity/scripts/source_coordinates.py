"""Retrieve original measurement code, check the exact channel names and original centroid table."""
import re,json,hashlib,struct,zlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests,pandas as pd
from urllib.parse import quote
import image_archive as ia
out=ia.out;pub=out/'public_sources';work=out/'work';project=out.parents[2]
listed=json.loads((pub/'matusiak_codex_index.json').read_text(encoding='utf-8'))['items']
base='https://storage.googleapis.com/spatial-mac-data/'
def specific(ending,dest):
    rows=[t for t in listed if t['name'].endswith(ending)];assert len(rows)==1
    item=rows[0];size=int(item['size']);url=base+quote(item['name'])
    if dest.exists() and dest.stat().st_size==size:return dest
    def part(ab):
        a,b=ab;s=requests.Session();s.trust_env=False
        for att in range(3):
            try:
                with s.get(url,headers={'Range':f'bytes={a}-{b-1}'},timeout=(8,40)) as r:
                    assert r.status_code==206 and r.headers['Content-Range']==f'bytes {a}-{b-1}/{size}'
                    data=r.content;assert len(data)==b-a;return data
            except requests.RequestException:
                if att==2:raise
    with ThreadPoolExecutor(6) as pool, dest.with_suffix('.assembling').open('wb') as f:
        for data in pool.map(part,[(a,min(a+2**20,size)) for a in range(0,size,2**20)]):f.write(data)
    assert dest.with_suffix('.assembling').stat().st_size==size
    dest.with_suffix('.assembling').replace(dest);return dest
# Before any large transfer, inspect the primary source distance code for a declared conversion.
code={}
for pat,file in [('2_script_compute_dist_from_the_closest_tumor_Cell.ipynb','source_distance.ipynb'),('2_Fig4C_S3C_plot_CODEX_distances.R','source_distance_plot.R'),('tissue_region_meta_data_CODEX_spatial_MAC_Map.csv','source_region_metadata.csv')]:
    file=specific(pat,pub/file)
    if file.suffix=='.ipynb':
        cells=json.loads(file.read_text(encoding='utf-8'))['cells']
        lines=[z.rstrip() for c in cells for z in c.get('source',[]) if isinstance(z,str)]
    else:lines=file.read_text(encoding='utf-8-sig').splitlines()
    code[file.name]=[z for z in lines if re.search(r'micron|microm|pixel|µm|μm|resolution|spacing|euclidean|spatial_distance|distances?\s*[/=*]|[*/]\s*0\.\d+',z,re.I)]
(out/'results/source_scale_code.json').write_text(json.dumps(code,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
ia.ledger_file=out/'results/channel_header_range.json';head=ia.fetch(0,636)
at=head.index(b'channelnames.txt');start=head.rfind(b'PK\x03\x04',0,at)
names,extra=struct.unpack_from('<HH',head,start+26);compressed=struct.unpack_from('<I',head,start+18)[0]
p=start+30+names+extra
stream=zlib.decompressobj(-15);decoded=stream.decompress(head[p:]);assert stream.eof
assert len(decoded.splitlines())==76 and decoded==(pub/'reg020_channelnames.txt').read_bytes()
metadata=specific('1_input_annotated_CODEX_cell_metadata.csv',work/'source_cell_centres_complete.csv')
tab=pd.read_csv(metadata);d=tab.loc[tab.region_num.eq('reg020Colon')]
frozen=pd.read_csv(project/'results/refined/protein/spatial_cells.tsv.gz',sep='\t',usecols=['region','x','y','author_cell_type'])
frozen=frozen.loc[frozen.region.eq('reg020')]; joined=frozen.merge(d,on=['x','y'],how='outer',indicator=True,validate='one_to_one')
data=dict(source_file_bytes=metadata.stat().st_size,sha256=hashlib.sha256(metadata.read_bytes()).hexdigest(),source_field_cells=len(d),frozen_cells=len(frozen),coordinate_match=joined['_merge'].value_counts().to_dict(),source_x_shift=(d.Xcorr-d.x).unique().tolist(),source_y_shift=(d.Ycorr-d.y).unique().tolist(),channel_list_verified=True)
assert len(d)==len(frozen)==14856 and joined['_merge'].eq('both').all()
(out/'results/reg020_source_table_join.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8');print(data)
