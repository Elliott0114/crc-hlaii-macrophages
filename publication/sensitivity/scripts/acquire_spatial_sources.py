"""Populate the small source files required for geometric and registration replay, without fetching the image archive."""
import json, struct, zlib
from pathlib import Path
from urllib.parse import quote
import requests
import image_archive as ia

d=ia.out/'public_sources';d.mkdir(exist_ok=True)
s=requests.Session();s.trust_env=False
api='https://storage.googleapis.com/storage/v1/b/spatial-mac-data/o'
for file,prefix in [('matusiak_codex_index.json','Analysis_code_and_tab_data/CODEX/')]:
    dest=d/file
    if not dest.is_file():
        r=s.get(api,params={'prefix':prefix,'fields':'nextPageToken,items(name,size)','maxResults':1000},timeout=(8,45))
        r.raise_for_status();js=r.json();assert not js.get('nextPageToken')
        dest.write_text(json.dumps(js,indent=2)+'\n',encoding='utf-8')
listing=json.loads((d/'matusiak_codex_index.json').read_text(encoding='utf-8'))['items']
obj=next(x for x in listing if x['name'].endswith('2_res_CRC_MAC_dist_to_Epi_by_niche.csv'))
dest=d/'source_CRC_distance.csv'
if not dest.is_file():
    r=s.get('https://storage.googleapis.com/spatial-mac-data/'+quote(obj['name']),timeout=(10,90))
    r.raise_for_status();assert len(r.content)==int(obj['size']);dest.write_bytes(r.content)
dest=d/'reg020_channelnames.txt'
if not dest.is_file():
    ia.ledger_file=ia.out/'results/channel_header_range.json'
    head=ia.fetch(0,636);start=head.rfind(b'PK\x03\x04',0,head.index(b'channelnames.txt'))
    names,extra=struct.unpack_from('<HH',head,start+26);z=zlib.decompressobj(-15)
    buf=z.decompress(head[start+30+names+extra:]);assert z.eof and len(buf.splitlines())==76
    dest.write_bytes(buf)
assert dest.read_text(encoding='utf-8').splitlines()[0]=='Hoechst1'
