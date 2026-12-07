"""Recover only the named ZIP member and verify its original CRC and full byte count."""
from pathlib import Path
import json,struct,hashlib,re,zlib,os,threading
from concurrent.futures import ThreadPoolExecutor
import numpy as np,pandas as pd,requests
import image_archive as src
out=src.out;folder=out/'work/reg020_compressed_parts';folder.mkdir(exist_ok=True)
scope=json.loads((out/'results/image_archive_scope.json').read_text(encoding='utf-8'));a=scope['target_range_start']
info=pd.read_csv(out/'public_sources/inner_crc_archive_directory.csv').set_index('member').loc[scope['member']]
dest=out/'work/reg020_verified.tif';manifest=out/'results/reg020_verified_member.json'
def hashfile(path):
    with path.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
def main():
    if manifest.exists() and dest.exists():
        prev=json.loads(manifest.read_text(encoding='utf-8'))
        if dest.stat().st_size==int(info.uncompressed) and hashfile(dest)==prev['sha256']:return
    head=b''.join(next(src.cache.glob(f'{j}-{j+262144}.bin')).read_bytes() for j in (a,a+262144))
    prefix=(src.cache/'reg020_TIFF_prefix.bin').read_bytes();b=np.frombuffer(head,dtype='u1')
    candidates=np.flatnonzero(((b[:-3]^b[2:-1])==255)&((b[1:-2]^b[3:])==255))
    state=None
    for i in candidates:
        length=int.from_bytes(head[i:i+2],'little')
        if not 8000<=length<=65535 or i+length+5>=len(head):continue
        try:
            outer=zlib.decompressobj(-15,zdict=bytes(32768));u=outer.decompress(b'\0'+head[i:])
        except zlib.error:continue
        for j0 in re.finditer(b'PK\x03\x04',u[32768:]):
            j=j0.start()+32768;fn,ex=struct.unpack_from('<HH',u,j+26)
            if u[j+30:j+30+fn]!=scope['member'].encode():continue
            inner=zlib.decompressobj(-15);compressed=u[j+30+fn+ex:];plain=inner.decompress(compressed)
            if plain[:len(prefix)]==prefix:state=(outer,inner,len(compressed),plain);break
        if state:break
    assert state
    outer,inner,used,first=state
    final=dest.with_suffix('.tif.part');crc=zlib.crc32(first);h=hashlib.sha256(first);size=len(first)
    part_size=2**20*2;start=a+len(head)
    # Small guard allows outer compression overhead. No retrieval of unrelated whole members.
    stop=start+int(info.compressed)*1.001+4*2**20
    slots=[(j,min(j+part_size,int(stop))) for j in range(start,int(stop),part_size)]
    local=threading.local()
    def get(t):
        j,k=t;file=folder/f'{j}-{k}.deflate'
        if file.exists() and file.stat().st_size==k-j:return file.read_bytes()
        if not hasattr(local,'s'):local.s=requests.Session();local.s.trust_env=False
        for attempt in range(4):
            try:
                with local.s.get(src.url,headers={'Range':f'bytes={j}-{k-1}'},timeout=(8,50),stream=True) as r:
                    r.raise_for_status();assert r.status_code==206 and r.headers['Content-Range']==f'bytes {j}-{k-1}/{src.TOTAL}';data=r.content;assert len(data)==k-j
                file.write_bytes(data);return data
            except (requests.RequestException,OSError):
                if attempt==3:raise
    last=0
    with final.open('wb') as f,ThreadPoolExecutor(8) as pool:
        f.write(first)
        for j in range(0,len(slots),12):
            if used==int(info.compressed):break
            for ix,data in enumerate(pool.map(get,slots[j:j+12])):
                if used==int(info.compressed):break
                dec=outer.decompress(data)
                new=dec[:min(len(dec),int(info.compressed)-used)];used+=len(new)
                raw=inner.decompress(new);size+=len(raw);f.write(raw);crc=zlib.crc32(raw,crc);h.update(raw)
                last=slots[j+ix][1]
            if j%60==0:print('verified stream input reached',round(100*used/info.compressed,1),'percent',flush=True)
    assert inner.eof and not inner.unused_data and used==int(info.compressed)
    assert (size,format(crc,'08x'))==(int(info.uncompressed),info.crc32)
    final.replace(dest)
    meta=dict(member=scope['member'],source_url=src.url,outer_bytes=src.TOTAL,inner_compressed_bytes=used,raw_TIFF_bytes=size,crc32=f'{crc:08x}',sha256=h.hexdigest(),outer_start_including_guard=a,last_consumed_outer_range_end=last,cached_parts_bytes=sum(f.stat().st_size for f in folder.glob('*.deflate')),verified=True)
    manifest.write_text(json.dumps(meta,indent=2)+'\n',encoding='utf-8');print(meta)
if __name__=='__main__':main()
