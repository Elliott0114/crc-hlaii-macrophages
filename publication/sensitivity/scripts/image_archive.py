"""Read narrowly addressed members of the public nested image ZIP using verified Deflate block boundaries."""
from pathlib import Path
import io,json,re,struct,zlib,zipfile,hashlib,requests
import numpy as np
from concurrent.futures import ThreadPoolExecutor
out=Path(__file__).resolve().parents[1];cache=out/'work/image_ranges';cache.mkdir(exist_ok=True)
url='https://storage.googleapis.com/spatial-mac-data/Analysis_code_and_tab_data/CODEX/stacked_TIF_images/CRC_stacked_TIFs_with_channel_names.zip'
TOTAL=41230088629
ledger=[]
ledger_file=out/'results/image_byte_ranges.json'
def fetch(start,end):
    assert 0<=start<end<=TOTAL and end-start<=16*1024**2
    size=256*1024
    def part(bounds):
        a,b=bounds;file=cache/f'{a}-{b}.bin'
        if file.exists() and file.stat().st_size==b-a:return file.read_bytes()
        s=requests.Session();s.trust_env=False
        for attempt in range(3):
            try:
                with s.get(url,headers={'Range':f'bytes={a}-{b-1}'},stream=True,timeout=(8,25)) as r:
                    assert r.status_code==206 and r.headers['Content-Range']==f'bytes {a}-{b-1}/{TOTAL}'
                    data=r.content;assert len(data)==b-a;file.write_bytes(data);return data
            except requests.RequestException:
                if attempt==2:raise
    blocks=[(i,min(i+size,end)) for i in range(start,end,size)]
    with ThreadPoolExecutor(5) as pool:data=b''.join(pool.map(part,blocks))
    ledger.append(dict(start=start,end_exclusive=end,bytes=len(data),sha256=hashlib.sha256(data).hexdigest()))
    ledger_file.write_text(json.dumps(ledger,indent=2),encoding='utf-8')
    return data
def decoded(data,final=False):
    # An uncompressed Deflate block advertises LEN and bitwise-complement NLEN. The next
    # block begins byte-aligned. Try both prefix histories and validate the recovered bytes.
    b=np.frombuffer(data,dtype='u1');mask=(b[:-3]^b[2:-1]==255)&(b[1:-2]^b[3:]==255)
    for i in np.flatnonzero(mask):
        length=int.from_bytes(data[i:i+2],'little')
        if not 8000<=length<=65535 or i+length+5>=len(data):continue
        raw=b'\0'+data[i:];decoded_states=[]
        try:
            for prior in [bytes(32768),b'\xff'*32768]:
                z=zlib.decompressobj(-15,zdict=prior)
                s=z.decompress(raw,2*len(data)+4096)
                if len(s)<35000 or (final and not z.eof):break
                decoded_states.append(s)
        except zlib.error:continue
        if len(decoded_states)==2 and decoded_states[0][32768:]==decoded_states[1][32768:]:
            yield decoded_states[0][32768:]
class TailView(io.RawIOBase):
    def __init__(self,data,size):self.data=data;self.n=size;self.pos=0;self.start=size-len(data)
    def seekable(self):return True
    def tell(self):return self.pos
    def seek(self,off,whence=0):self.pos=[off,self.pos+off,self.n+off][whence];return self.pos
    def read(self,n=-1):
        assert self.pos>=self.start
        end=self.n if n<0 else min(self.n,self.pos+n)
        data=self.data[self.pos-self.start:end-self.start];self.pos=end;return data
def outer_sizes():
    tail=fetch(TOTAL-65557,TOTAL)
    assert hashlib.sha256(tail).hexdigest()=='ae7ea5c09ed266284ad91a5c20ee840bad2dbc09eaf509b03536b262b54f799b'
    for i in (m.start() for m in re.finditer(b'PK\x01\x02',tail)):
        a=struct.unpack_from('<4s6H3L5H2L',tail,i);n,ex=a[10:12]
        if tail[i+46:i+46+n]!=b'CRC_stacked_TIFs.zip':continue
        extra=tail[i+46+n:i+46+n+ex];p=0
        while p<len(extra):
            tag,sz=struct.unpack_from('<HH',extra,p)
            if tag==1:
                plain,packed=struct.unpack_from('<QQ',extra,p+4);off=a[-1]
                header=fetch(off,off+256);fn,extra=struct.unpack_from('<HH',header,26)
                assert header[:4]==b'PK\x03\x04' and header[30:30+fn]==b'CRC_stacked_TIFs.zip'
                return off+30+fn+extra,plain,packed
            p+=4+sz
    raise RuntimeError('no external central directory member')
def main():
    start,plain,packed=outer_sizes();end=start+packed
    for span in [256*1024,1024**2,2*1024**2]:
        tail=fetch(end-span,end);infos=None
        for raw in decoded(tail,True):
            if b'PK\x05\x06' not in raw:continue
            try:
                with zipfile.ZipFile(TailView(raw,plain)) as zz:infos=zz.infolist()
            except (AssertionError,zipfile.BadZipFile,ValueError):continue
            if infos:break
        if infos:break
    if not infos:raise RuntimeError('No verifiable nested central directory within bounded tail')
    assert any(i.filename=='reg005_montage.tif' for i in infos) and all(0<=i.header_offset<plain for i in infos)
    import pandas as pd
    tab=pd.DataFrame([dict(member=i.filename,local_header_offset=i.header_offset,compressed=i.compress_size,uncompressed=i.file_size,crc32=f'{i.CRC:08x}',method=i.compress_type) for i in infos])
    tab.to_csv(out/'public_sources/inner_crc_archive_directory.csv',index=False)
    matches=[i for i in infos if re.search(r'(^|/)reg0*20([^0-9]|$)',i.filename,re.I)]
    print('directory members',len(infos),'exact-field entries',[(i.filename,i.compress_size) for i in matches],flush=True)
    outcome=dict(outer_size=TOTAL,nested_uncompressed=plain,nested_compressed=packed,outer_deflate_offset=start,inner_members=len(infos),matched_names=[i.filename for i in matches],mask_named=[i.filename for i in infos if re.search('mask|segm|boundar',i.filename,re.I)],image_header_verified=False)
    file=out/'results/image_archive_scope.json'
    def save():file.write_text(json.dumps(outcome,indent=2)+'\n',encoding='utf-8')
    save()
    tgt=next((i for i in matches if i.filename.lower().endswith(('.tif','.tiff')) and not i.filename.startswith('__MACOSX/')),None)
    if tgt is None:return
    name=tgt.filename.encode();prediction=start+round(tgt.header_offset*packed/plain)
    # The inner and outer sizes and validated central offsets guide this bounded probe.
    for radius in [256*1024,1024**2,4*1024**2]:
        a=max(start,prediction-radius);data=fetch(a,min(end,prediction+radius))
        for s in decoded(data):
            for m in re.finditer(b'PK\x03\x04',s):
                pos=m.start()
                if pos+30+len(name)>len(s):continue
                flags,mode=struct.unpack_from('<HH',s,pos+6);fn,ex=struct.unpack_from('<HH',s,pos+26)
                if s[pos+30:pos+30+fn]!=name or mode!=tgt.compress_type:continue
                member=s[pos+30+fn+ex:]
                if len(member)<1000:continue
                tif=member if mode==0 else zlib.decompressobj(-15).decompress(member,max_length=2*1024**2)
                if tif[:4] not in (b'II*\x00',b'MM\x00*',b'II+\x00',b'MM\x00+'):continue
                outcome.update(image_header_verified=True,member=tgt.filename,header_crc_from_directory=f'{tgt.CRC:08x}',tiff_header_prefix_bytes=len(tif),target_range_start=a,within_requested_range=pos)
                (cache/'reg020_TIFF_prefix.bin').write_bytes(tif);save();print('Matched TIFF prefix',len(tif),flush=True);return
            # The first verified common decoded span includes all later common spans.
            break
    print('Central-directory identity verified; bounded target ranges did not yield the TIFF start.')
if __name__=='__main__':main()
