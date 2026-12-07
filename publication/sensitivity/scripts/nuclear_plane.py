"""Extract the entire first native plane of exactly one public TIFF, with a bounded download."""
import io,json,struct,zlib,re,hashlib
from pathlib import Path
import numpy as np
from PIL import Image
import image_archive as archive
out=archive.out
archive.ledger_file=out/'results/nuclear_plane_byte_ranges.json'
scope=json.loads((out/'results/image_archive_scope.json').read_text(encoding='utf-8'))
assert scope['image_header_verified'] and scope['member']=='reg020_montage.tif'
channel=(out/'public_sources/reg020_channelnames.txt').read_text(encoding='utf-8').splitlines()
assert len([z for z in channel if z.strip()])==76 and channel[0]=='Hoechst1'
prefix=(archive.cache/'reg020_TIFF_prefix.bin').read_bytes()
im=Image.open(io.BytesIO(prefix));width,height=im.size;tags=im.tag_v2
assert (width,height)==(4620,3468) and im.mode=='I;16B' and tags.get(259,1)==1 and len(tags[273])==1
off=tags[273][0];size=tags[279][0];need=off+size
assert size==width*height*2
a=scope['target_range_start'];length=512*1024
data=archive.fetch(a,a+length);b=np.frombuffer(data,dtype='u1');cand=np.flatnonzero((b[:-3]^b[2:-1]==255)&(b[1:-2]^b[3:]==255))
dec=None;inner=None;headlen=None
for i in cand:
    n=int.from_bytes(data[i:i+2],'little')
    if not 8000<=n<=65535 or i+n+5>=len(data):continue
    try:
        tmp=zlib.decompressobj(-15,zdict=bytes(32768));rr=tmp.decompress(b'\0'+data[i:])
    except zlib.error:continue
    for m in re.finditer(b'PK\x03\x04',rr[32768:]):
        j=m.start()+32768
        if j+30>len(rr):continue
        fn,ex=struct.unpack_from('<HH',rr,j+26)
        if rr[j+30:j+30+fn]!=b'reg020_montage.tif':continue
        inn=zlib.decompressobj(-15)
        outbytes=inn.decompress(rr[j+30+fn+ex:])
        if outbytes[:len(prefix)]!=prefix:continue
        dec,inner,headlen=tmp,inn,j+30+fn+ex;plane=bytearray(outbytes);break
    if dec is not None:break
assert dec is not None
pos=a+length;limit=64*1024**2
while len(plane)<need and pos-a<limit:
    chunk=min(4*1024**2,limit-(pos-a));raw=archive.fetch(pos,pos+chunk);pos+=chunk
    plane.extend(inner.decompress(dec.decompress(raw)))
    print('source bytes',pos-a,'decoded TIFF bytes',len(plane),'needed',need,flush=True)
assert len(plane)>=need
arr=np.frombuffer(plane,dtype='>u2',count=width*height,offset=off).reshape(height,width).astype(np.uint16)
dest=out/'work/reg020_Hoechst1_native.npy'
np.save(dest,arr,allow_pickle=False)
sha=lambda d:hashlib.sha256(d).hexdigest()
result=dict(archive_member=scope['member'],channel=channel[0],width=width,height=height,planes_in_source=76,first_plane_complete=True,raw_bits=16,
    tiff_strip_start=off,tiff_strip_bytes=size,source_selected_range_start=a,source_bytes_requested_for_plane=pos-a,
    raw_big_endian_strip_sha256=sha(plane[off:need]),array_min=int(arr.min()),array_max=int(arr.max()),
    physical_tags={str(k):str(tags.get(k)) for k in (282,283,296)},imagej_description=tags.get(270),
    whole_TIFF_verified=False,source_mask_verified=False,physical_scale_verified=False)
(out/'results/reg020_nuclear_plane.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print(result)
