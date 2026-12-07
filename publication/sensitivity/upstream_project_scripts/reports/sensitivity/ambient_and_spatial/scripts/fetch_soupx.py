"""Obtain official R sources only; do not install or alter any Conda environment."""
from pathlib import Path
import hashlib,json,subprocess,tarfile
out=Path(__file__).resolve().parents[1]/'public_sources'
dest=out/'SoupX';dest.mkdir(exist_ok=True)
commit='8d89492306a7e82a79a3c0588b806d5127f2003c'
def obtain(url,path):
    if not path.exists():
        subprocess.run(['curl','-fsSL','--connect-timeout','7','--max-time','60','--retry','1',url,'-o',str(path)],check=True)
tar=out/'SoupX_commit.tar.gz';tree=out/'SoupX_tree.json'
obtain(f'https://codeload.github.com/constantAmateur/SoupX/tar.gz/{commit}',tar)
obtain(f'https://api.github.com/repos/constantAmateur/SoupX/git/trees/{commit}?recursive=1',tree)
objects={v['path']:v['sha'] for v in json.loads(tree.read_text(encoding='utf-8'))['tree']}
entries=[]
with tarfile.open(tar) as archive:
    for n in sorted(k for k in objects if (k.startswith('R/') and k.endswith('.R')) or k in ['DESCRIPTION','LICENSE']):
        data=archive.extractfile('SoupX-'+commit+'/'+n).read()
        assert hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==objects[n]
        (dest/Path(n).name).write_bytes(data)
        entries.append(dict(file=n,commit=commit,sha256=hashlib.sha256(data).hexdigest(),git_blob=objects[n]))
(dest/'source_manifest.json').write_text(json.dumps(entries,indent=2)+'\n',encoding='utf-8')
