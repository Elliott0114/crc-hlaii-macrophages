#!/usr/bin/env bash
set -eu
unset HTTP_PROXY HTTPS_PROXY ALL_PROXY http_proxy https_proxy all_proxy
revision_dir="$(cd "$(dirname "$0")/.." && pwd)"
runner="${STUDY_PYTHON:-python}"
mkdir -p "$revision_dir/work/wheels" "$revision_dir/work/vendor"
requirements=(cellpose==3.1.1.1 opencv-python-headless==4.11.0.86 fastremap==1.21.0 roifile==2026.2.10 tifffile==2026.3.3 fill-voids==2.1.2 imagecodecs==2026.3.6 segment-anything==1.0)
for registry in https://pypi.tuna.tsinghua.edu.cn/simple https://pypi.org/simple; do
 if "$runner" -m pip download --disable-pip-version-check --retries 1 --timeout 12 --no-cache-dir --no-deps --only-binary=:all: --index-url "$registry" -d "$revision_dir/work/wheels" "${requirements[@]}"; then break; fi
done
"$runner" - "$revision_dir/work" <<'PY'
from pathlib import Path
import zipfile,sys,hashlib
p=Path(sys.argv[1])
paths=sorted((p/'wheels').glob('*.whl'))
assert len(paths)==8,[f.name for f in paths]
with (p/'wheel_sha256.tsv').open('w',encoding='utf-8') as f:
 for w in paths:
    print(w.name,hashlib.sha256(w.read_bytes()).hexdigest(),sep='\t',file=f)
    with zipfile.ZipFile(w) as z:z.extractall(p/'vendor')
PY
