"""Prepare an isolated analysis directory and verify the archived numerical inputs."""
import argparse, csv, hashlib, json, os, shutil, subprocess, sys, zipfile
from pathlib import Path

# Archive manifest -> code manifest at the time that immutable archive was deposited.
# Restyling a plot does not change the numerical release.
V1 = '06657968b946e6ffc6cdd6bf6632c0e7638813fa547c2f55b39450cb876fb155'
V2 = '4a362f2cbc84fa6a8722d65975a1c8356b0704193ef288b3ec17c205e78546b1'
DEPOSITED = {
    V1: 'b0cb9a424693d462ab5358ab705a3f31b81d58a1944170d1e94e453b79af6652',
    V2: '700c81a5acf5bd0b01651f4d2082a5eea7c402673d85ec79a8a394ad1b430c14',
}
# The original S1/S4 plot functions are shared with the from-source pipeline.
SHARED = ('workflow_paths.py', 'src/__init__.py', 'src/reporting/__init__.py',
          'src/reporting/figures.py', 'src/reporting/labels.py')

def check(condition, name):
    if not condition:
        raise ValueError(str(name))

def verified_code_manifest(root):
    manifest = (root / 'PUBLIC_FILES.sha256').read_bytes()
    seen = set()
    for line in manifest.decode('utf-8').splitlines():
        expected, name = line.split('  ', 1)
        rel = Path(name)
        check(name not in seen and not rel.is_absolute() and '..' not in rel.parts, name)
        seen.add(name)
        path = root / rel
        check(path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() == expected,
              f'Code checksum mismatch: {name}')
    check({*SHARED, 'publication/check_release.py', 'publication/plots/figure3.py',
           'publication/plots/check_display_data.py', 'publication/plots/draw_figures.py',
           'publication/plots/figure1_symbols.png'} <= seen,
          'Code manifest omits a required release entry')
    return hashlib.sha256(manifest).hexdigest()

def verify_reported_contrast(base, original_archive):
    """Check the reported Fig. 6e contrast without equating two bootstrap runs."""
    import math
    source = 'figures/source_rows.csv'
    with (base/source).open(encoding='utf-8-sig', newline='') as f:
        hits = [(i, r) for i, r in enumerate(csv.DictReader(f), 2)
                if r['Figure panel'] == 'Figure_6E' and r['endpoint'] == 'delta_heterodimer']
    check(len(hits) == 1, 'Expected one six-chain contrast for Fig. 6e')
    line, row = hits[0]
    with (base/'results/reported_and_recalculated.csv').open(encoding='utf-8-sig', newline='') as f:
        records = [r for r in csv.DictReader(f) if r['Quantity'] ==
                   'Whole myeloid minus monocyte/macrophage, six HLA chain transcripts']
    versions = {r['Version']: r for r in records}
    check(len(records) == 2 and set(versions) == {'Reported figure or text', 'Independent computation'},
          'Expected reported and independent estimates')
    check(row['n_patients'] == '20' and all(r['Patients'] == '20' for r in records), 'Fig. 6e patient count')
    if not original_archive:
        locator = f'{source} (Figure panel = Figure_6E, endpoint = delta_heterodimer, row {line})'
        check(all(r['Location of reported value'] == locator for r in records), 'Fig. 6e source locator')
    reported = versions['Reported figure or text']
    for column, field in [('Estimate', 'rho_difference'), ('Lower', 'bonferroni_ci97_5_low'),
                          ('Upper', 'bonferroni_ci97_5_high')]:
        check(math.isclose(float(reported[column]), float(row[field]), rel_tol=0, abs_tol=1e-12),
              f'Fig. 6e reported {column}')

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('out', type=Path, help='new directory, outside the checkout')
    parser.add_argument('--figures',action='store_true',help='render all six main figures and eight supplementary figures')
    args=parser.parse_args()
    archive, out=args.archive.resolve(), args.out.resolve()
    src=Path(__file__).resolve().parent
    check(not out.is_relative_to(src.parent), 'Choose an output directory outside the repository')
    check(not sys.flags.optimize, 'Run Python without -O')
    digest=verified_code_manifest(src.parent)
    out.mkdir(parents=True,exist_ok=False)
    base=out/'analysis'
    with zipfile.ZipFile(archive) as z:
        info=z.namelist()
        check(len(info)==len(set(info)), 'Duplicate members')
        sums=z.read('SHA256SUMS.txt')
        checks={line[66:]:line[:64] for line in sums.decode('utf-8').splitlines()}
        check(set(checks)|{'SHA256SUMS.txt'}==set(info),'Unexpected archive members')
        for member, expected in checks.items():
            check(not Path(member).is_absolute() and '..' not in Path(member).parts,member)
            data=z.read(member)
            check(hashlib.sha256(data).hexdigest()==expected,member)
            if member.startswith('code/'):
                continue
            dst=base/member
            dst.parent.mkdir(parents=True,exist_ok=True)
            dst.write_bytes(data)
    with (base/'Index.csv').open(encoding='utf-8-sig',newline='') as f:
        entries=list(csv.DictReader(f))
    for row in entries:
        name=row['File']
        check(name in checks or (not name and row['Type']=='Model'), (row['Label'],name))
    check(any(row['Type']=='Display' for row in entries), 'No display references')
    archive_id = hashlib.sha256(sums).hexdigest()
    check(archive_id in DEPOSITED, 'Unrecognised archive manifest. Use the Figshare v1 or v2 release.')
    check('Code manifest SHA-256 '+DEPOSITED[archive_id] in (base/'README.md').read_text(encoding='utf-8'),
          'Code and data releases differ')
    print('Verified code manifest', digest, 'and Figshare', 'v1' if archive_id == V1 else 'v2', flush=True)
    verify_reported_contrast(base, archive_id == V1)
    protocol=base/'workflow/reports/cell_states/inputs/frozen_protocol.json'
    check(hashlib.sha256(protocol.read_bytes()).hexdigest()==protocol.with_suffix('.sha256').read_text().strip(), 'State specification')
    check(json.loads(protocol.read_text())['excluded_symbols_sha256']==hashlib.sha256((protocol.parent/'excluded_symbols.csv').read_bytes()).hexdigest(), 'State exclusions')
    for p in src.rglob('*'):
        if p.is_file() and '__pycache__' not in p.parts and not p.name.startswith('.'):
            dest=base/p.relative_to(src)
            check(not dest.exists(),dest)
            dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(p,dest)
    for name in SHARED:
        dest = base/name
        check(not dest.exists(), dest)
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src.parent/name, dest)
    for target,source in json.loads((src/'layout.json').read_text()).items():
        dest=base/target
        check(not dest.exists(),dest)
        dest.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(base/source,dest)
    env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')
    def run(*cmd,cwd=base):
        subprocess.run([sys.executable,'-B',*cmd],check=True,cwd=cwd,env=env)
    run('run.py','revision','replay','--supplement',archive,'--out-dir',out/'replay',cwd=src.parent)
    run('reproduce_main.py')
    run('method/check_regulon_holm.py')
    run('plots/check_display_data.py')
    run('plots/reproduce_figure5f.py')
    if args.figures:
        run('plots/draw_figures.py','--out',out/'art')
        expected = {f'Figure_{i}.pdf' for i in range(1, 7)}
        expected.update(f'Figure_S{i}.pdf' for i in range(1, 9))
        expected.update(f'{i+2:02d}_Figure_{i}.tiff' for i in range(1, 7))
        for name in sorted(expected):
            path = out/'art'/name
            check(path.is_file() and path.stat().st_size, f'Missing figure: {name}')
    print('Verified the input manifest, replay, displayed estimates and local matches.')
if __name__=='__main__':
    main()
