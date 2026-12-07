#!/usr/bin/env python
"""Reproduce the manuscript from public source inputs, without bundled data."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import importlib.metadata

CODE = Path(__file__).resolve().parent
STAGES = [
    ('discovery-extraction', 'rna', 'src/data/discovery.py'),
    ('discovery-statistics', 'rna', 'src/rna/discovery.R'),
    ('atlas-metadata', 'rna', 'src/data/atlas_metadata.py'),
    ('atlas-counts', 'rna', 'src/data/atlas_counts.py'),
    ('atlas-paired-tissues', 'rna', 'src/rna/paired_atlas.py'),
    ('atlas-lineages', 'rna', 'src/rna/lineage_decomposition.py'),
    ('atlas-depth', 'rna', 'src/rna/depth_standardization.py'),
    ('atlas-states', 'rna', 'src/rna/states.py'),
    ('rna-normalization', 'rna', 'src/rna/normalization.py'),
    ('rna-context', 'rna', 'src/rna/context.py'),
    ('rna-sensitivity', 'rna', 'src/rna/sensitivity.py'),
    ('rna-additional-sources', 'rna', 'src/rna/additional_sources.py'),
    ('rna-matching', 'rna', 'src/rna/matching.py'),
    ('rna-gene-definitions', 'rna', 'src/rna/gene_definitions.py'),
    ('rna-background-scores', 'rna', 'src/rna/background_scores.py'),
    ('rna-raw-counts', 'rna', 'src/rna/raw_counts.py'),
    ('rna-conditional-holdout', 'rna', 'src/rna/conditional_and_holdout.py'),
    ('rna-components', 'rna', 'src/rna/components.py'),
    ('protein-classification', 'protein', 'src/protein/classification.py'),
    ('protein-sensitivity', 'protein', 'src/protein/sensitivity.py'),
    ('protein-neighborhoods', 'protein', 'src/protein/neighborhoods.py'),
    ('protein-panel', 'protein', 'src/protein/panel_sensitivity.py'),
    ('protein-identity', 'protein', 'src/protein/identity_and_magnitude.py'),
    ('protein-original-sensitivity', 'protein', 'src/protein/original_sensitivity.py'),
    ('clinical-source', 'clinical', 'src/data/clinical.py'),
    ('clinical-longitudinal', 'clinical', 'src/clinical/longitudinal.py'),
    ('clinical-alignment', 'clinical', 'src/clinical/lineage_alignment.py'),
    ('clinical-contrasts', 'clinical', 'src/clinical/compartment_contrasts.py'),
    ('clinical-post-treatment', 'clinical', 'src/clinical/post_treatment.py'),
    ('clinical-baseline', 'clinical', 'src/clinical/baseline_and_costimulation.py'),
    ('inflammation', 'clinical', 'src/clinical/inflammation.py'),
    ('figure-inputs', 'reporting', 'src/reporting/prepare.py'),
    ('figures', 'reporting', 'src/reporting/figures.py'),
    ('graphical-abstract', 'reporting', 'src/reporting/graphical_abstract.py'),
    ('tables', 'reporting', 'src/reporting/tables.py'),
]

def sha(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()

def inputs():
    return json.loads((CODE / 'config/inputs.json').read_text(encoding='utf-8'))

def selected_inputs(args):
    records=inputs()
    if args.task in ['rna','protein','clinical']:
        records=[r for r in records if args.task in r['modules']]
    if args.source:
        records=[r for r in records if r['source'] in args.source]
    return records

def check_environment():
    expected=json.loads((CODE/'config/environment_versions.json').read_text(encoding='utf-8'))
    actual={name:importlib.metadata.version(name) for name in expected['python_packages']}
    mismatches={name:{'expected':version,'actual':actual[name]} for name,version in expected['python_packages'].items() if actual[name]!=version}
    if sys.version.split()[0]!=expected['python']:
        mismatches['python']={'expected':expected['python'],'actual':sys.version.split()[0]}
    command=['Rscript','-e','cat(as.character(getRversion()), as.character(packageVersion("dplyr")), sep="\\n")']
    r=subprocess.run(command,check=True,text=True,capture_output=True).stdout.strip().splitlines()
    if r!=[expected['r'],expected['r_dplyr']]:mismatches['R / dplyr']={'expected':[expected['r'],expected['r_dplyr']],'actual':r}
    if mismatches:raise RuntimeError('Environment version mismatch: '+json.dumps(mismatches))
    return expected

def input_path(item, args, overrides):
    if item['path'] in overrides:
        return Path(overrides[item['path']]).expanduser().resolve()
    if args.data_root is None:
        return (args.out_dir / 'data' / item['path']).resolve()
    return (args.data_root / item['path']).resolve()

def stage_inputs(args):
    overrides = json.loads(args.input_map.read_text(encoding='utf-8')) if args.input_map else {}
    records = []
    for item in selected_inputs(args):
        source = input_path(item, args, overrides)
        if not source.is_file():
            raise FileNotFoundError(f"Missing {item['path']}. Source: {item['url']}")
        if source.stat().st_size != item['bytes']:
            raise ValueError(f"Source size differs from the manuscript version: {item['path']}")
        if not args.fast:
            print('Checking SHA-256:', item['path'], flush=True)
            if sha(source) != item['sha256']:
                raise ValueError(f"Source SHA-256 differs: {item['path']}")
        if args.task != 'check':
            target = args.out_dir / 'data' / item['path']
            target.parent.mkdir(parents=True, exist_ok=True)
            if target.is_symlink():
                if target.resolve() != source:
                    raise ValueError(f'Existing input points at another file: {target}')
            elif target.exists():
                if sha(target) != item['sha256']:
                    raise ValueError(f'Existing staged input differs: {target}')
            else:
                target.symlink_to(source)
        records.append({'path': item['path'], 'bytes': source.stat().st_size,
                        'expected_sha256': item['sha256'], 'hash_checked': not args.fast})
    return records

def download(args):
    import requests
    if args.data_root is None:
        raise ValueError('download requires --data-root')
    session = requests.Session()
    session.trust_env = False
    for item in selected_inputs(args):
        target = args.data_root.resolve() / item['path']
        if target.exists():
            if sha(target) != item['sha256']:
                raise ValueError(f'Existing source differs; it was not overwritten: {target}')
            print('Verified existing source:', item['path'], flush=True)
            continue
        if item.get('manual'):
            raise RuntimeError(f"Obtain {item['path']} from {item['url']}. {item.get('instructions', '')}")
        target.parent.mkdir(parents=True, exist_ok=True)
        part = target.with_name(target.name + '.part')
        print('Downloading directly:', item['url'], flush=True)
        with session.get(item['url'], stream=True, timeout=(30, 120)) as response:
            response.raise_for_status()
            with part.open('wb') as handle:
                for block in response.iter_content(1024 * 1024):
                    handle.write(block)
        if part.stat().st_size != item['bytes'] or sha(part) != item['sha256']:
            raise ValueError(f'Download does not match the recorded source version: {part}')
        part.replace(target)

def main():
    if sys.argv[1:2] == ['revision']:
        from src.revision.cli import main as run_revision
        return run_revision(sys.argv[2:])
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('task', choices=['download', 'check', 'all', 'rna', 'protein', 'clinical', 'prepare', 'figures', 'tables', 'validate', 'steps', 'revision'])
    parser.add_argument('--data-root', type=Path)
    parser.add_argument('--input-map', type=Path, help='JSON mapping input relative paths to existing source files')
    parser.add_argument('--out-dir', type=Path, default=CODE / 'outputs')
    parser.add_argument('--steps', nargs='+', choices=[s[0] for s in STAGES], help='Run explicit stages in the documented order')
    parser.add_argument('--fast', action='store_true', help='check: file sizes only; not a hash verification')
    parser.add_argument('--reference-dir', type=Path, help='Optional external manuscript baseline for regression comparison')
    parser.add_argument('--source', nargs='+', choices=sorted({i['source'] for i in inputs()}), help='download/check: select public resources')
    parser.add_argument('--figure', nargs='+', choices=[str(i) for i in range(1,7)]+['S'+str(i) for i in range(1,7)], help='figures: redraw selected figure numbers from existing analysis outputs')
    args = parser.parse_args()
    args.out_dir = args.out_dir.resolve()
    for key in list(os.environ):
        if key.lower() in {'http_proxy','https_proxy','all_proxy'}:os.environ.pop(key)
    if args.fast and args.task!='check':parser.error('--fast is only available for the check task')
    if args.source and args.task not in ['download','check']:parser.error('--source applies only to download/check')
    if args.figure and args.task!='figures':parser.error('--figure applies only to figures')
    if args.task == 'steps':
        for name, group, script in STAGES: print(f'{name:28} {group:10} {script}')
        return
    if args.task == 'download':
        download(args)
        return
    if args.task == 'check':
        check_environment()
        records = stage_inputs(args)
        print(f'Checked {len(records)} public source files; hashes={not args.fast}')
        return
    env = os.environ.copy()
    for key in list(env):
        if key.lower() in {'http_proxy', 'https_proxy', 'all_proxy'}: env.pop(key)
    env.update(CRC_HLAII_OUTPUT=str(args.out_dir), PYTHONPATH=str(CODE),
               OPENBLAS_NUM_THREADS='2', OMP_NUM_THREADS='2', MKL_NUM_THREADS='2',
               PYTHONHASHSEED='0', PYTHONUTF8='1', PYTHONDONTWRITEBYTECODE='1')
    environment=check_environment()
    if args.task == 'validate':
        command = [sys.executable, str(CODE / 'src/reporting/validate.py')]
        if args.reference_dir: command += ['--reference-dir', str(args.reference_dir.resolve())]
        subprocess.run(command, cwd=CODE, env=env, check=True)
        return
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for name in ['results/atlas', 'results/context', 'results/matching_spatial', 'results/expanded/rna',
                 'results/expanded/replication', 'results/refined/rna', 'results/refined/protein',
                 'results/refined/clinical', 'results/source_tables', 'results/depth', 'results/longitudinal',
                 'results/figure_inputs', 'publication', 'reports', 'logs/atlas', 'logs/context',
                 'logs/matching_spatial', 'logs/expanded', 'logs/refined', 'logs/longitudinal']:
        (args.out_dir / name).mkdir(parents=True, exist_ok=True)
    if args.task in ['all', 'rna', 'protein', 'clinical']:
        records = stage_inputs(args)
        (args.out_dir / 'input_check.json').write_text(json.dumps(records, indent=2), encoding='utf-8')
    (args.out_dir/'logs/environment.json').write_text(json.dumps(environment,indent=2)+'\n',encoding='utf-8')
    selected = [s for s in STAGES if (s[0] in args.steps if args.steps else
                args.task == 'all' or s[1] == args.task or
                args.task == 'prepare' and s[0] == 'figure-inputs' or
                args.task == 'figures' and s[0] in (['figures'] if args.figure else ['figures', 'graphical-abstract']) or
                args.task == 'tables' and s[0] == 'tables')]
    logdir = args.out_dir / 'logs'
    for name, group, script in selected:
        path = CODE / script
        command = ['Rscript' if path.suffix == '.R' else sys.executable, str(path)]
        if name=='figures' and args.figure:command+=['--figures',*args.figure]
        started = time.time()
        print('Starting:', name, flush=True)
        stage_env=env.copy()
        if name=='protein-original-sensitivity':
            stage_env.update(OPENBLAS_NUM_THREADS='32',OMP_NUM_THREADS='32',MKL_NUM_THREADS='32')
        with (logdir / f'{name}.log').open('w', encoding='utf-8') as log:
            process = subprocess.run(command, cwd=CODE, env=stage_env, stdout=log, stderr=subprocess.STDOUT)
        status = {'stage': name, 'script': script, 'code_sha256': sha(path), 'returncode': process.returncode,
                  'started_unix': started, 'elapsed_seconds': time.time()-started,'blas_threads':stage_env['OPENBLAS_NUM_THREADS']}
        with (logdir / 'execution.jsonl').open('a', encoding='utf-8') as record:
            record.write(json.dumps(status)+'\n')
        if process.returncode:
            print((logdir / f'{name}.log').read_text(encoding='utf-8')[-8000:], file=sys.stderr)
            raise SystemExit(f'Failed: {name}. See {logdir / (name + ".log")}')
        print(f'Finished: {name} ({time.time()-started:.1f} s)', flush=True)

if __name__ == '__main__':
    main()
