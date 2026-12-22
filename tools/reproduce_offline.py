#!/usr/bin/env python3
"""Validate separately obtained inputs/snapshots and reproduce in a fresh workspace."""
from pathlib import Path
import argparse
import csv
import hashlib
import importlib.metadata
import json
import os
import shutil
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
PYTHON_VERSION = (3, 11, 15)
PACKAGES = {'pandas': '3.0.3', 'openpyxl': '3.1.5', 'numpy': '2.4.6',
            'et-xmlfile': '2.0.0', 'python-dateutil': '2.9.0.post0', 'six': '1.17.0'}


class ValidationError(RuntimeError):
    pass


def digest(path):
    result = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            result.update(chunk)
    return result.hexdigest()


def read_manifest(path):
    with path.open(encoding='utf-8') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def verify_manifest(base, manifest):
    base = base.resolve()
    checked = []
    for row in read_manifest(manifest):
        relative = Path(row['path'])
        if relative.is_absolute() or '..' in relative.parts:
            raise ValidationError('Unsafe manifest path: ' + row['path'])
        path = base / relative
        if path.is_symlink() or not path.resolve().is_relative_to(base):
            raise ValidationError('Snapshot must be a regular local file: ' + row['path'])
        if not path.is_file():
            raise ValidationError('Missing required file: ' + row['path'])
        if path.stat().st_size != int(row['bytes']) or digest(path) != row['sha256']:
            raise ValidationError('Checksum mismatch: ' + row['path'])
        checked.append(row['path'])
    return checked


def check_runtime():
    if sys.version_info[:3] != PYTHON_VERSION:
        raise ValidationError('Verified Python version is 3.11.15; see environment.yml')
    for name, version in PACKAGES.items():
        try:
            installed = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError as exc:
            raise ValidationError('Missing package: ' + name) from exc
        if installed != version:
            raise ValidationError(f'Verified dependency is {name}=={version}; found {installed}')


def check_workspace(workspace, repository=ROOT):
    workspace = workspace.resolve()
    repository = repository.resolve()
    if workspace == repository or workspace.is_relative_to(repository) or repository.is_relative_to(workspace):
        raise ValidationError('Workspace must be separate from the public repository')
    if not workspace.is_dir():
        raise ValidationError('Create a workspace containing only the staged data/ directory')
    if {p.name for p in workspace.iterdir()} != {'data'}:
        raise ValidationError('Fresh workspace must contain only data/; existing outputs/code are refused')
    if any(p.is_symlink() for p in workspace.rglob('*')):
        raise ValidationError('Workspace symlinks are refused')
    return workspace


def steps():
    mapping = ['scripts/04_uniprot_accession_mapping.py',
               '--identifiers', 'data/interim/proteomics_identifiers_local.tsv',
               '--tokens', 'data/interim/proteomics_identifier_tokens_long.tsv',
               '--outdir', 'data/interim/uniprot', '--external-dir', 'data/external/uniprot',
               '--qc-outdir', 'results/qc/uniprot']
    return [
        ['scripts/00_prepare_inputs.py'],
        ['scripts/02_fetch_ensembl_annotations.py'],
        ['scripts/02_fetch_ensembl_annotations.py', '--fetch', '--sleep-seconds', '0'],
        mapping,
        ['scripts/04_bulk_fill_uniprot_cache.py', '--sleep-seconds', '0'],
        mapping + ['--fetch', '--retries', '4', '--sleep-seconds', '0'],
        ['scripts/05_extract_uniprot_go_reactome_xrefs.py',
         '--cache', 'data/external/uniprot/uniprot_accession_cache.jsonl',
         '--identifiers', 'data/interim/uniprot/all_regulated_identifiers_with_uniprot.tsv',
         '--outdir', 'data/interim/uniprot', '--qc-outdir', 'results/qc/uniprot'],
        ['scripts/03_build_unified_evidence.py'],
        ['scripts/06_annotate_cell_cycle_evidence.py'],
        ['scripts/07_export_results.py'],
        ['scripts/09_audit_cross_omics_biology.py'],
        ['-m', 'py_compile', *['scripts/' + p.name for p in sorted((ROOT/'scripts').glob('*.py'))]],
        ['-m', 'unittest', 'discover', '-s', 'tests', '-v'],
        ['scripts/08_prepare_manuscript_delivery.py'],
    ]


def reproduce(workspace, check_only=False):
    check_runtime()
    workspace = check_workspace(workspace)
    verify_manifest(ROOT, ROOT/'reproducibility/scientific_source.tsv')
    manifests = [ROOT/'reproducibility/input_checksums.tsv', ROOT/'reproducibility/annotation_snapshots.tsv']
    verified = [name for manifest in manifests for name in verify_manifest(workspace, manifest)]
    actual = {str(p.relative_to(workspace)) for p in (workspace/'data').rglob('*') if p.is_file()}
    if actual != set(verified):
        raise ValidationError('Stage only the files listed in the input and annotation manifests')
    print(f'Preflight passed: {len(verified)} input/snapshot files', flush=True)
    if check_only:
        return
    for name in ['scripts', 'config', 'tests']:
        shutil.copytree(ROOT/name, workspace/name, ignore=shutil.ignore_patterns('__pycache__', '*.pyc'))
    logs = workspace/'logs'
    logs.mkdir()
    network_log = logs/'network-attempts.jsonl'
    env = os.environ.copy()
    env['PYTHONDONTWRITEBYTECODE'] = '1'
    env['ABETA_NETWORK_LOG'] = str(network_log)
    records = []
    for index, args in enumerate(steps(), 1):
        log = logs/f'{index:02d}.log'
        start = time.time()
        print(f'{index:02d}: ' + ' '.join(args[:2]), flush=True)
        with log.open('w') as handle:
            result = subprocess.run([sys.executable, str(ROOT/'tools/offline_entry.py'), *args],
                                    cwd=workspace, stdout=handle, stderr=subprocess.STDOUT, env=env)
        records.append({'step': index, 'argv': args, 'exit_code': result.returncode,
                        'seconds': round(time.time()-start, 3), 'log': str(log.relative_to(workspace))})
        (workspace/'run-record.json').write_text(json.dumps(records, indent=2)+'\n')
        if result.returncode:
            raise ValidationError(f'Stage {index} failed; inspect {log}')
    if network_log.exists() and network_log.stat().st_size:
        raise ValidationError('A network operation was attempted; inspect the workspace log')
    for manifest in manifests:
        verify_manifest(workspace, manifest)
    print('Reproduction complete; all staged input/snapshot hashes remain unchanged.', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workspace', type=Path, required=True)
    parser.add_argument('--check-only', action='store_true')
    args = parser.parse_args()
    try:
        reproduce(args.workspace, args.check_only)
    except (ValidationError, OSError) as exc:
        parser.exit(1, str(exc)+'\n')


if __name__ == '__main__':
    main()
