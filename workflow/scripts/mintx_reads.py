"""Resolve inputs on the computing node, without a recursive archive search."""
import json
import re
import subprocess
import sys
from pathlib import Path
from urllib.request import urlopen


def experiment_for(run):
    # Only used when the DRA mount exists but metadata has no experiment ID.
    with urlopen(f'https://ddbj.nig.ac.jp/search/api/entries/sra-run/{run}', timeout=15) as response:
        data = json.loads(response.read(1024 * 1024))
    if data['identifier'] != run:
        raise ValueError('DDBJ returned a different run')
    return data['properties']['RUN_SET']['RUN']['EXPERIMENT_REF']['accession']


def is_lite(file):
    """Some NIG Lite archives still have a plain .sra suffix."""
    if file.name.endswith(('.sralite', '.lite.sra')):
        return True
    # In the mixed DRA mirror both formats live under litesra. Inspect
    # physical columns, not QUALITY synthesized by VDB when reading Lite.
    if 'litesra' not in file.parts:
        return False
    listing = subprocess.run(['kar', '-t', str(file)], capture_output=True, text=True,
                             check=True, timeout=60).stdout
    columns = {line.rsplit('/', 1)[-1] for line in listing.splitlines()
               if line.rpartition('/')[0] in ('col', 'tbl/SEQUENCE/col')}
    if columns & {'QUALITY', 'ORIGINAL_QUALITY'}:
        return False
    if 'READ' in columns:
        return True
    raise ValueError(f'unrecognized SRA columns: {file}')


def archive_directories(row, roots, lookup):
    run = row['run']
    prefix = run[:2] + 'X'
    exp = next((row.get(k, '').strip() for k in ('experiment', 'experiment_accession', 'experiment_id')
                if re.fullmatch(prefix + r'\d+', row.get(k, '').strip())), None)
    by_exp = []
    for root in map(Path, roots):
        yield root
        yield root / run
        for layout in ('ByRun/sra', 'ByRun/litesra'):
            yield root / layout / run[:3] / run[:6] / run
        for base in (root / 'sra/ByExp/sra', root / 'ByExp/sra',
                     root / 'sralite/ByExp/litesra', root / 'ByExp/litesra'):
            # Directly probe a known path even on nodes with automounted archives.
            if exp or (base / prefix).is_dir():
                by_exp.append(base)
    if not by_exp:
        return
    if not exp and lookup:
        try:
            exp = experiment_for(run)
        except (OSError, ValueError, KeyError, TypeError) as error:
            print(f'DRA experiment lookup failed for {run}: {error}', file=sys.stderr)
    if isinstance(exp, str) and re.fullmatch(prefix + r'\d+', exp):
        for base in by_exp:
            yield base / exp[:3] / exp[:6] / exp / run


def local_archive(row, roots, *, lookup=True, lite=False):
    for directory in archive_directories(row, roots, lookup):
        for suffix in (('.sralite', '.lite.sra', '.sra') if lite else ('.sra',)):
            file = directory / (row['run'] + suffix)
            if not file.is_file():
                continue
            if not file.stat().st_size:
                raise ValueError(f'empty SRA file: {file}')
            try:
                matches = is_lite(file) == lite
            except FileNotFoundError:
                if not lookup:
                    raise ValueError(f'kar (SRA Toolkit) required to identify mixed archive: {file}')
                print(f'Skipping ambiguous {file}: kar (SRA Toolkit) unavailable', file=sys.stderr)
                continue
            if matches:
                return file
    return None


def private_keys(row):
    if row.get('lib_layout') not in {'single', 'paired'}:
        raise ValueError('private runs require lib_layout')
    archive = row.get('read1_path', '').endswith(('.sra', '.sralite'))
    if archive and row.get('read2_path'):
        raise ValueError('an SRA file must be supplied as read1_path only')
    return ['read1_path', 'read2_path'] if row['lib_layout'] == 'paired' and not archive else ['read1_path']


def resolve_reads(row, config, scratch):
    if row.get('private_file', '').lower() == 'yes':
        read1, read2 = row.get('read1_path'), row.get('read2_path')
        if not read1 or not Path(read1).is_file() or (read2 and not Path(read2).is_file()):
            raise ValueError('private read file missing')
        if read2:
            return ['-1', read1, '-2', read2], 'paired_fastq'
        if row.get('lib_layout', '').lower() == 'paired' and not read1.endswith(('.sra', '.sralite')):
            raise ValueError('paired private reads require read2_path')
        return ['-i', read1], 'local_file'
    run = row['run']
    if not re.fullmatch(r'[DES]RR\d+', run):
        raise ValueError(f'expected a public SRA run accession: {run}')
    mode = config['reads']
    if mode in ('auto', 'local'):
        file = local_archive(row, config['sra_roots'], lookup=mode == 'auto')
        if file:
            return ['-i', str(file)], 'local_sra'
        if mode == 'local':
            file = local_archive(row, config['sra_roots'], lookup=False, lite=True)
            if file:
                return ['-i', str(file)], 'local_sra_lite'
            raise ValueError(f'no local SRA archive for {run}')
    provider = mode if mode in ('ena', 'ddbj', 'sra') else 'auto'
    return ['-i', run, '--read-source', provider, '--sra-cache', str(scratch / 'reads')], 'public_' + provider


def lite_fallback(row, config, scratch):
    if config['reads'] == 'auto':
        file = local_archive(row, config['sra_roots'], lite=True)
        if file:
            return ['-i', str(file)], 'local_sra_lite'
    return ['-i', row['run'], '--read-source', 'sra', '--sra-lite',
            '--sra-cache', str(scratch / 'reads')], 'public_sra_lite'
