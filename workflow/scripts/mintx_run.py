"""One MinTx assembly and group-TPM fit, then marker estimation on the selected CDS."""
from collections import deque
import csv
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import warnings

from busco_phylogeny import fasta_records
from common import atomic_writer, now, read_tsv, write_json
from dataset_assets import (COUNTS, busco_full, register_busco, register_quant, register_reference,
                            validate_abundance, verify)
from mintx_reads import resolve_reads
from read_acquisition import assemble_reads
from read_processing import check_read_inputs
from sample_processing import generating_conditions

POLICY_VERSION = 1


def quant_diagnostics(lines, *, errors=None):
    """Forward MinTx stderr and record the point fit, independently of bootstraps."""
    result = {}
    for line in lines:
        sys.stderr.write(line)
        if errors is not None:
            if line.startswith('Error: '):
                errors.clear()
            errors.append(line)
        match = re.fullmatch(r'mintx quant: \d+ of \d+ fragments assigned, (\d+) EM iterations', line.strip())
        if match:
            result['em_iterations'] = int(match[1])
            result.setdefault('em_limit_warning', 0)
        elif line.strip() == 'warning: EM reached its iteration limit before convergence':
            result['em_limit_warning'] = 1
    return result


def runtime_directory(work):
    return Path(work) / 'scratch'


def cleanup(path, manifest, item, apply=True, discard=False):
    from dataset import workspace
    temp = runtime_directory(workspace(path, manifest, item))
    result = dict(state='complete', completed_sample_cleanup=POLICY_VERSION, errors=[])
    result['reclaimable_bytes'] = 0
    if temp.is_symlink() or not temp.resolve().is_relative_to(Path(path).resolve()):
        raise ValueError('unsafe sample scratch path')
    if manifest['config'].get('storage', {}).get('keep_intermediates') and not discard:
        result['state'] = 'retained'
    elif temp.exists():
        result['reclaimable_bytes'] = sum(p.stat().st_size for p in temp.rglob('*')
                                          if not p.is_symlink() and p.is_file())
        if apply:
            try:
                shutil.rmtree(temp)
            except OSError as exc:
                result.update(state='pending', errors=[{'path': str(temp), 'error': str(exc)}])
                warnings.warn(f'cleanup incomplete: {exc}', RuntimeWarning)
    if apply:
        write_json(Path(path) / 'jobs/cleanup' / (item['species'] + '.sample.json'), result)
    return result


def observation(work):
    status = Path(work) / 'progress.json'
    try:
        value = json.loads(status.read_text())
        if isinstance(value, dict) and value.get('state'):
            return value
    except (OSError, ValueError):
        pass
    return {'state': 'unavailable', 'current_stage': None, 'completed_stages': []}


def convert(cds, quant, species, dest):
    """Assign globally unique IDs once. Preserve the MinTx transcript number."""
    ids = {}
    with atomic_writer(dest / 'cds.fa.gz') as out:
        for tx, seq in fasta_records(cds):
            if not re.fullmatch(r'tx[0-9]+', tx) or tx in ids or not seq or len(seq) % 3:
                raise ValueError(f'invalid MinTx coding sequence {tx}')
            name = f'{species}_g{tx[2:]}'
            ids[tx] = name
            out.write(f'>{name}\n{seq}\n')
    seen = set()
    with open(quant) as src, atomic_writer(dest / 'abundance.tsv.gz') as out:
        out.write('target_id\ttpm\n')
        for row in csv.DictReader(src, delimiter='\t'):
            name = row['Name']
            if name in seen or name not in ids:
                raise ValueError(f'unexpected representative ID: {name}')
            seen.add(name)
            out.write(f"{ids[name]}\t{row['TPM']}\n")
    if not ids or seen != ids.keys():
        raise ValueError('representative CDS and group TPM IDs differ')
    validate_abundance(dest / 'abundance.tsv.gz', dest / 'cds.fa.gz')


def markers(summary, table, cds, output, ref):
    """Use the existing lineage-table reader. Scores are MinTx estimates."""
    row, = read_tsv(summary)
    if (row['set'] != 'full' or row['estimator'] != 'mintx-completeness-v4-estimate'
            or row['source_sha256'] != ref['sha256'] or row['lineage'] != ref['lineage']
            or int(row['n']) != ref['markers']):
        raise ValueError('MinTx estimator or lineage mismatch')
    lengths = {gene: len(seq) // 3 for gene, seq in fasta_records(cds)}
    if len(lengths) != int(row['transcripts']):
        raise ValueError('MinTx marker input size mismatch')
    names = {'S': 'Complete', 'D': 'Duplicated', 'F': 'Fragmented', 'M': 'Missing'}
    seen = set()
    with atomic_writer(output) as out:
        out.write(f"# MinTx {row['estimator']} sha256={ref['sha256']}\n"
                  f"# The lineage dataset is: {ref['lineage']}\n"
                  "# Busco id\tStatus\tSequence\tScore\tLength\n")
        for call in read_tsv(table):
            key, code = call['marker_id'], call['full_status']
            if not key or key in seen or code not in names:
                raise ValueError(f'invalid or duplicate MinTx marker: {key}')
            seen.add(key)
            if code == 'M':
                out.write(f'{key}\tMissing\n')
                continue
            hits = call['full_hit_ids'].split(';')
            scores = call['full_score'].split(';')
            # A fragmented marker can have several partial hits. Retain them
            # without promoting the marker to a complete duplication.
            if (len(hits) != len(scores) or len(set(hits)) != len(hits)
                    or (code == 'S' and len(hits) != 1) or (code == 'D' and len(hits) < 2)):
                raise ValueError(f'ambiguous MinTx hit list: {key}')
            for tx, score in zip(hits, scores):
                if tx not in lengths or not 0 <= float(score) < math.inf:
                    raise ValueError(f'invalid MinTx hit: {tx}')
                out.write(f'{key}\t{names[code]}\t{tx}\t{score}\t{lengths[tx]}\n')
    counts = dict(zip(COUNTS, [int(row[k]) for k in ('S', 'D', 'F', 'M', 'n')]))
    if counts != busco_full(output, ref['lineage'], cds):
        raise ValueError('MinTx summary and marker table disagree')
    return counts


def run(path, manifest, item, work, products, lock):
    cfg, name = manifest['config'], item['species']
    m, ref = cfg['mintx'], manifest.get('busco_reference')
    work.mkdir(parents=True, exist_ok=True)
    receipt = path / 'jobs/status' / (name + '.sample.json')
    completed = []
    job_id = os.environ.get('SLURM_JOB_ID')
    if os.environ.get('SLURM_ARRAY_JOB_ID') and os.environ.get('SLURM_ARRAY_TASK_ID'):
        job_id = os.environ['SLURM_ARRAY_JOB_ID'] + '_' + os.environ['SLURM_ARRAY_TASK_ID']
    scheduler = 'slurm' if job_id else 'age' if os.getenv('JOB_ID') else None
    scheduler_id = job_id or os.getenv('JOB_ID')
    if scheduler == 'age' and os.getenv('SGE_TASK_ID', '').isdigit():
        scheduler_id += '_' + os.environ['SGE_TASK_ID']

    def stage(state, step=None, **info):
        data = dict(state=state, at=now(), run=item["row"]["run"], stage=step, current_stage=step,
                    native_exit_code=0 if state in ('complete', 'reused') else None,
                    completed_stages=completed, slurm_id=job_id, job_id=scheduler_id,
                    scheduler=scheduler, scheduler_id=scheduler_id, **info)
        write_json(receipt, data)
        write_json(work / 'progress.json', data)

    if all(products.get(k) for k in ('reference', 'quant', 'busco')):
        stage('reused')
        cleanup(path, manifest, item)
        return
    keep = cfg['storage'].get('keep_intermediates')
    parent = runtime_directory(work) if keep else Path(os.getenv('PHENORADAR_TASK_SCRATCH') or runtime_directory(work))
    if parent.is_symlink():
        raise ValueError('unsafe sample scratch path')
    parent.mkdir(parents=True, exist_ok=True)
    scratch = Path(tempfile.mkdtemp(dir=parent, prefix='mintx-'))
    step = 'assembly'
    try:
        stage('running', step)
        code = str(cfg['translation']['table'])
        threads = str(os.getenv('SLURM_CPUS_PER_TASK') or os.getenv('NSLOTS') or 1)
        env = dict(os.environ, TMPDIR=str(scratch), OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
        def execute(*args, capture_quant=False):
            command = list(map(str, args))
            options = dict(cwd=scratch, env=env, pass_fds=(lock.fileno(),))
            if not capture_quant:
                subprocess.run(command, check=True, **options)
                return
            with subprocess.Popen(command, stderr=subprocess.PIPE, text=True, errors='replace', **options) as proc:
                # MinTx reports acquisition and assembly failures with the same exit code.
                tail = deque(maxlen=24)
                diagnostics = quant_diagnostics(proc.stderr, errors=tail)
                if proc.wait():
                    raise subprocess.CalledProcessError(proc.returncode, command, stderr=''.join(tail))
                return diagnostics
        dest = work / 'products'
        dest.mkdir(exist_ok=True)
        processing = generating_conditions(manifest)
        def provenance(key):
            return dict(source='mintx', condition=cfg['conditions'][key], processing=processing,
                        raw_inputs=manifest['raw_inputs'].get(name, {}))
        if not products.get('reference') or not products.get('quant'):
            raw = manifest['raw_inputs'].get(name, {})
            row = dict(item['row'], **{key: value['path'] for key, value in raw.items()})
            args = ['--max-reads', m['max_reads']] if m.get('max_reads') else []
            def assemble(inputs):
                return execute(
                    m['executable'], 'assemble', *inputs, *args, '-t', threads, '--genetic-code', code,
                    '--representative-grouping', 'standard', '--representative-selection', 'standard',
                    '--representatives', 'reps.fa', '--representative-quant', 'groups.tsv',
                    '-o', 'transcripts.fa', '--report', 'report.tsv', capture_quant=True)
            quant_qc, acquisition = assemble_reads(row, m, scratch, resolve_reads(row, m, scratch), assemble)
            report = dict(line.split('\t', 1) for line in (scratch / 'report.tsv').read_text().splitlines())
            processing['read_processing'] = {
                'assembly': {**acquisition, 'records': int(report['input_records']),
                             'bases': int(report['input_bases'])},
                'quant': quant_qc}
            for key in ('reference', 'quant'):
                if products.get(key):
                    check_read_inputs(products[key].get('provenance', {}).get('processing'), processing)
            step = 'cds'
            stage('running', step)
            opts = ['--threads', 1, '--codon_table', code]
            for command, src, target in [('longestorf', 'reps.fa', 'orf.fa'), ('pad', 'orf.fa', 'cds.fa')]:
                execute(manifest['mintx'][1]['path'], command, '-s', src, '-o', target, *opts)
            convert(scratch / 'cds.fa', scratch / 'groups.tsv', name, scratch)
            from dataset_assets import stage_file, record
            # Regenerate only unpublished files after a failed registration.
            for key, f in [('reference', 'cds.fa.gz'), ('quant', 'abundance.tsv.gz')]:
                if not products.get(key):
                    (dest / f).unlink(missing_ok=True)
                stage_file(record(scratch / f), dest / f)
            products['reference'] = register_reference(cfg['store'], item, dest / 'cds.fa.gz', provenance('assembly'))
            products['quant'] = register_quant(cfg['store'], products['reference'], item,
                                              dest / 'abundance.tsv.gz', provenance('quant'))
        completed.extend(['assembly', 'quant'])
        if not products.get('busco'):
            step = 'busco'
            stage('running', step)
            cds = verify(products['reference']['cds'])
            execute(m['executable'], 'completeness', '-i', cds, '-t', threads, '--genetic-code', code,
                    '--lineage', ref['source'], '--db-dir', cfg['busco']['cache_dir'],
                    '--no-auto-download-db', '--marker-out', 'markers.tsv', '-o', 'summary.tsv')
            full = dest / 'markers.tsv.gz'
            counts = markers(scratch / 'summary.tsv', scratch / 'markers.tsv', cds, full, ref)
            products['busco'] = register_busco(cfg['store'], products['reference'], counts, full,
                lineage=ref['lineage'], provenance=dict(provenance('busco'), lineage_sha256=ref['sha256']))
        completed.append('busco')
        stage('complete')
    except BaseException as exc:
        stage('failed', step, error=str(exc))
        raise
    finally:
        if not keep:
            shutil.rmtree(scratch, ignore_errors=True)
            cleanup(path, manifest, item)


def scheduler_states(jobs):
    """Accounting evidence supplements native records after OOM/SIGKILL/timeouts."""
    jobs = list(jobs)
    from scheduler import detect, age_states
    age = [job for job in jobs if job.get('scheduler') == 'age' or
           not job.get('scheduler') and not job.get('slurm_id') and detect(required=False) == 'age']
    age_ids = {str(job.get('scheduler_id') or job.get('job_id')) for job in age
               if re.fullmatch(r'[0-9]+(?:_[0-9]+)?', str(job.get('scheduler_id') or job.get('job_id')))}
    ids = sorted({str(job.get('scheduler_id') or job.get('slurm_id') or job.get('job_id')) for job in jobs
                  if re.fullmatch(r'[0-9]+(?:_[0-9]+)?', str(job.get('scheduler_id') or job.get('slurm_id') or job.get('job_id')))} - age_ids)
    states = {}
    if age_ids:
        try:
            states.update(age_states(sorted(age_ids)))
        except (OSError, subprocess.SubprocessError):
            pass
    for offset in range(0, len(ids), 512):
        batch = ids[offset:offset + 512]
        try:
            result = subprocess.run(['sacct', '--noheader', '--parsable2', '--allocations',
                                     '--jobs', ','.join(batch), '--format=JobID%64,State%32,ExitCode'],
                                    capture_output=True, text=True, timeout=5, check=True)
            for line in result.stdout.splitlines():
                fields = line.split('|')
                state = fields[1].strip().split() if len(fields) >= 3 else []
                if state and fields[0].strip() in batch:
                    states[fields[0].strip()] = {'state': state[0],
                                                 'exit_code': fields[2].strip()}
        except (OSError, subprocess.SubprocessError):
            continue
    return states
