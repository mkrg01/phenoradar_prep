"""Record what MinTx 0.7.9 actually used, before sample scratch is removed."""
import json
import re
import subprocess
import sys
from pathlib import Path

from common import sha256
from dataset_assets import stat_identity
from mintx_reads import is_lite, lite_fallback


def download_receipt(cache, run):
    """Only the winning provider publishes a complete marker in a fresh cache."""
    markers = {
        cache / run / f'{run}.sra.verified': ('NCBI', 'SRA_Full'),
        cache / run / f'{run}.sralite.verified': ('NCBI', 'SRA_Lite'),
        cache / 'ena' / run / 'filereport.json': ('ENA', 'FASTQ'),
        cache / 'ddbj' / run / 'fastq.verified.json': ('DDBJ', 'FASTQ'),
    }
    found = [path for path in markers if path.is_file()]
    if len(found) != 1:
        raise ValueError(f'expected one verified MinTx download for {run}, found {len(found)}')
    path, = found
    source, fmt = markers[path]
    if source == 'NCBI':
        size, checksum = path.read_text().split()
        entries = [(path.stem, size, checksum)]
    elif source == 'ENA':
        report, = json.loads(path.read_text())
        if report['run_accession'] != run:
            raise ValueError('incorrect ENA run accession')
        entries = sorted((Path(url).name, size, checksum) for url, size, checksum in zip(
            *(report[k].split(';') for k in ('fastq_ftp', 'fastq_bytes', 'fastq_md5')), strict=True))
    else:
        entries = json.loads(path.read_text())
    if source != 'NCBI':
        suffix = '.fastq.gz' if source == 'ENA' else '.fastq.bz2'
        names = [entry[0] for entry in entries]
        if names not in ([run + suffix], [run + '_1' + suffix, run + '_2' + suffix]):
            raise ValueError(f'unexpected {source} FASTQ for {run}')
    # Reuse the checksums MinTx verified instead of rereading large downloads.
    algo, length = ('sha256', 64) if source == 'DDBJ' else ('md5', 32)
    checksums = []
    for name, size, checksum in entries:
        if (not re.fullmatch('[a-fA-F0-9]{%d}' % length, checksum)
                or int(size) <= 0 or (path.parent / name).stat().st_size != int(size)):
            raise ValueError(f'invalid verified {source} input for {run}')
        checksums.append(f'{algo}:{checksum.lower()}')
    return dict(source=source, format=fmt, checksums=checksums)


def fallback_reason(run, error):
    """Recognize terminal acquisition failures, not earlier probe warnings."""
    if error.returncode != 1:
        return None
    message = error.stderr or ''
    if f'no available public read source for {run}' in message:
        return 'no_full_source'
    if (f'no public full-quality SRA archive for {run}' in message
            or f'no supported public download location for {run}' in message):
        return 'no_full_source'
    if f'could not obtain {run} in ' in message and (
            'remote transfer failed' in message or 'NCBI lookup failed' in message):
        return 'full_download_failed'
    return None


def local_receipt(inputs, method):
    file = Path(inputs[1])
    if method in ('local_sra', 'local_sra_lite'):
        source = 'NIG_DRA' if file.is_relative_to('/usr/local/shared_data/dra') else 'local'
        return dict(source=source, format='SRA_Full' if method == 'local_sra' else 'SRA_Lite',
                    checksums=['sha256:' + sha256(file)])
    if file.name.endswith(('.sra', '.sralite')):
        fmt = 'SRA_Lite' if is_lite(file) else 'SRA_Full'
    elif re.search(r'\.(fastq|fq)(\.gz|\.bz2)?$', file.name, re.I):
        fmt = 'FASTQ'
    elif re.search(r'\.(fasta|fa|fna)(\.gz)?$', file.name, re.I):
        fmt = 'FASTA'
    elif file.suffix.lower() == '.bam':
        fmt = 'BAM'
    else:
        fmt = 'unknown'
    return dict(source='private', format=fmt)


def assemble_reads(row, config, scratch, selection, assemble):
    """Prefer full-quality sources within the configured local/provider scope."""
    inputs, method = selection
    reason = 'no_local_full' if method == 'local_sra_lite' else 'none'
    while True:
        remote = '--sra-cache' in inputs
        before = None if remote else stat_identity(inputs[1])
        try:
            diagnostics = assemble(inputs)
        except subprocess.CalledProcessError as error:
            if method not in ('public_auto', 'public_sra'):
                raise
            reason = fallback_reason(row['run'], error)
            if not reason:
                raise
            inputs, method = lite_fallback(row, config, scratch)
            print(f"{row['run']}: {reason}, trying {method}", file=sys.stderr)
            continue
        if remote:
            receipt = download_receipt(scratch / 'reads', row['run'])
            selected = {'NCBI': 'public_sra', 'ENA': 'public_ena', 'DDBJ': 'public_ddbj'}[receipt['source']]
            if receipt['format'] == 'SRA_Lite':
                selected = 'public_sra_lite'
            if method != selected and not (method == 'public_auto' and selected != 'public_sra_lite'):
                raise ValueError('verified MinTx download differs from requested source')
            method = selected
        else:
            receipt = local_receipt(inputs, method)
            if before != stat_identity(inputs[1]):
                raise ValueError('local read file changed during assembly')
        return diagnostics, dict(receipt, method=method, fallback_reason=reason)
