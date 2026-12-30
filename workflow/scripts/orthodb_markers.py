"""Acquire versioned OrthoDB groups, independently of the subsampled mapping DB."""
from collections import Counter
from contextlib import closing
from http.client import IncompleteRead
from itertools import groupby
import json
from pathlib import Path
import re
import sqlite3
import sys
import tempfile
import time
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import urlopen

from angiosperms353_reference import fasta
from common import atomic_writer, sha256, text_open, write_json
from dataset_assets import locked, record

GENE = re.compile(r'([1-9][0-9]*_[0-9]+):[0-9a-fA-F]+')
MARKER = re.compile(r'[0-9]+at([1-9][0-9]*)')


def api_url(release):
    return 'https://data.orthodb.org/v' + release.replace('.', '-')


def fetch(url):
    """The public FASTA endpoint allows one request per second, including retries."""
    for attempt in range(4):
        try:
            with urlopen(url, timeout=90) as response:
                return response.read()
        except (URLError, TimeoutError, IncompleteRead, ConnectionError) as error:
            retry = not isinstance(error, HTTPError) or error.code in (429, 500, 502, 503, 504)
            if not retry or attempt == 3:
                raise ValueError(f'OrthoDB request failed: {url} ({error}). Retry with the same cache '
                                 'or import the matching flat files with --orthodb-data.') from error
            time.sleep(2 ** (attempt + 1))


def save_group(directory, marker, records, source):
    """Count copies before any sequence filtering. Identical proteins in different taxa are distinct."""
    genes = {}
    counts = Counter()
    for gene, sequence in records:
        match = GENE.fullmatch(gene)
        sequence = sequence.upper().removesuffix('*')
        if not match or not re.fullmatch('[A-Z*]+', sequence) or gene in genes:
            raise ValueError(f'invalid or repeated OrthoDB protein in {marker}: {gene}')
        genes[gene] = sequence
        counts[match[1]] += 1
    if not genes:
        raise ValueError(f'empty OrthoDB FASTA for {marker}')
    path = directory / f'{marker}.faa.gz'
    with atomic_writer(path) as output:
        for gene, sequence in sorted(genes.items()):
            if counts[gene.split(':')[0]] == 1:
                output.write(f'>{gene}\n{sequence}\n')
    write_json(directory / f'{marker}.json', dict(marker=marker, source=source, members=len(genes),
               single_copy=sum(n == 1 for n in counts.values()), sha256=sha256(path)))


def api_groups(directory, release, clade, markers):
    base = api_url(release)
    actual = json.loads(fetch(base + '/orthodb_release_id'))
    if actual != 'v' + release:
        raise ValueError(f'OrthoDB release mismatch: expected v{release}, received {actual!r}')
    for index, marker in enumerate(markers, 1):
        if index > 1:
            time.sleep(1)
        if index == 1 or index % 100 == 0:
            print(f'Fetching OrthoDB v{release} marker {index}/{len(markers)}', file=sys.stderr, flush=True)
        url = base + '/fasta?' + urlencode(dict(id=marker, species=clade, seqtype='protein'))
        with tempfile.TemporaryDirectory(dir=directory) as temp:
            path = Path(temp) / 'response.faa'
            path.write_bytes(fetch(url))
            save_group(directory, marker, api_records(path, marker), url)


def api_records(path, marker):
    for header, sequence in fasta(path):
        gene = header.split()[0]
        if '{' in header:
            info = json.loads(header[header.index('{'):])
            if info.get('pub_og_id') not in (None, marker):
                raise ValueError(f'unexpected OrthoDB group in response for {marker}: {header}')
        yield gene, sequence


def flat_groups(directory, release, markers, source):
    """Stream the official dumps once. Only stage proteins belonging to requested OGs."""
    prefix = 'odb' + release.replace('.', 'v')
    mapping, proteins = [Path(source) / f'{prefix}_{suffix}.gz' for suffix in ('OG2genes.tab', 'aa_fasta')]
    for path in (mapping, proteins):
        if not path.is_file():
            raise ValueError(f'missing OrthoDB v{release} flat file: {path}')
    wanted = {marker.encode() for marker in markers}
    genes = {}
    with text_open(mapping, 'rb') as handle:
        for line in handle:
            marker, _, gene = line.rstrip().partition(b'\t')
            if marker in wanted:
                if gene in genes:
                    raise ValueError(f'repeated OrthoDB group member: {gene!r}')
                genes[gene] = marker
    if wanted - set(genes.values()):
        raise ValueError(f'missing requested OrthoDB groups in {mapping}')
    with tempfile.TemporaryDirectory(dir=directory) as temp, closing(sqlite3.connect(Path(temp) / 'groups.db')) as db:
        db.execute('CREATE TABLE proteins (marker TEXT, gene TEXT, sequence TEXT)')
        def selected():
            for header, sequence in fasta(proteins):
                gene = header.split()[0]
                marker = genes.pop(gene.encode(), None)
                if marker:
                    yield marker.decode(), gene, sequence
        db.executemany('INSERT INTO proteins VALUES (?, ?, ?)', selected())
        if genes:
            raise ValueError(f'{len(genes)} OrthoDB group members absent from {proteins}')
        rows = db.execute('SELECT marker, gene, sequence FROM proteins ORDER BY marker')
        for marker, hits in groupby(rows, key=lambda row: row[0]):
            save_group(directory, marker, ((gene, seq) for _, gene, seq in hits), f'{mapping.name},{proteins.name}')


def marker_files(cache, release, clade, markers, *, flat_dir=None, offline=False):
    """One portable checkpoint per complete group, reusable across NCBI snapshots."""
    root = Path(cache).resolve() / 'orthodb' / 'markers' / f'v{release}' / str(clade)
    with locked(root / '.lock'):
        missing = [m for m in markers if not (root / f'{m}.json').is_file()]
        if missing:
            if flat_dir:
                flat_groups(root, release, missing, flat_dir)
            elif offline:
                raise ValueError(f'offline OrthoDB cache lacks {len(missing)} groups for v{release}, including {missing[0]}')
            else:
                api_groups(root, release, clade, missing)
        files, stats = {}, {}
        for marker in markers:
            info = json.loads((root / f'{marker}.json').read_text())
            path = root / f'{marker}.faa.gz'
            entry = record(path)
            if info['marker'] != marker or entry['sha256'] != info['sha256']:
                raise ValueError(f'corrupt OrthoDB marker cache: {path}')
            files[marker], stats[marker] = entry, info
        return files, stats
