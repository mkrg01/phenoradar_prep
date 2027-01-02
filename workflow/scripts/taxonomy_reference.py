"""Freeze one ETE taxonomy database for all native sample jobs."""
import fcntl
import json
from pathlib import Path
import shutil
import tempfile

import busco_reference as shared
from common import now, write_json
from dataset_assets import ProductIntegrityError, UncachedVerification, digest, record, verify


REQUIRED = ('taxa.sqlite', 'taxa.sqlite.traverse.pkl', 'taxdump.tar.gz')


def read_metadata_archive(cache, expected_sha256=None):
    """Verify the AMALGKIT source without importing AMALGKIT on build hosts."""
    directory = Path(cache) / 'amalgkit'
    marker = directory / 'source.json'
    archive = directory / 'ete_taxonomy/taxdump.tar.gz'
    if not marker.is_file() or archive.is_symlink() or not archive.is_file():
        raise ProductIntegrityError(f'incomplete metadata taxonomy cache: {directory}')
    receipt = json.loads(marker.read_text())
    if expected_sha256 and receipt['sha256'] != expected_sha256:
        raise ProductIntegrityError('taxonomy archive differs from the frozen snapshot')
    verify(dict(path=str(archive), sha256=receipt['sha256']))
    return archive, receipt


def settings(root, config):
    if set(config) - {'cache_dir', 'database', 'missing_taxid'}:
        raise ValueError('unknown build.taxonomy settings')
    cache = config.get('cache_dir', 'resources/taxonomy')
    if cache is not None:
        if not isinstance(cache, str) or not cache.strip() or '\n' in cache or '\r' in cache:
            raise ValueError('taxonomy.cache_dir must be null or a directory path without newlines')
        cache = str((Path(root) / cache).resolve())
    config['cache_dir'] = cache
    database = config.get('database')
    if database is not None and (not isinstance(database, str) or not database.strip() or '\n' in database):
        raise ValueError('taxonomy.database must be null or a SQLite path')
    config['database'] = str((Path(root) / database).resolve()) if database else None
    policy = config.setdefault('missing_taxid', 'exclude')
    if policy not in ('exclude', 'error', None):
        raise ValueError('taxonomy.missing_taxid must be exclude, error or null')


def read_reference(root, expected=None, *, taxdump_sha256=None):
    root = Path(root)
    marker = root / 'reference.json'
    if expected is not None:
        if Path(expected['receipt']['path']) != marker:
            raise ProductIntegrityError('taxonomy reference path differs from the frozen snapshot')
        verify(expected['receipt'])
    if not marker.is_file():
        raise ProductIntegrityError(f'incomplete taxonomy reference: {root}; use a new cache directory')
    data = json.loads(marker.read_text())
    inventory = data.get('files', [])
    if (data.get('schema_version') != 1 or data.get('kind') != 'ete-taxonomy'
            or not inventory or digest(inventory) != data.get('sha256')):
        raise ProductIntegrityError('taxonomy reference inventory changed')
    if expected is not None and data['sha256'] != expected['sha256']:
        raise ProductIntegrityError('taxonomy reference differs from the frozen snapshot')
    directory = root / 'dataset'
    files = shared.tree_files(directory, 'taxonomy')
    if [str(p.relative_to(directory)) for p in files] != [entry['path'] for entry in inventory]:
        raise ProductIntegrityError('taxonomy reference files are missing or unexpected')
    for entry in inventory:
        verify(dict(entry, path=str(directory / entry['path'])))
    if not set(REQUIRED + ('identity.json',)) <= {entry['path'] for entry in inventory}:
        raise ProductIntegrityError('incomplete taxonomy database')
    if any(not (directory / name).is_dir() for name in ('ete', 'ete4')):
        raise ProductIntegrityError('taxonomy cache directories are missing')
    if data.get('taxdump_sha256') != next(entry['sha256'] for entry in inventory if entry['path'] == 'taxdump.tar.gz'):
        raise ProductIntegrityError('taxonomy archive identity differs from its inventory')
    if taxdump_sha256 and data['taxdump_sha256'] != taxdump_sha256:
        raise ProductIntegrityError('build taxonomy differs from the metadata taxonomy archive')
    return {'sha256': data['sha256'], 'dataset': str(directory),
            'taxdump_sha256': data['taxdump_sha256'], 'receipt': record(marker)}


def prepare(config, *, expected=None, cached_only=False):
    if not config.get('cache_dir'):
        return None
    root = Path(config['cache_dir']) / 'ete'
    pinned = config.get('metadata_taxdump_sha256')
    if expected is not None or root.exists():
        return read_reference(root, expected, taxdump_sha256=pinned)
    if cached_only:
        raise UncachedVerification('uncached taxonomy reference preparation')
    root.parent.mkdir(parents=True, exist_ok=True)
    with (root.parent / 'ete.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if root.exists():
            return read_reference(root, expected, taxdump_sha256=pinned)
        staging = Path(tempfile.mkdtemp(prefix='.ete-', dir=root.parent))
        try:
            from ete4 import NCBITaxa
            from urllib.request import urlretrieve
            dataset = staging / 'dataset'
            dataset.mkdir()
            for cache in ('ete', 'ete4'):
                (dataset / cache).mkdir()
            archive = dataset / 'taxdump.tar.gz'
            if pinned or (root.parent / 'amalgkit').exists():
                source, receipt = read_metadata_archive(root.parent, pinned)
                shutil.copyfile(source, archive)
                pinned = receipt['sha256']
            else:
                urlretrieve('https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz', archive)
            NCBITaxa(dbfile=str(dataset / 'taxa.sqlite'), taxdump_file=str(archive), update=False)
            if any(not (dataset / name).is_file() or not (dataset / name).stat().st_size for name in REQUIRED):
                raise ValueError('incomplete ETE taxonomy database')
            taxdump = record(dataset / 'taxdump.tar.gz')['sha256']
            if pinned and taxdump != pinned:
                raise ProductIntegrityError('taxonomy archive changed during ETE preparation')
            identity = {name: record(dataset / name)['sha256'] for name in REQUIRED}
            write_json(dataset / 'identity.json', identity, compact=True)
            inventory = [dict(path=str(p.relative_to(dataset)), bytes=p.stat().st_size, sha256=record(p)['sha256'])
                         for p in shared.tree_files(dataset, 'taxonomy')]
            write_json(staging / 'reference.json', {'schema_version': 1, 'kind': 'ete-taxonomy',
                       'created_at': now(), 'taxdump_sha256': taxdump,
                       'sha256': digest(inventory), 'files': inventory}, compact=True)
            staging.rename(root)
            return read_reference(root)
        finally:
            if staging.exists():
                shutil.rmtree(staging)
