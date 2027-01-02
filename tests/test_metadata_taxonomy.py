"""Offline checks of the boundary between the metadata and build environments."""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys
from types import SimpleNamespace
from urllib.error import URLError

import ete4
import pytest

from common import sha256
from dataset_assets import ProductIntegrityError
import metadata_taxonomy as metadata
import taxonomy_reference as ete
from taxonomy_selection import cached_database


@pytest.fixture
def tools(monkeypatch):
    events = []

    def fetch(path):
        events.append('download')
        Path(path).write_bytes(b'archive')

    def native(args):
        events.append('native')
        data = Path(args.download_dir) / 'ete_taxonomy'
        assert (data / 'taxdump.tar.gz').read_bytes() == b'archive'
        (data / 'taxa.sqlite').write_bytes(b'native')
        return SimpleNamespace(close=lambda: None)

    def build(dbfile, taxdump_file, update):
        events.append('ete')
        assert Path(taxdump_file).read_bytes() == b'archive'
        Path(dbfile).write_bytes(b'ete')
        Path(dbfile + '.traverse.pkl').write_bytes(b'tree')

    api = SimpleNamespace(NCBI_TAXDUMP_URL='https://example.org/taxdump.tar.gz',
                          ensure_ncbi_taxdump_file=fetch, get_ncbi_taxonomy=native)
    monkeypatch.setitem(sys.modules, 'amalgkit.download_utils', api)
    monkeypatch.setattr(metadata.time, 'sleep', events.append)
    monkeypatch.setattr(ete4, 'NCBITaxa', build)
    monkeypatch.setattr('urllib.request.urlretrieve', lambda *a: pytest.fail('second download'))
    return api, events


def test_retry_and_shared_archive(tmp_path, tools):
    api, events = tools
    fetch = api.ensure_ncbi_taxdump_file
    errors = [URLError('TLS handshake timed out'), ValueError('checksum mismatch')]

    def flaky(path):
        if errors:
            raise errors.pop(0)
        fetch(path)

    api.ensure_ncbi_taxdump_file = flaky
    with ThreadPoolExecutor(max_workers=2) as pool:
        first, second = pool.map(lambda _: metadata.prepare(tmp_path, {}), range(2))
    assert first == second
    downloads, receipt = first
    assert receipt['prepared_at'] and receipt['source'] == api.NCBI_TAXDUMP_URL
    assert receipt['sha256'] == sha256(downloads / 'ete_taxonomy/taxdump.tar.gz')
    config = {'cache_dir': str(tmp_path / 'resources/taxonomy'), 'metadata_taxdump_sha256': receipt['sha256']}
    assert cached_database({'taxonomy': config}) is None
    reference = ete.prepare(config)
    assert reference['taxdump_sha256'] == receipt['sha256']
    assert cached_database({'taxonomy': config}).read_bytes() == b'ete'
    assert (downloads / 'ete_taxonomy/taxa.sqlite').read_bytes() == b'native'
    assert events == [5, 15, 'download', 'native', 'ete']
    with pytest.raises(ValueError, match='differs'):
        cached_database({'taxonomy': dict(config, metadata_taxdump_sha256='b' * 64)})


def test_failure_cleans_staging_and_allows_retry(tmp_path, tools):
    api, events = tools
    fetch = api.ensure_ncbi_taxdump_file

    def fail(path):
        events.append('attempt')
        raise URLError('unreachable')

    api.ensure_ncbi_taxdump_file = fail
    with pytest.raises(ValueError, match='before SRA retrieval'):
        metadata.prepare(tmp_path, {})
    assert events == ['attempt', 5, 'attempt', 15, 'attempt', 45, 'attempt']
    assert not list((tmp_path / 'resources/taxonomy').glob('*amalgkit*'))
    api.ensure_ncbi_taxdump_file = fetch
    metadata.prepare(tmp_path, {})
    assert events[-2:] == ['download', 'native']


@pytest.mark.parametrize('name', ['taxdump.tar.gz', 'taxa.sqlite'])
def test_modified_cache_cannot_silently_refresh(tmp_path, tools, name):
    _, events = tools
    directory, original = metadata.prepare(tmp_path, {})
    (directory / 'ete_taxonomy' / name).write_bytes(b'changed')
    with pytest.raises((ProductIntegrityError, ValueError)):
        metadata.prepare(tmp_path, {})
    assert events == ['download', 'native']
    fresh, _ = metadata.prepare(tmp_path, {'taxonomy': {'cache_dir': 'resources/next'}})
    assert fresh != directory
    assert json.loads((directory / 'source.json').read_text()) == original


def test_missing_pinned_source_never_falls_back_to_network(tmp_path, tools):
    config = {'cache_dir': str(tmp_path), 'metadata_taxdump_sha256': 'a' * 64}
    with pytest.raises(ProductIntegrityError, match='incomplete metadata'):
        ete.prepare(config)
    assert not (tmp_path / 'ete').exists()


def test_existing_ete_archive_is_preserved(tmp_path, tools, monkeypatch):
    _, events = tools
    monkeypatch.setattr('urllib.request.urlretrieve', lambda url, dest: Path(dest).write_bytes(b'archive'))
    reference = ete.prepare({'cache_dir': str(tmp_path / 'resources/taxonomy')})
    _, receipt = metadata.prepare(tmp_path, {})
    assert receipt['sha256'] == reference['taxdump_sha256']
    assert events == ['ete', 'native']
