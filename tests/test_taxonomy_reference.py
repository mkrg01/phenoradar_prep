"""The ETE taxonomy snapshot is shared, immutable and built only once."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest
import ete4
import taxonomy_reference as taxonomy
from dataset_assets import ProductIntegrityError, UncachedVerification


@pytest.fixture
def local(tmp_path, monkeypatch):
    calls = []
    def retrieve(url, path):
        calls.append(url)
        Path(path).write_bytes(b"archive")
    def create(dbfile, taxdump_file, update):
        assert Path(taxdump_file).is_file()
        Path(dbfile).write_bytes(b"database")
        Path(dbfile + ".traverse.pkl").write_bytes(b"tree")
    monkeypatch.setattr("urllib.request.urlretrieve", retrieve)
    monkeypatch.setattr(ete4, "NCBITaxa", create)
    return {"cache_dir": str(tmp_path)}, calls


def test_single_shared_initialization(local):
    config, calls = local
    assert taxonomy.prepare({"cache_dir": None}) is None
    with pytest.raises(UncachedVerification):
        taxonomy.prepare(config, cached_only=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        first, second = pool.map(taxonomy.prepare, [config, config])
    assert first == second == taxonomy.prepare(config, expected=first)
    assert len(calls) == 1


@pytest.mark.parametrize("name", taxonomy.REQUIRED)
@pytest.mark.parametrize("damage", ["change", "remove", "symlink"])
def test_damage_stops_without_refresh(local, name, damage):
    config, calls = local
    result = taxonomy.prepare(config)
    path = Path(result["dataset"]) / name
    path.unlink()
    if damage == "change":
        path.write_bytes(b"changed")
    if damage == "symlink":
        path.symlink_to(path.parent / "identity.json")
    with pytest.raises((ProductIntegrityError, ValueError)):
        taxonomy.prepare(config, expected=result)
    assert len(calls) == 1
