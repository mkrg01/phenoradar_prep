"""Prepare AMALGKIT's own taxonomy cache before starting an SRA query."""
import fcntl
from contextlib import redirect_stdout
from http.client import HTTPException
from pathlib import Path
import shutil
import sys
import tempfile
import time
from types import SimpleNamespace
from urllib.error import HTTPError

from common import now, sha256, write_json
from taxonomy_reference import read_metadata_archive, read_reference, settings


def download(archive):
    # The pinned AMALGKIT validates the tar members and NCBI's published MD5
    # before atomically installing the archive. Retry the entire pair together.
    from amalgkit.download_utils import ensure_ncbi_taxdump_file
    for delay in (5, 15, 45, None):
        try:
            with redirect_stdout(sys.stderr):
                ensure_ncbi_taxdump_file(str(archive))
            return
        except (OSError, HTTPException, ValueError) as error:
            if isinstance(error, HTTPError) and error.code < 500 and error.code not in (408, 429):
                raise
            if delay is None:
                raise ValueError(f'NCBI taxonomy download failed before SRA retrieval: {error}') from error
            print(f'NCBI taxonomy download failed ({error}). Retrying in {delay}s.', file=sys.stderr, flush=True)
            time.sleep(delay)


def prepare(root, build):
    """Publish both the source archive and the native DB under one lock."""
    from amalgkit.download_utils import NCBI_TAXDUMP_URL, get_ncbi_taxonomy
    config = dict(build.get('taxonomy', {}))
    settings(root, config)
    cache = Path(config['cache_dir'] or Path(root) / 'resources/taxonomy')
    destination = cache / 'amalgkit'
    cache.mkdir(parents=True, exist_ok=True)
    with (cache / 'ete.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        ete = read_reference(cache / 'ete') if (cache / 'ete').exists() else None
        if not destination.exists():
            with tempfile.TemporaryDirectory(dir=cache, prefix='.amalgkit-') as tmp:
                directory = Path(tmp) / 'downloads'
                data = directory / 'ete_taxonomy'
                data.mkdir(parents=True)
                archive = data / 'taxdump.tar.gz'
                if ete:
                    # Older installations can already have a frozen ETE source.
                    shutil.copyfile(Path(ete['dataset']) / archive.name, archive)
                    source = 'ete'
                else:
                    download(archive)
                    source = NCBI_TAXDUMP_URL
                stamp = now()
                # Fail before the long XML retrieval if the local DB cannot be built.
                with redirect_stdout(sys.stderr):
                    get_ncbi_taxonomy(args=SimpleNamespace(download_dir=str(directory))).close()
                receipt = {'source': source, 'prepared_at': stamp, 'sha256': sha256(archive),
                           'database_sha256': sha256(data / 'taxa.sqlite')}
                if ete and receipt['sha256'] != ete['taxdump_sha256']:
                    raise ValueError('AMALGKIT and ETE taxonomy archives differ')
                write_json(directory / 'source.json', receipt)
                directory.rename(destination)
        _, receipt = read_metadata_archive(cache, ete['taxdump_sha256'] if ete else None)
        database = destination / 'ete_taxonomy/taxa.sqlite'
        if database.is_symlink() or not database.is_file() or sha256(database) != receipt['database_sha256']:
            raise ValueError('AMALGKIT taxonomy database changed. Use a new taxonomy.cache_dir.')
    return destination, receipt
