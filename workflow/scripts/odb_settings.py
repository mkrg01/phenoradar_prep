"""OrthoDB release selection and the shared reference pin for one build."""
import fcntl
import json
import re
from pathlib import Path

from common import write_json

RELEASE = re.compile(r'v[1-9][0-9]*(?:\.(?:0|[1-9][0-9]*))?')


def validate(odb):
    version = odb.get('version', 'v12')
    if not isinstance(version, str) or not RELEASE.fullmatch(version):
        raise ValueError('odb.version must be a fixed release such as v12.2 or v12')


def mapper_version(version):
    """A database ID bypasses Orthologer's API lookup and fallback to current."""
    validate({'version': version})
    return 'odb' + version[1:].replace('.', 'v') if '.' in version else version


def check_release(version, api, directory):
    """Keep v12.2 (config), v12-2 (API) and odb12v2 (mapper) in agreement."""
    requested = mapper_version(version)
    resolved = api.replace('-', '.') if isinstance(api, str) else ''
    if (not RELEASE.fullmatch(resolved)
            or not (resolved == version or resolved.startswith(version + '.'))):
        raise ValueError(f'ODB-mapper selected {api!r}, requested {version}; install a mapper supporting this release')
    if directory not in (requested, mapper_version(resolved)):
        raise ValueError('mapper database ID does not match the requested release')


def identity(odb):
    return {'version': odb.get('version', 'v12'), 'node': odb['ncbi_tax_id']}


def matches(source, odb):
    return (source.get('version'), source.get('node')) == (
        odb.get('version', 'v12'), odb['ncbi_tax_id'])


def cache_namespace(odb):
    return f'{odb.get("version", "v12")}_{odb["ncbi_tax_id"]}'


def reference_directory(odb):
    return 'resources/orthodb/' + cache_namespace(odb)


def pin_reference(path, version, node, reference_sha256=None):
    """All concurrent chunks and retries must use the same reference bytes."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(str(path) + '.lock', 'a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        expected = {'version': version, 'node': node, 'reference_sha256': reference_sha256}
        if path.exists():
            saved = json.loads(path.read_text())
            if (saved['version'], saved['node']) != (version, node):
                raise ValueError('OrthoDB reference pin version/node changed')
            previous = saved.get('reference_sha256')
            if previous and reference_sha256 and previous != reference_sha256:
                raise ValueError('OrthoDB reference differs from the pinned build snapshot; restore the original reference')
            if previous or reference_sha256 is None:
                return saved
        write_json(path, expected)
        return expected
