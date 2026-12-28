"""Small shared helpers; no workflow-engine dependency."""
import csv
import gzip
import hashlib
import io
import json
import os
import re
import tempfile
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path


# Fixed across representative/pair selection and phylogenetic inference.
RANDOM_SEED = 12345


def numerical_environment(**overrides):
    """Bound implicit library pools; tools keep their explicit CPU requests.

    NumPy imports can otherwise reserve many thread stacks based on the whole
    node, exceeding scheduler virtual-memory limits before any analysis runs.
    OMP_NUM_THREADS is a default, unlike OMP_THREAD_LIMIT: tools such as MMseqs
    can still select their requested thread count explicitly.
    """
    return {**os.environ, **overrides, **dict.fromkeys((
        'OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS',
        'BLIS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS'), '1')}


def species_from_gene_id(gene_id):
    """Recover the computational sample key from a {sample}_g{number} ID.

    The function name is retained for existing consumers; this is not taxonomy."""
    match = re.fullmatch(r"([A-Za-z0-9][A-Za-z0-9_.-]*)_g[0-9]+", gene_id)
    if match is None:
        raise ValueError(f"gene ID must use {{species}}_g{{number}}: {gene_id!r}")
    return match.group(1)


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def file_record(path):
    path = Path(path).resolve()
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": sha256(path)}


def text_open(path, mode="rt", **kwargs):
    if str(path).endswith(".zst"):
        import zstandard
        return zstandard.open(path, mode, **kwargs)
    opener = gzip.open if str(path).endswith(".gz") else open
    return opener(path, mode, **kwargs)


def existing_product(path, default_gzip=False):
    """Find a product across supported encodings, respecting explicit suffixes."""
    path = Path(path)
    explicit = path.suffix in {'.gz', '.zst'}
    plain = path.with_suffix('') if explicit else path
    if explicit and path.is_file():
        return path
    for suffix in ('.zst', '.gz', ''):
        candidate = Path(str(plain) + suffix)
        if candidate.is_file():
            return candidate
    return Path(str(path) + ".gz") if default_gzip and not explicit else path


def content_sha256(entry):
    """Scientific identity is independent of the product's storage encoding."""
    return entry.get("content_sha256", entry["sha256"])


def protein_provenance(path):
    path = Path(path)
    return (path.with_suffix("") if path.suffix == ".gz" else path).with_suffix(".json")


def now():
    return datetime.now(timezone.utc).isoformat()


def mount_csv(rows):
    """Serialize APPTAINER_MOUNT records with the field count its parser requires."""
    rows = [list(row) for row in rows]
    width = max(map(len, rows), default=0)
    text = io.StringIO()
    # Apptainer's Go CSV reader rejects rows of unequal length. Repeating the
    # supported bind type pads short rows without changing paths or permissions.
    csv.writer(text, lineterminator='\n').writerows(
        row + ['type=bind'] * (width - len(row)) for row in rows)
    return text.getvalue().rstrip('\n')


@contextmanager
def atomic_writer(path, mode="w"):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
    try:
        if "b" not in mode and path.suffix == ".zst":
            with os.fdopen(fd, "wb") as raw:
                import zstandard
                with zstandard.open(raw, "wt", encoding="utf-8", newline="", closefd=False) as handle:
                    yield handle
        elif "b" not in mode and path.suffix == ".gz":
            with os.fdopen(fd, "wb") as raw:
                with gzip.GzipFile(filename="", fileobj=raw, mode="wb", compresslevel=6, mtime=0) as zipped:
                    with io.TextIOWrapper(zipped, encoding="utf-8", newline="") as handle:
                        yield handle
        else:
            kwargs = {} if "b" in mode else {"encoding": "utf-8", "newline": ""}
            with os.fdopen(fd, mode, **kwargs) as handle:
                yield handle
        os.replace(name, path)
    finally:
        if os.path.exists(name):
            os.unlink(name)


def write_json(path, value, compact=False):
    with atomic_writer(path) as handle:
        if compact:
            handle.write(json.dumps(value, separators=(",", ":"), ensure_ascii=False, allow_nan=False))
        else:
            json.dump(value, handle, indent=2, ensure_ascii=False, allow_nan=False)
        handle.write("\n")


def read_tsv(path):
    with text_open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, fields, rows):
    with atomic_writer(path) as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
