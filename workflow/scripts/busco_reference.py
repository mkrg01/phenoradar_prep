"""Resolve the offline MinTx marker index before launching the array."""
from pathlib import Path
import re
import subprocess

from dataset_assets import UncachedVerification


def settings(root, config):
    if set(config) - {"lineage", "cache_dir", "directory", "source_sha256"}:
        raise ValueError("unknown build.busco settings")
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", config["lineage"]):
        raise ValueError("busco.lineage must be a dataset name")
    config["cache_dir"] = str((Path(root) / (config.get("cache_dir") or "resources/mintx")).resolve())
    if config.get("directory"):
        config["directory"] = str((Path(root) / config["directory"]).resolve())
    if config.get("source_sha256") and not re.fullmatch("[0-9a-f]{64}", config["source_sha256"]):
        raise ValueError("invalid lineage source digest")


def prepare(config, software, *, expected=None, cached_only=False):
    if cached_only and not expected:
        raise UncachedVerification("MinTx marker index not verified")
    lineage = config["lineage"]
    source = config.get("directory") or lineage
    cmd = [software["executable"], "db", "ensure", "completeness", "--lineage", source,
           "--db-dir", config["cache_dir"]]
    if cached_only:
        cmd.append("--no-auto-download-db")
    result = subprocess.run(cmd, text=True, capture_output=True)
    info = result.stdout + result.stderr
    match = re.search(r"completeness (\S+) (\S+) markers=(\d+) sha256=([0-9a-f]{64})", info)
    if result.returncode or not match or match[1] != lineage:
        raise ValueError(f"could not verify MinTx lineage {lineage}: {info}")
    if (config.get("source_sha256") and match[4] != config["source_sha256"]
            or expected and match[4] != expected["sha256"]):
        raise ValueError("MinTx lineage content differs from the requested snapshot")
    return dict(lineage=lineage, source=source, date=match[2], markers=int(match[3]), sha256=match[4])


def tree_files(directory, label='BUSCO'):
    if Path(directory).is_symlink():
        raise ValueError(f'{label} reference must not be a symlink: {directory}')
    files = []
    for path in sorted(Path(directory).rglob('*')):
        if path.is_symlink():
            raise ValueError(f'{label} reference must not contain symlinks: {path}')
        if path.is_file():
            files.append(path)
    return files
