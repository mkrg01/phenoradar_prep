#!/usr/bin/env python3
"""Initialize a new OrthoDB snapshot; completed snapshots are never updated."""
import argparse
import fcntl
import json
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

from common import atomic_writer, file_record, now, sha256, write_json
from odb_environment import command_path, odb_environment, pin_local_api, software_records
from odb_settings import check_release, mapper_version, pin_reference, validate as validate_odb
from check_odb_runtime import check as check_runtime


def import_data(source, dest):
    """Publish a complete private copy. A retry must see the same bytes."""
    if dest.is_symlink() or dest.resolve().is_relative_to(source) or source.is_relative_to(dest.resolve()):
        raise ValueError('mapper data paths overlap or contain an unsafe link')
    paths = list(source.rglob('*'))
    if any(p.is_symlink() or not (p.is_file() or p.is_dir()) for p in paths):
        raise ValueError('local mapper data must be self-contained')
    if not dest.exists() or not any(dest.iterdir()):
        with tempfile.TemporaryDirectory(dir=dest.parent, prefix='import-') as tmp:
            staged = Path(tmp) / dest.name
            shutil.copytree(source, staged)
            staged.rename(dest)
    return {str(p.relative_to(source)): sha256(p) for p in paths if p.is_file()}


def _initialize(reference_dir, command="ODB-mapper", prefix="", version="v12", node=3193, local_data=None):
    root = Path(reference_dir).resolve()
    validate_odb({'version': version})
    if type(node) is not int or node < 1:
        raise ValueError("OrthoDB requires a positive node ID")
    if not re.fullmatch(r"[A-Za-z0-9_./+-]+", str(root)):
        raise ValueError(f"ODB path contains unsupported characters: {root}")
    root.mkdir(parents=True, exist_ok=True)
    with open(root / ".prepare.lock", "w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        marker = root / "reference.json"
        if marker.exists():
            record = json.loads(marker.read_text())
            if record["version"] != version or record["node"] != node:
                raise ValueError("reference settings changed; use a new reference directory")
            check_release(version, record.get("api_version", version), record.get("mapper_directory", version))
            if not Path(record["data_dir"]).is_dir():
                raise ValueError("reference marker exists but its data directory is missing")
            print(f"Keeping existing reference snapshot: {marker}")
            return
        env = odb_environment(prefix, mapper_version(version))
        command = command_path(command, env)
        # Check new downloads without adding run-specific dependencies to a frozen snapshot.
        check_runtime(command=command, prefix=prefix, version=version, work_dir=root)
        settings = {"node": node, "version": version, "command": command}
        if local_data is not None:
            pin_local_api(env, root, version)
            local = Path(local_data).resolve()
            if (local.name != mapper_version(version)
                    or not (local / 'og_descriptions_tsv' / f'{node}.tsv').is_file()
                    or not any(p.is_file() for p in local.glob(f'*/Cluster/{node}.og'))):
                raise ValueError(f'expected installed {version} mapper data for node {node} under {local}')
            settings['local_data'] = str(local)
        setup = root / "setup_identity.json"
        if setup.exists() and json.loads(setup.read_text()) != settings:
            raise ValueError("incomplete reference has different settings; use a new reference directory")
        write_json(setup, settings)
        env["ODBMAPPER_WORK_BASE"] = env["ODBMAPPER_WORK"] = str(root / "odbmapper")
        subprocess.run([command, 'SETUP'], env=env, check=True)
        api = subprocess.check_output([command, "CONFIG", "apiver"], env=env, text=True).strip()
        project = Path(subprocess.check_output([command, "CONFIG", "project"], env=env, text=True).strip())
        directory = project.parent.name
        check_release(version, api, directory)
        if project != root / "odbmapper" / directory / "pipeline":
            raise ValueError(f"unexpected Orthologer project directory: {project}")
        # 3.9 uses the resolved database ID, e.g. odb13v0. Freeze it before download.
        if directory != version:
            env["ODBAPI_URL_VERSION"] = directory
            db = project.parent / "data" / directory
            # 3.9.2 sets this for MAP but leaves it empty for DOWNLOAD and DBINFO.
            # Set it in this generated project only, leaving the installation intact.
            conf = project / "orthomapper_conf.sh"
            if conf.is_file():
                lines = [s for s in conf.read_text().splitlines() if not s.startswith("MAP_ORTHODB_DATA=")]
                with atomic_writer(conf) as handle:
                    handle.write("\n".join([*lines, f"MAP_ORTHODB_DATA={db}", ""]))
            if local_data is not None:
                imported = import_data(local, db)
        subprocess.run([command, 'DOWNLOAD', str(node)], env=env, check=True)
        data = project.parent / "data"
        files = sorted(p for p in data.rglob("*") if p.is_file())
        if sum(p.stat().st_size for p in files) < 1024**2:
            raise ValueError(f"downloaded reference looks incomplete: {data}")
        for name, args in [("dbinfo.txt", ["DBINFO"]), ("config.txt", ["CONFIG"])]:
            with atomic_writer(root / name) as handle:
                subprocess.run([command, *args], env=env, stdout=handle, check=True)
        print(f"Recording SHA256 checksums for {len(files)} reference files", flush=True)
        inventory = [{"relative_path": str(p.relative_to(data)), **file_record(p)} for p in files]
        if local_data is not None:
            installed = {str(Path(entry["relative_path"]).relative_to(directory)): entry["sha256"]
                         for entry in inventory if Path(entry["relative_path"]).is_relative_to(directory)}
            if imported != installed:
                raise ValueError('local mapper data differs from the installed snapshot')
        write_json(root / "files.json", inventory)
        write_json(marker, {"created_at": now(), "version": version, "api_version": api, "mapper_directory": directory, "node": node,
                            "local_data": settings.get("local_data"),
                            "data_dir": str(data), "inventory": file_record(root / "files.json"),
                            "software": software_records(command, prefix)})


def prepare(reference_dir, command="ODB-mapper", prefix="", version="v12", node=3193,
            receipt=None, reference_pin=None, local_data=None):
    """Validate the immutable snapshot before pinning it for this build.

    Snakemake owns only the per-run receipt, so reruns cannot remove imported
    reference files before the existing-snapshot check executes.
    """
    root = Path(reference_dir).resolve()
    validate_odb({'version': version})
    if type(node) is not int or node < 1:
        raise ValueError("OrthoDB requires a positive node ID")
    marker = root / 'reference.json'
    if reference_pin:
        pinned = pin_reference(reference_pin, version, node)
        if pinned['reference_sha256']:
            if not marker.is_file():
                raise ValueError('pinned reference is missing; restore the original reference')
            pin_reference(reference_pin, version, node, sha256(marker))
    _initialize(root, command, prefix, version, node, local_data=local_data)
    reference = file_record(marker)
    data = json.loads(marker.read_text())
    inventory = Path(data['inventory']['path'])
    if not inventory.is_file() or sha256(inventory) != data['inventory']['sha256']:
        raise ValueError('reference inventory missing or modified')
    entries = json.loads(inventory.read_text())
    if not entries:
        raise ValueError('reference inventory is empty')
    directory = Path(data['data_dir']).resolve()
    for entry in entries:
        path = (directory / entry['relative_path']).resolve()
        if not path.is_relative_to(directory):
            raise ValueError(f'reference file escapes data directory: {path}')
        if not path.is_file() or path.stat().st_size != entry['bytes']:
            raise ValueError(f'reference file missing or size changed: {path}')
    if sha256(marker) != reference['sha256']:
        raise ValueError('reference marker changed during validation')
    if reference_pin:
        pin_reference(reference_pin, version, node, reference['sha256'])
    result = {'schema_version': 1, 'checked_at': now(), 'version': version, 'node': node,
              'reference': reference, 'inventory': file_record(inventory), 'files_checked': len(entries)}
    if receipt:
        write_json(receipt, result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-dir", required=True)
    parser.add_argument("--command", default="ODB-mapper")
    parser.add_argument("--prefix", default="")
    parser.add_argument("--version", default="v12")
    parser.add_argument("--node", type=int, default=3193)
    parser.add_argument("--local-data", help="Import an installed mapper data directory such as /archive/odb12v2 offline")
    parser.add_argument("--receipt")
    parser.add_argument("--reference-pin")
    prepare(**vars(parser.parse_args()))
