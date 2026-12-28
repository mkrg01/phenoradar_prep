"""ODB subprocess and reference helpers shared by setup and mapping."""
import os
import shutil
from pathlib import Path

from common import file_record, write_json
from odb_settings import mapper_version


def odb_environment(prefix, version):
    env = os.environ.copy()
    # ODB exports API/work variables. Do not inherit another project's settings.
    for key in list(env):
        if key.startswith("ODBAPI_") or key in {
                "ODBMAPPER_WORK", "ODBMAPPER_WORK_BASE", "MAP_ORTHODB_DATA", "MAP_ORTHODB_DATA_BASE", "DBI_DOWNLOAD"}:
            env.pop(key)
    env["ODBAPI_URL_VERSION"] = version
    if prefix:
        prefix = str(Path(prefix).resolve())
        if not Path(prefix, "bin").is_dir():
            raise ValueError(f"ODB environment not found: {prefix}")
        env["PATH"] = str(Path(prefix, "bin")) + os.pathsep + env["PATH"]
        env["CONDA_PREFIX"] = prefix
    return env


def pin_local_api(env, work, release):
    """Orthologer 3.9 re-resolves v12-2 inside child processes, even offline."""
    env['ODBAPI_URL_VERSION'] = mapper_version(release)
    if '.' not in release:
        raise ValueError('offline mapping requires an exact release such as v12.2')
    base = Path(work).resolve() / 'api'
    write_json(base / release.replace('.', '-') / 'orthodb_release_id', release)
    env['ODBAPI_URL_BASE'] = base.as_uri()


def command_path(command, env):
    path = shutil.which(command, path=env["PATH"])
    if path is None:
        raise ValueError(f"ODB executable not found: {command}")
    return str(Path(path).absolute())


def software_records(command, prefix):
    records = [file_record(command)]
    if not prefix and (Path(command).parent.parent / "conda-meta").is_dir():
        prefix = str(Path(command).parent.parent)
    if prefix:
        # Package records pin every installed dependency; hash actual Orthologer
        # scripts too, including local modifications to the installed package.
        paths = list(Path(prefix, "conda-meta").glob("*.json"))
        root = Path(prefix, "orthologer")
        for directory in ["bin", "etc"]:
            paths.extend(p for p in (root / directory).rglob("*") if p.is_file())
        records.extend(file_record(p) for p in sorted(set(paths)))
        repair = Path(prefix, "share/phenoradar/odb-runtime.json")
        if repair.is_file():
            records.append(file_record(repair))
    return records
