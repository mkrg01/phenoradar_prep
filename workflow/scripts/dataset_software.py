"""Pin the native executables used by sample jobs."""
from pathlib import Path
import shutil
import subprocess

from dataset_assets import record


def validate(config, root=None):
    allowed = {'version', 'executable', 'reads', 'sra_roots', 'max_reads', 'completeness_threshold'}
    if not isinstance(config, dict) or set(config) - allowed:
        raise ValueError("invalid mintx settings")
    if config.get("version") != "0.7.9":
        raise ValueError("mintx.version must be 0.7.9")
    if config.setdefault('reads', 'auto') not in ('auto', 'local', 'remote', 'ena', 'ddbj', 'sra'):
        raise ValueError("invalid mintx.reads source")
    roots = config.setdefault('sra_roots', ['/usr/local/shared_data/sra', '/usr/local/shared_data/dra'])
    if not isinstance(roots, list) or not all(isinstance(r, str) and Path(r).is_absolute() for r in roots):
        raise ValueError("mintx.sra_roots requires a list of absolute directories")
    limit = config.get('max_reads')
    if limit is not None and (type(limit) is not int or limit < 1):
        raise ValueError('mintx.max_reads must be null or a positive integer')
    cutoff = config.setdefault('completeness_threshold', 0.5)
    if type(cutoff) not in (float, int) or not 0 <= cutoff <= 1:
        raise ValueError('mintx.completeness_threshold must be between 0 and 1')
    exe = config.setdefault('executable', 'mintx')
    if not isinstance(exe, str) or not exe or ('/' in exe and not Path(exe).is_absolute()):
        raise ValueError('mintx.executable must be a command name or absolute path')


def resolve(config):
    validate(config)
    tools = {}
    for command, version in [(config['executable'], config['version']), ('cdskit', '0.27.0')]:
        exe = shutil.which(command)
        if not exe:
            raise ValueError(f"missing {command} {version}, see docs/mintx.md")
        result = subprocess.run([exe, '--version'], text=True, capture_output=True, check=True)
        if version not in (result.stdout + ' ' + result.stderr).split():
            raise ValueError(f"expected {command} {version}, got {result.stdout} {result.stderr}")
        tools[command] = record(Path(exe).resolve())
    return dict(config, executable=tools[config['executable']]['path']), list(tools.values()), {
        'engine': 'mintx', 'version': config['version'], 'files': list(tools.values())}


def resolve_cached(config):
    # The submit host may lack tools installed on compute nodes.
    if not shutil.which(config.get('executable', 'mintx')) or not shutil.which('cdskit'):
        return None
    return resolve(config)
