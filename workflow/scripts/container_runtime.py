"""Select one host container runtime for preparation and workflow execution."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess


def resolve_runtime():
    configured = os.environ.get('PHENORADAR_CONTAINER_RUNTIME')
    if configured:
        path = Path(configured)
        if (not path.is_absolute() or path.name not in {'apptainer', 'singularity'}
                or not path.is_file() or not os.access(path, os.X_OK)):
            raise ValueError('PHENORADAR_CONTAINER_RUNTIME must name an executable apptainer or singularity '
                             'at an absolute path')
        return str(path)
    runtime = shutil.which('apptainer') or shutil.which('singularity')
    if not runtime:
        raise ValueError('Apptainer or Singularity is unavailable; add it to PATH or set '
                         'PHENORADAR_CONTAINER_RUNTIME to its absolute executable path')
    return runtime


def workflow_path():
    """Use the same installation for Snakemake and GeneGalleon's singularity command."""
    runtime = Path(resolve_runtime()).absolute()
    compatibility = runtime.with_name('singularity')
    if not compatibility.is_file() or not os.access(compatibility, os.X_OK):
        raise ValueError(f'{runtime.parent} must provide an executable singularity compatibility command')
    version = subprocess.check_output([str(runtime), '--version'], text=True).strip()
    if not compatibility.samefile(runtime):
        compatibility_version = subprocess.check_output([str(compatibility), '--version'], text=True).strip()
        if version != compatibility_version:
            raise ValueError('apptainer and singularity must refer to the same runtime installation')
    return os.pathsep.join([str(runtime.parent), os.environ.get('PATH', os.defpath)])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--path', action='store_true', help='Print PATH for the selected installation')
    args = parser.parse_args()
    try:
        path = workflow_path()
        print(path if args.path else resolve_runtime())
    except (ValueError, OSError, subprocess.SubprocessError) as error:
        parser.exit(2, f'{error}\n')
