# Installation

[Documentation](index.md) · [Cluster examples](containers.md)

Use a [release](https://github.com/mkrg01/phenoradar_prep/releases) with a matching
workflow image. Unpack the source on a shared filesystem visible to all workers.
Run commands from the repository root. Avoid spaces and shell metacharacters in paths.

You need Linux x86-64, Bash, Conda, Cargo, Slurm or AGE, and Apptainer or
Singularity. Workers need network access for uncached software, reads and
[reference data](reference/databases.md).

## Host environment

```bash
conda env create -n phenoradar_prep -f environment.yaml
conda activate phenoradar_prep
cargo install --locked --git https://github.com/kfuku52/mintx --rev 1ae57ab9395ef5bd4fed8137880e4bac7a6bd5d7 --root "$CONDA_PREFIX" mintx
./run_build.sh fetch-software --config config/build.yaml
```

Activate this environment before each submission. The check verifies MinTx and
cdskit. If MinTx cannot load NCBI VDB, set `MINTX_VDB_LIBRARY` to the absolute
path of `libncbi-vdb.so`. For optional [metadata selection](../datasets/README.md)
use the [metadata environment](../datasets/environment.yaml).

## Workflow image

Snakemake needs the `singularity` command, including when using Apptainer.
On a compute node with at least 20 GB allocated, fetch and cache the image once.

```bash
python workflow/scripts/container_runtime.py
./run_pipeline.sh --prepare-container --cores 1 --resources mem_gb=16
```

For a runtime outside `PATH`, set `PHENORADAR_CONTAINER_RUNTIME` to its absolute
executable path. See [NIG and HGC](containers.md) for scheduler commands.

Continue to the [AMALGKIT quick start](quickstart.md).
