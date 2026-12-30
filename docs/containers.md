# Cluster setup

[Installation](running.md) · [Resource budgets](guide/resources.md)

`execution.scheduler: auto` checks the current allocation and then the scheduler
clients. Set it to `slurm` or `age` if both are available. Use a shared host
environment and image cache for every submission.

## Slurm on NIG

Adjust the runtime path and partitions to your allocation.

```bash
export PHENORADAR_CONTAINER_RUNTIME=/opt/pkg/apptainer/1.4.5/bin/apptainer
python workflow/scripts/container_runtime.py
sbatch --export=ALL --partition=epyc,rome,medium --cpus-per-task=4 --mem=24G \
  --time=01:00:00 run_pipeline.sh --prepare-container \
  --set-threads prepare_container=4 --set-resources prepare_container:mem_mb=16000
```

Slurm needs accounting via `sacct`. For direct read access on NIG, include the
experiment accession in your [metadata](mintx.md#read-sources).

## AGE on HGC

AGE uses `qconf` to detect a single-node parallel environment and per-slot
memory resource. To override them, set these values in your config.

```yaml
execution:
  scheduler: auto
  age:
    parallel_environment: def_slot
    memory_resource: s_vmem
```

Specify total memory per job. The workflow converts it to a per-slot request.
Keep all slots on one node and enable `qacct` for completion checks.

If an older system runtime cannot limit compression threads or memory, use a
[relocatable Apptainer](https://apptainer.org/docs/admin/1.4/installation.html#install-unprivileged-from-pre-built-binaries)
on a shared path. Check that `unshare -Ur true` succeeds on a worker.
The example installer requires `curl`, `rpm2cpio` and `cpio`.

```bash
runtime_dir="$HOME/.local/apptainer-1.4.5"
installer_dir=$(mktemp -d)
curl -fsSL --retry 3 https://raw.githubusercontent.com/apptainer/apptainer/v1.4.5/tools/install-unprivileged.sh \
  -o "$installer_dir/install-unprivileged.sh"
curl -fsSL --retry 3 https://github.com/apptainer/apptainer/releases/download/v1.4.5/apptainer-1.4.5-1.x86_64.rpm \
  -o "$installer_dir/apptainer-1.4.5-1.x86_64.rpm"
bash "$installer_dir/install-unprivileged.sh" -e \
  -v "$installer_dir/apptainer-1.4.5-1.x86_64.rpm" "$runtime_dir"
```

Select the runtime and submit image preparation through AGE.

```bash
export PHENORADAR_CONTAINER_RUNTIME="$HOME/.local/apptainer-1.4.5/bin/apptainer"
python workflow/scripts/container_runtime.py
qsub -cwd -V -S /bin/bash -pe def_slot 4 -l s_vmem=8G,mem_req=8G,h_rt=10800 \
  run_pipeline.sh --prepare-container --set-threads prepare_container=4 \
  --set-resources prepare_container:mem_mb=16000
```

See [troubleshooting](guide/troubleshooting.md) for accounting delays and retries.
