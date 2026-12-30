# Installation and execution

[Documentation](index.md) · [Build and analysis guide](datasets.md)

## Installation and normal execution

Use Linux x86-64/Bash with Conda, Slurm or AGE, and Apptainer/Singularity. Compute nodes
need `snakemake` and `singularity` on `PATH`; Apptainer must provide its
`singularity` compatibility command.

From the repository root, create the host environment once and activate it in
each session:

```bash
conda env create -n phenoradar_prep -f environment.yaml
conda activate phenoradar_prep
```

[Install MinTx](mintx.md) in this environment. For optional metadata
selection, install AMALGKIT using `python -m pip install "amalgkit @ https://codeload.github.com/kfuku52/amalgkit/tar.gz/ccd5e050e1a2d1ea10593fc34f90f9fe3c23431b"`.
A separate [metadata environment](../datasets/environment.yaml) is also available.

Mapping and analysis require a matching workflow image. For an unpublished
development checkout, build the image on a Linux x86-64 machine with Docker
and Apptainer, then put the SIF on shared storage.

```bash
python workflow/scripts/generate_container.py
docker build -t phenoradar-prep:dev .
apptainer build phenoradar-dev.sif docker-daemon://phenoradar-prep:dev
export PHENORADAR_DEV_SIF="$PWD/phenoradar-dev.sif"
```

Use the same environment and SIF for every submission. Rebuild after modifying
a workflow environment. For a published release, leave `PHENORADAR_DEV_SIF`
unset. This command checks a local image or fetches the matching release.

```bash
./run_pipeline.sh --prepare-container --cores 1 --resources mem_gb=16
```

The first OCI-to-SIF conversion needs more memory than running an existing
image. Allocate at least 20 GB in Slurm to leave room for the launcher's 4 GB
overhead reservation. Compression uses at most the requested CPUs and one
quarter of the memory budget (capped at 4 GiB); temporary files stay on the
image-cache filesystem unless a task scratch directory, `APPTAINER_TMPDIR`,
`SINGULARITY_TMPDIR`, or `TMPDIR` is available. Failed conversions cannot publish
a partial image. Apptainer installations with `build --mksquashfs-args` support
use that option for OCI conversion, including setuid installations. Older
runtimes use an invocation-local config for unprivileged installations, or
require sufficiently strict administrator `mksquashfs procs` and
`mksquashfs mem` limits for setuid installations. System settings are never edited.

If the runtime is installed outside PATH, set `PHENORADAR_CONTAINER_RUNTIME`
to its absolute executable path. The launchers use that installation's
`singularity` compatibility command for Snakemake. The build
and analysis submit launchers check runtime availability before submitting.
For example, on NIG with the installed Apptainer 1.4.5 (adjust the path for
your system):

```bash
export PHENORADAR_CONTAINER_RUNTIME=/opt/pkg/apptainer/1.4.5/bin/apptainer
python workflow/scripts/container_runtime.py
sbatch --export=ALL --partition=epyc,rome,medium --cpus-per-task=4 --mem=24G \
  --time=01:00:00 run_pipeline.sh --prepare-container \
  --set-threads prepare_container=4 --set-resources prepare_container:mem_mb=16000
```

### User-installed Apptainer on HGC and other clusters

The HGC system installation of Apptainer 1.2.4 has no job-specific compression
limits for OCI-to-SIF conversion. If the compute nodes allow unprivileged user
namespaces (`unshare -Ur true`), install a newer runtime in your shared home
from a compute node with network access. The following example uses the official
[relocatable Apptainer 1.4.5 installer](https://apptainer.org/docs/admin/1.4/installation.html#install-unprivileged-from-pre-built-binaries)
and requires `curl`, `rpm2cpio` and `cpio`:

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

From the repository root in the active host environment, select the installed
runtime. On HGC, submit image preparation through AGE:

```bash
export PHENORADAR_CONTAINER_RUNTIME="$HOME/.local/apptainer-1.4.5/bin/apptainer"
python workflow/scripts/container_runtime.py
qsub -cwd -V -S /bin/bash -pe def_slot 4 -l s_vmem=8G,mem_req=8G,h_rt=10800 \
  run_pipeline.sh --prepare-container --set-threads prepare_container=4 \
  --set-resources prepare_container:mem_mb=16000
```

Continue with [building a database and running analyses](datasets.md). For a saved
run, use its original release and [resume from the saved path](datasets.md#failure-and-recovery-behavior).

The same launchers and configs work with both schedulers. `execution.scheduler:
auto` first checks the current allocation, then the available client commands
(`sbatch/squeue/sacct` or `qsub/qstat/qacct`). `run_pipeline.sh` also detects the
scheduler; explicit `--cores` runs locally. Inside an allocation it uses that
allocation unless called with `--cluster` by a build/analysis controller.

AGE discovers a single-node parallel environment and memory resource through
`qconf`. If detection is ambiguous, set `execution.scheduler: slurm` or `age`
(or `PHENORADAR_SCHEDULER`). Site resource overrides belong in the same config:

```yaml
execution:
  scheduler: auto
  age:
    parallel_environment: def_slot
    memory_resource: s_vmem
```

Those AGE overrides are normally unnecessary on HGC. Optional `age.queue` and
`age.extra_resources` select site resources. Job memory is a **total** request;
AGE converts it to per-slot memory. All slots must be on one node. AGE worker
completion requires `qacct`; disappearance from `qstat` does not imply success.
An ambiguous submission is recorded and blocks retry until reconciled, under
`jobs/` for controllers/arrays or `.snakemake/cluster_submissions/` for workers.

Slurm workers use greedy scheduling. A serialized `sbatch` gate limits actual
submissions to one per two seconds; the controller disables Snakemake's duplicate
rate-limit timers. Completion checks use `sacct`, so Slurm accounting must be
available and retain finished jobs. Temporary explicit rejections are retried up to three times. After an
ambiguous timeout, the launcher looks for its unique submission token in Slurm
before proceeding. If acceptance cannot be established, it stops and keeps the
receipt in `.snakemake/slurm_submissions/`; reconcile that receipt before retrying.

## Targets

To run a branch in an existing analysis:

```bash
./run_analysis.sh submit --analysis results/leaf/downstream/carnivory --target phylogeny
```

Targets include missing prerequisites within the analysis. They use the saved
settings and never rebuild upstream sample products.

`submit` inspects pending work before queuing the controller. If the inspection
exceeds the default 300 seconds, allow more time with `--inspection-timeout 900`.
The option also works with `--dry-run`.

| Target | Work requested |
| --- | --- |
| `all` (default) | Merge OG/per-sequence expression, run enabled branches, validate native outputs, and record completion |
| `alignments` | [All-copy OG alignments](alignments.md) and per-sequence TPM |
| `kegg` | [KO annotation and expression](kegg.md) |
| `phylogeny_prepare` | BUSCO input audit, outgroup, and marker plan |
| `phylogeny` | Infer trees selected by `phylogeny.trees` |
| `phylogeny_calibrations` | Trees and [AngioCal or TimeTree calibrations](dating.md), without dating |
| `timetree` | [treePL dating](dating.md) |
| `taxonomy_check` | [Tree-based taxonomy QC](taxonomy_check.md) |
| `contrast_pairs` | [Trait pairs](contrast_pairs.md) on selected trees |

Dating, taxonomy checks, and contrast pairs require their enabled flag even
when targeted explicitly. `alignments` and `kegg` work without enabling their
inclusion in `all`. See [build execution](datasets.md#build-a-reusable-database)
for the complete per-sample native workflow and database publication.

## Resource budgets

Edit `execution` in the relevant build or analysis config:

| Setting | Controls |
| --- | --- |
| `scheduler` | `auto` (default), `slurm`, or `age` |
| `partition` | Slurm partition; `null` uses the cluster default |
| `total_limits.jobs` | Running array tasks or queued/running Snakemake workers; excludes the controller |
| `total_limits.cpus`, `total_limits.mem_gb` | Total requested CPUs/memory for one build or analysis, including its controller |
| `per_job_resources.<job>` | Per-job `cpus`, `mem_gb`, and `time` |

A `null` total limit adds no workflow cap. Limits apply independently to each
run and measure requested allocations, not actual usage. Cluster limits still
apply.

The build configs, including angiosperm, default to `total_limits.jobs: null`.
Analyses use finite CPU/memory budgets (64 CPUs/256 GB by default), so worker
concurrency follows each job's allocation. Prepared analyses
keep their saved settings; use resource overrides to change a later submission.

```yaml
execution:
  total_limits:
    jobs: 64
    cpus: null
    mem_gb: 512
  per_job_resources:
    sample: {cpus: 8, mem_gb: 128, time: "16-00:00:00"}
    odb_map: {cpus: 16, mem_gb: 128, time: "2-00:00:00"}
```

Here the memory budget allows at most four sample tasks at once. For Snakemake
workers, the controller's allocation is subtracted first; queued workers also
occupy budget. A job that cannot fit fails with an error rather than receiving
fewer resources.

`per_job_resources.sample` sizes the entire MinTx assembly, quantification and marker assessment job.
The supplied config requests 1 CPU, 16 GB, and 16 days per sample; the allocation
remains reserved throughout processing.

Samples run as array tasks, split into sequential batches to fit the scheduler's
array limits and the workflow budget. Preparation reads these limits through
`scontrol show config` (Slurm) or `qconf -sconf` (AGE) before
submitting arrays. Task numbers are local to each batch; use `status` to identify
the corresponding samples, including retries. Failed samples do not block other
samples; database publication waits for all of them to succeed.

`per_job_resources.controller` sizes preparation and the controllers
that manage mapping and analysis jobs. The default build controller requests
four CPUs and 64 GB. Checksum verification uses up to four threads, limited to allocated
CPUs. Local rules also share this CPU limit. Inside Slurm or AGE allocations,
`run_pipeline.sh` caps `--local-cores` at the allocated CPU count; worker job
requests and concurrency remain controlled by their own resources and limits.

Each `translate_cds` job requests one CPU and 16 GB, including jobs that
retrieve a cached translation. Use `per_job_resources.translate_cds` to override it.

OG expression aggregation processes up to 50 runs per job. Set
`per_job_resources.aggregate_tpm` for each batch (default: one CPU and 2 GB).
Logs are named `orthogroups/expression/batch_*.log`; retries reuse completed runs.

`merge_tpm` combines the run tables in one job and reads each table once. It
retains compact expression columns and writes wide tables one run at a time.
The default request is one CPU and 32 GB; use `per_job_resources.merge_tpm` to
override it.

Resource overrides take precedence over rule defaults. Enable optional
branches in the analysis settings.

Memory uses positive integer GB (`mem_gb: 128` becomes `128000` MB). Both backends
accept the same quoted
walltimes, such as `"1-00:00:00"` for one day or `"02:00:00"` for two hours.
Time limits apply to each job, including the controller.

To change resources for an existing run:

```bash
./run_build.sh submit --build results/leaf --resources config/build.yaml
./run_analysis.sh submit --analysis results/leaf/downstream/carnivory --resources config/analysis.yaml
```

Only the supplied `execution` settings change; scientific settings stay frozen.
Partial resource files may contain just the changed limits or job entries.

MinTx uses the CPU allocation of the sample job.

Captus taxonomy screening requires a temporary directory whose resolved path
contains no `__`, including parent directories. Generated task names use UUIDs
to avoid this delimiter; use `storage.temporary_directory` to select a compatible
parent if needed.

## Re-running and recovery

Use the run's `status` command, `squeue`/`qstat`, and `jobs/logs/` to inspect progress.
See [failure recovery](datasets.md#failure-and-recovery-behavior) for retry commands
and [database reuse](datasets.md#reusing-completed-databases) for new builds.

AGE workers submitted by Snakemake retain stdout and stderr in
`jobs/logs/age-workers-<controller-id>.tar.gz`, with entries grouped by worker job
ID and a `job.json` recording its rule and accounting outcome. Completed workers,
including failed workers, are archived after `qacct` confirms their termination.
Each verified append retires its individual log files. One archive, one small
recovery journal and one lock remain per controller; running or unconfirmed jobs
keep their individual logs outside Snakemake's temporary directory.

Normal controller exit finalizes the archive on success or failure. After a hard
kill, the next run collects confirmed workers and recovers interrupted appends.
To recover logs without restarting computation, run from the repository root:

```bash
python workflow/scripts/age_logs.py recover --usage results/leaf/jobs/storage --state .snakemake/cluster_submissions
tar -tzf results/leaf/jobs/logs/age-workers-<controller-id>.tar.gz
```

Replace `results/leaf` with the build or analysis directory. Low-level runs use
`.snakemake/storage` and `.snakemake/logs` instead. Archival errors retain raw logs
and print a diagnostic; they do not change the worker's accounting result.

### Taxonomic review before functional analysis

Use `./run_analysis.sh submit --analysis PATH --target review` to prepare expression,
proteins, orthogroup mappings and the configured BUSCO phylogenies, dating and
[tree QC](taxonomy_check.md). With the default all-sample check, family-level
candidates are pruned before expression and dating. Review omits all-OG
alignment, KEGG, and MapMan annotation.

For additional exclusions, export the retained cohort using `filter_species`
(see [species filtering](species_filter.md)). When filtering an analysis that
already has OG alignments or KEGG results, the direct export command accepts
`--defer-derived` to omit these products. With no exclusions, use the original
analysis directory as the final cohort. Complete the contrast and metadata
steps as usual.

Run the functional workflow on the selected cohort:

```bash
./run_pipeline.sh --final-cohort --cores 32 --resources mem_gb=128 \
  --configfile PATH/pipeline.yaml \
  --config cohort=PATH/filtered source_analysis=PATH mapman_enabled=true \
  -- all
```

For an unfiltered cohort, set `cohort=PATH` and omit `source_analysis`. The
original analysis supplies the per-run OG expression tables; the cohort's own
sample manifest, mapping and proteins determine alignment occupancy, alignment
sequences, and representative selection. KEGG and Mercator share the newly
selected representatives. The `alignment.enabled` and `kegg.enabled` settings
control the corresponding branches; `mapman_enabled=true` requests Mercator.
Set `alignment.trimal_mode: none` to retain untrimmed OG alignments. Use a clean
functional output directory for the first execution on a cohort, and resume
with the same paths and settings if interrupted. The `all` target records the
resulting products and updates the filtered manifest. The existing whole-analysis
`all` target remains available for analyses without a separate review stage.
