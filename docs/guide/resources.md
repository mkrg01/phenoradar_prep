# Resources and storage

[Documentation](../index.md) · [Cluster setup](../containers.md) · [Retries](troubleshooting.md)

## Resource budgets

Set `execution` in the build or analysis config.

| Setting | Controls |
| --- | --- |
| `scheduler` | `auto` (default), `slurm`, or `age` |
| `partition` | Slurm partition. `null` uses the cluster default |
| `total_limits.jobs` | Running array tasks or queued/running Snakemake workers, excluding the controller |
| `total_limits.cpus`, `total_limits.mem_gb` | Total requested CPUs/memory for one build or analysis, including its controller |
| `per_job_resources.<job>` | Per-job `cpus`, `mem_gb`, and `time` |

A `null` limit adds no cap. Limits apply to requested resources per run.
The default analysis budget is 64 CPUs and 256 GB. Each MinTx sample job
requests 1 CPU and 16 GB for up to 24 hours. The build controller requests
4 CPUs and 64 GB.

```yaml
execution:
  total_limits:
    jobs: 64
    cpus: null
    mem_gb: 512
  per_job_resources:
    sample: {cpus: 8, mem_gb: 128, time: "1-00:00:00"}
    odb_map: {cpus: 16, mem_gb: 128, time: "2-00:00:00"}
```

This example allows up to four simultaneous sample tasks. Queued Snakemake
workers count against the budget, after reserving controller resources.
Array tasks run in batches within scheduler limits. Check `status` for the
sample assigned to each task. A job too large for the budget stops submission.

Memory is in decimal GB. Quote times as `"days-HH:MM:SS"` or `"HH:MM:SS"`.
To change only execution settings for saved runs, pass a full config or a
partial YAML with the relevant `execution` keys.

```bash
./run_build.sh submit --build results/leaf --resources config/build.yaml
./run_analysis.sh submit --analysis results/leaf/downstream/tree --resources config/analysis.yaml
```

## Storage pilot

Measure a representative subset before scaling up. Prepare the
[leaf dataset](../../datasets/angiosperm_leaf/README.md) first.

```bash
./run_build.sh plan --config datasets/angiosperm_leaf/build.yaml --pilot-size 20
./run_build.sh submit --config datasets/angiosperm_leaf/build.yaml --pilot-size 20
./run_build.sh status --build results/PILOT_NAME --storage --expected-samples 8000
```

Use the printed directory name for `PILOT_NAME`. The independent pilot
disables reuse and samples across read volumes, falling back to accession
order. At least ten eligible samples must survive TaxID checks.

After completion, `reports/storage.json` shows retained bytes and inodes,
sampled peaks and a projection (default factor 1.3). Check `jobs/storage/`
for individual attempts. A 20-sample pilot cannot measure the peak of a full
50-sample mapping chunk. Compare similar concurrency and chunk sizes.

## Storage cleanup

The default removes scratch files and compacts successful logs. It preserves
private reads, reusable products and shared references. For debugging, set
[intermediate storage](../reference/configuration.md#intermediate-storage) before submission.

Preview cleanup after an interruption or compaction after a successful build.

```bash
./run_build.sh status --build results/leaf --storage
./run_build.sh cleanup --build results/leaf
./run_analysis.sh cleanup --analysis results/leaf/downstream/tree
./run_build.sh compact --build results/leaf
```

Review the list before adding `--apply`. Cleanup removes temporary files.
Compaction archives verified diagnostics and retires unused private OrthoDB
caches. Active jobs are protected. Retry pending cleanup with the same command.
