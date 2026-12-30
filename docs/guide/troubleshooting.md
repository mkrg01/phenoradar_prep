# Diagnose and resume a run

[Documentation](../index.md) · [Resource limits](resources.md)

## Check progress

```bash
./run_build.sh status --build results/leaf
./run_analysis.sh status --analysis results/leaf/downstream/tree
```

Check `jobs/logs/` and the scheduler. Add `--verify` to check completed
files, including large products. If analysis inspection times out, add
`--inspection-timeout 900` to `submit`.

| Symptom | What to check |
| --- | --- |
| Plan reports conflicts | Inspect `needs_attention.tsv` and [pin a compatible source](reuse.md). |
| No samples reach mapping | Check TaxIDs and [marker completeness](../methods/sample_processing.md). An all-fail build keeps its sample checkpoints. |
| Captus rejects a path | Choose a `storage.temporary_directory` with no `__` anywhere in its resolved path. |
| AGE task disappears | Wait for `qacct`. For exit 152 compare `maxvmem` to `s_vmem` × slots and check CPU soft limits. |
| Submission status uncertain | Reconcile scheduler records with `jobs/`, `.snakemake/cluster_submissions/` or `.snakemake/slurm_submissions/` before retrying. |

## Resume

Resume from the saved path with the original code and image after jobs stop. The workflow skips verified
products and blocks duplicate submissions for active or unresolved jobs.

```bash
./run_build.sh submit --build results/leaf
./run_analysis.sh submit --analysis results/leaf/downstream/tree
```

If per-run TPM publication runs out of memory, increase the controller
allocation with [a resource override](resources.md#resource-budgets).
For a stale lock, verify that **no workflow is using the checkout** before
unlocking the affected run.

```bash
snakemake --snakefile workflow/Snakefile --configfile results/leaf/pipeline.yaml \
  --cores 1 --unlock -- database
```

Changing scientific settings requires a [new run](reuse.md). A build waits
for all included samples. For curated datasets you can
[exclude failed accessions](../../datasets/README.md#abandoning-incomplete-samples)
from subsequent builds.

## Recover AGE logs

After accounting confirms completion, worker logs and `job.json` are archived
under `jobs/logs/age-workers-<controller-id>.tar.gz`. A restart collects
unarchived logs. To recover them separately, run

```bash
python workflow/scripts/age_logs.py recover --usage results/leaf/jobs/storage --state .snakemake/cluster_submissions
```
