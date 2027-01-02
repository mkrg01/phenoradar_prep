# Angiosperm leaf

One representative leaf Illumina RNA-seq run per original NCBI taxid.
[Build settings](build.yaml) define the search and MinTx completeness threshold, pin the
software, and enable `reuse_from: auto`.
See the [shared selection policy](../README.md#selection-policy).

Uses the AMALGKIT `plantae` [curation rules](select_rules.tsv), restricted to
`leaf` before exclusion and control filtering.
The [exclusion list](excluded_accessions.tsv) starts empty. Record accepted
and excluded runs after reviewing each build.

## Setup

Complete [installation](../../docs/running.md)
and run from the repository root:

```bash
conda activate phenoradar_prep
./run_build.sh fetch-software --config datasets/angiosperm_leaf/build.yaml
```

Install AMALGKIT for metadata work. A standalone
[environment](../environment.yaml) is available.

## Updating metadata

Edit curation rules and exclusions as needed, then submit an update:

```bash
sbatch run_metadata.sh update
```

The job [prepares taxonomy](../README.md#taxonomy-before-sra-retrieval),
retrieves NCBI metadata, curates it, and publishes representative
metadata. It prints a UTC timestamped work path under
`work/datasets/angiosperm_leaf/`. To review first, add `--dry-run`, then use the
printed `accept` command after inspection.

To select replacements after recording low completeness or changing exclusions:

```bash
sbatch run_metadata.sh update \
  --metadata work/datasets/angiosperm_leaf/20261002T000000Z/curate/metadata/metadata.tsv
```

This reuses the curated table from the original job. An updated TaxID for an
accepted run still requires SRA and BioSample confirmation. For curation rule changes or processing retries, see
[restart options](../README.md#choosing-where-to-restart).

## Building the database

After the metadata job finishes, submit a new build:

```bash
./run_build.sh plan --config datasets/angiosperm_leaf/build.yaml
./run_build.sh submit --config datasets/angiosperm_leaf/build.yaml
```

The same commands detect Slurm or AGE automatically. For an independent
capacity trial of at least 10 samples, add `--pilot-size 20` to `plan` and `submit`, then
follow the [storage measurement instructions](../../docs/guide/resources.md#storage-pilot).
The shared build config adds no worker-count cap, storage reservation, or
byte/inode ceiling. The scheduler controls allocations; storage usage is measured
and temporary files are cleaned normally. See [storage settings](../../docs/reference/configuration.md#intermediate-storage)
to choose scratch or change a saved build's operational policy.

Builds use `results/angiosperm_leaf_<UTC timestamp>/` and reuse compatible stages
automatically. The command prints the exact path; `--name` sets a name manually.
Current products are in `results/angiosperm_leaf_latest/database/`. Use an exact
build path to pin an analysis. See [versioning and provenance](../../docs/guide/building.md#saved-settings-and-previews).

## Recording QC and retrying

Record results using the build name printed by `submit`:

```bash
./run_metadata.sh record --build results/{build_name}
```

`record` adopts completed runs that pass the completeness threshold and excludes new runs below the
threshold. Incomplete runs remain eligible for retry:

```bash
./run_build.sh submit --build results/{build_name}
```

Add `--resources retry.yaml` to change the allocation; completed stages are reused.
After deciding to stop retrying, exclude remaining inactive incomplete samples
and remove their downloaded reads and temporary work:

```bash
./run_metadata.sh record --build results/{build_name} --exclude-failed
```

Add `--dry-run` to either `record` command for an optional preview. Products and
logs are kept; active or unresolved samples stay on hold. Then update metadata
and prepare a new build to select replacements and reuse completed work.
For specific accessions or an editable plan, see
[recording results](../README.md#recording-results).
