# Build a database and run analyses

[Documentation](index.md) · [Configuration](configuration.md)

[Build](#build-a-reusable-database) · [Analyze](#run-an-analysis) ·
[Reuse](#reusing-completed-databases) · [Reprocess samples](#reprocess-selected-samples) ·
[Update OrthoDB](#update-orthodb-for-all-samples)

A **build** produces a reusable sample database: assembly, marker assessment, quantification,
OrthoDB mapping, and OG expression. An **analysis** uses that database with its
own sample selection, traits, and optional analyses.

## Build a reusable database

Complete [installation](running.md#installation-and-normal-execution), prepare
[metadata](inputs.md), and edit [config/build.yaml](../config/build.yaml).
Set `reuse_from: null` for your first build, or [reuse existing results](#reusing-completed-databases).

Use the build directory name printed by `submit` for `{build_name}` below.

```bash
./run_build.sh plan
./run_build.sh submit
./run_build.sh status --build results/{build_name}
```

`submit` saves inputs and settings, verifies reusable products, then
submits the required jobs through Slurm or AGE. Add `--prepare-locally` to
import already verified inputs on the submit host.

Builds first check every candidate TaxID against one frozen taxonomy snapshot,
including builds that reuse all sample products. `taxonomy.missing_taxid: exclude`
omits unresolved IDs before import or sample dispatch; merged IDs remain included
with their original identity. Use `error` to stop instead, or `null` to disable
this check. `taxonomy.database` can select an existing SQLite snapshot.

Review `taxonomy_selection.tsv` and `taxonomy_excluded_runs.tsv` in the build.
`taxonomy_selection.json` pins the decisions and reference checksum for resumes;
mapping uses that same snapshot. Source metadata and manual exclusions are unchanged.
Published `excluded_runs.tsv` reflects the final decisions; taxonomy records are
copied into `provenance/`.
An unreadable reference or an empty selected set stops the build. Plans show cached
decisions, or report taxonomy eligibility as pending without downloading a reference.

The completed database is `results/{build_name}/database/`. See
`qc/completeness.tsv` for the result of the pre-mapping screen.

### Sample processing

[MinTx](mintx.md) assembles each run separately, selects representatives
and estimates group TPM. cdskit extracts and pads the longest ORFs. MinTx
estimates completeness on that CDS set. Only samples meeting the configured
threshold proceed to translation and orthogroup mapping.

The [Kew/OrthoDB screen](taxonomy_screening.md) is a
separate step after sample processing. Reused samples keep their recorded
generating conditions; see the [sample processing table](#sample-processing-table).

## Plans and progress

Build `plan` shows sample and mapping reuse and saves `reports/plan/plan.tsv`.
It checks compatibility and checksums, reusing checks only for unchanged files.
`status` shows progress and log paths for failed jobs;
`status --verify` also checks product integrity.

| Option | Result |
| --- | --- |
| `plan --outdir DIR` | Save `plan.tsv` and `needs_attention.tsv` in `DIR` |
| `plan --split` | Also group reports by reuse, pending, conflict, and exclusion |
| `status --outdir DIR` | Save `status.tsv` and `failed.tsv` in `DIR` |
| `status --json` | Print the detailed report as JSON |

## Run an analysis

Edit [config/analysis.yaml](../config/analysis.yaml) to choose samples, the trait
column, and optional analyses. For OG expression only, set `alignment.enabled`
and `kegg.enabled` to `false`, use `phylogeny.trees: []`, and disable its
dating, taxonomy check, and contrast pair flags. Set `inputs.species_trait: null`
if traits are unused.
Replace `{analysis_name}` with a name for your analysis.

```bash
./run_analysis.sh plan --build results/{build_name}
./run_analysis.sh submit --build results/{build_name} --name {analysis_name}
./run_analysis.sh status --analysis results/{build_name}/downstream/{analysis_name}
```

Analysis `plan` verifies database products and prints a summary. It saves
`plan.tsv` (all samples) and `excluded.tsv` in `reports/analysis/plan/`.
Use `--outdir DIR` to change the directory, relative to the repository root.
Reports are overwritten on each run; `--json` prints detailed JSON instead of
the summary while still saving TSVs. Selected counts precede tree-specific
trait filtering and representative selection.

Use `status` to check the controller, workers, and logs. Use `status --verify`
to check frozen inputs and completed outputs, including large files. Use
`submit --analysis PATH --dry-run` to preview pending work from a saved analysis.
A run is complete after output validation and publication of `completed.json`.

Analyses inherit the database's BUSCO lineage, genetic code, and OrthoDB reference.
The default target `all` runs enabled analyses and validates native outputs.
[Use those outputs directly in PhenoRadar](phenoradar_inputs.md).
Several analyses can share one database;
use an [analysis target](running.md#targets) to run a single branch.

## Saved settings and previews

Inputs and settings are saved at first submission. Config edits do not change
a saved run: resume with `--build` or `--analysis`, or create a new run for
changed software or scientific settings. Use
[resource overrides](running.md#resource-budgets) for job resources.

| Naming or preview option | Behavior |
| --- | --- |
| Default naming | New builds append a UTC timestamp; resume using the printed path |
| `--name NAME` | Use an exact name |
| `name_mode: fixed` | Repeated `submit` resumes the configured build |
| Build `--dry-run` | Save the build and preview jobs without submitting |
| Analysis `--dry-run` | Preview without saving or changing the analysis |

## Failure and recovery behavior

Check the run's `status` and `jobs/logs/`, then retry with its saved path:

```bash
./run_build.sh submit --build results/{build_name}
./run_analysis.sh submit --analysis results/{build_name}/downstream/{analysis_name}
```

Completed samples are skipped; incomplete samples resume from verified
checkpoints. Active or unresolved scheduler jobs block duplicate submissions.

For failures during per-run TPM publication, check the controller allocation
because this step runs locally on the controller. On AGE, compare `maxvmem`
from `qacct -j JOB_ID` with the requested `s_vmem` multiplied by the number of
slots. Exceeding that soft memory limit can produce `SIGXCPU` (exit status 152).
CPU soft limits can also produce this signal. See
[Grid Engine resource limits](https://manpages.debian.org/unstable/gridengine-common/sge_queue_conf.5.en.html).

To increase controller memory, save an execution override as `retry.yaml`:

```yaml
execution:
  per_job_resources:
    controller:
      mem_gb: 128
```

Run `./run_build.sh submit --build results/BUILD --resources retry.yaml` to
resume the saved build. If a terminated controller leaves a stale Snakemake
lock, confirm that no workflow is using the checkout before unlocking it.

```bash
snakemake --snakefile workflow/Snakefile --configfile results/BUILD/pipeline.yaml \
  --cores 1 --unlock -- database
```

Missing or modified sample products are rebuilt when reads are available.
Conflicting metadata, settings, or shared manifests stop the build; check
`needs_attention.tsv` or `status`. For a damaged reference pinned by `reference_id`,
create a new build without that pin. Publication requires every included sample
to succeed; other samples can continue after one fails.

For interrupted jobs, see [storage cleanup](outputs.md#storage-cleanup).
To abandon incomplete samples in a curated dataset, use
[`record --exclude-failed`](../datasets/README.md#abandoning-incomplete-samples).

## Manually excluding unusable accessions

Edit [config/excluded_accessions.tsv](../config/excluded_accessions.tsv):

```tsv
accession	reason
SRR123456	download_failed_repeatedly
LOCAL_BAD1	unusable_reads
```

`accession` matches the metadata `run` exactly; `reason` is optional. Set
`excluded_accessions` to this file, or `null` to disable exclusions. Exclusions
apply before computation and reuse. After edits, create a new build; review its
excluded samples in `excluded_runs.tsv`.

## Updating samples

Edit metadata and submit a new build with `reuse_from` pointing to previous
results. Added samples run missing work; removed samples are omitted. Changing
a run creates a new sample. Previous builds remain available.

For a pilot, add `--species-list pilot.txt` with one species or sample ID per line.
Resume with the same `--build` path and without the list to finish all samples.
Use `--until quant` to finish sample processing without publishing a database.

## Reusing completed databases

Set `reuse_from` in [config/build.yaml](../config/build.yaml):

| Value | Reusable results |
| --- | --- |
| `results/previous_build/database` | Sample processing, translated proteins, mapping, and OG expression |
| `results/previous_build/build.json` | Registered sample processing checkpoints |
| `auto` | Compatible databases and checkpoints under `results/` |
| `null` | Process all samples from scratch |

A list of paths is also accepted. Reuse requires matching sample identities and
scientific settings. Assembly, marker assessment, and quantification form one sample unit:

| Sample state | Behavior in a new build |
| --- | --- |
| Complete | Reuse matching MinTx products and keep the original version |
| Incomplete, same software | Resume verified checkpoints |
| Incomplete, updated software | Restart from assembly |

Completed samples and checkpoints are matched by run accession, scientific
name, TaxID, and sample IDs. A run selected under an updated name or TaxID
starts from assembly unless a compatible result already exists for that
identity. See the [metadata selection policy](../datasets/README.md#selection-policy).

Keep sources available until preparation finishes importing products; the new
build then uses its own cache. Complete products can be reused without FASTQs.
Published products may share hard links: **do not edit them in place**.

### Reprocess selected samples

For a fix affecting existing results, list exact sample IDs or run accessions:

```yaml
reuse_from: results/previous_build/database
rebuild_samples: [SRR123456, Species_name_SRR789012]
```

Submit a new build. Selected samples restart from assembly; other compatible
samples are reused. Unknown IDs are rejected. Remove any explicit metadata
`reference_id` for a sample being rebuilt.

For subsequent builds, clear `rebuild_samples` and point `reuse_from` to the fixed
database. `auto` stops on conflicting products from different builds.

### Update OrthoDB for all samples

Set `odb.version` in the build config, then submit a **new build**. Each sample's
recorded OrthoDB version is checked automatically:

| Existing result | Action |
| --- | --- |
| Same release and clade | Reuse mapping and OG expression |
| Different release or clade | Redo mapping and OG expression |
| No mapping yet | Run mapping and OG expression |

Compatible assembly, marker assessment, quantification, and translated proteins are reused.
Example for OrthoDB v12.2:

```yaml
reuse_from: results/previous_build/database
rebuild_samples: []
odb:
  version: v12.2
  ncbi_tax_id: 3193
  chunk_size: 50
```

```bash
./run_build.sh plan
./run_build.sh submit --name orthodb_refresh
```

Samples mapped with the configured release and clade are reused; other samples
are remapped. The finished database uses the configured release for all
samples. BUSCO lineage is independent; the mapper must support the selected release.

Resume this build with `submit --build results/orthodb_refresh`; completed chunks
remain reusable. Run downstream analyses against the new database to use its
updated OGs. See [reference storage and checks](references.md#preparing-and-verifying-the-reference).

### Sample processing table

The database includes `database/sample_processing.tsv`: one row per sample with
generating versions, methods, read acquisition and fastp status, references,
and MinTx completeness.
To export it to a separate directory without rerunning analyses:

```bash
./run_build.sh export-processing --build results/{build_name} \
  --outdir reports/sample_processing
```

Reused samples keep their generating versions; unrecorded values are
`unknown`. See the [column definitions](outputs.md#sample-processing-table).

## Copying a completed build to another project

Copy the entire **`database/` directory** into the destination project, for example
`results/baseline/database/`, then run:

```bash
./run_analysis.sh submit --build results/baseline --name carnivory
```

Both the build directory and its `database/` path are accepted. Original reads
and working caches are unnecessary; the destination supplies analysis settings,
traits, software, and reference resources.
