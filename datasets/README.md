# Curated datasets

Retrieve and curate public RNA-seq metadata with AMALGKIT, then select and
maintain representative runs. Metadata updates and database builds use separate
commands.

| Dataset | Scope |
| --- | --- |
| [angiosperm_leaf](angiosperm_leaf/README.md) | One leaf RNA-seq run per submitted NCBI TaxID |
| [angiosperm_root](angiosperm_root/README.md) | One root RNA-seq run per submitted NCBI TaxID |

Both presets adapt AMALGKIT's `plantae` selection rules
([MIT license](AMALGKIT-LICENSE.txt)).

Complete [installation](../docs/running.md)
and run commands from the repository root. `run_metadata.sh` defaults to
`datasets/angiosperm_leaf/build.yaml`; use `--config datasets/<name>/build.yaml`
for another dataset. See [builds and analyses](../docs/guide/building.md) for database
submission, reuse, resources, and retries.

## Taxonomy before SRA retrieval

`./run_metadata.sh update` and `fetch` prepare NCBI taxonomy **before** the SRA
query. The first run uses the pinned AMALGKIT installation to download
`taxdump.tar.gz`, check its contents and published MD5, and build a local
database. A temporary download failure gets up to three retries after 5, 15
and 45 seconds. If preparation fails, no SRA query starts. Rerun `update`
with a new work directory or let it choose one automatically.

The default cache is `resources/taxonomy/amalgkit/`. Keep it on storage visible
to both metadata and build jobs. The fetch provenance records the preparation
time and archive SHA-256. Subsequent updates reuse this snapshot. Reselecting
from a curated table with `update --metadata` skips the download step entirely.

To fetch a newer snapshot, choose an unused directory in the dataset's
`build.yaml` before running `update` and use it for the corresponding build.
Keep previous directories for older builds.

```yaml
taxonomy:
  cache_dir: resources/taxonomy/2027-01-02
```

See [taxonomy references](../docs/reference/databases.md#taxonomy-reference)
for how builds use the same archive and how an explicit SQLite path takes
precedence.

## Selection policy

Select one run per submitted TaxID by default. Apply accession exclusions and
reviewed overrides, then retain QC-approved representatives whose scientific
name and TaxID match `accepted_samples.tsv`. For each remaining TaxID, choose the
eligible run with the largest positive `total_bases`, breaking ties by accession.
New candidates must pass AMALGKIT curation for the configured `sample_group`.

Species names ending in a bare `sp.` or `sp` are excluded, including QC-approved
representatives and overrides. Names with a following identifier, such as
`Actinidia sp. A1A`, remain eligible. When a taxonomy snapshot is configured, the
rule uses its resolved species name. Exclusions are recorded as
`species_name_ends_with_sp` in `selection.tsv`.

To select by species in a fixed NCBI taxonomy snapshot, set
`metadata_selection.taxonomy_database` and the build's `taxonomy.database` to
the same SQLite file. See [taxonomy references](../docs/reference/databases.md#taxonomy-reference).

An accepted run whose name or TaxID changes competes again under the updated
identity. SRA/BioSample confirmation uses submitted TaxIDs, or species-level
identities when a taxonomy snapshot is supplied. Review the changes in
`selection.tsv`; `record` registers the run again after processing and QC.

## Choosing where to restart

| Purpose | Command |
| --- | --- |
| Retrieve, curate, and select metadata | `./run_metadata.sh update` |
| Reselect from a saved curated table | `./run_metadata.sh update --metadata CURATED.tsv` |
| Apply changed curation rules to saved raw metadata | `./run_metadata.sh curate --work work/ATTEMPT --metadata RAW.tsv`, then `update --metadata` with its output |

For Slurm, submit metadata jobs with `sbatch run_metadata.sh update` (4 CPUs,
128 GB, 24 hours by default). For AGE, use
`qsub -cwd -V -pe def_slot 4 -l s_vmem=32000M,h_rt=86400 run_metadata.sh update`,
adjusting resource names for the site.

Allow enough memory for the full SRA query before filtering by tissue.
For large searches, see the [higher-memory AGE example](angiosperm_root/README.md#updating-metadata).

`update` publishes representative metadata and prints a timestamped work path
under `work/datasets/<name>/`. Add `--dry-run` to prepare a candidate for review,
then use the printed `accept` command to publish it. `--work NEW_PATH` selects a
work path; it must not already exist.

If the update reports `review_required`, inspect the candidate's `selection.tsv`
and resolve missing or changed representatives before publishing. Reselection
requires the curated table from before representative selection. Run `update`
to regenerate a missing dataset `metadata.tsv`.

## Recording results

After sample processing, use the build name printed by `submit`:

```bash
./run_metadata.sh record --build results/BUILD
```

`record` applies `mintx.completeness_threshold` (default `0.5`, counting
single-copy and duplicated BUSCOs):

| Sample result | Action |
| --- | --- |
| Assembly, BUSCO, and quantification complete; BUSCO passes | Register in `accepted_samples.tsv` |
| BUSCO complete; new run below the threshold | Add to `excluded_accessions.tsv`, after CDS and group TPM are available |
| Incomplete processing | Keep eligible for retry |

Use `--dry-run` to preview decisions and cleanup, or `--runs SRR123 SRR456` to
review selected accessions. Metadata selection and the build must use the same
exclusion table.

### Abandoning incomplete samples

After deciding to stop retrying:

```bash
./run_metadata.sh record --build results/BUILD --exclude-failed
```

Inactive incomplete runs are excluded and their downloaded reads and temporary
work are removed. Original inputs, saved products, checkpoints, and logs are
kept. Active or unresolved jobs stay on hold. Rerun to retry failed cleanup.
Then run `update` and prepare a new build to select replacements and reuse
completed products.

## Optional review plan

To review or edit decisions before applying them:

```bash
./run_metadata.sh record --build results/BUILD \
  --exclude-failed --plan work/reviews/BUILD.tsv
./run_metadata.sh record --apply work/reviews/BUILD.tsv
```

Edit only `action` (`accept`, `exclude`, `hold`) and `reason`, or remove rows to
leave them unchanged. Keep the generated JSON files with the TSV. Creating a
plan changes no records and deletes no files; applying it verifies the saved
inputs. Reapply the unchanged plan to retry cleanup.

For [sequence-based taxonomy screening](../docs/guide/taxonomy_qc.md), add
`--taxonomy-screen work/BUILD-taxonomy/screen.json --exclude-taxonomy` when
creating a plan. Applying the plan saves flagged accessions as exclusions for
subsequent metadata selection. Completed accepted runs are otherwise retained
when the BUSCO threshold changes; choose `exclude` explicitly to withdraw one.

## Dataset files

| File | Purpose |
| --- | --- |
| `build.yaml` | Metadata selection, QC, build settings, and pinned software |
| `select_rules.tsv` | AMALGKIT curation rules |
| `excluded_accessions.tsv` | Excluded accessions and reasons; `accession` required |
| `overrides.tsv` | Optional choices with `taxid`, `run`, and `reason` |
| `accepted_samples.tsv` | QC-approved runs registered by `record` |
| `metadata.tsv` | Generated representative metadata; ignored by Git |
| `selection.tsv` | Selection decisions and changes to review |
| `provenance.json`, `accepted_samples.provenance.json` | Metadata and QC history |

Keep settings and reviewed records in Git. A build's `database/source_metadata.tsv`
preserves its input metadata. To use the installed AMALGKIT curation rules, run
`./run_metadata.sh rules --replace`.

## Adding another dataset

Copy a dataset's configuration and rules, then adjust the query, paths, tissue,
BUSCO lineage, and OrthoDB node. Choose a `metadata_selection.sample_group`
allowed by `select_rules.tsv` and create an exclusion table with an `accession`
header. Pass `--config datasets/<name>/build.yaml` to metadata and build commands.
