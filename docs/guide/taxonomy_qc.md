# Check taxonomy without traits

[Documentation](../index.md) · [Decision rules](../methods/taxonomy_qc.md)

| Stage | When | Action |
| --- | --- | --- |
| TaxID check | Build preparation | Omit unresolved IDs by default |
| MinTx completeness | Before translation | Require at least 50% complete markers by default |
| Kew or OrthoDB | Separate command after sample processing | Report conflicts, then optionally export a filtered database |
| Tree QC | Analysis with an `all` tree | Prune family-level candidates by default |

Run any of these checks before assigning traits. To use sequence exclusions
in the analysis, point `--build` at the filtered database.

## Sequence screening

The supplied `taxonomy_screen.enabled: true` allows the commands below.
A build never starts this screen automatically. Use Kew Angiosperms353
release 4.0 for flowering plants.

```bash
conda env create -n phenoradar-taxonomy -f datasets/angiosperms353.environment.yaml
conda activate phenoradar-taxonomy
```

For the OrthoDB screen set `taxonomy_screen.method: orthodb` and create
the environment with [orthodb.environment.yaml](../../datasets/orthodb.environment.yaml)
instead. The BUSCO lineage determines the marker groups and **screening**
release, independently of `odb.version` for expression. The build's
`busco.lineage` allows reuse of compatible MinTx calls. Override it with
`taxonomy_screen.busco_lineage` if needed.

## Run the screen

Replace `BUILD` with your build name. Use `--database results/BUILD/database`
instead of `--build results/BUILD` for a portable database.

```bash
./run_metadata.sh screen-taxonomy --config config/build.yaml \
  --build results/BUILD --output work/BUILD-taxonomy
```

| Option | Purpose |
| --- | --- |
| `--cluster` | Submit one Slurm or AGE array task per batch |
| `--threads N`, `--ram GB` | Override each batch's CPU count and search memory budget |
| `--taxonomy PATH` | Use an existing NCBI taxonomy SQLite snapshot |
| `--runs SRR123 SRR456` | Screen selected accessions |
| `--min-loci N` | Minimum comparable loci for assessment (default: 50) |
| `--blat PATH` | Select a BLAT executable for Captus |

The screen reuses the build's taxonomy snapshot when available. Without
`--cluster` the batches run sequentially. Retry with the same output directory
and settings to resume. Use `prepare-taxonomy --config config/build.yaml`
with `./run_metadata.sh` to cache references in advance.

### Preparing OrthoDB references

Preparation requests one FASTA group per marker at up to one request per
second. Resume with the same cache (`resources/orthodb_screen`). For offline
use, copy the cache, BUSCO lineage and taxonomy snapshot and pass `--offline`.

If you already have OrthoDB flat files, import the matching release directly.
For example, a lineage with `OrthoDB_version=12.2` in `dataset.cfg` requires
`odb12v2_OG2genes.tab.gz` and `odb12v2_aa_fasta.gz` in the same directory.

```bash
./run_metadata.sh prepare-taxonomy --config config/build.yaml \
  --busco-dataset /path/to/lineage --taxonomy /path/to/taxonomy.sqlite \
  --orthodb-data /path/to/flat-files --offline
```

Reuse `--cache`, `--busco-dataset` and `--taxonomy` for screening.
Inspect `reference_species.tsv` and `reference_markers.tsv` in the reported
`reference_dir` for assemblies, marker counts and sequence checksums.

## Read the results

| Output | Contents |
| --- | --- |
| `taxonomy_summary.tsv` | One row per run with rank, locus counts, vote percentages and decision |
| `taxonomy_table_notes.txt` | Column definitions and thresholds |
| `summary.tsv`, `screen.json` | Machine-readable results, inputs, versions, and settings |
| `loci.tsv` | Per-marker evidence at the assessment rank |
| `exclusion_candidates.tsv` | Flagged run accessions |
| `registered_support_by_rank.svg`, `registered_support_by_rank.pdf` | Vote-share histograms by rank with the cutoff marked |

The default flags less than 10% support at the first rank with 50 comparable
loci. Keep inconclusive calls separate. To change the support cutoff, edit
`taxonomy_screen.max_registered_support` and regenerate the report from saved
votes at the original assessment ranks.

```bash
./run_metadata.sh report-taxonomy --config config/build.yaml \
  --screen work/BUILD-taxonomy/screen.json --output work/BUILD-taxonomy-report
```

## Exclude flagged samples

After review, export a new database without the flagged accessions.

```bash
./run_metadata.sh filter-taxonomy --config config/build.yaml \
  --database results/BUILD/database --screen work/BUILD-taxonomy/screen.json \
  --output results/BUILD-filtered/database
```

The source stays intact. For future builds, update the
[exclusion list](building.md#manually-excluding-unusable-accessions) or use a
[curated review plan](../../datasets/README.md#optional-review-plan).

## Validation inputs

Use `--samples PATH` instead of `--build` or `--database` to supply a TSV with
`run`, `taxid`, and `cds` columns. Optional `source_runs` records query accessions
and `exclude_accessions` masks reference accessions. `--omit-same-species` uses
the TSV's `scientific_name` column to mask exact species-name matches. `--loci`
limits comparisons to a marker list.

## Tree QC

Start with the [trait-free example](analysis.md#check-the-tree-without-traits).
Only the `all` tree controls exclusions. Set `phylogeny.taxonomy_check.exclude_ranks`
to `[]` to keep flagged samples, or `[family]` for the supplied pruning policy.
An optional `phenotyped` tree uses the retained cohort and reports its own conflicts.

### Tree reports

Files in `phylogeny/all/taxonomy_check/` describe the tree before pruning.
A tip can be an outlier in its own group and an intruder in another.

| File | Contents |
| --- | --- |
| `taxon_results.tsv` | Distances, ties, minimum overlap and Jaccard similarity |
| `candidates.tsv` | Individual conflicts with roles, runs and rank decisions |
| `protected_groups.tsv` | Maximal pure groups containing protected candidates |
| `samples.tsv`, `excluded_samples.tsv` | Decisions per run and excluded subset |
| `taxonomy.tsv`, `rank_status.tsv` | Registered labels and assessment by rank |
| `summary.json` | Input checksums, settings, method and counts |

Enable `plots` for annotated PDF and SVG cladograms under `ranks/<rank>/`.

Use `metadata/sample_qc.tsv` to join traits later and `metadata/qc_summary.tsv`
for sequential counts. Sequence evidence is blank if no screen was supplied.
Check the original tree under `phylogeny/all/before_taxonomy/` and the retained
tips in `phylogeny/all/species_tree.nwk`. Review rooting if pruning removes
one side of the root.
