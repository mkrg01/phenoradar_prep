# Check taxonomy without traits

[Documentation](../index.md) · [Decision rules](../methods/taxonomy_qc.md)

| Stage | When | Action |
| --- | --- | --- |
| TaxID check | Build preparation | Omit unresolved IDs by default |
| MinTx completeness | Before translation | Require at least 50% complete markers by default |
| Kew or OrthoDB | Alongside mapping | Save votes in the database and apply exclusions at analysis time |
| Tree QC | Analysis with an `all` tree | Prune family-level candidates by default |

## Sequence screening

The `angiosperm_leaf` and `angiosperm_root` presets use Kew Angiosperms353
release 4.0. For other builds, set `taxonomy_screen.on_build: true` in the
build YAML. Choose `method: orthodb` for other groups. The BUSCO lineage
determines the marker groups and screening release independently of
`odb.version`. Set `taxonomy_screen.busco_lineage` to override the lineage.

Check `database/qc/taxonomy/summary.tsv`. The database keeps every run that
passed completeness QC. By default an analysis excludes runs with less
than 10% support for the registered taxon at the first rank with at least
50 comparable loci. Inconclusive runs stay eligible.

To change the cutoff without repeating a search, set these options in the
**analysis** YAML and preview the selection with `./run_analysis.sh plan`.

```yaml
taxonomy_screen:
  enabled: auto  # true requires stored evidence, false ignores it
  max_registered_support: 0.05  # null inherits the build cutoff
```

## Standalone screen

Use the separate commands for a custom locus minimum, validation or a
filtered database copy. They require `taxonomy_screen.enabled: true` and
the corresponding environment. For OrthoDB use
[orthodb.yaml](../../workflow/envs/orthodb.yaml) in the command below.

```bash
conda env create -n phenoradar-taxonomy -f workflow/envs/angiosperms353.yaml
conda activate phenoradar-taxonomy
```

Replace `BUILD` with your build name. Use `--build results/BUILD` for a
frozen build before database completion.

```bash
./run_metadata.sh screen-taxonomy --config config/build.yaml \
  --database results/BUILD/database --output work/BUILD-taxonomy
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

## Standalone results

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

For a screen run with `--database`, export a copy without flagged accessions.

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

The [tree check](../methods/taxonomy_qc.md#unrooted-tree-comparisons) flags
samples whose placement conflicts with their recorded taxonomy. By default,
the workflow prunes individual family-level outliers and intruders from
the `all` tree before generating orthogroup expression tables and alignments.

To review flagged samples without removing them, set
`phylogeny.taxonomy_check.exclude_ranks` to `[]` as in the
[trait-free example](analysis.md#check-the-tree-without-traits).
The `phenotyped` tree reports conflicts without changing the retained samples.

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
The strip follows tip order before pruning. The legend counts tips at that rank.
**Isolated mismatch** (vermilion) marks individual candidates. **Clustered
mismatch** (blue) marks conflicting tips protected by a group of at least
two species from the same registered taxon. Only these tips have name labels.
Leaders separate crowded labels, and run IDs distinguish repeated scientific names.
**Not flagged** includes annotated tips without either flag, even when evidence was
insufficient. **Unassigned** means the registered lineage lacks this rank.
See the [tree comparison rules](../methods/taxonomy_qc.md#unrooted-tree-comparisons)
for the distinction between individual candidates and protected groups.

Use `metadata/sample_qc.tsv` to join traits later and `metadata/qc_summary.tsv`
for sequential counts. Sequence evidence is blank if no screen was supplied.
The accompanying `metadata/run_retention.svg` starts with the audited run count.
Each subsequent bar shows how many runs remain after dropping the runs with
that recorded reason. Reasons with zero exclusions are omitted from the plot.
A run with conflicting placements at multiple ranks counts once.
Check the original tree under `phylogeny/all/before_taxonomy/` and the retained
tips in `phylogeny/all/species_tree.nwk`. Review rooting if pruning removes
one side of the root.
