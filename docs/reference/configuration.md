# Configuration

[Documentation](../index.md) · [Build YAML](../../config/build.yaml) · [Analysis YAML](../../config/analysis.yaml)

## Loading settings and paths

`--config PATH` selects a build config or overrides individual analysis
settings. Paths resolve from the repository root, except private reads
relative to the metadata directory. Keep imported databases inside the
project. Submission freezes settings. Use [resource overrides](../guide/resources.md)
for retries and a new run for other changes.

## Build settings

| Setting | Purpose |
| --- | --- |
| `name`, `name_mode` | Dataset name with UTC suffix (`timestamp`) or exact name (`fixed`). `--name` always gives an exact name. |
| `metadata`, `excluded_accessions` | [Run table and exclusions](inputs.md#file-formats) |
| `metadata_provenance` | Optional metadata history JSON verified and copied into the database |
| `metadata_selection` | [Representative runs](../../datasets/README.md#selection-policy) for curated datasets |
| `taxonomy_screen.on_build` | Save [sequence votes](../guide/taxonomy_qc.md) with `method: angiosperms353` or `orthodb`. Enabled in both angiosperm presets |
| `reuse_from` | [Prior products](../guide/reuse.md) from a path, list of paths, `auto` (default) or `null` |
| `rebuild_samples` | Sample IDs or runs to restart from assembly (default `[]`) |
| `mintx.reads`, `mintx.max_reads` | [Read source](../mintx.md#read-sources) (default `auto`) and individual read limit (`null` uses all reads) |
| `mintx.completeness_threshold` | Minimum complete fraction before translation and mapping (default 0.5) |
| `busco.lineage`, `busco.cache_dir` | `embryophyta_odb12`, indexed under `resources/mintx` |
| `taxonomy.cache_dir`, `taxonomy.database` | Shared NCBI cache (`resources/taxonomy`) or a [fixed SQLite snapshot](databases.md#taxonomy-reference) |
| `taxonomy.missing_taxid` | `exclude` (default), `error` or `null` to disable eligibility checks |
| `translation.table` | NCBI genetic code (default 1) |
| `execution` | [Per-job resources and limits](../guide/resources.md#resource-budgets) |

### OrthoDB

| Setting | Default | Purpose |
| --- | --- | --- |
| `odb.version` | `v12.2` | Fixed release supported by ODB-mapper |
| `odb.ncbi_tax_id` | `3193` | [Mapping clade](databases.md#choosing-an-orthodb-mapping-clade), here Embryophyta |
| `odb.chunk_size` | `50` | Maximum samples per mapping chunk |

Changing the release or clade [triggers remapping](../guide/reuse.md#update-orthodb-for-all-samples).
Major and point releases use separate caches.

### Shared marker references

MinTx indexes the lineage before sample jobs. For offline setup, set
`busco.directory` to an unpacked lineage. Pin `busco.source_sha256` for a
specific digest. `odb.version` does not change the marker dataset.

## Analysis settings

Analyses inherit the genetic code, marker lineage and mapping reference.
Unset unused paths with `null`. Disable branches that require omitted inputs.

| Setting | Purpose |
| --- | --- |
| `build` | Completed build or portable database, overridden by `--build` |
| `inputs.species_trait`, `trait` | [Trait table and column](inputs.md#traits) |
| `trait_state_labels` | Optional display names for states 0 and 1 in tree figures |
| `inputs.species_list`, `exclude_species` | [Sample inclusion and exclusion](inputs.md#species-selection) |
| `selection.completeness_threshold` | Minimum analysis fraction (default 0.5) |
| `taxonomy_screen.enabled` | `auto` applies stored votes if present, `true` requires them, `false` skips them |
| `taxonomy_screen.max_registered_support` | Fraction below which a run is excluded. `null` uses the database cutoff |
| `inputs.fossil_calibration_map` | Reviewed [fossil placements](../methods/dating.md#review-fossil-placements) |
| `inputs.rooting_guide` | Optional rooted Newick for [automatic rooting](../methods/phylogeny.md#rooting) |
| `execution` | [Resources](../guide/resources.md) for this analysis |

### Trait labels in figures

Set `trait_state_labels` next to `trait` in `config/analysis.yaml`. For example,
if your table codes C₃ as 0 and C₄ as 1, use

```yaml
trait: C4
trait_state_labels: {0: "C₃", 1: "C₄"}
```

Both names appear verbatim in the dated tree and phylogenetic block legends
for observed states. The block summary uses them for the count columns and
the representative heading. The dated tree tips TSV records the display name
in `trait_label` and keeps the original value in `trait_state`. Missing values
still appear as `Missing`. Set `trait_state_labels: null` (the default) to keep
numeric labels. The names do not affect pairing, counts or colors.

## Optional analyses and exports

The supplied config enables all branches below. The [minimal example](../../examples/minimal/analysis.yaml)
disables them. Use [targets](../guide/analysis.md#targets) to request individual branches.

| Setting | Default behavior |
| --- | --- |
| `alignment.enabled`, `alignment.min_sample_fraction` | [Align all copies](../methods/expression.md#protein-alignments) at ≥50% sample occupancy |
| `kegg.enabled`, `kegg.ambiguity` | [Assign full OG TPM to each accepted KO](../methods/annotation.md) |
| `phylogeny.trees`, `phylogeny.outgroup` | [All-sample tree](../methods/phylogeny.md) with automatic rooting |
| `phylogeny.dating` | [AngioCal fossil calibration](../methods/dating.md) |
| `phylogeny.contrast_pairs` | [Binary trait pairs and blocks](../methods/contrast_pairs.md) |
| `phylogeny.taxonomy_check` | [Tree QC](../guide/taxonomy_qc.md#tree-qc) with family-level pruning |

## Choosing species trees

Select [tree sets](../methods/phylogeny.md#species-sets) with `phylogeny.trees`.
Use `[]` and disable postprocessing to skip inference. Dating and taxonomy
checks support `all` and `phenotyped`. Disable both for `representatives`.
For non-angiosperms set `phylogeny.dating.calibration_source: timetree` or
disable dating. AngioCal uses angiosperm fossils and a 154 Ma sampled-root maximum.

## Intermediate storage

Both phases default to `storage.keep_intermediates: false`. Enable it before
submission to retain temporary files for debugging. See
[cleanup and pilot measurements](../guide/resources.md#storage-cleanup).

| Setting | Default | Purpose |
| --- | --- | --- |
| `storage.temporary_directory` | `auto` | Where each job creates its temporary files |
| `storage.allow_shared_scratch` | `true` | Permit the automatic project-scratch fallback |
| `storage.compact_logs` | `true` | Archive ODB RunLogs per chunk while retaining their checksums |
| `storage.max_bytes`, `storage.max_inodes` | `null` | Optional project-wide allocated-byte and inode ceilings |
| `storage.interval_seconds` | `300` | Seconds between disk usage checks during a job |
| `storage.scratch_min_free_bytes` | `0` | Required free bytes when selecting scratch and while running |
| `storage.scratch_min_free_inodes` | `0` | Required free inodes, checked before starting and at least once per second between inventories |
| `storage.scratch_max_bytes` | `null` | Per-job scratch ceiling |
| `storage.scratch_max_inodes` | `null` | Per-job scratch inode ceiling |
| `storage.scratch_reserve_bytes`, `storage.scratch_reserve_inodes` | `0` | Reserve headroom against other cooperating jobs on the same node/filesystem before starting |
| `storage.start_fraction`, `storage.stop_fraction` | `0.85`, `0.95` | Refuse new work and stop active work before the configured project ceilings |
| `storage.series_max_bytes` | `1048576` | Bound each live measurement series. Keep one compressed previous window and compress on completion |
| `storage.task_limits` | `{}` | Override scratch limits/reservations by task or rule name, e.g. `sample` and `odb_map`, on both schedulers |
| `storage.projection_factor` | `1.3` | Safety factor for pilot extrapolation |

Each job creates a temporary directory on the execution node. With `auto`,
it tries `/data1`, `$TMPDIR`, and `/tmp` in that order, using a writable
directory on a separate filesystem when available. The fallback is the
project's `work/scratch/`. Set `workspace` to use that project directory,
`env` to use `$TMPDIR`, or provide an existing absolute directory.

Limits are optional. Project ceilings cover all builds and caches. Scratch
reservations coordinate this user's jobs on each node and filesystem.
Usage receipts record effective limits. Prepare a new run to change them.
