# Inputs and sample selection

[Documentation](../index.md) · [Configuration](configuration.md)

## File formats

Each row of [metadata](../../examples/minimal/metadata.tsv) represents one
run. An AMALGKIT table or a three-column TSV works. The workflow processes
runs of the same species independently. Set unused optional paths to `null`.

| Path or setting | Required columns or format |
| --- | --- |
| `input/metadata.tsv` | `scientific_name`, unique `run`, positive NCBI `taxid` |
| `config/excluded_accessions.tsv` | `accession` and optional `reason` |
| `input/species_trait.tsv` | `species` and a binary trait column |
| `inputs.species_list` | One biological species ID or sample ID per line |
| `inputs.fossil_calibration_map` | `fossil_id`, `left_species` and `right_species` for [dating](../methods/dating.md#review-fossil-placements) |

Use `experiment` for [direct DRA access](../mintx.md#read-sources).
For private reads, fill in the fields below or run
[`amalgkit integrate`](https://github.com/kfuku52/amalgkit/wiki/amalgkit-integrate)
to generate them. Check `scientific_name` and `taxid` for each private run
before passing the table to `run_build.sh` with `--metadata`.

| Column | Value |
| --- | --- |
| `private_file` | `yes` |
| `lib_layout` | `single` or `paired` |
| `read1_path` | FASTQ or SRA path |
| `read2_path` | Second FASTQ path for paired reads |

Private FASTQ paths resolve from the metadata directory. The workflow does
not checksum their contents. Change the run ID if reads change. Avoid spaces
and shell metacharacters in ODB-mapper paths.

## Identifiers

| Identifier | Example | Meaning |
| --- | --- | --- |
| `species_id` | `Abelia_chinensis` | Biological species |
| `analysis_sample_id` | `Abelia_chinensis_SRR14320411` | Run-specific sample |
| Gene ID | `Abelia_chinensis_SRR14320411_g0` | Assembled gene matching abundance `target_id` |

**Output `species` and tree tips identify samples.** Join through
`metadata/samples.tsv` to recover the biological species, TaxID and run.
Run names can contain underscores. File paths use `{species}` for the sample ID
and `{odb_species}` for its spelling with hyphens replaced by underscores.

## Species selection

[Run exclusions](../guide/building.md#manually-excluding-unusable-accessions)
apply before building. Analysis uses `inputs.species_list`, `exclude_species`
and a minimum complete marker fraction of 0.5 by default. A biological species
ID selects all its runs. A sample ID selects one. The metadata `exclusion`
column has no effect. Check `metadata/selection.json` for decisions.

## Traits

The input `species` field identifies a **biological species**. Each run
inherits that trait. Names normalize to species IDs. Duplicate normalized
names are errors. See the [example table](../../examples/trait_analysis/traits.tsv).

- `0` is the reference state and `1` the focal state.
- Blanks, `NA`, `NaN`, `nan` and missing rows are unknown.
- Other nonmissing values for selected species stop analysis.

The workflow saves `metadata/species_trait.tsv` and `metadata/species_trait.json`
with states, missing counts and source checksums. For trait-free analyses
[disable trait-dependent branches](../guide/analysis.md#check-the-tree-without-traits).
