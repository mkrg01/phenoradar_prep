# Prepare samples

[Documentation](../index.md) · [Input formats](../reference/inputs.md) · [Reuse](reuse.md)

After [installation](../running.md), prepare `input/metadata.tsv` or use a
[curated dataset](../../datasets/README.md). Each row is one run. See the
[example TSV](../../examples/phylogeny/metadata.tsv) for the three required
columns. The optional `experiment` column supports [local SRA lookup](../mintx.md).
For private reads add [file paths and layout](../reference/inputs.md#file-formats).

## Build a reusable database

Check [config/build.yaml](../../config/build.yaml) before submitting.
The supplied marker panel (`embryophyta_odb12`) and OrthoDB mapping clade
(3193) are for land plants. For another group, choose both references and
check the [translation table](../reference/configuration.md#build-settings).
Set `reuse_from: null` for a fresh build.

```bash
./run_build.sh plan --split
./run_build.sh submit --name leaf
./run_build.sh status --build results/leaf --verify
```

- Check `reports/plan/plan.tsv` and `needs_attention.tsv`. To use another
  metadata file pass `--metadata PATH` to both `plan` and `submit`.
- Taxonomy can remain pending in the preview. Submission checks TaxIDs against
  a frozen snapshot. By default it omits unresolved IDs and keeps merged IDs
  under the original sample identity. Review `taxonomy_selection.tsv` and
  `taxonomy_excluded_runs.tsv` in the build directory.
- [MinTx processing](../methods/sample_processing.md) stops low-completeness
  samples before protein translation. Check `database/qc/completeness.tsv`.
  The leaf and root presets also save [sequence taxonomy votes](taxonomy_qc.md).
- Wait for `database/manifest.json` before starting an [analysis](analysis.md).
  For a small test of sample processing alone, use `submit --until quant`.
  To estimate space for a large dataset, use a [storage pilot](resources.md#storage-pilot).

## Saved settings and previews

By default `submit` appends a UTC timestamp. `--name` chooses an exact
directory. Reusing the same name resumes saved settings. Build `--dry-run`
creates a saved build. Use `plan` for a preview without creating one.
For changed inputs or scientific settings, start a new build with
[compatible products](reuse.md).

## Manually excluding unusable accessions

Add a row to [config/excluded_accessions.tsv](../../config/excluded_accessions.tsv).

```tsv
accession	reason
SRR123456	download_failed_repeatedly
LOCAL_BAD1	unusable_reads
```

`accession` matches the metadata `run` exactly. `reason` is optional. Set
`excluded_accessions` to this file, or `null` to disable exclusions. Exclusions
apply before computation and reuse. After edits, create a new build. Review its
excluded samples in `excluded_runs.tsv`.
