# Estimate orthogroup expression from one RNA-seq run

[Documentation](index.md) · [Installation](running.md)

This example builds a database from [one public *Croton tiglium* run](../examples/minimal/metadata.tsv)
(`SRR6239848`) and exports a table of orthogroup abundances in transcripts
per million (TPM). It uses no trait data and infers no species tree.

You need the [host environment](running.md) to preview the plan.
Submission also requires the cluster, software and reference data. The
first build can download the complete library and shared references.
On NIG the [read lookup](mintx.md) can use the supplied experiment ID.

Run these commands in the repository root. Use a fresh build name if
`results/demo` already exists.

## 1. Preview the build without submitting jobs

```bash
./run_build.sh plan --metadata examples/minimal/metadata.tsv
```

On a fresh checkout expect one included sample, one to process and zero
needing attention. Taxonomy can be pending until submission. Review
`reports/plan/plan.tsv`.

## 2. Build the database

```bash
./run_build.sh submit --metadata examples/minimal/metadata.tsv --name demo
./run_build.sh status --build results/demo
```

Wait for completion before continuing. Check `results/demo/database/manifest.json`
and `results/demo/database/sample_processing.tsv`. If no sample passes,
inspect `results/demo/qc/completeness.tsv` and [sample QC](guide/taxonomy_qc.md).

## 3. Export orthogroup expression

The [minimal settings](../examples/minimal/analysis.yaml) export expression
and sample metadata. For tree inference, see the [six-species example](guide/analysis.md).

```bash
./run_analysis.sh plan --build results/demo --config examples/minimal/analysis.yaml
./run_analysis.sh submit --build results/demo --config examples/minimal/analysis.yaml --name expression
./run_analysis.sh status --analysis results/demo/downstream/expression
```

After completion, open `results/demo/downstream/expression/`.

| File | What to check |
| --- | --- |
| `metadata/species_metadata.tsv` | One sample named `Croton_tiglium_SRR6239848` |
| `orthogroups/expression/tpm.tsv.zst` | One row per observed sample–OG combination |
| `orthogroups/expression/mapping_qc.tsv` | Fraction of TPM assigned to OGs |

See [how TPM is normalized](methods/expression.md). For failed jobs use
[status and retries](guide/troubleshooting.md).
