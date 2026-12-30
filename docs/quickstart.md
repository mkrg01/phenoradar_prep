# From one RNA-seq run to expression

[Documentation](index.md) · [Installation](running.md)

Start with [one public plant run](../examples/minimal/metadata.tsv).
You need the [host environment](running.md) to preview the plan.
Submission also requires the cluster, software and reference data. The
first build can download the complete library and shared references.
On NIG the [read lookup](mintx.md) can use the supplied experiment ID.

Run these commands in the repository root. Use a fresh build name if
`results/demo` already exists.

## 1. Preview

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

The [minimal settings](../examples/minimal/analysis.yaml) skip trees, alignments,
functional annotation and trait comparisons.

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

See [how TPM is normalized](methods/expression.md) or try the
[six-species example](guide/analysis.md). For failed jobs use
[status and retries](guide/troubleshooting.md).
