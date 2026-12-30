# From public RNA-seq runs to orthogroup expression

[Documentation](index.md) · [Installation](running.md)

Select one leaf RNA-seq run per *Cleome* species from
[BioProject PRJNA542714](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA542714),
then estimate orthogroup expression in transcripts per million (TPM).
Run the commands from the repository root after installation.

## 1. Select leaf samples with AMALGKIT

Create the metadata environment once. This step needs internet access but
does not download reads.

```bash
conda env create -n phenoradar_metadata -f datasets/environment.yaml
conda activate phenoradar_metadata

amalgkit metadata --out_dir work/cleome/sra \
  --search_string 'PRJNA542714 AND Cleome[Organism]'
amalgkit select --out_dir work/cleome/sra \
  --select_rules_tsv datasets/angiosperm_leaf/select_rules.tsv
```

[`amalgkit metadata`](https://github.com/kfuku52/amalgkit/wiki/amalgkit-metadata)
retrieves the SRA records. [`amalgkit select`](https://github.com/kfuku52/amalgkit/wiki/amalgkit-select)
applies the leaf rules. The resulting table can still contain excluded runs.
Select the eligible run with the most sequenced bases per TaxID and review the choices.

```bash
./run_metadata.sh update --config examples/cleome/metadata.yaml \
  --metadata work/cleome/sra/metadata/metadata.tsv
cut -f2,4 work/cleome/selection.tsv
```

Expect about five species. The final sample table is `work/cleome/metadata.tsv`.

<details>
<summary>Run all three steps with one command</summary>

With the metadata environment active, the [example settings](../examples/cleome/metadata.yaml)
run the same search, curation and selection. Edit `search_string` to try another project.

```bash
./run_metadata.sh update --config examples/cleome/metadata.yaml
```

</details>

## 2. Build the database

Switch to the workflow environment. Check the sample count before submitting.
The build retrieves reads and any missing references, runs MinTx and maps proteins to OrthoDB.

```bash
conda activate phenoradar_prep
./run_build.sh plan --metadata work/cleome/metadata.tsv
./run_build.sh submit --metadata work/cleome/metadata.tsv --name cleome
./run_build.sh status --build results/cleome
```

Wait for the build to finish. Review [sample QC](guide/taxonomy_qc.md) in
`results/cleome/database/qc/completeness.tsv`.

## 3. Export expression for the retained samples

The [expression settings](../examples/minimal/analysis.yaml) require no trait
table or species tree.

```bash
./run_analysis.sh submit --build results/cleome \
  --config examples/minimal/analysis.yaml --name expression
./run_analysis.sh status --analysis results/cleome/downstream/expression
```

After completion, open `results/cleome/downstream/expression/`.

| File | Contents |
| --- | --- |
| `metadata/species_metadata.tsv` | Retained samples and taxonomy |
| `orthogroups/expression/tpm.tsv.zst` | [TPM](methods/expression.md#tpm-interpretation) per sample and orthogroup |
| `orthogroups/expression/mapping_qc.tsv` | Fraction of TPM assigned to orthogroups |

See the [six-species example](guide/analysis.md) for tree inference and trait contrasts.
