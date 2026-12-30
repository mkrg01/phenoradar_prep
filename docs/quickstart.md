# From public RNA-seq runs to PhenoRadar inputs

[Documentation](index.md) · [Installation](running.md)

Select leaf RNA-seq runs with AMALGKIT, check sample quality on a species
tree and add a binary trait to prepare [PhenoRadar inputs](guide/phenoradar.md).

After installation, run commands from the repository root. Repeat each
`status` command until the submitted job finishes.

## 1. Select leaf samples with AMALGKIT

Search [BioProject PRJNA542714](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA542714)
for five *Cleome* species and add *Croton tiglium* (SRR6239848) as the outgroup.

```bash
conda env create -n phenoradar_metadata -f datasets/environment.yaml
conda activate phenoradar_metadata

amalgkit metadata --out_dir work/cleome/sra \
  --search_string '(PRJNA542714 AND Cleome[Organism]) OR SRR6239848'
amalgkit select --out_dir work/cleome/sra \
  --select_rules_tsv datasets/angiosperm_leaf/select_rules.tsv
```

[`amalgkit metadata`](https://github.com/kfuku52/amalgkit/wiki/amalgkit-metadata)
retrieves SRA records. [`amalgkit select`](https://github.com/kfuku52/amalgkit/wiki/amalgkit-select)
applies the leaf rules and marks exclusions. From the eligible runs, select
the one with the most sequenced bases per TaxID.

```bash
./run_metadata.sh update --config examples/cleome/metadata.yaml \
  --metadata work/cleome/sra/metadata/metadata.tsv
cut -f2,4 work/cleome/selection.tsv
```

Expect six species in `work/cleome/metadata.tsv`. Public records can change.

<details>
<summary>Run the search and selection with one command</summary>

With the metadata environment active, the [example settings](../examples/cleome/metadata.yaml)
run the same steps. Edit `search_string` to try another project.

```bash
./run_metadata.sh update --config examples/cleome/metadata.yaml
```

</details>

## 2. Build the database and check completeness

The build retrieves reads, runs MinTx and maps proteins to OrthoDB.
Use a [new build name](guide/building.md#saved-settings-and-previews) if
`results/cleome` already exists with different samples.
For [Kew screening](guide/taxonomy_qc.md#sequence-screening), set
`taxonomy_screen.on_build` to `true` in [the build settings](../config/build.yaml)
before submitting.

```bash
conda activate phenoradar_prep
./run_build.sh plan --metadata work/cleome/metadata.tsv
./run_build.sh submit --metadata work/cleome/metadata.tsv --name cleome
./run_build.sh status --build results/cleome
```

Check the MinTx complete marker fraction (`complete`) and pass flag (`passed`).
Runs below 50% stop before mapping. If you enabled Kew screening, the analysis
plan also shows which runs were excluded by sequence evidence.

```bash
cut -f1-5 results/cleome/database/qc/completeness.tsv
./run_analysis.sh plan --build results/cleome --config examples/cleome/tree.yaml
cat reports/analysis/plan/plan.tsv
```

Check that at least four species remain selected, including *Croton tiglium*.
If the outgroup is missing, [choose another outgroup](methods/phylogeny.md#rooting)
in [tree.yaml](../examples/cleome/tree.yaml) and [analysis.yaml](../examples/cleome/analysis.yaml).

## 3. Infer and review the tree without traits

If you already have trait data, go straight to [step 4](#4-prepare-a-binary-trait)
to infer the tree only once.

```bash
./run_analysis.sh submit --build results/cleome --name tree \
  --config examples/cleome/tree.yaml --target taxonomy_check
./run_analysis.sh status --analysis results/cleome/downstream/tree
```

This target infers the tree from single-copy markers and prunes family-level
[taxonomic outliers](guide/taxonomy_qc.md#tree-qc). Orthogroup alignments
wait until step 5. At `target_complete`, check the counts, reasons for
exclusion and rooted tree.

```bash
tree=results/cleome/downstream/tree
cat "$tree/metadata/qc_summary.tsv"
cat "$tree/metadata/sample_qc.tsv"
cat "$tree/phylogeny/all/species_tree.nwk"
```

## 4. Prepare a binary trait

Save one row per **biological species** in `work/cleome/traits.tsv`. Use the
scientific name without the run accession. The tab-separated table uses
`0` for the reference state, `1` for the focal state and `NA` for unknown.
Unknowns stay in the full tree and are omitted from [pair selection](methods/contrast_pairs.md).

To try the example, copy the [fictional labels](../examples/cleome/traits.tsv).

```bash
cp -n examples/cleome/traits.tsv work/cleome/traits.tsv
cat work/cleome/traits.tsv
```

For your own data, make a template from the species retained in step 3.

```bash
awk -F '\t' 'BEGIN {print "species\tdemo_state"} NR > 1 && !seen[$1]++ {print $1 "\tNA"}' \
  results/cleome/downstream/tree/metadata/samples.tsv > work/cleome/traits.template.tsv
```

Fill in the template and save it as `work/cleome/traits.tsv`. If you rename
`demo_state`, change `trait` in [analysis.yaml](../examples/cleome/analysis.yaml) to match.

## 5. Generate PhenoRadar inputs

This analysis reuses the database and infers the tree again if you ran step 3.
To omit a sample, set [`exclude_species`](guide/filtering.md) before submitting.

```bash
./run_analysis.sh submit --build results/cleome --name contrasts \
  --config examples/cleome/analysis.yaml
./run_analysis.sh status --analysis results/cleome/downstream/contrasts --verify
```

Open `results/cleome/downstream/contrasts/` and check the [PhenoRadar inputs](guide/phenoradar.md).

| File | Contents |
| --- | --- |
| `metadata/species_metadata.tsv` | Trait, `contrast_pair_id` and `phylogenetic_block_id` per sample |
| `phylogeny/all/species_tree.nwk` | Rooted tree after QC |
| `orthogroups/expression/tpm.tsv.zst` | TPM per sample and orthogroup |
| `orthogroups/alignments/*.faa.zst` | Trimmed protein alignments with per-copy TPM |

Pair and block assignments depend on the tree and observed states.
A small example can yield few or no pairs.
