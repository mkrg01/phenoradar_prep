# Use analysis outputs in PhenoRadar

[Documentation](index.md) · [Output formats](outputs.md)

Point [PhenoRadar](https://github.com/mkrg01/phenoradar) at the files in `results/BUILD/downstream/ANALYSIS/`.
Use files from the same analysis or from the same [exported subset](species_filter.md).

## Input files

Paths are relative to the analysis directory.

| Input | Path |
| --- | --- |
| Traits, taxonomy, and available pair/block IDs | `metadata/species_metadata.tsv` |
| OG expression | `orthogroups/expression/tpm.tsv.zst` |
| KO expression | `kegg/ko_tpm_sum.tsv.gz` |
| Trimmed OG alignments | `orthogroups/alignments/*.faa.zst` |
| Per-copy weights | `tpm=` in each FASTA header |
| Species tree | `phylogeny/<tree>/species_tree.nwk` |
| Dated tree, when enabled | `phylogeny/<tree>/dating/species_tree.dated.nwk` |

The `all` target creates the PhenoRadar metadata after the enabled contrast
branches finish. `species` identifies a sample in PhenoRadar inputs and in tree
tips. Keep repeated samples of a species in the same validation group.

This development layout requires Zstandard support in the downstream
reader. The `species` column is the analysis sample ID, including the run
accession. Use this key for all joins.

## Names for the Rust workflow

Prepare the name tables once for a dataset, including an existing dataset.
Use the same node and reference release as the OG assignments. For example,
run the following from the project root.

```sh
ODB_DATA=resources/orthodb/v12.2_3193/odbmapper/odb12v2/data/odb12v2
python workflow/scripts/prepare_phenoradar_annotations.py \
  --odb-descriptions "$ODB_DATA/og_descriptions_tsv/3193.tsv" \
  --orthodb-release v12.2 --download-kegg-names --out annotations
```

This writes `orthodb/orthogroups.tsv`, three KEGG name tables and
`name_provenance.json` with source and product checksums. Existing name
tables are protected. Keep `kegg/*_names.tsv` with the corresponding
KEGG membership files. Use `orthogroup_names: annotations/orthodb/orthogroups.tsv`
in the PhenoRadar run YAML for either mode.

Omit `--download-kegg-names` for OrthoDB alone. For offline KEGG use
`--kegg-lists DIR` containing the raw [KEGG list](https://www.kegg.jp/kegg/rest/keggapi.html)
responses `ko.tsv`, `module.tsv` and `pathway.tsv`. Preserve this snapshot
when reusing a run. Name updates leave the original memberships unchanged.

## Cell-type CPM for the Rust workflow

Run this optional step once per atlas, independently of the cohort or fit.
It requires Python with NumPy and h5py (`conda install -c conda-forge numpy h5py`).
Use a new output directory.

```sh
python workflow/scripts/prepare_cell_type_cpm.py \
  --h5ad atlas.h5ad --gene-to-orthogroup gene_to_orthogroup.tsv.gz \
  --out annotations/atlas
```

- Supply raw counts in `X` or use `--counts-layer counts` for `layers/counts`.
  Dense, CSR and CSC matrices can contain individual cells or pseudobulk rows.
- The mapping TSV or TSV.gz needs `gene_id` and `orthogroup`. Match the unique
  H5AD variable names exactly and use the same OG level and release as the fit.
  Duplicate pairs count once. A gene assigned to multiple OGs counts in each.
- Labels come from `obs.cell_type` by default. Override with `--cell-type-col`.
  Blank and unknown labels are omitted by default. Repeat `--cell-type NAME`
  to choose a subset in order.

For each cell type, counts are pooled across observations before normalization.
OG CPM is one million times the sum for its mapped genes divided by the total
for **all** genes, including unmapped genes. Unmatched OGs and cell types with
zero library size are omitted. Measured zero counts stay zero.

Use the result in either PhenoRadar mode. Paths are relative to the run YAML.

```yaml
enrichment:
  cell_type_cpm: annotations/atlas/cell_type_cpm.tsv
```

Check `cell_type_summary.tsv` for library sizes, mapped counts and inclusion.
`n_obs` counts input rows, which can already be pooled. The accompanying
`cell_type_provenance.json` records the matrix, labels, mapping coverage and
input and output checksums.

## Expression settings

```yaml
data:
  metadata_path: results/leaf/downstream/c4/metadata/species_metadata.tsv
  tpm_path: results/leaf/downstream/c4/orthogroups/expression/tpm.tsv.zst
  species_col: species
  feature_col: orthogroup
  value_col: tpm
```

OG `tpm` is rescaled over genes assigned to OGs. For KO expression,
use `kegg/ko_tpm_sum.tsv.gz`, `feature_col: ko`, and `value_col: tpm_sum`.
KO values sum renormalized OG `tpm`, using all OG-assigned sequences as the
normalization basis.
Use matching [orthogroup annotations](https://github.com/mkrg01/phenoradar/blob/main/docs/data-format.md#orthogroup-annotations)
with OG features, or leave `data.orthogroup_annotation_path` unset.

Absent sample–feature coordinates are filled with zero by default in PhenoRadar.
With supported models, set `preprocess.expression.absent_feature_fill: nan` to
keep them missing. Use the long tables to preserve the distinction between an
absent coordinate and an observed zero. See [TPM interpretation](outputs.md#tpm-interpretation)
and the [PhenoRadar data format](https://github.com/mkrg01/phenoradar/blob/main/docs/data-format.md#expression-tsv).

## Amino acid inputs

```yaml
data:
  feature_mode: amino_acid
  metadata_path: results/leaf/downstream/c4/metadata/species_metadata.tsv
  alignment_dir: results/leaf/downstream/c4/orthogroups/alignments
preprocess:
  amino_acid:
    aggregation: tpm_weighted_frequency
```

These files require a reader that supports Zstandard streams and FASTA
headers like `>Plant_one_DRR123_g42 tpm=0.125`. Split the header at the
first whitespace to obtain the sequence ID. The tag holds original MinTx
group TPM for this copy. Preserve zeros and reject missing, duplicate,
negative or nonfinite values for weighted aggregation. See
`run.json` → `phenoradar_inputs` for the layout version and path conventions.
The Rust reader is developed separately.

## Validation groups

With one contrast branch, use `contrast_pair_id` for contrasting sister-clade
pairs or `phylogenetic_block_id` for [phylogenetic blocks](contrast_pairs.md#phylogenetic-blocks).
With several branches, use a suffixed column such as `contrast_pair_id_all` or
`phylogenetic_block_id_phenotyped`. Unassigned samples have blank IDs.
`trait_clade_id` identifies the same-state clade shown on the tree. When several
trees contribute metadata, this column has the corresponding tree suffix.
Use the species tree and group IDs from the same branch to keep the IDs in
ascending order down the PhenoRadar tree heatmap.

The combined metadata copies `representative` (the selected sample ID) and
`is_representative` (1 or 0) from each branch's `contrast/species_metadata.tsv`.
`representative_pair_id` contains the pair ID only for the selected sample
on each side of a contrast pair. All three columns follow the same tree suffix
rule as `trait_clade_id`. Older sources without these annotations leave them blank.

For fixed representatives in PhenoRadar, set
`sampling.training_subset_col: representative_pair_id`. For a random sample
per side, use `contrast_pair_id` with `strategy: group_balanced` and
`max_samples_per_trait_state_per_group: 1`. Keep the same split group for
both. A nonempty-value filter on `is_representative` would also include zeros.

For leave-one-group-out validation on phylogenetic blocks:

```yaml
data:
  contrast_group_col: phylogenetic_block_id
split:
  group_col: phylogenetic_block_id
  outer_cv_strategy: logo
```

Using the same column in both settings sends labeled samples with blank groups to
`external_test` and makes contrast-aware ranking use the blocks. For taxonomic
holdouts, set `split.group_col` to `family` or `order` and review
missing group labels before running. See [PhenoRadar's split rules](https://github.com/mkrg01/phenoradar/blob/main/docs/data-format.md#metadata-tsv).

## Verify completed outputs

```bash
./run_analysis.sh status --analysis results/leaf/downstream/c4 --verify
```

Verification checks the recorded files and consistency of the completed
analysis. It can read large tables. Use plain `status` for job progress.
