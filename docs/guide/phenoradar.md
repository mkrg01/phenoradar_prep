# Use outputs in PhenoRadar

[Documentation](../index.md) · [Output reference](../reference/outputs.md) · [PhenoRadar](https://github.com/mkrg01/phenoradar)

Use a version that reads Zstandard-compressed tables and FASTA.
Check `run.json` → `phenoradar_inputs` for the layout and paths.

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

## Expression settings

Use `tpm` for OGs and `tpm_sum` for KOs. Preserve measured zeros and
distinguish them from missing sample–feature combinations. See
[normalization](../methods/expression.md#tpm-interpretation).

## Amino acid inputs

In `>Plant_one_DRR123_g42 tpm=0.125`, the first token identifies the
copy and `tpm` gives its original group TPM. Preserve zeros and reject
missing, duplicate, negative or nonfinite weights.

## Validation groups

With one contrast branch, use `contrast_pair_id` for contrasting sister-clade
pairs or `phylogenetic_block_id` for [phylogenetic blocks](../methods/contrast_pairs.md#phylogenetic-blocks).
With several branches, use a suffixed column such as `contrast_pair_id_all` or
`phylogenetic_block_id_phenotyped`. Use the matching tree and check for blank
IDs on unassigned samples. `trait_clade_id` identifies the same-state clade.
`representative` and `is_representative` identify its display sample.

Select nonempty `representative_pair_id` for one sample per side of a pair.
`is_representative` can also mark unpaired clades. Review block sizes and
trait balance before grouped validation.

## Optional name tables

Match the release and clade used for mapping. From the repository root run

```sh
ODB_DATA=resources/orthodb/v12.2_3193/odbmapper/odb12v2/data/odb12v2
python workflow/scripts/prepare_phenoradar_annotations.py \
  --odb-descriptions "$ODB_DATA/og_descriptions_tsv/3193.tsv" \
  --orthodb-release v12.2 --download-kegg-names --out annotations
```

Keep `orthodb/orthogroups.tsv`, the KEGG name tables and `name_provenance.json`
with the corresponding membership data.

Omit `--download-kegg-names` for OrthoDB alone. For offline KEGG use
`--kegg-lists DIR` containing the raw [KEGG list](https://www.kegg.jp/kegg/rest/keggapi.html)
responses `ko.tsv`, `module.tsv` and `pathway.tsv`. Preserve this snapshot
when reusing a run. Name updates leave the original memberships unchanged.

## Optional cell-type CPM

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

Use `cell_type_cpm.tsv` for enrichment. Check `cell_type_summary.tsv` for
library sizes and `cell_type_provenance.json` for mapping and checksums.
