# Orthogroup expression and protein alignments

[Methods](index.md) · [PhenoRadar inputs](../guide/phenoradar.md)

## TPM interpretation

ODB-mapper assigns translated representative CDS to orthogroups at the
[chosen clade and release](../reference/databases.md#orthodb-reference).
Each gene's input abundance is the **MinTx group TPM** of its representative,
including the group's other isoforms.

The long table `orthogroups/expression/tpm.tsv.zst` contains `species`
(sample ID), `orthogroup` and `tpm`. Per-run tables retain the original sums.

- **`tpm_sum`** sums original gene TPM within each OG. Unmapped genes are omitted.
- **`tpm`** divides each OG sum by the total TPM of genes assigned to OGs in that
  run, then multiplies by one million. A run's mapped TPM fraction can shift
  all of its rescaled values. Review `mapping_qc.tsv` when comparing samples.

An absent long-table coordinate has no quantified target assigned to that OG
in the sample. A recorded zero means one or more assigned targets were
quantified with a total TPM of zero.

Duplicate gene/OG pairs count once. A quantified gene assigned to multiple OGs
stops aggregation. Duplicate targets, negative/nonfinite TPM, and no positive
retained TPM also cause errors.

For example, an OG with 20 original TPM in a run with 800,000 mapped TPM
has 25 rescaled TPM. [KO expression](annotation.md) sums these rescaled values.

## Protein alignments

FAMSA aligns all copies of each selected OG. `alignment.min_sample_fraction`
sets the occupancy threshold.

Occupancy is the fraction of selected sample IDs with at least one mapped
protein in the OG. Separate runs of the same species count separately. A
threshold of `0.5` keeps groups present in at least half the samples. Use `0`
to align all observed groups or `1` to require every sample. The cutoff applies
only to OG alignments.

The default trimAl mode is `gappyout`. Other choices are `automated1` and
`none`. Identical copies and singletons are retained. The standalone
alignment target includes a multi-OG gene in each assigned OG.

Under `orthogroups/alignments/`, `occupancy.tsv` lists selection decisions,
`provenance.json` records completed alignments and `{og}.faa.zst` holds
the aligned copies.

Headers have the form `>Plant_one_DRR123_g42 tpm=0.125`. Each mapped copy retains its original group TPM. trimAl
treats noncanonical residues as gaps while selecting columns and restores the
original characters in retained columns. Copies can become entirely gaps.
Positions refer to the trimmed alignment. For full-length coordinates, map a
reference protein back to that alignment.

The optional low-level Snakemake rule `merge_sequence_tpm` writes
`expression/sequence_tpm.tsv.gz`. Standard `all` and `alignments` targets
supply per-copy weights in FASTA headers.
