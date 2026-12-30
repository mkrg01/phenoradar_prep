# Sequence and tree taxonomy checks

[Methods](index.md) · [Run and review QC](../guide/taxonomy_qc.md)

## Sequence votes

Assess ranks from genus towards order. At the first rank with at least
50 comparable loci, divide the votes supporting the registered taxon by
the total comparable votes at that rank. Flag a run if this share is
**strictly below 0.10**. All alternatives count together. The analysis
applies its cutoff to exact stored vote fractions before tree inference.
Changing the minimum locus count requires a standalone screen because it
can change the assessment rank. In `summary.tsv`, `registered_support` is this share,
`discordance_support` combines alternatives and `support` reports only
the leading alternative.

A run with too few comparisons remains eligible. `no_reference` indicates
no eligible reference for the reported taxon. Other inconclusive runs receive
`insufficient_comparison`. Support is `NA` for zero comparable loci.

### Kew Angiosperms353

Kew names are matched case-insensitively to NCBI scientific names and synonyms,
with merged TaxIDs resolved and candidates restricted to the queried rank within
Embryophyta (TaxID 3193). Matching tries species, then genus, then Kew family
annotations when the preceding rank has no eligible match. Multiple candidates
are assigned to their lowest common ancestor. References contribute only at
that node or above. Unmatched references and assignments above order are omitted.

Captus uses one Scipio pass to recover loci from single contigs. Loci with
multiple distinct retained copies are omitted. MMseqs2 searches corresponding
loci. For each locus and rank, the highest-scoring alignment is retained within
each taxon. The reported taxon is compared with the alternative taxa having the
highest raw score, using the same unambiguous A/C/G/T positions. Comparisons
require at least 150 positions covering 70% of the query CDS. The highest
sequence identity wins one vote. Tied taxa share the vote equally. Named
intermediate ranks between genus and order are included.

References from the query's sequencing run or species are eligible. Reference
assignments are shared across batches, and higher-rank comparisons reuse the
same sequence searches.

### OrthoDB/BUSCO

For each OrthoDB group, only assemblies with one member contribute a sequence.
Identical proteins from different species are retained. Within the lineage the
screen selects one assembly per NCBI species, preferring the most single-copy
markers. Query markers come from compatible MinTx or BUSCO tables, or from
BUSCO runs on proteins translated from the saved CDS. Each marker compares
amino-acid identity over at least 50 shared residues and 70% of the query.
Ties cast no vote. Assessment considers genus, family, and order.

## Unrooted tree comparisons

For each rank, omit unannotated tips and compare each registered taxon with
both sides of every edge of the unrooted tree. Minimize the number of tips in
the symmetric difference. A candidate must disagree with **every** optimal
split, and every optimum must match at least three distinct biological species.
Jaccard similarity is diagnostic only.

Protect a candidate at this rank if it belongs to a side containing only its
registered taxon and at least two distinct species. This can protect a subset
of a taxon. Inspect these groups for shared mislabels. A disagreement can also
reflect incomplete sampling, taxonomy or tree error. Each sample is one tip,
including when the same species has multiple runs.

The default ranks are family, subfamily, tribe, subtribe and genus. Only
individual candidates at configured exclusion ranks on the `all` tree
are removed. Prune once, preserving path lengths and dropping internal support
on contracted trees. No tree is re-estimated. Marker alignments and gene trees
retain the original inference inputs.
