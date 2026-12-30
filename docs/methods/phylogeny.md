# Species trees from single-copy markers

[Methods](index.md) · [Tree files](../phylogeny.md) · [Dating](dating.md)

Each selected sample contributes one tip, even when several runs represent
one biological species. Branch lengths are substitutions per site.
Use the `phylogeny_prepare` [target](../guide/analysis.md#targets) to check
the marker plan and rooting anchor before inference.

## Species sets

| Tree | Samples used |
| --- | --- |
| `all` | All samples passing analysis selection. No traits required |
| `phenotyped` | Selected samples with a known species trait |
| `representatives` | Known-trait samples reduced using the NCBI guide and MinTx marker completeness |

With [tree QC](../guide/taxonomy_qc.md), the all-sample tree determines exclusions
before any phenotyped selection. Use `[]` to disable inference.
Representative selection needs two observed trait states and at least four
representatives. See [selection details](../methods/contrast_pairs.md#representative-selection).
Dating and taxonomy checks support only `all` and `phenotyped`.

## Marker and sequence selection

Only unambiguous single-copy `Complete` hits are used. Duplicated, fragmented,
multiply reported hits and genes assigned to several markers are omitted.
Coverage counts distinct biological species, so extra samples do not inflate it.

| Setting under `phylogeny` | Default | Meaning |
| --- | --- | --- |
| `max_markers` | `null` | All eligible markers. A positive integer caps by species coverage, then BUSCO ID |
| `min_taxa` | `0.5` | Minimum fraction (0 to 1) of the tree's selected species represented per marker |
| `min_protein_length` | `100` | Minimum known amino acids per extracted/trimmed sequence |
| `max_unknown_fraction` | `0.05` | Maximum unknown fraction in prepared proteins |
| `trimal_mode` | `gappyout` | `gappyout` or `automated1` |

cdskit pads, masks, and translates CDS using the build's genetic code. Stops and
unresolved codons become X. Review padding in `species/*.json`. It can affect reading
frames. QC cannot verify ORFs or exclude paralogy.

FAMSA aligns proteins and trimAl selects columns with X treated as gaps.
Short sequences are removed after trimming. Species coverage is checked at
marker selection, before alignment, and after trimming and sequence filtering,
using all species selected for that tree as the denominator.
Variable and parsimony-informative site counts
are recorded for diagnosis. Gene trees require at least two tips for CASTLES-II
branch-length estimation. The complete analysis still requires at least four
species. The marker list is fixed at selection.

## Rooting

`phylogeny.outgroup` accepts `auto`, a species/sample ID, or a list of IDs.
Each selector expands to all selected samples of that biological species.
The complete group must lie on one side of a split in the molecular tree.
A nonmonophyletic group stops inference. No extra species are added.

With `auto`, the workflow first resolves a candidate split for ASTRAL.

1. To supply your own rooted Newick, set `inputs.rooting_guide` in the analysis
   YAML. Use species or sample IDs. The guide is copied into the analysis and
   takes precedence over taxonomy lookups.
2. Otherwise, a binary root in the frozen NCBI guide supplies the split.
3. For an unresolved NCBI root, scientific names are sent to OpenTree and
   TimeTree. OpenTree uses unique OTT IDs and checks available NCBI TaxIDs.
   TimeTree uses unique exact names. Successful splits are cached in
   `rooting/*.split.json` for the same selection.

Partial guides need at least three matched species spanning both original root
branches. Unmatched samples stay in the molecular tree. ASTRAL uses the most
complete sample on the smaller matched side of the first usable guide.
Explicit outgroups bypass guides and use the first sample in sorted order.

After inference, every usable guide must identify the same unique edge.
An ambiguous or conflicting root stops the workflow. Check `rooting/anchor.json`
and the rooting logs, then supply a reviewed guide or an explicit outgroup.
`rooting/outgroup.json` records the final split.

Rooting preserves topology and branch lengths, splitting a new root edge
at its midpoint. The ASTRAL anchor can affect branch lengths. Keep
`rooting/astral.nwk` and `rooting/astral.json` for the original estimates.

## Inference

VeryFastTree uses double precision and `-lg -gamma` (LG+CAT search with Gamma20
length rescaling), reporting SH-like local support. ASTRAL-IV reports local
posterior probabilities and CASTLES-II substitution lengths. Both use seed
`12345`. VeryFastTree defaults to one thread for reproducible topology searches.

Check the [tree files and diagnostics](../phylogeny.md#outputs) for each branch.
Review coverage and rooting before interpreting the tree. Missing data,
gene-tree error, paralogy, and model assumptions affect the estimates.

[OG alignments](expression.md#protein-alignments) contain all mapped
copies and are independent of single-copy marker selection.
