# Contrast pairs and phylogenetic blocks

[Methods](index.md) · [Trait example](../guide/analysis.md#add-a-trait)

NWKIT identifies sister clades with opposite observed states of a binary
trait. A trait clade is a maximal clade with one observed state. All members
on both sides of a contrast retain pair membership.

| Tree | Selection before pairing |
| --- | --- |
| `all` | Infer all selected samples, then prune missing-trait tips |
| `phenotyped` | Remove missing-trait samples before inference |
| `representatives` | Remove missing-trait samples and select NCBI representatives before inference |

All/phenotyped trees with zero or one observed state produce zero pairs.
Missing-trait samples keep empty pair IDs.

For `all` and `phenotyped`, assign pairs and blocks directly on the molecular
tree before choosing display representatives. Pair selection uses topology
and states without a branch-support cutoff. The number of pairs describes
sampled contrasts. Estimating independent origins requires a separate analysis.

## Representative selection

### Before tree inference

Representative inference requires exactly two observed states and at least four
representatives. It also works with pair selection disabled.

1. Group homogeneous trait clades on the NCBI guide and choose representatives
   by MinTx marker completeness, breaking ties with seed `12345`.
2. Resolve the outgroup and infer a BUSCO tree for those representatives.
3. Identify opposite-state sister trait clades and their blocks directly on the
   inferred molecular tree. Unresolved multiway cases remain unpaired.
4. Map original samples through the groups to their representatives and pairs.

Both trait states are reduced. A manual outgroup must belong to the selected
representatives. Review `phylogeny/representatives/selection/`.

### For summary figures

After pairing, figures show one sample per trait clade chosen by MinTx
marker completeness with seeded tie breaking. Membership is unchanged.

## Phylogenetic blocks

`phylogenetic_block_id` assigns the largest rooted clade containing one selected
contrast pair and no other selected pair. Start at each pair's common ancestor
on the input molecular tree, then ascend until the parent contains another
pair. Unpaired tips remain available during expansion. The exported
`trait_clade_tree.nwk` shows the same assignments using one display tip per trait
clade. The pair-only `contrastive.nwk` omits unpaired tips.

Blocks are disjoint and use the anchoring pair IDs. An added sample
can have a block ID and a blank original pair ID. Missing-trait
samples and branches outside the blocks have blank IDs. With a single
pair, its block can include the entire observed tree.

For leave-one-group-out validation, review the number of blocks and their
sample counts and label balance. A block can be much larger than
its anchor pair. See [PhenoRadar validation groups](../guide/phenoradar.md#validation-groups).

## Outputs and interpretation

Check `phylogeny/<tree>/contrast/` in the analysis directory.

| Output | Contents |
| --- | --- |
| `contrast_pairs.tsv` | Pair states, representatives, and counts |
| `species_metadata.tsv` | Traits, trait-clade membership, display representatives, and nullable pair/block IDs |
| `phylogenetic_blocks.tsv` | Anchoring pairs, block membership counts, and both trait-state counts |
| `trait_clade_tree.nwk`, `.all.tsv`, `.sampled.tsv` | One display tip per trait clade, plus full and sampled membership tables |
| `contrastive.nwk`, `.all.tsv`, `.sampled.tsv` | Representative views of pair candidates, including unresolved candidates |
| `phylogenetic_block_tree*.pdf`, `*.svg` | Rectangular, circular and summary views of block membership |
| `trait_membership.pdf`, `trait_membership.svg` | Sample counts and percentages by trait state |
| `summary.json` | Counts, settings, and provenance |

Each bar in `trait_membership.svg` includes every sample with that observed
state. **In a pair** includes all members of the contrasting clades.
**Block only** covers additional samples included by block expansion.
**Outside blocks** covers the remainder. The figure lists missing states
separately. When a segment is too narrow, the counts and percentages appear
below the bars in legend order.

The `all` target joins branch-specific assignments to
[PhenoRadar metadata](../guide/phenoradar.md#input-files).

IDs follow the displayed tip order from top to bottom. They are specific to
the tree and cohort and can change after [filtering](../guide/filtering.md).
Counts distinguish species (`n_species_*`) from sample tips (`n_samples_*`).
Plots use ages when available. Pair and block assignments always use the
molecular tree.

### Apply to saved results

To add block columns to an existing analysis with complete saved pairs,
trait-clade trees, metadata and summaries, run this in the
[dating environment](../../workflow/envs/dating.yaml).

```bash
python workflow/scripts/expanded_pair_clades.py --analysis results/leaf/downstream/carnivory
```

The separate `phylogenetic_blocks/` directory contains updated metadata, block
counts, plots and provenance. This export preserves original pairs and
expression files. Use `--outdir` for a different destination.
