# Tree-based taxonomy QC

[Documentation](index.md) · [Sequence screening](taxonomy_screening.md) · [Species filtering](species_filter.md)

The supplied analysis config checks the inferred species tree against the frozen
NCBI taxonomy. The optional Kew or OrthoDB sequence screen is a separate,
earlier step. Use its filtered database to carry the sequence decisions forward.

## Run without traits

Set `inputs.species_trait: null`, select `phylogeny.trees: [all]` and disable
`phylogeny.contrast_pairs.enabled` for a trait-free analysis. To run through
tree QC alone, submit the prepared analysis with the following target.

```bash
./run_analysis.sh submit --analysis results/leaf/downstream/review --target taxonomy_check
```

```yaml
phylogeny:
  trees: [all]
  taxonomy_check:
    enabled: true
    ranks: [family, subfamily, tribe, subtribe, genus]
    exclude_ranks: [family]
    plots: false
```

Only the `all` tree determines exclusions. Any individual candidate at a listed
exclusion rank is removed. Set `exclude_ranks: []` to report all candidates and
keep every sample. The optional `phenotyped` tree is assessed for review only.
When both trees are requested, phenotyped selection uses the retained samples.

## Method

For each rank, omit unannotated tips and compare each registered taxon with
both sides of every edge of the unrooted tree. Minimize the number of tips in
the symmetric difference. A candidate must disagree with **every** optimal
split, and every optimum must match at least three distinct biological species.
Jaccard similarity is reported for reference.

Protect a candidate at this rank if it belongs to a side containing only its
registered taxon and at least two distinct species. This can protect a subset
of a taxon. Inspect these groups for shared mislabels. A disagreement can also
reflect incomplete sampling, taxonomy or tree error. Each sample is one tip,
including when the same species has multiple runs.

## Results

Under `phylogeny/all/taxonomy_check/` the following tables describe the input
tree before pruning. A tip can be an outlier in its own group and an intruder
in another group. A focal taxon is the group being assessed.

| File | Contents |
| --- | --- |
| `taxon_results.tsv` | Distances, ties, minimum overlap and Jaccard similarity |
| `candidates.tsv` | Individual conflicts with roles, runs and rank decisions |
| `protected_groups.tsv` | Maximal pure groups containing protected candidates |
| `samples.tsv`, `excluded_samples.tsv` | Decisions per run and excluded subset |
| `taxonomy.tsv`, `rank_status.tsv` | Registered labels and assessment by rank |
| `summary.json` | Input checksums, settings, method and counts |

Enable `plots` for annotated PDF and SVG cladograms under `ranks/<rank>/`.
The source tree is kept under `phylogeny/all/before_taxonomy/`. The published
`phylogeny/all/species_tree.nwk` and `metadata/samples.tsv` contain the same
retained samples. Pruning preserves path lengths and drops internal supports
on contracted trees. Gene trees and marker alignments retain their original
inference inputs. There is no second inference or iterative exclusion. If one
entire side of the root disappears, review the outgroup before dating or pairing.

Use `metadata/sample_qc.tsv` to join traits later by species or run. It includes
earlier exclusions recorded in the input database. Sequence-screen fields are
blank when no evidence was supplied. `metadata/qc_summary.tsv` gives sequential
run counts. Expression, mapping, alignments, dating and contrast analyses use
the retained cohort. The input database stays unchanged.
