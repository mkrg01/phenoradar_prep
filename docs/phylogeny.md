# Check phylogeny inputs and results

[Tree example](guide/analysis.md) · [Inference and rooting](methods/phylogeny.md)

## Inputs

MinTx marker calls are stored in BUSCO table format alongside their CDS. Full tables
must contain `Busco id`, `Status`, `Sequence`, `Score`, and `Length`, a lineage
header, and the same complete marker-ID set. Counts-only summaries and genome-mode
tables are unsupported.

Original CDS must be oriented, in-frame, and match BUSCO hits. A hit such as
`Species_run_g123:60-698` resolves to `Species_run_g123`. The full original CDS
is translated. Missing or ambiguous IDs stop extraction.

Use exactly one table per sample. Supported paths under the marker directory
are `{species}.busco.full.tsv`, `{species}.tsv`, `{species}/full_table.tsv`
and `{species}/run_{lineage}/full_table.tsv`, optionally with a `.gz` suffix.

## Outputs

Inspect the tree directory under `phylogeny/` in the analysis.

| Output | Review |
| --- | --- |
| `species_tree.nwk`, `species_tree.json` | Rooted tree and inference provenance |
| `species_coverage.tsv` | Retained loci per sample. Every selected sample must appear |
| `selection/`, `rooting/`, `plan/` | Sample selection, outgroup, and marker choices |
| `species/*.json`, `alignments/*.json` | Sequence and alignment QC |
| `alignments/*.faa`, `*.columns.tsv` | Trimmed alignments and final-to-raw column positions |
| `gene_trees/`, `gene_trees.nwk`, `gene_trees.json` | Locus trees and diagnostics |

For a missing executable, check the matching [workflow image](running.md#workflow-image).
If the root is ambiguous, review the [outgroup](methods/phylogeny.md#rooting).
