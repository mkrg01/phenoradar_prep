# phenoradar_prep

Build a reusable RNA-seq database and prepare inputs for cross-species
analyses in [PhenoRadar](https://github.com/mkrg01/phenoradar).

## Workflow

Use AMALGKIT to [retrieve public RNA-seq metadata](datasets/README.md),
[integrate private FASTQ files](docs/reference/inputs.md#file-formats), or combine both.

![A reusable RNA-seq database supplies PhenoRadar inputs. Each of five species tree tips lines up with its trait value, pair and block IDs, orthogroup expression and aligned amino-acid sequence.](docs/images/workflow.svg)

Sister clades with opposite states of a binary trait form a contrast pair.
A [phylogenetic block](docs/methods/contrast_pairs.md#phylogenetic-blocks)
is the largest clade containing exactly one such pair. Here, the first
sample is unpaired but belongs to block 1.

[Install](docs/running.md) · [Quick start](docs/quickstart.md) · [Documentation](docs/index.md) · [Cite](docs/reference/citations.md)
