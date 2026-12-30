# phenoradar_prep

Build a reusable RNA-seq database and prepare inputs for cross-species
analyses in [PhenoRadar](https://github.com/mkrg01/phenoradar).

## Workflow

Start with RNA-seq reads from multiple species.
[AMALGKIT](https://github.com/kfuku52/amalgkit) helps you select runs by
species and tissue using metadata from the Sequence Read Archive (SRA).

![A reusable RNA-seq database supplies PhenoRadar inputs. Each of five species tree tips lines up with its trait value, pair and block IDs, orthogroup expression and aligned amino-acid sequence.](docs/images/workflow.svg)

The [outputs](docs/guide/phenoradar.md#input-files) include a species tree,
sample metadata, orthogroup expression tables (TPM) and amino-acid alignments.
For binary traits, the metadata records trait values, contrast pair IDs
and phylogenetic block IDs.

[Install](docs/running.md) · [Quick start](docs/quickstart.md) · [Documentation](docs/index.md) · [Cite](docs/reference/citations.md)
