# phenoradar_prep

[![Tests](https://github.com/mkrg01/phenoradar_prep/actions/workflows/container.yml/badge.svg?branch=main&event=push)](https://github.com/mkrg01/phenoradar_prep/actions/workflows/container.yml?query=branch%3Amain+event%3Apush)
[![Release](https://img.shields.io/github/v/release/mkrg01/phenoradar_prep?label=Release)](https://github.com/mkrg01/phenoradar_prep/releases/latest)
[![License](https://img.shields.io/github/license/mkrg01/phenoradar_prep?label=License)](LICENSE)
[![Last commit](https://img.shields.io/github/last-commit/mkrg01/phenoradar_prep/main?label=Last%20commit&color=64748b)](https://github.com/mkrg01/phenoradar_prep/commits/main/)

Build a reusable RNA-seq database and prepare inputs for cross-species
analyses in [PhenoRadar](https://github.com/mkrg01/phenoradar).

## Workflow

![A reusable RNA-seq database supplies PhenoRadar inputs. Each of five species tree tips lines up with its trait value, pair and block IDs, orthogroup expression and aligned amino-acid sequence.](docs/images/workflow.svg)

The workflow uses [AMALGKIT](https://github.com/kfuku52/amalgkit) to search
the Sequence Read Archive (SRA) for RNA-seq runs and generate a sample table.
For each selected run, [MinTx](https://github.com/kfuku52/mintx) automatically
downloads the reads, assembles transcripts and estimates their abundance.
Predicted proteins are then mapped to [OrthoDB](https://www.orthodb.org/)
orthogroups, and expression is aggregated within each group.

The [outputs](docs/guide/phenoradar.md#input-files) include a species tree,
sample metadata, orthogroup expression tables (TPM) and amino-acid alignments.
For binary traits, the metadata records trait values, contrast pair IDs
and phylogenetic block IDs.

The workflow also supports [quality control](docs/guide/taxonomy_qc.md),
including assembly completeness assessment, taxonomic screening against
Kew Angiosperms353 or OrthoDB, and detection of taxonomic outliers in the
species tree.

[Install](docs/running.md) · [Quick start](docs/quickstart.md) · [Documentation](docs/index.md) · [Cite](docs/reference/citations.md)
