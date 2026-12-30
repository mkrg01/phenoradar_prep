# phenoradar_prep

phenoradar_prep converts RNA-seq reads from multiple species into orthogroup
expression tables and amino-acid alignments for [PhenoRadar](https://github.com/mkrg01/phenoradar).

## Workflow

Start with a [sample table](docs/reference/inputs.md) listing species names,
NCBI TaxIDs and RNA-seq run accessions. For local reads, include FASTQ or SRA
file paths. You can reuse the database and any [Kew or OrthoDB screening
results](docs/guide/taxonomy_qc.md) across analyses.

![Build a reusable database with MinTx and OrthoDB, select samples using quality checks and the species tree, then export metadata, expression and alignments for the retained samples.](docs/images/workflow.svg)

You can review the species tree before adding a binary trait. The workflow
then adds contrast pair and phylogenetic block IDs to the
[sample metadata](docs/guide/phenoradar.md). KEGG annotation and tree dating
are optional.

[Install](docs/running.md) · [Quick start](docs/quickstart.md) · [Documentation](docs/index.md) · [Cite](docs/reference/citations.md)
