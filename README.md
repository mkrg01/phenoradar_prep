# phenoradar_prep

phenoradar_prep converts RNA-seq reads from multiple species into orthogroup
expression tables and amino-acid alignments for [PhenoRadar](https://github.com/mkrg01/phenoradar).

## Workflow

Start with a [sample table](docs/reference/inputs.md) listing species names,
NCBI TaxIDs and RNA-seq run accessions. You can also supply local FASTQ or
SRA files. Build the database once and reuse it for different sets of samples
and traits.

```mermaid
flowchart TD
    A[RNA-seq reads and sample table] --> B[MinTx assembly, quantification<br/>and completeness QC]
    B --> C[OrthoDB mapping]
    B -.-> D[Optional Kew or OrthoDB screening]
    C --> E[(Reusable database)]
    D --> E
    E --> F[Sample selection]
    F --> G[Marker alignments and species tree]
    G --> H[Tree QC]
    H --> I[Retained samples]
    I --> J[Orthogroup expression<br/>and amino-acid alignments]
    I --> K[KEGG functional<br/>annotation]
    I --> L[Dated species tree]
    I --> M[Contrast pairs and<br/>phylogenetic blocks]
    N[Binary trait table] --> M
```

You can review the species tree before adding traits. With a binary trait,
the workflow adds contrast pair and phylogenetic block IDs to the
[sample metadata](docs/guide/phenoradar.md) for grouped validation in PhenoRadar.

[Install](docs/running.md) · [Quick start](docs/quickstart.md) · [Documentation](docs/index.md) · [Cite](docs/reference/citations.md)
