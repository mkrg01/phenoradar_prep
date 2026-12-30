# phenoradar_prep

phenoradar_prep converts RNA-seq reads from multiple species into orthogroup
expression tables and amino-acid alignments for [PhenoRadar](https://github.com/mkrg01/phenoradar).

[Install](docs/running.md) · [Quick start](docs/quickstart.md) · [Documentation](docs/index.md) · [Cite](docs/reference/citations.md)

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

## Estimate orthogroup expression from one RNA-seq run

After [installation](docs/running.md), build a database from one *Croton tiglium*
sample ([SRR6239848](examples/minimal/metadata.tsv)). Run these commands from
the repository root.

```bash
./run_build.sh submit --metadata examples/minimal/metadata.tsv --name demo
./run_build.sh status --build results/demo
```

Once the build finishes, export expression in transcripts per million (TPM).
The [minimal configuration](examples/minimal/analysis.yaml) requires no trait
data or species tree.

```bash
./run_analysis.sh submit --build results/demo --config examples/minimal/analysis.yaml --name expression
./run_analysis.sh status --analysis results/demo/downstream/expression
```

The table at `results/demo/downstream/expression/orthogroups/expression/tpm.tsv.zst`
contains the sample ID, orthogroup ID and TPM for each observed orthogroup.
