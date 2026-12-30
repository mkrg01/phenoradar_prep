# phenoradar_prep

Build a reusable RNA-seq database and prepare orthogroup (OG) expression,
protein alignments and phylogenetic groups for [PhenoRadar](https://github.com/mkrg01/phenoradar).

[Install](docs/running.md) · [Quick start](docs/quickstart.md) · [Documentation](docs/index.md) · [Cite](docs/reference/citations.md)

## How it works

A **build** saves MinTx assemblies, expression estimates, OrthoDB mappings
and optional taxonomy checks. Each **analysis** selects samples from the
database. You can review the tree before assigning traits.

```mermaid
flowchart TD
    A[RNA-seq runs] --> B[MinTx assembly and completeness QC]
    B --> C[OrthoDB mapping]
    B -.-> D[Kew or OrthoDB screening]
    C --> E[(Reusable database)]
    D --> E
    E --> F[Sample selection]
    F --> G[Marker alignments and species tree]
    G --> H[Tree QC]
    H --> I[Retained samples]
    F -. Skip tree .-> I
    I --> J[OG expression and alignments]
    I --> K[Functional annotation]
    I --> L[Tree dating]
    I --> M[Contrast pairs and blocks]
    N[Optional traits] --> M
```

## Quick start

Use a Linux x86-64 cluster with Conda, Apptainer or Singularity, and Slurm
or AGE. After [installation](docs/running.md), preview one public run
from the repository root.

```bash
./run_build.sh plan --metadata examples/minimal/metadata.tsv
```

Check `reports/plan/plan.tsv`. The preview submits no jobs. Follow the
[one-run example](docs/quickstart.md) to build the database and export OG
expression without a trait file.

## Next steps

- [Use your own reads](docs/guide/building.md) or [select a curated dataset](datasets/README.md).
- [Infer a tree and add traits](docs/guide/analysis.md) or [reuse a database](docs/guide/reuse.md).
- [Review sample exclusions](docs/guide/taxonomy_qc.md) and [open results in PhenoRadar](docs/guide/phenoradar.md).
- [Report methods and versions](docs/methods/index.md) or [check release compatibility](CHANGELOG.md).
