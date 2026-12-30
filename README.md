# phenoradar_prep

Build a reusable RNA-seq database and prepare cross-species expression,
protein alignments and phylogenetic groups for [PhenoRadar](https://github.com/mkrg01/phenoradar).

[Install](docs/running.md) · [Quick start](docs/quickstart.md) · [Documentation](docs/index.md) · [Cite](docs/reference/citations.md)

## How it works

A **build** assembles and quantifies each run with MinTx, checks marker
completeness and maps proteins to OrthoDB orthogroups (OGs). An **analysis**
selects samples from that database. You can check the tree before assigning
traits, then use the same database for several traits.

```mermaid
flowchart LR
    A[RNA-seq runs] --> B[MinTx and sample QC]
    B --> C[OrthoDB mapping]
    C --> D[(Reusable database)]
    D --> E[OG expression and alignments]
    D --> F[Species tree and taxonomy QC]
    D --> G[Functional annotation]
    F --> H[Contrast pairs and blocks]
    I[Optional traits] --> H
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
