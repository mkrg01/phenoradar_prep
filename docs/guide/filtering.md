# Exclude species or export a subset

[Documentation](../index.md) · [PhenoRadar inputs](../guide/phenoradar.md)

For a new analysis, set `exclude_species` in `config/analysis.yaml`. Biological
species IDs exclude all their samples. Exact sample IDs exclude only that sample.
Exclusions apply before computation, including tree inference.

```yaml
exclude_species:
  - Lespedeza_davurica
  - Cleistogenes_squarrosa
```

To exclude runs from future builds, use the
[accession list](../guide/building.md#manually-excluding-unusable-accessions).

## Export from completed results

`filter_species` creates a subset without repeating the analysis. Save an
`exclude_species` list in `config/export_exclusions.yaml`, using exact sample IDs
from the source `metadata/samples.tsv`. This low-level command does not expand
biological species IDs. List every sample to exclude.

```bash
./run_pipeline.sh --cores 1 --resources mem_gb=8 \
  --configfile results/leaf/downstream/carnivory/pipeline.yaml config/export_exclusions.yaml -- filter_species
```

Use `filtered/` under the source analysis. Reruns read the unchanged source.
To recreate deleted exports, add `--forcerun filter_species` before `--`.

## What the export contains

| Output under `filtered/` | Contents |
| --- | --- |
| `metadata/`, `excluded_samples.tsv` | Retained metadata and excluded samples |
| `proteins/` | Links to retained proteins |
| `orthogroups/`, `kegg/` | Subset mappings, expression, alignments, and QC |
| `phylogeny/all/` | Pruned species/gene trees, alignments, and dated tree |
| `phylogeny/{all,phenotyped}/contrast/` | Recomputed pairs when source records are complete |
| `manifest.json` | Exported/skipped sections and checksums |

Representative results, phenotyped inference files, and taxonomy reports stay
in the source. Completed phenotyped trees can still supply new pairs.

Expression values and feature axes are preserved, including KO zeros versus
unavailable values. KO labels retain their original representative metadata,
even if a donor sample is excluded. Alignments keep all columns. Empty OGs are
omitted and listed in `filter_qc.json`.

Pruned trees preserve path lengths but are not new inference or dating estimates.
Internal supports are removed. Removing the outgroup marks the root for review
in `pruning.json`. No new root is chosen. Pair IDs may change. Keep source files
available for linked proteins, metadata, and original calibration records.

## Defer functional analysis

For a large analysis, request the [review target](analysis.md#targets)
first. The direct subset exporter accepts `--defer-derived` to omit existing
OG alignments and KEGG products. After reviewing the cohort, run the enabled
functional branches in a clean output directory.

```bash
./run_pipeline.sh --final-cohort --cores 32 --resources mem_gb=128 \
  --configfile PATH/pipeline.yaml \
  --config cohort=PATH/filtered source_analysis=PATH \
  -- all
```

Replace `PATH` with the original analysis directory. For the full cohort use
`cohort=PATH` and omit `source_analysis`. This recalculates occupancy and
selects donors from the retained samples. Add `mapman_enabled=true` under
`--config` only if you intend to [upload proteins to Mercator](annotation.md).
