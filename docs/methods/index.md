# Methods and reporting

[Documentation](../index.md) · [Output fields](../reference/outputs.md) · [Citations](../reference/citations.md)

Use the saved settings and records for the run you report. These pages
describe the supplied defaults. Reused samples can have different generating
versions. Count biological species and sequencing runs separately.

## From reads to a database

Paths are relative to the build directory unless indicated.

| Report | Evidence |
| --- | --- |
| [Selection](../../datasets/README.md#selection-policy), source accessions and exclusion reasons | `database/source_metadata.tsv`, `database/excluded_runs.tsv`, `taxonomy_selection.json` |
| [Assembly and quantification](sample_processing.md), read source, Full/Lite/FASTQ, read limits and EM warnings | `database/sample_processing.tsv`, `build.json` |
| Marker lineage, completeness criterion and screened samples | `database/qc/completeness.tsv`, `database/manifest.json` |
| [OrthoDB release and mapping clade](../reference/databases.md#orthodb-reference) | `database/odb/snapshot.json`, `database/sample_processing.tsv` |
| Optional [sequence screen](taxonomy_qc.md#sequence-votes), reference, thresholds and unresolved cases | `summary.tsv`, `loci.tsv.gz` and `provenance.json` in `database/qc/taxonomy/` |

## From a database to a cohort

Paths are relative to the analysis directory. For tree-specific records,
`<tree>` denotes a directory under `phylogeny/`.

| Report | Evidence |
| --- | --- |
| Analysis settings, software and input checksums | `run.json`, `pipeline.yaml`, `completed.json` |
| [Sample selection](../reference/inputs.md#species-selection) and optional traits | `metadata/selection.json`, `metadata/samples.tsv`, `metadata/species_trait.json` |
| [Inference and rooting](phylogeny.md), marker coverage, models and outgroup | `phylogeny/<tree>/species_tree.json`, `species_coverage.tsv` and `rooting/outgroup.json` in the same tree directory |
| Applied sequence cutoff and decisions | `analysis.yaml`, `input/qc_history.tsv` when screened |
| [Tree QC](taxonomy_qc.md#unrooted-tree-comparisons), exclusions by stage and retained counts | `metadata/sample_qc.tsv`, `metadata/qc_summary.tsv`, `phylogeny/all/taxonomy_check/summary.json` |
| [Expression and alignments](expression.md), normalization and occupancy | `orthogroups/expression/mapping_qc.tsv`, `orthogroups/alignments/occupancy.tsv` |
| [Functional annotation](annotation.md), reference and ambiguity policy | `kegg/provenance.json`, `kegg/mapping_qc.tsv`, `mapman/provenance.json` |
| [Dating](dating.md), calibration choices and fit | `phylogeny/<tree>/dating/provenance.json`, `angiocal/fossils.tsv` or `timetree/calibrations.tsv` under that tree |
| [Pairs and blocks](contrast_pairs.md), sample counts and trait balance | `phylogeny/<tree>/contrast/summary.json`, `metadata/species_metadata.tsv` |

Only enabled stages generate their reports. If traits arrive after QC, join
them to the original sample decisions using [stable IDs](../reference/inputs.md#identifiers).
Keep unknown labels separate. Record trait sources with the external trait
table. The workflow records the supplied file and column.
