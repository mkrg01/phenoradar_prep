# Sample processing

[Methods](index.md) · [Build guide](../guide/building.md) · [Installation](../running.md)

Each run is assembled and quantified independently. The supplied configuration
uses MinTx 0.7.9 and cdskit 0.27.0. Check each run's generating versions in
`database/sample_processing.tsv`, especially after [reuse](../guide/reuse.md).

See [read selection](../mintx.md#read-sources) for source priority, Full/Lite fallback
and local archive handling.

## Representative CDS and completeness

One CPU per sample is the default. `mintx.max_reads` counts individual reads.
The default `null` processes the entire library. Use the same settings for all
samples in an analysis.

1. `mintx assemble` groups transcripts and chooses representatives with its
   standard settings. The reported `TPM` covers each representative group,
   including expression from its other isoforms. `RepresentativeTPM` is unused.
2. cdskit 0.27.0 runs `longestorf` and `pad` on those representatives.
   MinTx `tx42` becomes `<sample_id>_g42` in the CDS and abundance table.
3. `mintx completeness` estimates marker recovery on the resulting CDS.
   The score is `(S + D) / n`, where S and D count complete single-copy and
   duplicated markers and n is the total number of markers.
   These are MinTx estimates, distinct from BUSCO program scores. A marker
   with several fragment hits counts once as fragmented. Only single-copy
   complete markers contribute sequences to tree inference.
4. Only samples at or above `mintx.completeness_threshold` (default 0.5)
   proceed to translation and mapping. Inspect `qc/completeness.tsv`.
   An all-fail build stops before mapping and keeps its sample checkpoints.

`em_limit_warning=1` means at least one set of transcripts sharing reads did
not converge within the MinTx EM limit. The warning is recorded for review
and does not exclude the sample. See the [sample processing table](../reference/outputs.md#sample-processing-table).

Completeness cutoffs are fractions. `completeness_percent` in the exported
table is a percentage. Preserve `database/qc/completeness.tsv` for evidence
from samples that failed the cutoff.
