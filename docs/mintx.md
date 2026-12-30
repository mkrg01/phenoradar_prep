# MinTx sample jobs

Install [MinTx](https://github.com/kfuku52/mintx) in the host environment on Linux.
The build checks both executable versions and records their hashes. With Cargo installed, run

```bash
conda activate phenoradar_prep
cargo install --locked --git https://github.com/kfuku52/mintx --rev 1ae57ab9395ef5bd4fed8137880e4bac7a6bd5d7 --root "$CONDA_PREFIX" mintx
./run_build.sh fetch-software --config config/build.yaml
```

The host environment includes NCBI VDB. If needed, export `MINTX_VDB_LIBRARY`
as the absolute path to `libncbi-vdb.so` on the worker. Public FASTQ downloads
can run without VDB. Keep the host environment active for job submission.

## Read sources

`mintx.reads` is evaluated on the compute node. Private files take priority.

| Setting | Behavior |
| --- | --- |
| `auto` (default) | Local Full → public Full or FASTQ → local Lite → public Lite. |
| `local` | Local Full → local Lite. No network lookup for reads or experiment IDs. |
| `remote` | Public Full or FASTQ → public Lite. |
| `sra` | NCBI Full → NCBI Lite. |
| `ena`, `ddbj` | Request FASTQ only from the specified provider. |

MinTx chooses among NCBI Full and ENA/DDBJ FASTQ by estimated transfer time.
Lite is tried only if MinTx cannot find or download a normal input. This can
include a temporary outage. Invalid local files and assembly failures stop the
job. Reuse keeps the original input choice even if Full becomes available later.

For [NIG](https://sc.ddbj.nig.ac.jp/guides/Database/) supply the experiment
accession in `experiment`, `experiment_accession` or `experiment_id`. For example,
`DRX014496` resolves `DRR016127` under
`/usr/local/shared_data/dra/sra/ByExp/sra/DRX/DRX014/DRX014496/DRR016127/DRR016127.sra`.
The DRA mirror under `sralite/ByExp/litesra` can contain both formats. Workers
use `kar -t` (SRA Toolkit) to inspect physical quality columns in its `.sra`
files. Without `kar`, `auto` skips those ambiguous files and `local` reports an
error. With `auto`, a missing experiment accession may require a DDBJ metadata
request. Use `local` to prevent downloads.

On other systems, add absolute roots to `mintx.sra_roots`. Each can contain
`RUN.sra`, `RUN/RUN.sra`, or the ByRun/ByExp archive layout. Lite files may
end in `.sralite` or `.lite.sra`. For a private
SRA file set `private_file=yes` and `read1_path` only. For paired FASTQ,
supply both paths. Files must be visible to the worker.

## Processing and reuse

One CPU per sample is the default. `mintx.max_reads` counts individual reads.
The default `null` processes the entire library. Use the same settings for all
samples in an analysis.

1. `mintx assemble` groups transcripts and chooses representatives with its
   standard settings. The reported `TPM` covers each representative group,
   including expression from its other isoforms. `RepresentativeTPM` is unused.
2. cdskit 0.27.0 runs `longestorf` and `pad` on those representatives.
   MinTx `tx42` becomes `<sample_id>_g42` in the CDS and abundance table.
3. `mintx completeness` estimates marker recovery on the resulting CDS.
   The score is `(S + D) / n`. The estimator, lineage and digest are recorded.
   These are MinTx estimates, distinct from BUSCO program scores. A marker
   with several fragment hits counts once as fragmented. Only single-copy
   complete markers contribute sequences to tree inference.
4. Only samples at or above `mintx.completeness_threshold` (default 0.5)
   proceed to translation and mapping. Inspect `qc/completeness.tsv`.
   An all-fail build stops before mapping and keeps its sample checkpoints.

`em_limit_warning=1` means at least one set of transcripts sharing reads did
not converge within the MinTx EM limit. The warning is recorded for review
and does not exclude the sample. See the [sample processing table](outputs.md#sample-processing-table).

The database uses schema 6. Start from reads when switching from older builds.
For a different cutoff, create a new build with `reuse_from` pointing at the
MinTx database or its `build.json`. Reusable CDS, group TPM and marker calls
include screened samples. Lowering the analysis cutoff alone cannot recover
samples excluded at build time. The build and analysis thresholds use fractions.
