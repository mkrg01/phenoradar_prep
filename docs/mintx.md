# Read inputs for MinTx

[Install MinTx and cdskit](running.md#host-environment) · [Sample processing](methods/sample_processing.md)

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

Check [sample_processing.tsv](reference/outputs.md#sample-processing-table)
for the actual source, format, fallback reason and checksums.
