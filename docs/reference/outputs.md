# Outputs and QC

[Documentation](../index.md) · [PhenoRadar inputs](../guide/phenoradar.md)

## Directory layout

| Path | Contents |
| --- | --- |
| `datasets/<dataset>/` | [Dataset settings and review records](../../datasets/README.md#dataset-files) |
| `work/datasets/<dataset>/<UTC timestamp>/` | [Metadata stages, candidates, and run history](../../datasets/README.md#choosing-where-to-restart) |
| `results/<build>/database/` | Portable sample products and provenance |
| `results/<dataset>_latest` | Newest completed timestamp-mode build, by preparation time |
| `results/<build>/downstream/<analysis>/` | Analysis settings, inputs, and results |
| `results/<build>/work/` | MinTx workspaces, computation, and build caches |
| `results/<build>/logs/` | Rule logs and benchmarks for the database and analyses |
| `results/<build>/jobs/`, `<analysis>/jobs/` | Submission records, stage status, and launcher logs |
| `reports/plan/` | Build preview reports. Use `plan --outdir DIR` to choose another location |
| `resources/` | Shared reference and software caches |

Keep generated products unchanged. Published databases may share hard links with
working files. To move a database, [copy the complete bundle](../guide/reuse.md#copying-a-completed-build-to-another-project).

## Database files

Paths below are relative to `results/<build>/database/`. Filename placeholders
follow the [sample identifier conventions](../reference/inputs.md#identifiers).

| Path | Contents |
| --- | --- |
| `metadata.tsv` | Metadata after run exclusions |
| `source_metadata.tsv` | Build input metadata before run exclusions |
| `excluded_runs.tsv` | Final run exclusions and reasons |
| `manifest.json` | Build ID, dataset name, preparation/completion dates, metadata history, and product checksums |
| `sample_processing.tsv` | One row per included sample, with generating versions, methods, references, and MinTx completeness |
| `provenance/metadata_provenance.json` | Frozen source metadata history, when configured |
| `provenance/odb_reference_pin.json` | Shared reference checksum for new mapping runs |
| `cds/{species}_longestCDS.fa.gz` | Longest ORF per MinTx representative |
| `busco/summary.tsv`, `busco/full/` | MinTx estimates and marker calls in BUSCO format |
| `qc/taxonomy/summary.tsv` | Optional per-run rank, support, status, exact registered votes and source database checksum for reused votes |
| `qc/gene_counts.svg`, `qc/gene_counts.tsv` | Two histograms and the underlying gene counts for all runs included in this database |
| `qc/taxonomy/loci.tsv.gz`, `qc/taxonomy/provenance.json` | Locus votes, release, reference checksums, settings and tools |
| `quant/{species}/{run}/{run}_abundance.tsv.gz` | Group expression including `target_id` and `tpm` |
| `proteins/{odb_species}_protein.fa.gz` | Translated proteins |
| `odb/snapshot.json`, `odb/species/*.tsv.gz` | Mapping provenance and gene/OG tables |
| `expression/runs/{run}.tsv.gz`, `{run}.qc.json` | Saved OG expression and QC |

Database and build caches gzip protein FASTA and expression tables.
Analysis uses Zstandard for OG expression and OG alignment FASTA, and gzip
for KO tables. `qc/completeness.tsv` includes screened samples. Their original
CDS, group TPM and marker calls are stored under `screened/` for reuse.

## Sample processing table

`sample_processing.tsv` records one row per sample. Reused products retain their generating versions.

| Column | Meaning |
| --- | --- |
| `sample_id` | Sample identifier used in analysis results |
| `scientific_name` | Biological species name |
| `run_accession` | Input run accession or private run identifier |
| `mintx_version`, `assembly_method` | Generating software |
| `read_acquisition_method` | Selected local or download method. Older builds may report only `public_auto`. |
| `read_source` | `NIG_DRA`, `local`, `NCBI`, `ENA`, `DDBJ`, or `private` |
| `read_format` | `SRA_Full`, `SRA_Lite`, `FASTQ`, `FASTA`, or `BAM` |
| `read_fallback_reason` | `none`, `no_local_full`, `no_full_source` (including failed lookups), or `full_download_failed` |
| `read_checksums` | File digests in mate order, comma-separated. MD5 for NCBI/ENA, SHA-256 for DDBJ and local public archives. Private files are not hashed. |
| `input_records`, `input_bases` | Individual reads and bases used by MinTx after applying the read limit |
| `fastp_applied` | `no` for the native workflow |
| `em_iterations` | Maximum number of MinTx EM steps across groups of transcripts sharing reads |
| `em_limit_warning` | 1 if MinTx reported a group reaching the limit before convergence, 0 otherwise |
| `marker_lineage`, `completeness_percent` | Marker panel and MinTx complete percentage |
| `phenoradar_prep_version` | Workflow version |
| `orthodb_release`, `orthodb_clade` | Mapping reference |

The read and EM fields also appear in `qc/completeness.tsv` for all screened
samples. Unrecorded values are blank or `unknown`. The checksums cover the
entire input files even when MinTx uses only a subset.

Export a copy without repeating the analysis.

```bash
./run_build.sh export-processing --build results/demo --outdir reports/sample_processing
```

## Result files

```text
results/<build>/downstream/<analysis>/
  metadata/                  # Selected samples, traits, and marker QC
  orthogroups/
    mapping/                 # gene_id / orthogroup tables and provenance
    expression/
      tpm.tsv.zst            # Rescaled OG TPM in long format
      mapping_qc.tsv
    alignments/              # Optional all-copy alignments
  kegg/                      # Optional KO annotation and expression
  phylogeny/                 # Trees, dating, pairs, and taxonomy reports
```

Review these files before downstream analysis.

| File | Review |
| --- | --- |
| `metadata/selection.json` | Which samples were included and why |
| `metadata/samples.tsv` | Sample IDs, biological species, and runs |
| `metadata/species_metadata.tsv` | Traits, taxonomy, and available pair/block IDs. Source checksums in the adjacent JSON |
| `phylogeny/<tree>/contrast/species_metadata.tsv` | Branch-specific trait-clade, pair/block, and display-sample assignments |
| `phylogeny/<tree>/contrast/phylogenetic_blocks.tsv` | One row per block with its anchoring pair and sample/species counts |
| `phylogeny/<tree>/contrast/trait_membership.svg`, `.pdf` | Sample counts and percentages in each pair/block category by trait state |
| `metadata/sample_qc.tsv`, `metadata/qc_summary.tsv` | [Tree QC](../guide/taxonomy_qc.md) decisions and counts for the all-sample analysis |
| `metadata/run_retention.svg` | Remaining runs and exclusions by reason when all-sample tree QC is enabled |
| `metadata/before_taxonomy/busco_completeness.svg` | MinTx completeness before tree QC. Without all-sample QC, the plot is in `metadata/` |
| `orthogroups/expression/mapping_qc.tsv` | Mapped/retained TPM fractions and ambiguous targets |
| `orthogroups/expression/gene_counts.svg` | Gene counts for retained runs using the database histogram axes when available |

The left histogram counts genes per run (`targets`, one MinTx representative
group per gene). The right counts those assigned to OrthoDB (`mapped_targets`).
Both include zero-TPM genes. The plots use the same bins and run-count scale
for comparison. Analyses of older databases without `qc/gene_counts.tsv`
derive both axes from the retained runs. These figures introduce no filters.

Optional [analysis guides](../index.md) describe their own outputs.
Keep `run.json`, branch provenance, reference snapshots, and the release's
`image.json` with your results.
