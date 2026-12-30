# Release notes

## 0.9.0

**Start a fresh build from reads.** Databases from the earlier assembly and
quantification workflow cannot be reused in the MinTx workflow (schema 6).
[Reuse compatible MinTx builds](docs/guide/reuse.md) for later updates.

- MinTx assembles reads, estimates group TPM and assesses marker completeness.
  Samples below the cutoff stop before translation and mapping.
- The supplied build uses OrthoDB v12.2 for mapping. The optional OrthoDB
  taxonomy screen uses the release specified by the marker dataset.
- The angiosperm presets save Kew votes alongside mappings. Analyses can
  change the support cutoff and reuse evidence before tree inference.
- Tree QC compares unrooted splits and prunes selected conflicts without a
  second inference. The source tree and per-sample decisions remain available.
- [PhenoRadar inputs](docs/guide/phenoradar.md) include Zstandard-compressed
  expression and alignment files. Alignment headers carry the original group TPM.

[Published releases](https://github.com/mkrg01/phenoradar_prep/releases)
