# Annotate orthogroups

[Documentation](../index.md) · [Methods](../methods/annotation.md) · [Reference data](../reference/databases.md#kofam-and-kegg-reference)

## KEGG

Set `kegg.enabled: true` for inclusion in `all`. Alternatively, request KEGG
for an existing analysis. Missing reference files are prepared automatically.

```bash
./run_analysis.sh submit --analysis results/plants/downstream/tree --target kegg
```

## Outputs

Look in the analysis directory under `kegg/`.

| Output | Contents |
| --- | --- |
| `ko_tpm_sum.tsv.gz`, `ko_tpm_sum_wide.tsv.gz` | Long (`species`, `ko`, `tpm_sum`) and wide expression |
| `ko_support.tsv.gz` | Observed contributing OG counts and TPM per KO/run |
| `mapping_qc.tsv` | Per-run counts, original TPM coverage, and normalized KO contributions |
| `orthogroups.tsv` | OG annotation status and representative metadata |
| `og_kos.tsv` | OG/KO hits and donor IDs. Use `accepted=1` rows |
| `representatives/representatives.tsv` | Selection details, lengths, and membership counts |
| `annotation/<batch>/detail.tsv` | Raw hits, scores, thresholds, and acceptance markers |
| `ko_modules.tsv`, `ko_pathways.tsv` | KO group memberships |
| `provenance.json`, `annotation_provenance.json`, `reference_qc.json` | Method, completion, reference, and checksums |

## MapMan

**This command uploads protein sequences** to
[Mercator v9.0](https://www.plabipd.de/mercator_main.html). Use it only with
sequences you can share. It requires Python, curl and the KEGG representative
directory. Replace `BUILD` and `ANALYSIS` with your run names.

```bash
python workflow/scripts/annotate_mapman.py annotate \
  --representatives results/BUILD/downstream/ANALYSIS/kegg/representatives \
  --output results/BUILD/downstream/ANALYSIS/mapman
```

By default all representatives are submitted. Use `--og-list` with one OG
per line for a subset. Keep the hidden `.OUTPUT.mercator` directory and retry
the same command after interruption.

## Reuse a downloaded classification

Supply the original ZIP, [v9.0 hierarchy](https://www.plabipd.de/mercator-app/json/v9.0/mercatorTree.json)
and submitted FASTA. IDs and sequence hashes must match the requested OGs.

```bash
python workflow/scripts/annotate_mapman.py import \
  --representatives results/BUILD/downstream/ANALYSIS/kegg/representatives \
  --table mercator_table.zip --hierarchy mercatorTree.json \
  --submitted-fasta submitted.faa \
  --output results/BUILD/downstream/ANALYSIS/mapman
```

For subsets, repeat `--og-list`. See `og_mapman.tsv` for OG–BIN assignments,
`bins.tsv` for names and `provenance.json` for source checksums.
