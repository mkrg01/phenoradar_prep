# MapMan annotation with Mercator

Classify the median-length protein representatives produced by KEGG
representative selection with [Mercator v9.0](https://www.plabipd.de/mercator_main.html).
The command requires Python, curl, and internet access to the Mercator web
service. It uploads the representative proteins, polls the submitted job, and
downloads the official classification table and version-matched BIN hierarchy.

```bash
python workflow/scripts/annotate_mapman.py annotate \
  --representatives results/BUILD/downstream/ANALYSIS/kegg/representatives \
  --output results/BUILD/downstream/ANALYSIS/mapman
```

By default, all saved OG representatives are submitted. Use `--og-list` with
one OG ID per line to limit the submission to the union of the model-input OGs
across CV folds and the final model. The web interface accepts FASTA files up
to 1 GB. The command expects v9.0 and uses the protein classification without
optional Swiss-Prot annotation. It uses the web interface's HTTP endpoints,
whose availability and format are controlled by the service.

If interrupted or if `--timeout` (seconds, default 86400) expires, run the same
command again. The hidden `.OUTPUT.mercator` working directory preserves the
submission and session. Keep it until the download succeeds. On an uncertain
submission, the software looks up the existing job before continuing. A failed
or expired remote job may require a new output directory or an imported result.

## Reuse a downloaded classification

Import the original Mercator table ZIP, the version-matched hierarchy JSON,
and the FASTA that was submitted. The FASTA IDs and sequence hashes must match
the requested OG representatives. For a manually downloaded result, the v9.0
hierarchy is available at
[mercatorTree.json](https://www.plabipd.de/mercator-app/json/v9.0/mercatorTree.json).

```bash
python workflow/scripts/annotate_mapman.py import \
  --representatives results/BUILD/downstream/ANALYSIS/kegg/representatives \
  --table mercator_table.zip --hierarchy mercatorTree.json \
  --submitted-fasta submitted.faa \
  --output results/BUILD/downstream/ANALYSIS/mapman
```

Use the same `--og-list`, if applicable, for the imported subset. The output
includes the submitted FASTA, original result ZIP, hierarchy JSON, and
`og_mapman.tsv` with one row per distinct OG–BIN assignment. OGs without a
functional assignment or representative have an empty BIN and explicit status.
Bins 50 (uncharacterised context) and 99 (not assigned) are excluded from the
functional assignments. `bins.tsv` gives the hierarchy's functional BIN names,
and `provenance.json` records the version, source, and checksums.

Pass the directory to `phenoradar mapman-enrichment RUN_DIR --annotation-dir
MAPMAN_DIR`. PhenoRadar resolves the assignments to the configured hierarchy
depth and counts each OG once per distinct bin.
