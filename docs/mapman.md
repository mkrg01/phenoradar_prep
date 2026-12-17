# MapMan annotation

Project PLAZA 5.0 MapMan assignments onto the protein FASTAs already produced
by KEGG representative selection. The two commands below run with Python and
[DIAMOND](https://github.com/bbuchfink/diamond) on a workstation or computing node.

## Prepare a reusable reference

For each reference species, download both `MapMan/mapman.<species>.csv.gz` and
`Fasta/proteome.selected_transcript.<species>.fasta.gz` from the same [PLAZA 5.0
instance](https://ftp.psb.ugent.be/pub/plaza/). Put the compressed files in one
directory. The panel below includes C3 and C4 grasses and two eudicot references.

```bash
python workflow/scripts/annotate_mapman.py prepare-reference \
  --plaza-dir resources/plaza5 --output resources/mapman/plaza5 \
  --source monocots_05:zma --source monocots_05:sbi --source monocots_05:svi \
  --source monocots_05:osa --source dicots_05:ath --source dicots_05:sly \
  --threads 16
```

The reference directory includes the DIAMOND database, the BIN hierarchy,
reference assignments, and source URLs and checksums.

## Annotate a saved cohort

```bash
python workflow/scripts/annotate_mapman.py annotate \
  --representatives results/BUILD/downstream/ANALYSIS/kegg/representatives \
  --reference resources/mapman/plaza5 \
  --output results/BUILD/downstream/ANALYSIS/mapman --threads 16
```

Use the same DIAMOND version to build and query the reference. The optional
`--og-list` takes one OG ID per line. DIAMOND uses sensitive protein search,
E-value at most 1e-5 and at least 70% coverage of both sequences. The top
5% bitscore window determines the candidate hits. Exact consensus among the
classified hits gives a BIN assignment. A single shared ancestor can resolve
differing assignments. Conflicting branches without a shared BIN or ancestor
are marked ambiguous. The PLAZA unassigned, auxiliary EC and unassigned
fallback categories (35, 50 and 99) are excluded from BIN transfer.

The output contains `og_mapman.tsv` with one row per requested OG and its
assignment status, `bins.tsv` with identifiers and names, and `provenance.json`
with source versions, hashes, and coverage counts. Pass this directory to
`phenoradar mapman-enrichment RUN_DIR --annotation-dir MAPMAN_DIR`.
