# Functional annotation

[Methods](index.md) · [Run annotation](../guide/annotation.md)

The KEGG branch annotates one median-length protein per observed OG with
KofamScan, then sums renormalized OG TPM by KO. Representatives come from samples
selected for the analysis. Searches use KOfam's `eukaryote.hal`. KOs outside
that selection are not assessed.

## Representative selection

Choose the sequence closest to the median OG protein length. Ties favor the
longer sequence, then fewer nonstandard amino acids, then the smallest gene ID.
One terminal stop is removed. Empty sequences, internal stops, and non-letter
characters are excluded. An OG without a valid sequence receives no KO.
Proteins assigned to multiple OGs are rejected.

These labels describe the selected representative. Other OG members are not
searched, so within-OG functional differences are not assessed. Donor IDs and
selection details are saved for review.

## Assignment and quantification

Only KofamScan hits marked as accepted contribute expression. `kegg.ambiguity`
controls OGs with several accepted KOs.

| Policy | Behavior |
| --- | --- |
| `duplicate` (default) | Assign full OG TPM to every accepted KO |
| `drop` | Exclude multi-KO OGs |
| `error` | Reject quantified multi-KO OGs, including observed zeros |

Values sum **OG `tpm`, rescaled to one million across all OG-assigned sequences
in each sample**, including OGs without an accepted KO. No further normalization
is applied after summing by KO. With `duplicate`, an OG with normalized TPM 10
assigned to two KOs contributes 10 to each, so total KO TPM can exceed one million.
Repeated hits to the same KO count once.

## Coverage

Measured zeros remain zero. KOs with no quantified OGs have blank TPM in wide/
support tables and no numeric long-table row. Partially quantified KOs sum only
observed OGs. All-zero runs are valid. Duplicate OG rows and negative/nonfinite
TPM are errors.

Coverage QC uses original TPM and counts each retained OG once. `total_tpm`
includes all quantified transcripts, `odb_mapped_tpm` counts mapped OGs, and
`retained_tpm` counts OGs retained by KO assignment and the ambiguity policy.
`retained_normalized_tpm` sums those OGs' renormalized TPM once each.
`ko_tpm_sum` sums their contributions across KOs and can count an OG more than once.
The expression provenance records the normalization basis and input column.

## MapMan

Mercator v9.0 classifies the same representative proteins without Swiss-Prot
annotation. `og_mapman.tsv` records distinct OG–BIN assignments. Bins 50
(uncharacterised context) and 99 (unassigned) are excluded. OGs without a
functional assignment or representative retain an explicit status and blank BIN.
