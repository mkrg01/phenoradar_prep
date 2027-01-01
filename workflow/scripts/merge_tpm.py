#!/usr/bin/env python3
"""Combine per-run TPM outputs without implicitly pooling biological samples."""
import argparse
import csv
import json
from pathlib import Path

from common import atomic_writer, existing_product, read_tsv
from sample_identity import sample_run_map


def merge(samples, run_dir, outdir, compressed=True):
    manifest = sorted(read_tsv(samples), key=lambda row: (row["species"], row["run"]))
    sample_run_map(manifest)
    fields = ["species", "run", "targets", "protein_genes", "quantified_proteins", "mapped_targets",
              "ambiguous_targets", "retained_targets", "orthogroups", "total_tpm", "mapped_tpm",
              "mapped_tpm_fraction", "retained_tpm", "retained_tpm_fraction", "multimap"]
    path = Path(outdir) / ("tpm.tsv.zst" if compressed else "tpm.tsv")
    with atomic_writer(path) as table, atomic_writer(Path(outdir) / "mapping_qc.tsv") as qc:
        writer = csv.writer(table, delimiter="\t", lineterminator="\n")
        reports = csv.writer(qc, delimiter="\t", lineterminator="\n")
        writer.writerow(["species", "orthogroup", "tpm"])
        reports.writerow(fields)
        # Keep at most one run in memory. The build retains the unscaled sums.
        for sample in manifest:
            run = sample["run"]
            rows = read_tsv(existing_product(Path(run_dir) / f"{run}.tsv"))
            if not rows or any(row["run"] != run or row["species"] != sample["species"] for row in rows):
                raise ValueError(f"per-run table does not match manifest: {run}")
            seen = {row["orthogroup"] for row in rows}
            if len(seen) != len(rows):
                raise ValueError(f"duplicate OG rows in {run}")
            writer.writerows((row["species"], row["orthogroup"], row["tpm"]) for row in rows)
            report = json.loads((Path(run_dir) / f"{run}.qc.json").read_text())
            reports.writerow([report[key] for key in fields])
    path.with_name("tpm.tsv" if compressed else "tpm.tsv.zst").unlink(missing_ok=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ["samples", "run-dir", "outdir"]:
        parser.add_argument(f"--{flag}", required=True)
    parser.add_argument('--plain', dest='compressed', action='store_false')
    parser.add_argument('--database-counts')
    args = parser.parse_args()
    merge(args.samples, args.run_dir, args.outdir, args.compressed)
    from plot_gene_counts import plot_gene_counts
    out = Path(args.outdir)
    plot_gene_counts(read_tsv(out / 'mapping_qc.tsv'), out / 'gene_counts.svg', reference=args.database_counts)
