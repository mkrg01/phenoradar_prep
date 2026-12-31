#!/usr/bin/env python3
"""Validate inputs, select candidate species by BUSCO, and add frozen taxonomy."""
import argparse
import json
import re
from pathlib import Path

import pandas as pd

from common import atomic_writer, file_record, now, write_json, write_tsv, existing_product
from figure_colors import HISTOGRAM_BAR_COLOR, HISTOGRAM_THRESHOLD_COLOR
from sample_identity import annotate, select_samples

RANKS = ["kingdom", "phylum", "class", "order", "family", "genus"]
COUNTS = ["busco_cds_single", "busco_cds_duplicated", "busco_cds_fragmented",
          "busco_cds_missing", "busco_cds_total"]


def plot_completeness(percentages, threshold, destination):
    """Plot nonmissing marker percentages before filtering, retaining the bin for 100%."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator, StrMethodFormatter

    cutoff = threshold * 100
    with plt.rc_context({"svg.fonttype": "none", "font.size": 7, "axes.linewidth": 0.55,
                         "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
                         "axes.spines.top": False, "axes.spines.right": False}):
        fig, ax = plt.subplots(figsize=(89 / 25.4, 52 / 25.4), layout="constrained")
        try:
            counts, _, _ = ax.hist(percentages, bins=range(102), color=HISTOGRAM_BAR_COLOR, rwidth=0.94)
            ax.set(xlim=(0, 101), ylim=(0, max(1, counts.max()) * 1.17), xticks=range(0, 101, 20),
                   xlabel="Marker completeness (%)", ylabel="No. of runs")
            ax.yaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))
            ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
            ax.tick_params(length=2.5, width=0.55, labelsize=6.5, pad=2.4)
            ax.axvline(cutoff, color=HISTOGRAM_THRESHOLD_COLOR, linewidth=0.75, dashes=(2.4, 1.8), zorder=3)
            # Put the count on the opposite side from the cutoff for thresholds near either edge.
            left = cutoff < 50
            ax.annotate(f"{cutoff:g}% threshold", (cutoff, 0.95), xycoords=ax.get_xaxis_transform(),
                        xytext=(4 if left else -4, 0), textcoords="offset points",
                        ha="left" if left else "right", va="center", fontsize=6.6,
                        color=HISTOGRAM_THRESHOLD_COLOR)
            ax.text(0.98 if left else 0.02, 0.95, f"n = {len(percentages):,}", transform=ax.transAxes,
                    ha="right" if left else "left", va="center", fontsize=6.6)
            with atomic_writer(destination, "wb") as handle:
                fig.savefig(handle, format="svg")
        finally:
            plt.close(fig)


def prepare(metadata, busco, cds_dir, quant_dir, taxonomy_db, outdir,
            threshold=0.5, species_list=None):
    if not 0 <= threshold <= 1:
        raise ValueError("BUSCO threshold must be between 0 and 1")
    meta = pd.read_csv(metadata, sep="\t", dtype=str, keep_default_na=False)
    bus = pd.read_csv(busco, sep="\t", dtype=str, keep_default_na=False)
    for frame, required, label in [(meta, ["scientific_name", "run", "taxid"], "metadata"),
                                   (bus, ["Species", *COUNTS], "BUSCO")]:
        absent = set(required) - set(frame.columns)
        if absent:
            raise ValueError(f"{label}: missing columns: {sorted(absent)}")
        if frame.empty or frame[required].eq("").any().any():
            raise ValueError(f"{label}: empty table or required values")
    if meta["run"].duplicated().any():
        raise ValueError("metadata: run IDs must be unique")
    if bus["Species"].duplicated().any():
        raise ValueError("BUSCO: Species must be unique")
    if (meta.groupby("scientific_name")["taxid"].nunique() > 1).any():
        raise ValueError("metadata: conflicting taxids for the same species")
    reserved = {"species", "odb_species", "busco_percent", *RANKS, *COUNTS, "busco_cds_summary"}
    if reserved.intersection(meta.columns):
        raise ValueError(f"metadata contains derived columns: {sorted(reserved.intersection(meta.columns))}")
    sample_mode = "analysis_sample_id" in meta.columns
    if sample_mode:
        meta = pd.DataFrame([annotate(r) for r in meta.to_dict("records")])
        meta["species"] = meta["analysis_sample_id"]
        if (meta.groupby("species_id")["taxid"].nunique() > 1).any():
            raise ValueError("metadata: conflicting taxids for the same normalized species")
    else:
        # Read-only compatibility for historical, already prepared analyses.
        meta["species"] = meta["scientific_name"].str.replace(" ", "_", regex=False)
    meta["odb_species"] = meta["species"].str.replace("-", "_", regex=False)
    for column in ["species", "run"]:
        if not meta[column].map(lambda value: bool(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", value))).all():
            raise ValueError(f"metadata: unsafe {column} label")
    if sample_mode and meta["odb_species"].duplicated().any():
        raise ValueError("sample IDs collide after space/hyphen normalization")
    if meta[["scientific_name", "odb_species"]].drop_duplicates()["odb_species"].duplicated().any():
        raise ValueError("species names collide after space/hyphen normalization")
    requested = None
    if species_list:
        requested = Path(species_list).read_text().splitlines()
        if not requested or any(not value for value in requested) or len(set(requested)) != len(requested):
            raise ValueError("species list must contain unique nonempty species IDs")
        try:
            requested = sorted(select_samples(meta.to_dict("records"), requested))
        except ValueError as error:
            raise ValueError(f"requested species absent from metadata: {error}") from error
    for column in COUNTS:
        bus[column] = pd.to_numeric(bus[column], errors="raise")
        if ((bus[column] < 0) | (bus[column] % 1 != 0)).any():
            raise ValueError(f"BUSCO: invalid counts in {column}")
    if (bus["busco_cds_total"] <= 0).any() or not bus[COUNTS[:-1]].sum(axis=1).eq(bus[COUNTS[-1]]).all():
        raise ValueError("BUSCO: counts must sum to a positive total")
    busco_key = "species" if sample_mode else "scientific_name"
    missing_busco = sorted(set(meta[busco_key]) - set(bus["Species"]))
    joined = meta.merge(bus.rename(columns={"Species": busco_key}),
                        on=busco_key, how="left", validate="many_to_one")
    joined["busco_percent"] = (joined[COUNTS[0]] + joined[COUNTS[1]]) / joined[COUNTS[-1]] * 100
    joined["selected"] = True if requested is None else joined["species"].isin(requested)
    # Missing BUSCO counts stay NaN, so even a zero threshold cannot select them.
    joined["selected"] &= (joined[COUNTS[0]] + joined[COUNTS[1]]) / joined[COUNTS[-1]] >= threshold
    if not joined["selected"].any():
        raise ValueError("no species passed selection")

    # The workflow prepares missing databases in its own rule. Keep this step offline.
    if not Path(taxonomy_db).is_file():
        raise ValueError(f"taxonomy database missing: {taxonomy_db}; run the workflow or prepare_taxonomy.py first")
    from ete4 import NCBITaxa
    ncbi = NCBITaxa(dbfile=str(Path(taxonomy_db).resolve()), update=False)
    taxonomy, unknown = [], []
    try:
        # Only species surviving both filters need taxonomy lookup.
        for taxid in sorted(set(joined.loc[joined["selected"], "taxid"]), key=int):
            try:
                lineage = ncbi.get_lineage(int(taxid))
            except ValueError:
                lineage = []
            if not lineage:
                unknown.append(taxid)
            ranks = ncbi.get_rank(lineage)
            names = ncbi.get_taxid_translator(lineage)
            row = {rank: "" for rank in RANKS}
            for tid in lineage:
                rank = ranks.get(tid)
                if rank in row and not row[rank]:
                    row[rank] = names.get(tid, "")
            taxonomy.append({"taxid": taxid, **row})
    finally:
        ncbi.db.close()
    if unknown:
        raise ValueError(f"taxids absent from frozen taxonomy: {unknown}")
    joined = joined.merge(pd.DataFrame(taxonomy, columns=["taxid", *RANKS]),
                          on="taxid", how="left", validate="many_to_one")
    selected = joined.loc[joined["selected"]].sort_values(["species", "run"]).copy()
    samples = []
    for row in selected.to_dict("records"):
        species, run = row["species"], row["run"]
        cds = (Path(cds_dir) / f"{species}_longestCDS.fa.gz").resolve()
        abundance = existing_product(Path(quant_dir) / species / run / f"{run}_abundance.tsv").resolve()
        for path in [cds, abundance]:
            if not path.is_file() or not path.stat().st_size:
                raise ValueError(f"input missing or empty: {path}")
        samples.append({key: row[key] for key in ["scientific_name", "species", "odb_species", "run", "taxid"]}
                       | ({key: row[key] for key in ["analysis_sample_id", "species_id"]} if sample_mode else {})
                       | {"cds": str(cds), "abundance": str(abundance)})
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    for name, frame in [("metadata_all.tsv", joined), ("metadata_high_busco.tsv", selected)]:
        with atomic_writer(out / name) as handle:
            frame.to_csv(handle, sep="\t", index=False)
    write_tsv(out / "samples.tsv", list(samples[0]), samples)
    with atomic_writer(out / "species_high_busco.txt") as handle:
        handle.write("\n".join(sorted(set(selected["species"]))) + "\n")
    plot_completeness(joined["busco_percent"].dropna(), threshold, out / "busco_completeness.svg")
    taxon_key = "species_id" if sample_mode else "species"
    report = {"created_at": now(), "input_runs": len(meta), "input_species": meta[taxon_key].nunique(),
              "selected_runs": len(selected), "selected_species": selected[taxon_key].nunique(),
              "selected_samples": selected["species"].nunique(),
              "missing_busco_species": missing_busco,
              "missing_busco_runs": int(meta[busco_key].isin(missing_busco).sum()),
              "completeness_threshold": threshold, "requested_species": requested, "unknown_taxids": unknown,
              "metadata": file_record(metadata), "busco": file_record(busco),
              "taxonomy": file_record(taxonomy_db)}
    write_json(out / "selection.json", report)
    print(json.dumps({k: report[k] for k in
                      ["input_runs", "selected_runs", "selected_species", "missing_busco_species", "missing_busco_runs"]}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ["metadata", "busco", "cds-dir", "quant-dir", "taxonomy-db", "outdir"]:
        parser.add_argument(f"--{flag}", required=True)
    parser.add_argument("--threshold", type=float, default=0.5)
    parser.add_argument("--species-list")
    prepare(**vars(parser.parse_args()))
