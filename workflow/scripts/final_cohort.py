"""Resolve a final cohort and its original per-run expression inputs."""
import argparse
import json
from pathlib import Path

from common import file_record, now, write_json

from filter_species import manifest
from versioning import read_version


def cohort_paths(cohort=None, source_analysis=None):
    if not cohort:
        raise ValueError("provide the final cohort directory with --config cohort=...")
    cohort = Path(cohort).resolve(strict=True)
    source = Path(source_analysis).resolve(strict=True) if source_analysis else cohort
    _, rows, _, _ = manifest(cohort / "metadata/samples.tsv")
    _, original_rows, _, _ = manifest(source / "metadata/samples.tsv")
    original = {row["run"]: row for row in original_rows}
    for row in rows:
        run = row["run"]
        if run not in original or any(row[key] != original[run][key] for key in ("species", "odb_species")):
            raise ValueError(f"final cohort run does not match original analysis: {run}")
    return str(cohort), str(source)


def record_products(cohort, source_analysis, products, output):
    cohort, source_analysis = map(Path, cohort_paths(cohort, source_analysis))
    roots = {"alignments": "orthogroups/alignments", "kegg": "kegg",
             "mapman": "annotations/mapman/mercator_v9"}
    if "mapman" in products and "kegg" not in products:
        roots["mapman_representatives"] = "kegg/representatives"
        products = [*products, "mapman_representatives"]
    paths = [roots[name] for name in products]
    records = []
    for root in paths:
        for path in sorted((cohort / root).rglob("*")):
            if path.is_file() and path.name != ".snakemake_timestamp":
                records.append(dict(file_record(path), path=str(path.relative_to(cohort)), storage="file"))
    report = {"report_type": "final_cohort", "created_at": now(),
              "source_analysis": str(source_analysis), "samples": file_record(cohort / "metadata/samples.tsv"),
              "phenoradar_prep_version": read_version(Path(__file__).resolve().parents[2]),
              "products": products, "outputs": records}
    marker = cohort / "manifest.json"
    if marker.is_file():
        data = json.loads(marker.read_text())
        if data.get("report_type") == "species_filter":
            data["outputs"] = [r for r in data["outputs"]
                               if not any(r["path"].startswith(root + "/") for root in paths)] + records
            data["final_cohort"] = {"products": products, "created_at": report["created_at"]}
            for name in products:
                data["sections"][name] = {"status": "ready", "missing": []}
            if "alignments" in products:
                data["policies"]["alignment_columns"] = "recomputed on the retained cohort"
            if "kegg" in products:
                data["policies"]["kegg"] = "representatives and KO assignments recomputed on the retained cohort"
            write_json(marker, data)
    write_json(output, report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--source-analysis", required=True)
    parser.add_argument("--products", nargs="*", choices=["alignments", "kegg", "mapman"], required=True)
    parser.add_argument("--output", required=True)
    record_products(**vars(parser.parse_args()))
