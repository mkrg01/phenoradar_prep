#!/usr/bin/env python3
"""Transfer PLAZA MapMan functional bins to saved orthogroup representatives."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
from itertools import groupby
import json
from pathlib import Path
import re
import subprocess
import tempfile

from busco_phylogeny import fasta_records
from common import file_record, now, read_tsv, text_open, write_json, write_tsv

PLAZA_URL = "https://ftp.psb.ugent.be/pub/plaza/"
BIN_ID = re.compile(r"[1-9][0-9]*(?:\.[0-9]+)*\Z")
# PLAZA 5.0 uses 35 for unassigned sequences and 50 for auxiliary EC classes.
EXCLUDED_BINS = {"35", "50", "99"}
COLUMNS = [
    "orthogroup", "bin_id", "assignment_status", "best_reference", "best_bitscore",
    "best_evalue", "query_coverage", "subject_coverage", "n_near_best", "n_with_bin",
]


def _temporary(output):
    output.parent.mkdir(parents=True, exist_ok=True)
    if output.exists():
        raise FileExistsError(f"Output already exists: {output}")
    return tempfile.TemporaryDirectory(prefix=f".{output.name}-", dir=output.parent)


def _diamond(command, *options, **kwargs):
    return subprocess.run([command, *map(str, options)], check=True, text=True, **kwargs)


def _plaza_bins(path, species):
    with text_open(path, encoding="utf-8", newline="") as handle:
        for line in handle:
            if line.startswith("#id\t"):
                fields = line.lstrip("#").rstrip().split("\t")
                break
        else:
            raise ValueError(f"Missing PLAZA MapMan header: {path}")
        if not {"species", "gene_id", "mapman", "desc"} <= set(fields):
            raise ValueError(f"Invalid PLAZA MapMan header: {path}")
        for row in csv.DictReader(handle, fieldnames=fields, delimiter="\t"):
            code = row["mapman"]
            if row["species"] != species or not BIN_ID.fullmatch(code):
                raise ValueError(f"Invalid species or MapMan BIN in {path}: {row}")
            if code.split(".")[0] not in EXCLUDED_BINS:
                yield row["gene_id"], code, row["desc"]


def _parents(code):
    parts = code.split(".")
    return [".".join(parts[:depth]) for depth in range(1, len(parts) + 1)]


def prepare_reference(plaza_dir, sources, output, diamond="diamond", threads=1):
    """Index a panel of matching PLAZA protein FASTAs and assignment inventories."""
    output = Path(output).absolute()
    plaza_dir = Path(plaza_dir)
    if not sources or len(sources) != len(set(sources)):
        raise ValueError("Give at least one unique PLAZA instance:species pair.")
    species_codes = [source.rsplit(":", 1)[-1] for source in sources]
    if len(species_codes) != len(set(species_codes)):
        raise ValueError("Use one assembly per PLAZA species code.")
    panel, names, descriptions, reference_bins = [], defaultdict(Counter), {}, []
    with _temporary(output) as temporary:
        stage = Path(temporary) / "result"
        stage.mkdir()
        fasta = stage / "reference.faa"
        with fasta.open("w", encoding="utf-8") as handle:
            for source in sorted(sources):
                match = re.fullmatch(r"(monocots_05|dicots_05):([a-z0-9]+)", source)
                if match is None:
                    raise ValueError(f"Expected a PLAZA 5.0 instance:species pair: {source}")
                instance, species = match.groups()
                mapping = plaza_dir / f"mapman.{species}.csv.gz"
                protein = plaza_dir / f"proteome.selected_transcript.{species}.fasta.gz"
                with text_open(mapping, encoding="utf-8") as stream:
                    if stream.readline().strip() != f"# PLAZA instance : {instance}":
                        raise ValueError(f"PLAZA instance differs from {instance}: {mapping}")
                annotations = defaultdict(set)
                for gene, code, description in _plaza_bins(mapping, species):
                    annotations[gene].add(code)
                    descriptions[code] = description
                    components = description.split(".")
                    parents = _parents(code)
                    if len(components) == len(parents):
                        for parent, component in zip(parents, components):
                            names[parent][component.strip()] += 1
                proteins, annotated_genes, n_annotated, invalid = set(), set(), 0, 0
                for header, sequence in fasta_records(protein, full_header=True):
                    transcript, separator, gene = header.partition(" | ")
                    transcript = transcript.split()[0]
                    gene = gene.strip() if separator else transcript
                    if transcript in proteins:
                        raise ValueError(f"Duplicate PLAZA transcript: {species}:{transcript}")
                    proteins.add(transcript)
                    sequence = sequence.removesuffix("*")
                    if not re.fullmatch(r"[A-Z]+", sequence):
                        invalid += 1
                        continue
                    ref_id = f"{species}:{transcript}"
                    handle.write(f">{ref_id}\n{sequence}\n")
                    if gene in annotations:
                        codes = sorted(annotations[gene])
                        annotated_genes.add(gene)
                        n_annotated += 1
                        reference_bins.extend(
                            {"reference_id": ref_id, "bin_id": code} for code in codes
                        )
                if not n_annotated:
                    raise ValueError(f"No shared annotated genes between {mapping} and {protein}")
                prefix = PLAZA_URL + f"plaza_public_{instance}/"
                panel.append({
                    "instance": instance, "species": species,
                    "mapman": dict(file_record(mapping), url=prefix + f"MapMan/{mapping.name}"),
                    "proteome": dict(file_record(protein), url=prefix + f"Fasta/{protein.name}"),
                    "proteins_indexed": len(proteins) - invalid, "invalid_proteins": invalid,
                    "proteins_with_bin": n_annotated,
                    "annotated_genes_without_valid_protein": len(annotations.keys() - annotated_genes),
                })
        categories = {parent for code in descriptions for parent in _parents(code)}
        write_tsv(stage / "bins.tsv", ["bin_id", "name"], [
            {"bin_id": code,
             "name": names[code].most_common(1)[0][0] if names[code] else descriptions.get(code, code)}
            for code in sorted(categories)
        ])
        write_tsv(stage / "reference_bins.tsv", ["reference_id", "bin_id"], reference_bins)
        version = _diamond(diamond, "version", capture_output=True).stdout.strip()
        _diamond(diamond, "makedb", "--in", fasta, "--db", stage / "plaza", "--threads", threads)
        fasta.unlink()
        write_json(stage / "reference.json", {
            "schema_version": 1, "plaza_release": "5.0", "excluded_top_level_bins": sorted(EXCLUDED_BINS),
            "diamond_version": version, "panel": panel,
            "results": [
                dict(file_record(path), path=path.name)
                for path in sorted(stage.iterdir()) if path.is_file()
            ],
        })
        stage.rename(output)


def _write_queries(representatives, fasta, og_list):
    rows = read_tsv(representatives / "representatives.tsv")
    entries = {row["orthogroup"]: row for row in rows}
    if len(entries) != len(rows):
        raise ValueError("Duplicate orthogroups in representatives.tsv")
    requested = set(og_list.read_text().split()) if og_list else set(entries)
    if not requested or not requested <= entries.keys():
        raise ValueError("The OG list must be nonempty and drawn from representatives.tsv")
    queries = {og for og in requested if entries[og]["selection_status"] == "selected"}
    batches = sorted({entries[og]["batch"] for og in queries})
    seen, records = set(), [file_record(representatives / "representatives.tsv")]
    if og_list:
        records.append(file_record(og_list))
    with fasta.open("w", encoding="utf-8") as handle:
        for batch in batches:
            if not re.fullmatch(r"batch_\d+", batch):
                raise ValueError(f"Invalid representative batch: {batch}")
            path = representatives / "batches" / f"{batch}.faa"
            records.append(file_record(path))
            for og, sequence in fasta_records(path):
                if og not in queries:
                    continue
                if og in seen or entries[og]["batch"] != batch:
                    raise ValueError(f"Duplicate or misplaced representative: {og}")
                if hashlib.sha256(sequence.encode()).hexdigest() != entries[og]["sequence_sha256"]:
                    raise ValueError(f"Representative checksum differs: {og}")
                seen.add(og)
                handle.write(f">{og}\n{sequence}\n")
    if queries != seen:
        raise ValueError("Selected representatives are missing from the FASTA batches")
    return requested, queries, records


def _agreement(bin_sets):
    """Use the most specific BIN supported by every annotated near-best hit."""
    if not bin_sets:
        return "", "no_reference_bin"
    exact = set.intersection(*bin_sets)
    if len(exact) == 1:
        return exact.pop(), "assigned"
    # A hit can have several BINs. Retain only ancestries shared by every hit.
    ancestors = [{p for code in codes for p in _parents(code)} for codes in bin_sets]
    shared = set.intersection(*ancestors)
    maximal = shared - {p for code in shared for p in _parents(code)[:-1]}
    if len(maximal) == 1:
        return maximal.pop(), "ancestor"
    return "", "ambiguous"


def _assignments(hits_path, requested, queries, ref_bins):
    result = {
        og: {"orthogroup": og, "assignment_status": (
            "no_hit" if og in queries else "no_representative"
        )}
        for og in requested
    }
    fields = ("query", "reference", "bitscore", "evalue", "qcov", "scov")
    with hits_path.open(encoding="utf-8") as handle:
        hits = csv.DictReader(handle, fieldnames=fields, delimiter="\t")
        for og, grouped in groupby(hits, key=lambda hit: hit["query"]):
            if og not in queries or "n_near_best" in result[og]:
                raise ValueError(f"Unexpected or out-of-order DIAMOND query: {og}")
            group = list(grouped)
            best = min(group, key=lambda hit: (-float(hit["bitscore"]), hit["reference"]))
            informative = [ref_bins[hit["reference"]] for hit in group if hit["reference"] in ref_bins]
            bin_id, status = _agreement(informative)
            result[og].update(
                bin_id=bin_id, assignment_status=status, best_reference=best["reference"],
                best_bitscore=best["bitscore"], best_evalue=best["evalue"], query_coverage=best["qcov"],
                subject_coverage=best["scov"], n_near_best=len(group), n_with_bin=len(informative),
            )
    return [result[og] for og in sorted(result)]


def annotate(representatives, reference, output, og_list=None, diamond="diamond", threads=1):
    """Query existing representatives and publish an OG-to-BIN table with provenance."""
    output = Path(output).absolute()
    representatives, reference = Path(representatives), Path(reference)
    if og_list is not None:
        og_list = Path(og_list)
    ref = json.loads((reference / "reference.json").read_text())
    expected = {"plaza.dmnd", "reference_bins.tsv", "bins.tsv"}
    if ref["schema_version"] != 1 or {item["path"] for item in ref["results"]} != expected:
        raise ValueError("Unexpected MapMan reference format")
    for item in ref["results"]:
        if file_record(reference / item["path"])["sha256"] != item["sha256"]:
            raise ValueError(f"MapMan reference changed: {item['path']}")
    ref_bins = defaultdict(set)
    for row in read_tsv(reference / "reference_bins.tsv"):
        ref_bins[row["reference_id"]].add(row["bin_id"])
    with _temporary(output) as temporary:
        stage = Path(temporary) / "result"
        stage.mkdir()
        fasta = Path(temporary) / "queries.faa"
        hits = Path(temporary) / "hits.tsv"
        requested, queries, inputs = _write_queries(representatives, fasta, og_list)
        if not queries:
            raise ValueError("No valid representative proteins for the requested OGs")
        version = _diamond(diamond, "version", capture_output=True).stdout.strip()
        search = ["--sensitive", "--evalue", "1e-5", "--query-cover", "70",
                  "--subject-cover", "70", "--top", "5"]
        print(f"Searching {len(queries):,} representative proteins", flush=True)
        _diamond(diamond, "blastp", "--db", reference / "plaza.dmnd", "--query", fasta,
                 "--out", hits, "--threads", threads, "--tmpdir", temporary,
                 "--outfmt", "6", "qseqid", "sseqid", "bitscore", "evalue", "qcovhsp", "scovhsp",
                 *search)
        rows = _assignments(hits, requested, queries, ref_bins)
        write_tsv(stage / "og_mapman.tsv", COLUMNS, rows)
        (stage / "bins.tsv").write_bytes((reference / "bins.tsv").read_bytes())
        write_json(stage / "provenance.json", {
            "schema_version": 1, "created_at": now(), "annotation_scope": "orthogroup",
            "method": "PLAZA MapMan bin transfer with DIAMOND",
            "orthodb_release": json.loads((representatives / "provenance.json").read_text())["odb_version"],
            "reference": file_record(reference / "reference.json"),
            "plaza_release": ref["plaza_release"],
            "panel": [f"{entry['instance']}:{entry['species']}" for entry in ref["panel"]],
            "diamond_version": version, "search_options": search,
            "representative_inputs": inputs,
            "status_counts": dict(sorted(Counter(row["assignment_status"] for row in rows).items())),
            "results": [dict(file_record(path), path=path.name) for path in sorted(stage.iterdir())],
        })
        stage.rename(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="task", required=True)
    reference = commands.add_parser("prepare-reference", help="Index downloaded PLAZA 5.0 files.")
    reference.add_argument("--plaza-dir", required=True)
    reference.add_argument("--source", dest="sources", action="append", required=True,
                           help="PLAZA instance and species, e.g. monocots_05:zma. Repeat as needed.")
    job = commands.add_parser("annotate", help="Project reference bins onto saved OG proteins.")
    job.add_argument("--representatives", required=True)
    job.add_argument("--reference", required=True)
    job.add_argument("--og-list", help="Optional list of orthogroup IDs, one per line.")
    for subcommand in (reference, job):
        subcommand.add_argument("--output", required=True)
        subcommand.add_argument("--diamond", default="diamond")
        subcommand.add_argument("--threads", type=int, default=1)
    options = vars(parser.parse_args())
    task = options.pop("task")
    if options["threads"] < 1:
        parser.error("--threads must be positive")
    try:
        (prepare_reference if task == "prepare-reference" else annotate)(**options)
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"{exc}\n")


if __name__ == "__main__":
    main()
