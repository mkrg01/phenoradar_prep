#!/usr/bin/env python3
"""Annotate saved orthogroup representatives with the Mercator web service."""
import argparse
from collections import Counter, defaultdict
import csv
import fcntl
import hashlib
import io
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time
from urllib.parse import urlparse
import zipfile

from busco_phylogeny import fasta_records
from common import file_record, now, read_tsv, sha256, write_json, write_tsv

SERVICE = "https://www.plabipd.de/mercator-app/"
VERSION = "v9.0"
BIN_ID = re.compile(r"[1-9][0-9]*(?:\.[0-9]+)*\Z")
# Mercator v9.0: uncharacterised context and not assigned.
EXCLUDED_BINS = {"50", "99"}
COLUMNS = ["orthogroup", "bin_id", "assignment_status"]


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
    seen, records = set(), [file_record(representatives / "representatives.tsv"),
                            file_record(representatives / "provenance.json")]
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


def _fasta_hashes(path):
    hashes = {}
    for og, sequence in fasta_records(path):
        if og in hashes:
            raise ValueError(f"Duplicate FASTA ID: {og}")
        hashes[og] = hashlib.sha256(sequence.encode()).hexdigest()
    return hashes


def _bin_names(hierarchy):
    tree = json.loads(hierarchy.read_text())
    if tree.get("name") != f"Mercator {VERSION}":
        raise ValueError(f"Expected the Mercator {VERSION} hierarchy")
    names = {}

    def visit(node, parent=None):
        code, name = node["code"], node["name"]
        if not BIN_ID.fullmatch(code) or not name or code in names:
            raise ValueError(f"Invalid or repeated Mercator BIN: {code}")
        if code.rpartition(".")[0] != (parent or ""):
            raise ValueError(f"Missing or incorrect parent of Mercator BIN: {code}")
        names[code] = name
        for child in node.get("children", []):
            visit(child, code)

    for node in tree["children"]:
        visit(node)
    return names


def _read_assignments(table, names, requested, queries):
    """Keep every distinct functional assignment; account for every submitted OG."""
    assignments, seen = defaultdict(set), set()
    with zipfile.ZipFile(table) as archive:
        members = [name for name in archive.namelist()
                   if name.endswith(f"_mercator_{VERSION}_table.tsv")]
        if len(members) != 1:
            raise ValueError(f"Expected one Mercator {VERSION} result table in {table}")
        with io.TextIOWrapper(archive.open(members[0]), encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if not {"Sequence", "Category code", "Category name"} <= set(reader.fieldnames or []):
                raise ValueError(f"Invalid Mercator result header: {table}")
            for row in reader:
                og, code = row["Sequence"], row["Category code"]
                if og not in queries or not code or not BIN_ID.fullmatch(code):
                    raise ValueError(f"Unexpected Mercator result: {og}, {code}")
                seen.add(og)
                if code.split(".")[0] in EXCLUDED_BINS:
                    continue
                if names.get(code) != row["Category name"] or code not in names:
                    raise ValueError(f"Mercator result BIN differs from hierarchy: {code}")
                assignments[og].add(code)
    if seen != queries:
        raise ValueError(f"Mercator results lack {len(queries - seen):,} submitted OGs")
    rows = []
    for og in sorted(requested):
        if assignments.get(og):
            rows.extend({"orthogroup": og, "bin_id": code, "assignment_status": "assigned"}
                        for code in sorted(assignments[og]))
        else:
            rows.append({"orthogroup": og, "bin_id": "", "assignment_status": (
                "unassigned" if og in queries else "no_representative"
            )})
    return rows


def _publish(stage, output, representatives, requested, queries, inputs, submission):
    names = _bin_names(stage / "mercator_tree.json")
    rows = _read_assignments(stage / "mercator_table.zip", names, requested, queries)
    write_tsv(stage / "og_mapman.tsv", COLUMNS, rows)
    write_tsv(stage / "bins.tsv", ["bin_id", "name"], [
        {"bin_id": code, "name": name} for code, name in sorted(names.items())
        if code.split(".")[0] not in EXCLUDED_BINS
    ])
    # Count affected OGs, not individual OG-to-BIN memberships.
    statuses = {row["orthogroup"]: row["assignment_status"] for row in rows}
    result_files = ("queries.faa", "mercator_tree.json", "mercator_table.zip", "og_mapman.tsv", "bins.tsv")
    write_json(stage / "provenance.json", {
        "schema_version": 2, "created_at": now(), "annotation_scope": "orthogroup",
        "method": "Mercator", "mercator_version": VERSION, "service": SERVICE,
        "orthodb_release": json.loads((representatives / "provenance.json").read_text())["odb_version"],
        "excluded_top_level_bins": sorted(EXCLUDED_BINS),
        "representative_inputs": inputs, "submission": submission,
        "status_counts": dict(sorted(Counter(statuses.values()).items())),
        "assigned_memberships": sum(row["assignment_status"] == "assigned" for row in rows),
        "results": [dict(file_record(stage / name), path=name) for name in result_files],
    })
    if output.exists():
        raise FileExistsError(f"Output already exists: {output}")
    stage.rename(output)
    print(f"Annotated {sum(value == 'assigned' for value in statuses.values()):,} "
          f"of {len(requested):,} requested OGs in {output}", flush=True)


def _curl(stage, url, *options, session=False, submit=False, destination=None):
    """Use the multipart form and session cookie used by the Mercator frontend."""
    args = ["curl", "--fail", "--silent", "--show-error", "--location",
            "--connect-timeout", "30", "--max-time", "600"]
    if not submit:
        args.extend(["--retry", "2"])
    if session:
        args.extend(["--cookie", "cookies.txt", "--cookie-jar", "cookies.txt"])
    if destination:
        args.extend(["--output", f"{destination}.partial"])
    result = subprocess.run([*args, *options, url], check=True, cwd=stage, capture_output=True)
    if destination:
        (stage / f"{destination}.partial").replace(stage / destination)
        return None
    return json.loads(result.stdout)


def _get_jobs(stage):
    return _curl(stage, SERVICE + "api/jobs", session=True)["jobs"]


def _job_for_request(jobs, request):
    matches = [job for job in jobs if job["job_info"]["name"] == request["name"]]
    if len(matches) != 1:
        raise ValueError("Could not identify the previous Mercator submission in its session. "
                         "Keep the working directory and recover the existing result with import when available.")
    return matches[0]


def _retrieve(stage, inputs, requested, queries, poll_seconds, timeout):
    state_path = stage / "request.json"
    identity = {"version": VERSION, "query_sha256": sha256(stage / "queries.faa"),
                "requested_ogs": len(requested), "inputs": inputs}
    if state_path.exists():
        request = json.loads(state_path.read_text())
        if request["identity"] != identity:
            raise ValueError("The representatives or OG list changed since Mercator submission")
        if "completed" in request:
            if sha256(stage / "mercator_table.zip") != request["table_sha256"]:
                raise ValueError("Cached Mercator table checksum differs from the downloaded result")
            return request["completed"]
        job = _job_for_request(_get_jobs(stage), request)
    else:
        if (stage / "queries.faa").stat().st_size > 1_000_000_000:
            raise ValueError("The Mercator FASTA exceeds the web service's 1 GB upload limit; use --og-list")
        config = _curl(stage, SERVICE + "api/config", session=True)
        if config.get("version") != VERSION:
            raise ValueError(f"Mercator service version is {config.get('version')!r}; expected {VERSION}")
        _curl(stage, SERVICE + f"json/{VERSION}/mercatorTree.json", destination="mercator_tree.json")
        _bin_names(stage / "mercator_tree.json")
        _get_jobs(stage)  # establish the private session before attempting the upload
        request = {"identity": identity, "name": "phenoradar_" + identity["query_sha256"][:24]}
        write_json(state_path, request)
        submitted = _curl(stage, SERVICE + "api/jobs", "--form", "IS_DNA=0", "--form",
                          "SEQUENCE=@queries.faa;type=text/plain", "--form", "Name=" + request["name"],
                          "--form", "Email=", session=True, submit=True)
        job = submitted
        print(f"Submitted {len(queries):,} OGs to Mercator: {job['job_info']['job_name']}", flush=True)
    start = time.monotonic()
    while job["job_info"]["job_status"] != "FINISHED":
        info = job["job_info"]
        if info["job_status"] == "FAILED":
            raise ValueError(f"Mercator job failed: {info['job_name']}")
        if time.monotonic() - start >= timeout:
            raise TimeoutError(f"Mercator job {info['job_name']} is still running; rerun the command to resume")
        time.sleep(poll_seconds)
        job = _job_for_request(_get_jobs(stage), request)
    info = job["job_info"]
    if int(info["sequence"]) != len(queries) or info["sequence_type"] != "Protein":
        raise ValueError("Mercator job input count or type differs from submitted proteins")
    url = job["results"]["download_table"]
    parsed = urlparse(url)
    if parsed.scheme != "https" or parsed.hostname != "www.plabipd.de":
        raise ValueError(f"Unexpected Mercator result URL: {url}")
    _curl(stage, url, destination="mercator_table.zip")
    submission = {"mode": "web_service", "job_id": info["job_name"], "table_url": url,
                  "submitted_proteins": len(queries), "swiss_prot": False}
    request.update(completed=submission, table_sha256=sha256(stage / "mercator_table.zip"))
    write_json(state_path, request)
    return submission


def annotate(representatives, output, og_list=None, poll_seconds=30, timeout=86400):
    """Submit one job and resume it if the command is interrupted."""
    representatives, output = Path(representatives), Path(output).absolute()
    og_list = Path(og_list) if og_list else None
    if output.exists():
        raise FileExistsError(f"Output already exists: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    stage = output.with_name(f".{output.name}.mercator")
    stage.mkdir(mode=0o700, exist_ok=True)
    # The working directory keeps the session across failures and serializes
    # concurrent invocations for the same output.
    fd = os.open(stage, os.O_RDONLY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if output.exists():
            raise FileExistsError(f"Output already exists: {output}")
        with tempfile.TemporaryDirectory(dir=stage) as temp:
            fasta = Path(temp) / "queries.faa"
            requested, queries, inputs = _write_queries(representatives, fasta, og_list)
            if not queries:
                raise ValueError("No valid representative proteins for the requested OGs")
            existing = stage / "queries.faa"
            if existing.exists() and sha256(existing) != sha256(fasta):
                raise ValueError("The FASTA changed since Mercator submission")
            if not existing.exists():
                fasta.replace(existing)
        (stage / "cookies.txt").touch(mode=0o600, exist_ok=True)
        submission = _retrieve(stage, inputs, requested, queries, poll_seconds, timeout)
        # Publish only reproducibility artifacts. Keep the private session in
        # the working directory until the result has been safely published.
        result = stage / "result"
        result.mkdir(exist_ok=True)
        for name in ("queries.faa", "mercator_tree.json", "mercator_table.zip"):
            shutil.copyfile(stage / name, result / name)
        _publish(result, output, representatives, requested, queries, inputs, submission)
        shutil.rmtree(stage)
    finally:
        os.close(fd)


def import_results(representatives, output, table, hierarchy, submitted_fasta, og_list=None):
    """Import a previously downloaded Mercator result for the same proteins."""
    representatives, output = Path(representatives), Path(output).absolute()
    og_list = Path(og_list) if og_list else None
    if output.exists():
        raise FileExistsError(f"Output already exists: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as temp:
        stage = Path(temp) / "result"
        stage.mkdir()
        requested, queries, inputs = _write_queries(representatives, stage / "queries.faa", og_list)
        if not queries or _fasta_hashes(stage / "queries.faa") != _fasta_hashes(Path(submitted_fasta)):
            raise ValueError("The previously submitted FASTA differs from the requested representatives")
        shutil.copyfile(table, stage / "mercator_table.zip")
        shutil.copyfile(hierarchy, stage / "mercator_tree.json")
        _publish(stage, output, representatives, requested, queries, inputs, {
            "mode": "import", "submitted_fasta": file_record(submitted_fasta),
            "submitted_proteins": len(queries),
        })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="task", required=True)
    job = commands.add_parser("annotate", help="Submit representative proteins to Mercator and retrieve results.")
    job.add_argument("--poll-seconds", type=int, default=30)
    job.add_argument("--timeout", type=int, default=86400, help="Maximum waiting time in seconds per invocation.")
    imported = commands.add_parser("import", help="Reuse an existing Mercator result without resubmission.")
    imported.add_argument("--table", required=True, help="Mercator table ZIP archive.")
    imported.add_argument("--hierarchy", required=True, help="Version-matched mercatorTree.json.")
    imported.add_argument("--submitted-fasta", required=True, help="Original FASTA sent to Mercator.")
    for command in (job, imported):
        command.add_argument("--representatives", required=True)
        command.add_argument("--output", required=True)
        command.add_argument("--og-list", help="Optional list of orthogroup IDs, one per line.")
    options = vars(parser.parse_args())
    task = options.pop("task")
    if task == "annotate" and min(options["poll_seconds"], options["timeout"]) < 1:
        parser.error("--poll-seconds and --timeout must be positive")
    try:
        (annotate if task == "annotate" else import_results)(**options)
    except subprocess.CalledProcessError as exc:
        parser.exit(1, f"Mercator network request failed: {exc.stderr.decode(errors='replace')}\n")
    except (OSError, ValueError, KeyError, zipfile.BadZipFile) as exc:
        parser.exit(1, f"{exc}\n")


if __name__ == "__main__":
    main()
