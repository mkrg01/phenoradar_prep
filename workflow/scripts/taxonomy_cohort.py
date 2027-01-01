"""Apply a single round of tree QC without repeating phylogenetic inference."""
import argparse
import json
from pathlib import Path

from common import atomic_writer, file_record, now, read_tsv, sha256, write_json, write_tsv
from phylogeny_outgroup import outgroup_ids, validate_root
from filter_species_phylogeny import prune
from sample_identity import species_id
from plot_run_retention import plot_retention, retention_rows


def decisions(directory, key, path):
    summary = json.loads((directory / "summary.json").read_text())
    if summary["inputs"][key]["sha256"] != sha256(path):
        raise ValueError(f"taxonomy check and {key} do not match")
    rows = read_tsv(directory / "samples.tsv")
    runs = {r["run"]: r for r in rows}
    excluded = {r["species"] for r in rows if r["decision"] == "exclude"}
    if (len(rows) != len(runs) or len(rows) != summary["runs"] or len(excluded) != summary["excluded_samples"]
            or any(r["decision"] != ("exclude" if r["species"] in excluded else "retain") for r in rows)):
        raise ValueError("inconsistent taxonomy decisions")
    return runs, excluded


def publish_tree(source, report, destination):
    """Keep the original root split when both sides survive. Never invent an outgroup."""
    from taxonomy_check import parse_tree

    path = source / "species_tree.nwk"
    runs, excluded = decisions(report, "tree", path)
    samples = {row["species"]: row for row in runs.values()}
    qc = json.loads((source / "species_tree.json").read_text())
    rooting = json.loads((source / "rooting/outgroup.json").read_text())
    newick = path.read_text()
    tree = parse_tree(newick, samples, exact=True)
    initial = outgroup_ids(qc["outgroup"])
    validate_root(tree, initial)
    retained = samples.keys() - excluded
    if len(retained) < 2:
        raise ValueError("tree QC leaves fewer than two tips. Inspect taxonomy_check or use exclude_ranks: []")
    outgroup = sorted(retained.intersection(initial))
    lost_root = not outgroup or set(outgroup) == retained
    if excluded:
        if lost_root:
            outgroup = []
            tree = tree.common_ancestor(list(retained)).detach()
        newick = prune(tree, retained, preserve_order=True)
        if set(tree.leaf_names()) != retained:
            raise ValueError("pruned tree differs from retained sample IDs")
        if not lost_root:
            validate_root(tree, outgroup)
    with atomic_writer(destination / "species_tree.nwk") as handle:
        handle.write(newick)
    with atomic_writer(destination / "rooting/outgroup.txt") as handle:
        handle.writelines(n + "\n" for n in outgroup)
    rooting.update(outgroup=outgroup, outgroup_species=sorted({species_id(samples[n]) for n in outgroup}),
                   original_outgroup=initial, requires_root_review=lost_root)
    root_path = destination / "rooting/outgroup.json"
    write_json(root_path, rooting)
    qc.update(species=len(retained), outgroup=outgroup, rooting=file_record(root_path),
              root_edge="requires review" if lost_root else "final outgroup split",
              taxonomy_qc=dict(source_tree=file_record(path), report=file_record(report / "summary.json"),
                               excluded=sorted(excluded), inferred_species=len(samples), reestimated=False,
                               requires_root_review=lost_root, internal_supports_removed=bool(excluded)))
    write_json(destination / "species_tree.json", qc)


def select(source, report, destination, history=None):
    samples = read_tsv(source / "samples.tsv")
    runs, excluded = decisions(report, "samples", source / "samples.tsv")
    if {r["run"]: r["species"] for r in samples} != {k: r["species"] for k, r in runs.items()}:
        raise ValueError("tree QC and metadata refer to different runs")
    retained = [r for r in samples if r["species"] not in excluded]
    if not retained:
        raise ValueError("no samples retained after tree QC")
    names = sorted({r["species"] for r in retained})
    past = read_tsv(history) if history else []
    build_cutoff = past[0].get("build_completeness_threshold") if past else None
    for row in past:
        row.pop("build_completeness_threshold", None)
    prior = {r["run"]: r for r in past}
    if len(past) != len(prior):
        raise ValueError("duplicate run in selection history")
    all_rows = read_tsv(source / "metadata_all.tsv")
    selected, audit = [], []
    for row in all_rows:
        run = row["run"]
        check = runs.get(run, {})
        if (row["selected"] == "True") != bool(check):
            raise ValueError("pre-QC metadata and sample manifest disagree")
        old = prior.pop(run, {})
        if history and old.get("species") != row["species"]:
            raise ValueError(f"selection history disagrees with metadata for {run}")
        reason = old.get("reason", "")
        if not check:
            reason = reason or ("missing_completeness" if not row["busco_percent"] else "pre_tree_selection")
        elif check["decision"] == "exclude":
            reason = "tree_" + check["exclusion_ranks"]
        else:
            selected.append(row)
        if check and bool(reason) != (check["decision"] == "exclude"):
            raise ValueError(f"tree selection disagrees with prior exclusion for {run}")
        row["selected"] = not bool(reason)
        audit.append(dict(species=row["species"], run=run, scientific_name=row["scientific_name"],
                          species_id=species_id(row), busco_percent=row["busco_percent"],
                          sequence_screen=old.get("sequence_screen", ""), screen_rank=old.get("screen_rank", ""),
                          comparable_loci=old.get("comparable_loci", ""), registered_support=old.get("registered_support", ""),
                          tree_qc=check.get("decision", "not_tested"),
                          candidate_ranks=check.get("candidate_ranks", ""), protected_ranks=check.get("protected_ranks", ""),
                          selected=row["selected"], reason=reason))
    if {r["run"] for r in retained} != {r["run"] for r in selected}:
        raise ValueError("final sample selection disagrees with tree results")
    for r in prior.values():
        if not r["reason"]:
            raise ValueError("selected run missing from input metadata")
        audit.append({**r, "selected": False, "tree_qc": "not_tested"})
    selected.sort(key=lambda r: (r["species"], r["run"]))
    write_tsv(destination / "samples.tsv", list(retained[0]), retained)
    write_tsv(destination / "metadata_high_busco.tsv", list(selected[0]), selected)
    write_tsv(destination / "metadata_all.tsv", list(all_rows[0]), all_rows)
    with atomic_writer(destination / "species_high_busco.txt") as handle:
        handle.writelines(n + "\n" for n in names)
    write_tsv(destination / "sample_qc.tsv", list(audit[0]), audit)
    stages = []
    conflicts = sum(r["reason"] == "sequence_screen" for r in audit if r["run"] not in prior)
    remaining = len(audit)
    for stage, count in [
        ("build_selection", sum(r["sequence_screen"] != "discordant" for r in prior.values())),
        ("sequence_screen", conflicts + sum(r["sequence_screen"] == "discordant" for r in prior.values())),
        ("analysis_selection", len(all_rows) - len(samples) - conflicts),
        ("tree_taxonomy", len(samples) - len(retained)),
    ]:
        stages.append(dict(stage=stage, input_runs=remaining, excluded_runs=count, retained_runs=remaining-count))
        remaining -= count
    write_tsv(destination / "qc_summary.tsv", list(stages[0]), stages)
    selection = json.loads((source / "selection.json").read_text())
    rows = retention_rows(audit, prior, build_cutoff, selection.get("completeness_threshold"))
    plot_retention(rows, destination / "run_retention.svg")
    selection.update(created_at=now(), selected_runs=len(retained), selected_samples=len(names),
                     selected_species=len({species_id(r) for r in retained}), before_tree_qc_runs=len(samples),
                     taxonomy_check=file_record(report / "summary.json"), tree_excluded_samples=len(excluded))
    write_json(destination / "selection.json", selection)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["select", "tree"])
    for name in ("source", "report", "destination"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--history", type=Path)
    args = parser.parse_args()
    if args.action == "select":
        select(args.source, args.report, args.destination, args.history)
    else:
        publish_tree(args.source, args.report, args.destination)
