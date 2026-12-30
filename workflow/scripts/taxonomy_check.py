#!/usr/bin/env python3
"""Screen unrooted species-tree splits against a frozen taxonomy."""
import argparse
from collections import defaultdict
from functools import lru_cache
import json
import math
from pathlib import Path
import sqlite3
import tempfile

import taxonomy_splits
from common import file_record, now, read_tsv, write_json, write_tsv
from phylogeny_outgroup import outgroup_ids, validate_root
from sample_identity import species_id

DEFAULTS = {"enabled": False, "ranks": ["family", "subfamily", "tribe", "subtribe", "genus"],
            "exclude_ranks": ["family"], "plots": False}
RANKS = set("domain superkingdom kingdom subkingdom superphylum phylum subphylum superclass class subclass "
            "infraclass superorder order suborder infraorder parvorder superfamily family subfamily "
            "supertribe tribe subtribe genus subgenus section subsection series subseries species subspecies "
            "varietas forma".split())


def validate_settings(settings):
    if not isinstance(settings, dict):
        raise ValueError("taxonomy_check must be a mapping")
    unknown = set(settings) - set(DEFAULTS)
    if unknown:
        raise ValueError("unknown taxonomy_check settings: " + ", ".join(sorted(unknown)))
    result = {**DEFAULTS, **settings}
    ranks = result["ranks"]
    if (not isinstance(ranks, list) or not ranks or
            any(not isinstance(r, str) or r not in RANKS for r in ranks) or len(set(ranks)) != len(ranks)):
        raise ValueError("taxonomy_check.ranks must be a nonempty list of unique named NCBI ranks")
    for key in ["enabled", "plots"]:
        if type(result[key]) is not bool:
            raise ValueError(f"taxonomy_check.{key} must be true or false")
    if "exclude_ranks" not in settings and "family" not in ranks:
        result["exclude_ranks"] = []
    exclude = result["exclude_ranks"]
    if (not isinstance(exclude, list) or any(r not in ranks for r in exclude)
            or len(set(exclude)) != len(exclude)):
        raise ValueError("taxonomy_check.exclude_ranks must be a unique subset of ranks")
    return result


class Taxonomy:
    """Read only the project's frozen ETE database; no NCBI/network calls."""
    def __init__(self, path):
        self.db = sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro", uri=True)

    @lru_cache(maxsize=None)
    def canonical(self, taxid):
        seen = set()
        while taxid not in seen:
            seen.add(taxid)
            row = self.db.execute("SELECT taxid_new FROM merged WHERE taxid_old=?", (taxid,)).fetchone()
            if row is None:
                return taxid
            taxid = row[0]
        raise ValueError("cycle in merged taxonomy IDs")

    @lru_cache(maxsize=None)
    def node(self, taxid):
        return self.db.execute("SELECT taxid,spname,rank,track FROM species WHERE taxid=?",
                               (self.canonical(taxid),)).fetchone()

    @lru_cache(maxsize=None)
    def lineage(self, taxid):
        node = self.node(taxid)
        if node is None:
            return {}
        result = {}
        for value in node[3].split(","):
            ancestor = self.node(int(value))
            if ancestor is None:
                raise ValueError(f"incomplete frozen taxonomy lineage for {taxid}")
            if ancestor[2] in RANKS:
                if ancestor[2] in result:
                    raise ValueError(f"repeated rank in frozen taxonomy lineage for {taxid}")
                result[ancestor[2]] = (ancestor[0], ancestor[1])
        return result


def load_samples(path):
    rows = read_tsv(path)
    species, runs = {}, set()
    for row in rows:
        if not all(row.get(k, "").strip() for k in ["species", "scientific_name", "taxid", "run"]):
            raise ValueError("samples require species, scientific_name, taxid and run")
        if row["run"] in runs:
            raise ValueError("duplicated run in samples: " + row["run"])
        runs.add(row["run"])
        int(row["taxid"])
        name = row["species"]
        if name in species and any(row[k] != species[name][k] for k in ["scientific_name", "taxid"]):
            raise ValueError("conflicting species metadata: " + name)
        species[name] = row
    if not species:
        raise ValueError("empty sample manifest")
    return rows, dict(sorted(species.items()))


def parse_tree(text, allowed, exact=False):
    from ete4 import Tree
    if not text.strip() or text.count(";") != 1:
        raise ValueError("expected one nonempty Newick tree")
    tree = Tree(text.strip(), parser=1)
    names = list(tree.leaf_names())
    if len(names) < 4 or len(names) != len(set(names)):
        raise ValueError("tree needs at least four unique species labels")
    if set(names) - set(allowed) or (exact and set(names) != set(allowed)):
        raise ValueError("tree species differ from sample manifest")
    for node in tree.traverse():
        if node.dist is not None and (not math.isfinite(node.dist) or node.dist < 0):
            raise ValueError("invalid branch length")
    return tree


def plot_rank(tree, labels, events, protected, path):
    """A compact cladogram in source tip order. Branch depth is topological."""
    from matplotlib.figure import Figure
    from matplotlib.collections import LineCollection
    from matplotlib.lines import Line2D
    candidates = {e["species"] for e in events}
    grouped = {n for g in protected for n in g["protected_tips"].split(";")}
    colors = {"Candidate": "#bd392c", "Protected": "#087b82", "Other": "#85929d", "Missing": "#dddde0"}
    fig = Figure(figsize=(11, min(60, max(5, len(labels) * 0.18))))
    ax = fig.subplots()
    depth, pos, lines = {}, {}, []
    for node in tree.traverse("preorder"):
        depth[node] = 0 if node.is_root else depth[node.up] + 1
    order = list(tree.leaves())
    for i, tip in enumerate(order):
        pos[tip] = -i
    for node in tree.traverse("postorder"):
        if not node.is_leaf:
            y = [pos[c] for c in node.children]
            pos[node] = (min(y) + max(y)) / 2
            lines.append([(depth[node], min(y)), (depth[node], max(y))])
        if not node.is_root:
            lines.append([(depth[node.up], pos[node]), (depth[node], pos[node])])
    ax.add_collection(LineCollection(lines, colors="#adb6c2", linewidths=0.45))
    tip_color = []
    for tip in order:
        name = tip.name
        kind = ("Candidate" if name in candidates else "Protected" if name in grouped else
                "Other" if name in labels else "Missing")
        if kind in ("Candidate", "Protected") or len(order) <= 100:
            ax.annotate(name, (depth[tip], pos[tip]), xytext=(4, 0), textcoords="offset points",
                        va="center", color=colors[kind], fontsize=7)
        tip_color.append(colors[kind])
    ax.scatter([depth[t] for t in order], [pos[t] for t in order], c=tip_color, s=6, linewidths=0)
    ax.legend(handles=[Line2D([], [], marker="o", linestyle="", color=color, label=k)
                       for k, color in colors.items()], ncol=4, loc="lower left", bbox_to_anchor=(0, 1))
    ax.set_axis_off()
    ax.set_title(path.name, loc="right")
    path.mkdir(parents=True)
    for ext in ("pdf", "svg"):
        fig.savefig(path / ("tree." + ext), bbox_inches="tight")


def check(tree, tree_qc, samples, taxonomy, outdir, settings=None):
    settings = validate_settings({} if settings is None else settings)
    inputs = {k: Path(v).resolve() for k, v in dict(tree=tree, tree_qc=tree_qc, samples=samples,
               taxonomy=taxonomy).items()}
    if Path(outdir).is_symlink():
        raise ValueError("check output directory must not be a symlink")
    out = Path(outdir).resolve()
    if any(out == p or out in p.parents for p in inputs.values()):
        raise ValueError("check output directory overlaps its inputs")
    if out.exists() and any(out.iterdir()):
        marker = out / "summary.json"
        if not marker.is_file() or json.loads(marker.read_text()).get("report_type") != "taxonomy_check":
            raise ValueError("refusing to replace a directory not owned by taxonomy_check")
    rows, species = load_samples(samples)
    names = list(species)
    source = parse_tree(inputs["tree"].read_text(), names, exact=True)
    tree_report = json.loads(inputs["tree_qc"].read_text())
    if tree_report.get("species") != len(names):
        raise ValueError("species-tree QC disagrees with its leaf count")
    outgroup = outgroup_ids(tree_report.get("outgroup"))
    validate_root(source, outgroup)
    records = {key: file_record(path) for key, path in inputs.items()}
    tax = Taxonomy(taxonomy)
    try:
        taxa = {name: tax.lineage(int(row["taxid"])) for name, row in species.items()}
    finally:
        tax.db.close()
    ranks = settings["ranks"]
    ids = {n: species_id(row) for n, row in species.items()}
    runs = defaultdict(list)
    for row in rows:
        runs[row["species"]].append(row["run"])
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".taxonomy-check-", dir=out.parent) as tmp:
        stage = Path(tmp) / "report"
        stage.mkdir()
        write_tsv(stage / "taxonomy.tsv", ["tip", *ranks], (
            {"tip": n, **{r: f"{v[1]} [{v[0]}]" for r, v in taxa[n].items() if r in ranks}} for n in names))
        reports, candidates, protected, rank_rows = [], [], [], []
        flags, shields = defaultdict(list), defaultdict(list)
        for rank in ranks:
            labels = {n: taxa[n][rank] for n in names if rank in taxa[n]}
            groups, events, saved = taxonomy_splits.assess(source, rank, labels, ids)
            reports.extend(groups)
            protected.extend(saved)
            for group in saved:
                for n in group["protected_tips"].split(";"):
                    shields[n].append(rank)
            for event in events:
                n = event["species"]
                candidates.append(dict(event, candidate_id=f"candidate_{len(candidates)+1:06d}",
                                       scientific_name=species[n]["scientific_name"],
                                       run_ids=";".join(sorted(runs[n])),
                                       exclude_at_rank=rank in settings["exclude_ranks"]))
                if rank not in flags[n]:
                    flags[n].append(rank)
            statuses = {g["focal_taxid"]: g["status"] for g in groups}
            for n in names:
                status = ("missing" if n not in labels else "candidate" if rank in flags[n]
                          else "protected" if rank in shields[n] else statuses[labels[n][0]])
                rank_rows.append(dict(species=n, rank=rank, status=status))
            if settings["plots"]:
                plot_rank(source, labels, events, saved, stage / "ranks" / rank)
        write_tsv(stage / "taxon_results.tsv", [
            "rank", "focal_taxid", "focal_taxon", "tips", "species_count", "status", "distance",
            "tied_splits", "min_matching_species", "min_matching_tips", "min_jaccard",
            "common_mismatches", "protected", "candidates"], reports)
        write_tsv(stage / "candidates.tsv", [
            "candidate_id", "species", "scientific_name", "run_ids", "rank", "role", "registered_taxid",
            "registered_taxon", "focal_taxid", "focal_taxon", "distance", "min_matching_species",
            "tied_splits", "exclude_at_rank"], candidates)
        write_tsv(stage / "protected_groups.tsv", [
            "rank", "registered_taxid", "registered_taxon", "species_count", "members",
            "protected_tips", "focal_taxids"], protected)
        write_tsv(stage / "rank_status.tsv", ["species", "rank", "status"], rank_rows)
        decisions = []
        for row in rows:
            n = row["species"]
            triggers = [r for r in flags[n] if r in settings["exclude_ranks"]]
            decisions.append(dict(row, candidate_ranks=";".join(flags[n]), protected_ranks=";".join(shields[n]),
                                  exclusion_ranks=";".join(triggers), decision="exclude" if triggers else "retain"))
        excluded = [r for r in decisions if r["decision"] == "exclude"]
        write_tsv(stage / "samples.tsv", list(decisions[0]), decisions)
        write_tsv(stage / "excluded_samples.tsv", list(decisions[0]), excluded)
        summary = dict(report_type="taxonomy_check", schema_version=3, method="nearest_split_isolated",
                       created_at=now(), settings=settings, min_matching_species=taxonomy_splits.MIN_MATCH,
                       species=len(names), runs=len(rows), outgroup=outgroup, protected_groups=len(protected),
                       candidate_species=sum(bool(flags[n]) for n in names), candidate_events=len(candidates),
                       excluded_samples=len({r["species"] for r in excluded}), inputs=records,
                       code=[file_record(__file__), file_record(taxonomy_splits.__file__)])
        write_json(stage / "summary.json", summary)
        # Replace only a previously owned report, with rollback on publication failure.
        backup = Path(tmp) / "previous"
        if out.exists():
            out.rename(backup)
        try:
            stage.rename(out)
        except BaseException:
            if backup.exists():
                backup.rename(out)
            raise
    print(json.dumps({"method": summary["method"], "candidate_species": summary["candidate_species"], "output": str(out)}), flush=True)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["tree", "tree-qc", "samples", "taxonomy", "outdir"]:
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--settings", default="{}", help="JSON; see taxonomy_check in config/analysis.yaml")
    args = vars(parser.parse_args())
    args["settings"] = json.loads(args["settings"])
    check(**args)


if __name__ == "__main__":
    main()
