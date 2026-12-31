#!/usr/bin/env python3
"""Screen unrooted species-tree splits against a frozen taxonomy."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import groupby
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


def spread_labels(positions, height, gap):
    """Fit ordered labels to the track with a minimum gap and minimal squared displacement."""
    # Subtract the required spacing, then pool adjacent out-of-order groups.
    groups = []
    for i, position in enumerate(positions):
        mean, count = position - i * gap, 1
        while groups and groups[-1][0] > mean:
            previous, size = groups.pop()
            mean = (mean * count + previous * size) / (count + size)
            count += size
        groups.append((mean, count))
    first = gap / 2
    last = height - (len(positions) - 0.5) * gap
    offsets = (min(last, max(first, mean)) for mean, size in groups for _ in range(size))
    return [offset + i * gap for i, offset in enumerate(offsets)]


def cladogram_segments(tree, tips, left, width, pitch):
    """Align all tips to the right and separate closely spaced twigs for lighter rendering."""
    depth, y = {}, {tip: (i + 0.5) * pitch for i, tip in enumerate(tips)}
    for node in tree.traverse("postorder"):
        depth[node] = 0 if node.is_leaf else 1 + max(depth[c] for c in node.children)
        if not node.is_leaf:
            y[node] = (y[node.children[0]] + y[node.children[-1]]) / 2
    x = {node: left + width * (1 - d / depth[tree]) for node, d in depth.items()}
    main, fine = [], []
    for node in depth:
        low, high = (y[node], y[node]) if node.is_leaf else (y[node.children[0]], y[node.children[-1]])
        lines = fine if pitch < 2 and high - low < 2 else main
        if not node.is_leaf:
            lines.append([(x[node], low), (x[node], high)])
        if not node.is_root:
            lines.append([(x[node.up], y[node]), (x[node], y[node])])
    return main, fine


def plot_rank(tree, labels, events, protected, path, samples=None):
    """Draw a tip-aligned cladogram in tree order. All distances here are in points."""
    import matplotlib as mpl
    from matplotlib.collections import LineCollection, PolyCollection
    from matplotlib.figure import Figure
    from matplotlib.font_manager import FontProperties
    from matplotlib.patches import Patch
    from matplotlib.textpath import TextToPath
    from figure_colors import TAXONOMY_COLORS as colors, TAXONOMY_LABELS

    candidates = {e["species"] for e in events}
    grouped = {n for g in protected for n in g["protected_tips"].split(";")}
    tips = list(tree.leaves())
    states = ["Candidate" if t.name in candidates else "Protected" if t.name in grouped else
              "Other" if t.name in labels else "Missing" for t in tips]
    counts = Counter(states)
    names = [samples[t.name]["scientific_name"] if samples else t.name for t in tips]
    repeats = Counter(names)
    flagged = [i for i, state in enumerate(states) if state in ("Candidate", "Protected")]
    suffixes = {i: samples[tips[i].name]["run"] if samples and repeats[names[i]] > 1 else ""
                for i in flagged}

    # Use every tip, including those missing the rank, to size the status track.
    gap = 10.5
    height = max(96, min(558, len(tips) * 8.5), gap * len(flagged))
    pitch = height / len(tips)
    positions = [(i + 0.5) * pitch for i in flagged]
    targets = spread_labels(positions, height, gap)
    font = FontProperties(family="DejaVu Sans", size=7.6, style="italic" if samples else "normal")
    upright = FontProperties(family="DejaVu Sans", size=7)
    measure = TextToPath()
    widths = {i: measure.get_text_width_height_descent(names[i], font, False)[0] for i in flagged}
    text_width = max((widths[i] + (4 + measure.get_text_width_height_descent(suffixes[i], upright, False)[0]
                                   if suffixes[i] else 0)
                      for i in flagged), default=0)
    margin, track, top = 12, 9, 34
    leaders = 38 if flagged else 0
    tree_width = max(260, 504 - 2 * margin - 4 - track - leaders - text_width)
    bar = margin + tree_width + 4
    label_x = bar + track + leaders
    width = label_x + text_width + margin
    total = top + height + margin

    with mpl.rc_context({"pdf.fonttype": 42, "svg.fonttype": "none", "text.parse_math": False,
                         "font.family": "DejaVu Sans", "text.color": "#202020"}):
        fig = Figure(figsize=(width / 72, total / 72))
        ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(height + margin, -top))
        ax.set_axis_off()
        ax.text(margin, -19, path.name.capitalize(), fontsize=9, weight="bold", va="center")
        handles = [Patch(facecolor=color, label=f"{TAXONOMY_LABELS[state]} ({counts[state]:,})")
                   for state, color in colors.items()]
        ax.legend(handles=handles, loc="center right", bbox_to_anchor=(width - margin, -19),
                  bbox_transform=ax.transData, frameon=False, ncol=4, fontsize=7.5,
                  handlelength=1, handletextpad=0.5, columnspacing=1.5, borderaxespad=0, borderpad=0)
        branches, fine = cladogram_segments(tree, tips, margin, tree_width, pitch)
        if fine:
            ax.add_collection(LineCollection(fine, colors="#B9BEC1", linewidths=min(0.25, pitch * 0.38),
                                             gid="terminal_branches"))
        ax.add_collection(LineCollection(branches, colors="#71777B", linewidths=0.32 if fine else 0.5,
                                         gid="cladogram"))
        cells, fills = [], []
        start = 0
        for state, run in groupby(states):
            end = start + sum(1 for _ in run)
            cells.append([(bar, start * pitch), (bar + track, start * pitch),
                          (bar + track, end * pitch), (bar, end * pitch)])
            fills.append(colors[state])
            start = end
        ax.add_collection(PolyCollection(cells, facecolors=fills, edgecolors="none", antialiaseds=False,
                                         gid="taxonomy_status"))
        for i, source_y, target_y in zip(flagged, positions, targets):
            color = colors[states[i]]
            ax.plot([bar + track, bar + track + 4, label_x - 7, label_x - 3],
                    [source_y, source_y, target_y, target_y], color=color, lw=0.5)
            ax.text(label_x, target_y, names[i], fontproperties=font, va="center", color=color,
                    gid=f"taxon_{i}")
            if suffixes[i]:
                ax.text(label_x + widths[i] + 4, target_y, suffixes[i], fontproperties=upright, va="center")
        path.mkdir(parents=True)
        for ext in ("pdf", "svg"):
            fig.savefig(path / ("tree." + ext), facecolor="white")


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
                plot_rank(source, labels, events, saved, stage / "ranks" / rank, samples=species)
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
