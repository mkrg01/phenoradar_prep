#!/usr/bin/env python3
"""Draw phylogenetic block trees without rerunning selection or inference."""
import argparse
from collections import Counter, defaultdict
from io import BytesIO
import json
import math
from pathlib import Path
from xml.dom import XML_NAMESPACE, minidom

from common import read_tsv
from contrast_metadata import (BLOCK_COLUMN, BLOCK_SUMMARY_TREE, CIRCULAR_SUFFIX, CONTRAST_PAIR_LABEL,
                               PHYLOGENETIC_BLOCK_TREE, canonical_rows)
from expanded_pair_clades import COLUMN, clade_roots
from figure_colors import (
    BINARY_TRAIT_COLORS, CONTRAST_PAIR_COLOR, PHYLOGENETIC_BLOCK_BACKGROUND,
    PHYLOGENETIC_BLOCK_COLOR, normalize_trait_state_labels,
)
from plot_circular_block_tree import LABEL_SIZE, TIP_LABEL_ID, draw_circular_tree
from plot_phylogenetic_block_summary import draw_block_summary, draw_rectangular_scale
from plot_membership import draw_membership
from sample_identity import species_id


def tip_identity(row, samples):
    """Resolve explicit names and runs without splitting computational sample IDs."""
    records = samples.get(row["species"], [row])
    names = {r.get("scientific_name") or r.get("species_id", "").replace("_", " ")
             for r in records}
    names.discard("")
    if len(names) > 1:
        raise ValueError(f"conflicting scientific names for plot tip: {row['species']}")
    name = next(iter(names), row.get("scientific_name") or row.get("species_id", "").replace("_", " "))
    runs = sorted({r["run"] for r in records if r.get("run")})
    # Legacy metadata may contain only an opaque sample ID. Keep it upright.
    return name or row["species"], bool(name), ", ".join(runs)


def paired_clades(phy, rows):
    """Validate that each recorded pair is exactly one two-tip summary clade."""
    pairs = {}
    for tip in phy.leaves():
        pair = rows[tip.name].get("contrast_pair_id", "")
        if pair:
            pairs.setdefault(pair, []).append(tip)
    clades = {}
    for pair, tips in pairs.items():
        if len(tips) != 2:
            raise ValueError(f"contrast pair {pair} must have exactly two representative tips")
        root = phy.common_ancestor(tips)
        if set(root.leaf_names()) != {tip.name for tip in tips}:
            raise ValueError(f"contrast pair {pair} is not a summary-tree clade")
        clades[pair] = root
    return clades


def use_dated_lengths(phy, path):
    """Use the dated tree's lengths on the existing rooted display topology."""
    from ete4 import Tree

    dated = Tree(Path(path).read_text(), parser=1)
    names = set(phy.leaf_names())
    available = list(dated.leaf_names())
    if len(set(available)) != len(available) or not names <= set(available):
        raise ValueError("dated tree must contain every display representative exactly once")
    if any(node.dist is None or not math.isfinite(node.dist) or node.dist < 0
           for node in dated.descendants()):
        raise ValueError("dated tree requires finite nonnegative branch lengths")
    dated.prune(sorted(names), preserve_branch_length=True)

    # Match rooted clades independently of child order or internal node labels.
    index = {}
    def clades(tree):
        keys = {}
        for node in tree.traverse("postorder"):
            key = node.name if node.is_leaf else tuple(sorted(keys[child] for child in node.children))
            keys[node] = index.setdefault(key, len(index))
        return {key: node for node, key in keys.items()}

    display, times = clades(phy), clades(dated)
    if display.keys() != times.keys():
        raise ValueError("dated tree and representative tree have different rooted topologies")
    heights = [dated.get_distance(dated, tip) for tip in dated.leaves()]
    # treePL writes branch lengths to six decimal places.
    if max(heights) - min(heights) > len(available) * 1.00001e-6:
        raise ValueError("dated tree requires ultrametric branch lengths")
    for key, node in display.items():
        if not node.is_root:
            node.dist = times[key].dist


def save_tree_svg(fig, path):
    """Let the viewer lay out each editable label using the font it renders."""
    with BytesIO() as svg:
        fig.savefig(svg, format="svg")
        document = minidom.parseString(svg.getvalue())
    labels = defaultdict(list)
    for group in document.getElementsByTagName("g"):
        group_id = group.getAttribute("id")
        if group_id.startswith(TIP_LABEL_ID):
            labels[group_id.rsplit("_", 1)[0]].append(group)
    for label_id, (prefix, species, suffix) in labels.items():
        text = prefix.getElementsByTagName("text")[0]
        text.setAttributeNS(XML_NAMESPACE, "xml:space", "preserve")
        name = species.getElementsByTagName("text")[0]
        ending = suffix.getElementsByTagName("text")[0]
        if "text-anchor: end" in ending.getAttribute("style"):
            for attr in ("style", "x", "y", "transform"):
                text.setAttribute(attr, ending.getAttribute(attr))
        span = document.createElementNS(text.namespaceURI, "tspan")
        if "font-style: italic" in name.getAttribute("style"):
            span.setAttribute("font-style", "italic")
        span.appendChild(name.firstChild)
        text.appendChild(span)
        text.appendChild(ending.firstChild)
        for group in (species, suffix):
            group.parentNode.removeChild(group)
        prefix.setAttribute("id", label_id)
    path.write_bytes(document.toxml(encoding="utf-8"))


def save_tree_figure(fig, outdir, stem):
    """Retire the old detailed filenames after saving both replacement formats."""
    output = Path(outdir)
    output.mkdir(parents=True, exist_ok=True)
    fig.savefig(output / f"{stem}.pdf")
    save_tree_svg(fig, output / f"{stem}.svg")
    for extension in ("pdf", "svg"):
        (output / f"{stem}_id.{extension}").unlink(missing_ok=True)


def plot(tree, metadata, summary, outdir, samples=None, expanded=True, dated_tree=None, taxonomy_tips=None,
         trait_state_labels=None):
    """Draw block phylograms and a block summary.

    Accept expanded for callers of the former two-mode renderer.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.font_manager import FontProperties
    from matplotlib.legend import Legend
    from matplotlib.lines import Line2D
    from matplotlib.textpath import TextToPath
    from ete4 import Tree
    info = json.loads(Path(summary).read_text())
    labels = normalize_trait_state_labels(trait_state_labels)
    stem = PHYLOGENETIC_BLOCK_TREE
    circular_stem = stem + CIRCULAR_SUFFIX
    metadata_rows = canonical_rows(read_tsv(metadata), trait_clades=True)
    rows = {r["species"]: r for r in metadata_rows if r["is_representative"] == "1"}
    if not Path(tree).read_text().strip():
        if rows or info["summary_species"]:
            raise ValueError("empty summary tree has nonempty representatives")
        fig, ax = plt.subplots(figsize=(7.2, 2))
        ax.set_axis_off()
        ax.text(0.5, 0.5, f"No species with observed {info['trait']}\n0 contrast pairs",
                ha="center", va="center", transform=ax.transAxes)
        try:
            save_tree_figure(fig, outdir, stem)
            save_tree_figure(fig, outdir, circular_stem)
            save_tree_figure(fig, outdir, BLOCK_SUMMARY_TREE)
            fig.set_size_inches(89 / 25.4, 1)
            save_tree_figure(fig, outdir, "trait_membership")
        finally:
            plt.close(fig)
        return
    phy = Tree(Path(tree).read_text(), parser=0)
    if not info.get("pair_ids_follow_tree"):
        # Preserve the layout of older results with name-ordered pair IDs.
        counts = {}
        for node in phy.traverse("postorder"):
            counts[node] = sum(counts[c] for c in node.children) if node.children else 1
            node.children.sort(key=lambda c: counts[c], reverse=True)
    tips = list(phy.leaves())
    if set(phy.leaf_names()) != set(rows):
        raise ValueError("plot labels differ from summary tree")
    if dated_tree:
        use_dated_lengths(phy, dated_tree)
    clades = paired_clades(phy, rows)
    paired_nodes = {node for root in clades.values() for node in root.traverse()}
    paired_edges = {node for root in clades.values() for node in root.descendants()}
    expanded_roots = clade_roots(phy, rows)
    expanded_nodes = {node for root in expanded_roots.values() for node in root.traverse()}
    expanded_edges = {node for root in expanded_roots.values() for node in root.descendants()}
    expected = {tip.name: pair for pair, root in expanded_roots.items() for tip in root.leaves()}
    if any(row.get(COLUMN, "") != expected.get(name, "") for name, row in rows.items()):
        raise ValueError("expanded-pair plot assignments differ from maximal clades")
    sample_rows = defaultdict(list)
    for row in read_tsv(samples) if samples else []:
        sample_rows[row["species"]].append(row)
    taxon_by_sample = {}
    samples_by_taxon = defaultdict(set)
    for row in metadata_rows:
        sample = row["species"]
        records = sample_rows.get(sample, [row])
        taxon = species_id({**row, **records[0]})
        taxon_by_sample[sample] = taxon
        samples_by_taxon[taxon].update((sample, record.get("run", "")) for record in records)
    identities = {node: tip_identity(rows[node.name], sample_rows) for node in tips}
    states = sorted({r[info["trait"]] for r in rows.values()})
    state_order = info.get("state_order", sorted({r[info["trait"]] for r in metadata_rows if r[info["trait"]] != ""}))
    # Preserve binary colors even in legacy summaries containing only one state.
    if set(state_order) <= {"0", "1"}:
        state_order = ["0", "1"]
    if "" in states or len(state_order) > 2 or not set(states) <= set(state_order):
        raise ValueError("plot requires at most two observed trait states matching the recorded state order")
    colors = dict(zip(state_order, BINARY_TRAIT_COLORS.values()))
    if labels is None:
        legacy = info.get("trait_labels", {})
        labels = {state: f"{info['trait']} = {legacy.get(state, state)}" for state in states}
    elif not set(states) <= labels.keys():
        raise ValueError("trait_state_labels requires binary trait states 0 and 1")
    tip_colors = {node: colors[rows[node.name][info["trait"]]] for node in tips}
    headings = {state: (labels[state], colors[state]) for state in states}
    trait_legend = [headings[state] for state in states]
    distance = {phy: 0.0}
    for node in phy.traverse("preorder"):
        for child in node.children:
            distance[child] = distance[node] + (child.dist or 0)

    # Lay out in physical points so 8 pt labels stay 8 pt in the exported figure.
    italic = FontProperties(family="DejaVu Sans", style="italic", size=8)
    upright = FontProperties(family="DejaVu Sans", size=8)
    text_path = TextToPath()
    def text_width(value, font):
        return text_path.get_text_width_height_descent(str(value), font, ismath=False)[0]
    def tip_label(node, upright_font, italic_font):
        row = rows[node.name]
        name, scientific, run = identities[node]
        clade = row.get("trait_clade_id") or "-"
        prefix = f"Clade {clade} (n = {row['n_species_in_trait_clade']}; "
        suffix = ")"
        if len(samples_by_taxon[taxon_by_sample[node.name]]) > 1:
            suffix = f"; run = {run})" if run else f"; sample = {node.name})"
        return ((prefix, upright_font), (name, italic_font if scientific else upright_font), (suffix, upright_font))

    def measure_labels(upright_font, italic_font):
        return {node: [(part, font, text_width(part, font))
                       for part, font in tip_label(node, upright_font, italic_font)] for node in tips}

    tip_labels = measure_labels(upright, italic)
    tip_width = max(sum(width for _, _, width in parts) for parts in tip_labels.values())
    margin, gap, row_height, legend_height = 12, 10, 13, 76
    tree_width = max(180, 7.2 * 72 - margin * 2 - gap - tip_width)
    name_x = margin + tree_width + gap
    legend_entries = [text_width(label, upright) + 30 for label, _ in trait_legend]
    inline_legend = sum(legend_entries) <= 7.2 * 72 - margin * 2
    legend_columns = len(states) if inline_legend else 1
    extra_legend_height = 16 * (len(states) - legend_columns)
    legend_height += extra_legend_height
    legend_width = max(sum(legend_entries) if inline_legend else max(legend_entries),
                       text_width(CONTRAST_PAIR_LABEL, upright) + 24 if clades else 0,
                       text_width("Phylogenetic block", upright) + 24 if expanded_roots else 0)
    height = (len(tips) - 1) * row_height + 44 + margin + legend_height
    maximum = max(distance.values())
    x = {node: margin + value / (maximum or 1) * tree_width for node, value in distance.items()}
    y = {node: 44 + i * row_height for i, node in enumerate(tips)}
    for node in phy.traverse("postorder"):
        if not node.is_leaf:
            y[node] = sum(y[c] for c in node.children) / len(node.children)

    labeled_roots = {f"Block {block_id}": root for block_id, root in expanded_roots.items()}
    groups = []
    for label, root in labeled_roots.items():
        positions = [y[tip] for tip in root.leaves()]
        groups.append((label, min(positions), max(positions)))
    group_width = max((text_width(label, upright) for label, _, _ in groups), default=0)

    def branch_color(node, pair_marks, block_marks):
        if node in pair_marks:
            return CONTRAST_PAIR_COLOR
        return PHYLOGENETIC_BLOCK_COLOR if node in block_marks else "#202020"

    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 8,
                         "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
                         "lines.solid_capstyle": "butt", "savefig.facecolor": "white",
                         "text.parse_math": False}):
        name_end = name_x + tip_width
        bracket_x = name_end + 12
        group_x = bracket_x + 6
        right_edge = group_x + group_width if groups else name_end
        width = max(7.2 * 72, right_edge + margin, margin * 2 + legend_width)
        fig = plt.figure(figsize=(width / 72, height / 72))
        ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(0, height))
        ax.set_axis_off()
        for label, bottom, top in groups:
            ax.fill_betweenx([bottom - row_height * 0.46, top + row_height * 0.46],
                             x[labeled_roots[label]], bracket_x + 2,
                             facecolor=PHYLOGENETIC_BLOCK_BACKGROUND, alpha=0.76,
                             linewidth=0, zorder=0)
            low, high = bottom - row_height * 0.32, top + row_height * 0.32
            ax.plot([bracket_x - 4, bracket_x, bracket_x, bracket_x - 4], [low, low, high, high],
                    color=PHYLOGENETIC_BLOCK_COLOR, linewidth=0.7)
            ax.text(group_x, (bottom + top) / 2, label, fontproperties=upright,
                    va="center", color=PHYLOGENETIC_BLOCK_COLOR)
        for node in phy.traverse():
            if node.children:
                ax.plot([x[node]] * 2, [min(y[c] for c in node.children), max(y[c] for c in node.children)],
                        color=branch_color(node, paired_nodes, expanded_nodes), linewidth=0.7)
            for child in node.children:
                ax.plot([x[node], x[child]], [y[child]] * 2,
                        color=branch_color(child, paired_edges, expanded_edges), linewidth=0.7)
        for tip_index, node in enumerate(tips):
            ax.plot([x[node] + 1, name_x - 3], [y[node]] * 2, color="#B4B4B4",
                    linewidth=0.4, linestyle=(0, (1.5, 2)), zorder=1)
            position = name_x
            for part_index, (part, font, part_width) in enumerate(tip_labels[node]):
                ax.text(position, y[node], part, fontproperties=font, va="center", color=tip_colors[node],
                        gid=f"{TIP_LABEL_ID}{tip_index}_{part_index}")
                position += part_width
        legend = ax.legend(
            handles=[Line2D([], [], linewidth=0, label=label) for label, _ in trait_legend],
            loc="upper left", bbox_to_anchor=(margin, height - margin), bbox_transform=ax.transData,
            ncol=legend_columns, frameon=False, borderaxespad=0,
            handlelength=0, handletextpad=0, columnspacing=1.5,
        )
        for text, (_, color) in zip(legend.get_texts(), trait_legend):
            text.set_color(color)
        if clades:
            handles = [Line2D([], [], color=CONTRAST_PAIR_COLOR, linewidth=0.7)]
            names = [CONTRAST_PAIR_LABEL]
            if expanded_roots:
                handles.append(Line2D([], [], color=PHYLOGENETIC_BLOCK_COLOR, linewidth=0.7))
                names.append("Phylogenetic block")
            ax.add_artist(Legend(ax, handles, names, loc="upper left",
                                 bbox_to_anchor=(margin, height - margin - 32 - extra_legend_height),
                                 bbox_transform=ax.transData, frameon=False, borderaxespad=0,
                                 handlelength=1.2, handletextpad=0.6))
        draw_rectangular_scale(ax, margin, tree_width, maximum, bool(dated_tree))
        try:
            save_tree_figure(fig, outdir, stem)
        finally:
            plt.close(fig)

        for font in (upright, italic):
            font.set_size(LABEL_SIZE)
        branch_colors = [{node: branch_color(node, pair, block) for node in distance}
                         for pair, block in [(paired_nodes, expanded_nodes), (paired_edges, expanded_edges)]]
        fig = draw_circular_tree(phy, distance, measure_labels(upright, italic), tip_colors,
                                 labeled_roots, branch_colors, trait_legend, dated=bool(dated_tree))
        try:
            save_tree_figure(fig, outdir, circular_stem)
        finally:
            plt.close(fig)

        annotations = {}
        reference_title = ""
        if expanded_roots:
            reference_state = state_order[-1]
            reference_title = f"Representative ({headings[reference_state][0]})"
            families = {row["species"]: row["family"] for row in read_tsv(taxonomy_tips)} if taxonomy_tips else {}
            counts = Counter((row.get(BLOCK_COLUMN), row[info["trait"]]) for row in metadata_rows)
            for block, pair in clades.items():
                tip, = (tip for tip in pair.leaves() if rows[tip.name][info["trait"]] == reference_state)
                name, scientific, _ = identities[tip]
                family = families.get(tip.name) or sample_rows.get(tip.name, [rows[tip.name]])[0].get("family", "")
                annotations[block] = (name, scientific, family, [counts[block, state] for state in state_order])
        fig = draw_block_summary(phy, distance, expanded_roots, annotations,
                                 [headings[state] for state in state_order if state in headings],
                                 reference_title, dated=bool(dated_tree))
        try:
            save_tree_figure(fig, outdir, BLOCK_SUMMARY_TREE)
        finally:
            plt.close(fig)
        fig = draw_membership(metadata_rows, info["trait"],
                              {state: headings[state] for state in state_order if state in headings})
        try:
            save_tree_figure(fig, outdir, "trait_membership")
        finally:
            plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["tree", "metadata", "summary", "outdir"]:
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--samples", help="Sample manifest with explicit scientific_name and run columns")
    parser.add_argument("--expanded", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--dated-tree", help="Use a matching dated species tree for plotted branch lengths")
    parser.add_argument("--taxonomy-tips", help="Use the family column of a matching dated-tree tips TSV")
    parser.add_argument("--trait-state-labels", type=json.loads, help="JSON mapping from 0 and 1 to figure labels")
    plot(**vars(parser.parse_args()))
