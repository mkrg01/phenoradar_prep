#!/usr/bin/env python3
"""Draw compressed contrast trees without rerunning selection or inference."""
import argparse
import json
import math
from pathlib import Path

from common import read_tsv
from contrast_metadata import CONTRAST_PAIR_TREE, canonical_rows
from expanded_pair_clades import COLUMN, clade_roots
from figure_colors import (
    BINARY_TRAIT_COLORS, CONTRAST_PAIR_COLOR, PHYLOGENETIC_BLOCK_BACKGROUND,
    PHYLOGENETIC_BLOCK_COLOR,
)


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
    clades = []
    for pair, tips in pairs.items():
        if len(tips) != 2:
            raise ValueError(f"contrast pair {pair} must have exactly two representative tips")
        root = phy.common_ancestor(tips)
        if set(root.leaf_names()) != {tip.name for tip in tips}:
            raise ValueError(f"contrast pair {pair} is not a summary-tree clade")
        clades.append(root)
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


def draw_time_axis(ax, left, width, age):
    from matplotlib.ticker import MaxNLocator

    ax.plot([left, left + width], [22, 22], color="#202020", linewidth=0.7)
    for tick in MaxNLocator(nbins=6, steps=[1, 2, 5, 10]).tick_values(0, age):
        if 0 <= tick <= age:
            position = left + (1 - tick / age) * width
            ax.plot([position, position], [19, 22], color="#202020", linewidth=0.7)
            ax.text(position, 16, f"{tick:g}", ha="center", va="top", fontsize=7)
    ax.text(left + width / 2, 3, "Age (Ma)", ha="center", va="bottom", fontsize=7)


def plot(tree, metadata, summary, outdir, samples=None, expanded=False, dated_tree=None):
    """Publication and ID phylograms, sharing topology, counts and pair colors."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.font_manager import FontProperties
    from matplotlib.legend import Legend
    from matplotlib.lines import Line2D
    from matplotlib.textpath import TextToPath
    from ete4 import Tree
    info = json.loads(Path(summary).read_text())
    stem = "phylogenetic_block_tree" if expanded else CONTRAST_PAIR_TREE
    stems = [stem, f"{stem}_id"]
    metadata_rows = canonical_rows(read_tsv(metadata), trait_clades=True)
    rows = {r["species"]: r for r in metadata_rows if r["is_representative"] == "1"}
    if not Path(tree).read_text().strip():
        if rows or info["summary_species"]:
            raise ValueError("empty summary tree has nonempty representatives")
        fig, ax = plt.subplots(figsize=(7.2, 2))
        ax.set_axis_off()
        ax.text(0.5, 0.5, f"No species with observed {info['trait']}\n0 contrast pairs",
                ha="center", va="center", transform=ax.transAxes)
        Path(outdir).mkdir(parents=True, exist_ok=True)
        for stem in stems:
            for extension in ["pdf", "svg"]:
                fig.savefig(Path(outdir) / f"{stem}.{extension}")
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
    paired_nodes = {node for root in clades for node in root.traverse()}
    paired_edges = {node for root in clades for node in root.descendants()}
    expanded_roots = clade_roots(phy, rows) if expanded else {}
    expanded_nodes = {node for root in expanded_roots.values() for node in root.traverse()}
    expanded_edges = {node for root in expanded_roots.values() for node in root.descendants()}
    if expanded:
        expected = {tip.name: pair for pair, root in expanded_roots.items() for tip in root.leaves()}
        if any(row.get(COLUMN, "") != expected.get(name, "") for name, row in rows.items()):
            raise ValueError("expanded-pair plot assignments differ from maximal clades")
    sample_rows = {}
    for row in read_tsv(samples) if samples else []:
        sample_rows.setdefault(row["species"], []).append(row)
    identities = {node: tip_identity(rows[node.name], sample_rows) for node in tips}
    states = sorted({r[info["trait"]] for r in rows.values()})
    state_order = info.get("state_order", sorted({r[info["trait"]] for r in metadata_rows if r[info["trait"]] != ""}))
    # Preserve binary colors even in legacy summaries containing only one state.
    if set(state_order) <= {"0", "1"}:
        state_order = ["0", "1"]
    if "" in states or len(state_order) > 2 or not set(states) <= set(state_order):
        raise ValueError("plot requires at most two observed trait states matching the recorded state order")
    colors = dict(zip(state_order, BINARY_TRAIT_COLORS.values()))
    labels = {state: info.get("trait_labels", {}).get(state, state) for state in states}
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
    def suffix(node, detailed):
        row = rows[node.name]
        fields = [f"n = {row['n_species_in_trait_clade']}"]
        if detailed:
            run = identities[node][2]
            fields += [f"run = {run}" if run else f"sample = {node.name}",
                       f"clade = {row.get('trait_clade_id') or '-'}", f"pair = {row.get('contrast_pair_id') or '-'}"]
            if expanded:
                fields.append(f"block = {row.get(COLUMN) or '-'}")
        return " (" + "; ".join(fields) + ")"
    def label_width(node, detailed):
        name, scientific, _ = identities[node]
        return text_width(name, italic if scientific else upright) + text_width(suffix(node, detailed), upright)
    margin, gap, row_height, legend_height = 12, 10, 13, 58
    if expanded:
        legend_height += 18
    # Keep the same branch-length scale and row spacing in both figures.
    tree_width = max(180, 7.2 * 72 - margin * 2 - gap - max(label_width(n, False) for n in tips))
    name_x = margin + tree_width + gap
    legend_width = max(text_width(info["trait"], upright),
                       sum(text_width(labels[state], upright) + 20 for state in states) + gap,
                       text_width("Contrast pair clade", upright) + 24 if clades else 0,
                       text_width("Phylogenetic block", upright) + 24 if expanded_roots else 0)
    height = (len(tips) - 1) * row_height + 44 + margin + legend_height
    maximum = max(distance.values())
    x = {node: margin + value / (maximum or 1) * tree_width for node, value in distance.items()}
    y = {node: 44 + i * row_height for i, node in enumerate(tips)}
    for node in phy.traverse("postorder"):
        if not node.is_leaf:
            y[node] = sum(y[c] for c in node.children) / len(node.children)

    def branch_color(node, pair_marks, block_marks):
        if node in pair_marks:
            return CONTRAST_PAIR_COLOR
        return PHYLOGENETIC_BLOCK_COLOR if node in block_marks else "#202020"

    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 8,
                         "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
                         "lines.solid_capstyle": "butt", "savefig.facecolor": "white",
                         "text.parse_math": False}):
        for detailed, stem in zip([False, True], stems):
            width = max(7.2 * 72, name_x + max(label_width(n, detailed) for n in tips) + margin,
                        margin * 2 + legend_width)
            fig = plt.figure(figsize=(width / 72, height / 72))
            ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(0, height))
            ax.set_axis_off()
            for root in expanded_roots.values():
                positions = [y[tip] for tip in root.leaves()]
                ax.axhspan(min(positions) - row_height * 0.46, max(positions) + row_height * 0.46,
                           color=PHYLOGENETIC_BLOCK_BACKGROUND, linewidth=0, zorder=0)
            for node in phy.traverse():
                if node.children:
                    ax.plot([x[node]] * 2, [min(y[c] for c in node.children), max(y[c] for c in node.children)],
                            color=branch_color(node, paired_nodes, expanded_nodes), linewidth=0.7)
                for child in node.children:
                    ax.plot([x[node], x[child]], [y[child]] * 2,
                            color=branch_color(child, paired_edges, expanded_edges), linewidth=0.7)
            for node in tips:
                row = rows[node.name]
                ax.plot([x[node] + 3, name_x - 4], [y[node]] * 2, color="#BBBBBB",
                        linewidth=0.4, linestyle=(0, (1.5, 2)), zorder=1)
                ax.scatter(x[node], y[node], color=colors[row[info["trait"]]], s=14,
                           edgecolors="white", linewidths=0.3, zorder=3)
                name, scientific, _ = identities[node]
                font = italic if scientific else upright
                ax.text(name_x, y[node], name, fontproperties=font, va="center", color="#202020")
                ax.text(name_x + text_width(name, font), y[node], suffix(node, detailed),
                        fontproperties=upright, va="center", color="#202020")
            ax.legend(handles=[Line2D([], [], color=colors[s], marker="o", markersize=4,
                                    linestyle="", label=labels[s]) for s in states],
                      title=info["trait"], title_fontsize=8,
                      loc="upper left", bbox_to_anchor=(margin, height - margin), bbox_transform=ax.transData,
                      ncol=len(states), frameon=False, borderaxespad=0,
                      handlelength=0.8, handletextpad=0.5, columnspacing=1.5)
            if clades:
                handles = [Line2D([], [], color=CONTRAST_PAIR_COLOR, linewidth=0.7)]
                names = ["Contrast pair clade"]
                if expanded_roots:
                    handles.append(Line2D([], [], color=PHYLOGENETIC_BLOCK_COLOR, linewidth=0.7))
                    names.append("Phylogenetic block")
                ax.add_artist(Legend(ax, handles, names, loc="upper left",
                                     bbox_to_anchor=(margin, height - margin - 32),
                                     bbox_transform=ax.transData, frameon=False, borderaxespad=0,
                                     handlelength=1.2, handletextpad=0.6))
            if maximum > 0 and dated_tree:
                draw_time_axis(ax, margin, tree_width, maximum)
            elif maximum > 0:
                target = maximum / 5
                magnitude = 10 ** math.floor(math.log10(target))
                scale = max(value * magnitude for value in [1, 2, 5] if value * magnitude <= target)
                end = margin + scale / maximum * tree_width
                ax.plot([margin, end], [22, 22], color="#202020", linewidth=0.7)
                for position in [margin, end]:
                    ax.plot([position] * 2, [20, 24], color="#202020", linewidth=0.7)
                ax.text(margin, 9, f"{scale:g} substitutions per site", va="center", fontsize=7)
            Path(outdir).mkdir(parents=True, exist_ok=True)
            for extension in ["pdf", "svg"]:
                fig.savefig(Path(outdir) / f"{stem}.{extension}")
            plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["tree", "metadata", "summary", "outdir"]:
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--samples", help="Sample manifest with explicit scientific_name and run columns")
    parser.add_argument("--expanded", action="store_true", help="Draw separate expanded-pair clade figures")
    parser.add_argument("--dated-tree", help="Use a matching dated species tree for plotted branch lengths")
    plot(**vars(parser.parse_args()))
