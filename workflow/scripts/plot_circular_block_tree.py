"""Draw trait-clade representatives and phylogenetic blocks on a circular tree."""
import math

from contrast_metadata import CONTRAST_PAIR_LABEL
from figure_colors import CONTRAST_PAIR_COLOR, PHYLOGENETIC_BLOCK_BACKGROUND, PHYLOGENETIC_BLOCK_COLOR


INK = "#202020"
AGE_AXIS_Y = 4
AGE_LABEL_Y = 7.8
LABEL_SIZE = 7.4
TIP_LABEL_ID = "trait_clade_label_"


def polar(radius, angle):
    return radius * math.cos(angle), radius * math.sin(angle)


def upright(angle):
    return (math.degrees(angle) + 90) % 180 - 90


def substitution_scale(maximum):
    target = maximum / 5
    magnitude = 10 ** math.floor(math.log10(target))
    return max(value * magnitude for value in (1, 2, 5) if value * magnitude <= target)


def draw_scale(ax, inner, outer, maximum, dated):
    from matplotlib.ticker import MaxNLocator

    span = outer - inner
    if dated:
        ax.plot([inner, outer], [AGE_AXIS_Y] * 2, color=INK, linewidth=0.65,
                gid="circular_age_axis")
        ticks = MaxNLocator(nbins=4, steps=[1, 2, 5, 10]).tick_values(0, maximum)
        for age in ticks:
            if 0 <= age <= maximum:
                x = outer - span * age / maximum
                ax.plot([x] * 2, [AGE_AXIS_Y, AGE_AXIS_Y + 2.5], color=INK, linewidth=0.6)
                ax.text(x, AGE_LABEL_Y, f"{age:g}", color=INK, ha="center", va="bottom",
                        fontsize=LABEL_SIZE, gid=f"age_tick_{age:g}")
        ax.text(outer + 12, AGE_LABEL_Y, "Age (Ma)", color=INK, va="bottom", fontsize=LABEL_SIZE)
    else:
        scale = substitution_scale(maximum)
        left = outer - span * scale / maximum
        ax.plot([left, outer], [AGE_AXIS_Y] * 2, color=INK, linewidth=0.65)
        for x in (left, outer):
            ax.plot([x] * 2, [AGE_AXIS_Y, AGE_AXIS_Y + 2.5], color=INK, linewidth=0.6)
        ax.text(outer + 12, AGE_LABEL_Y, f"{scale:g} substitutions per site", color=INK,
                va="bottom", fontsize=LABEL_SIZE)


def draw_circular_tree(tree, distance, tip_labels, tip_colors, groups,
                       branch_colors, trait_legend, *, dated):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Wedge
    from matplotlib.textpath import TextToPath
    import numpy as np

    def arc(radius, start, end, color, linewidth):
        angles = np.linspace(start, end, max(4, int(abs(end - start) * 48)))
        ax.plot(radius * np.cos(angles), radius * np.sin(angles), color=color, linewidth=linewidth)

    def radial_line(start, end, angle, **style):
        ax.plot(*zip(polar(start, angle), polar(end, angle)), **style)

    tips = list(tip_labels)
    intervals = len(tips) - 1
    step = min(math.tau / len(tips), math.radians(352) / max(1, intervals))
    # The topmost representative in the rectangular view is the last Newick tip.
    angles = np.linspace(0, -step * intervals, len(tips))[::-1]
    padding = step * 0.4
    inner = 58
    outer = max(272, 10 / step - 9)
    tip_radius = outer + 9
    maximum = max(distance.values())
    radius = {node: inner + value / (maximum or 1) * (outer - inner)
              for node, value in distance.items()}
    angle = dict(zip(tips, angles, strict=True))
    first, last = angle.copy(), angle.copy()
    for node in tree.traverse("postorder"):
        if node.children:
            first[node] = min(first[child] for child in node.children)
            last[node] = max(last[child] for child in node.children)
            child_angles = [angle[child] for child in node.children]
            angle[node] = (min(child_angles) + max(child_angles)) / 2

    tip_width = max(sum(width for _, _, width in parts) for parts in tip_labels.values())
    group_radius = tip_radius + tip_width + 6
    handles = [Line2D([], [], linewidth=0, label=label) for label, _ in trait_legend]
    if groups:
        handles.extend([
            Line2D([], [], color=CONTRAST_PAIR_COLOR, linewidth=0.8, label=CONTRAST_PAIR_LABEL),
            Line2D([], [], color=PHYLOGENETIC_BLOCK_COLOR, linewidth=0.8, label="Phylogenetic block"),
        ])
    text_path = TextToPath()
    font = next(iter(tip_labels.values()))[0][1].copy()
    font.set_size(8)
    legend_widths = [text_path.get_text_width_height_descent(handle.get_label(), font, ismath=False)[0] + 26
                     for handle in handles]
    limit = max(group_radius + 26, max(legend_widths) / 2 + 12)
    columns = len(handles) if sum(legend_widths) < 2 * limit else 1
    legend_height = 18 if columns > 1 else 14 * len(handles) + 4
    fig = plt.figure(figsize=(2 * limit / 72, (2 * limit + legend_height) / 72))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(-limit, limit), ylim=(-limit - legend_height, limit), aspect="equal")
    ax.set_axis_off()
    for label, root in groups.items():
        low, high = first[root] - padding, min(0, last[root] + padding)
        ax.add_patch(Wedge((0, 0), group_radius + 2, math.degrees(low), math.degrees(high),
                           width=group_radius + 2 - radius[root], facecolor=PHYLOGENETIC_BLOCK_BACKGROUND,
                           edgecolor="none", alpha=0.76, zorder=0))
        arc(group_radius, low, high, PHYLOGENETIC_BLOCK_COLOR, 0.72)
        for end in (low, high):
            radial_line(group_radius - 4, group_radius, end, color=PHYLOGENETIC_BLOCK_COLOR, linewidth=0.72)
        middle = (low + high) / 2
        ax.text(*polar(group_radius + 10, middle), label, color=PHYLOGENETIC_BLOCK_COLOR, fontsize=7.5,
                rotation=upright(middle + math.pi / 2), rotation_mode="anchor", ha="center", va="center")
    for node in tree.traverse():
        if node.children:
            child_angles = [angle[child] for child in node.children]
            arc(radius[node], min(child_angles), max(child_angles), branch_colors[0][node], 0.62)
            for child in node.children:
                radial_line(radius[node], radius[child], angle[child], color=branch_colors[1][child],
                            linewidth=0.62, gid="horizontal_tip_branch" if child is tips[-1] else None)
    for tip_index, tip in enumerate(tips):
        a = angle[tip]
        radial_line(radius[tip] + 1, tip_radius - 3, a, color="#B4B4B4",
                    linewidth=0.4, linestyle=(0, (1.5, 2)))
        rotation = upright(a)
        heading = math.radians(rotation)
        dx, dy = polar(1, heading)
        x, y = polar(tip_radius, a)
        parts = tip_labels[tip]
        faces_left = math.cos(a - heading) < 0
        if faces_left:
            width = sum(width for _, _, width in parts)
            x, y = x - dx * width, y - dy * width
        for part_index, (part, font, width) in enumerate(parts):
            next_x, next_y = x + dx * width, y + dy * width
            # Keep the end of a left-facing label anchored next to its tip.
            align_end = faces_left and part_index == len(parts) - 1
            position = (next_x, next_y) if align_end else (x, y)
            ax.text(*position, part, fontproperties=font, va="center", color=tip_colors[tip],
                    ha="right" if align_end else "left",
                    rotation=rotation, rotation_mode="anchor", gid=f"{TIP_LABEL_ID}{tip_index}_{part_index}")
            x, y = next_x, next_y
    if maximum > 0:
        draw_scale(ax, inner, outer, maximum, dated)
    legend = ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0, -limit - 2),
                       bbox_transform=ax.transData, frameon=False, ncol=columns, fontsize=8,
                       borderaxespad=0, handlelength=1.2, handletextpad=0.45, columnspacing=1.45)
    for text, (_, color) in zip(legend.get_texts(), trait_legend):
        text.set_color(color)
    return fig
