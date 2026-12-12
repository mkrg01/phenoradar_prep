"""Draw one row per phylogenetic block with selected representatives and counts."""

from figure_colors import PHYLOGENETIC_BLOCK_BACKGROUND, PHYLOGENETIC_BLOCK_COLOR
from plot_circular_contrast_tree import substitution_scale


def draw_rectangular_scale(ax, left, width, maximum, dated):
    from matplotlib.ticker import MaxNLocator

    if maximum <= 0:
        return
    ink = "#202020"
    if dated:
        ax.plot([left, left + width], [22, 22], color=ink, linewidth=0.7)
        for tick in MaxNLocator(nbins=6, steps=[1, 2, 5, 10]).tick_values(0, maximum):
            if 0 <= tick <= maximum:
                position = left + (1 - tick / maximum) * width
                ax.plot([position, position], [19, 22], color=ink, linewidth=0.7)
                ax.text(position, 16, f"{tick:g}", ha="center", va="top", fontsize=7)
        ax.text(left + width / 2, 3, "Age (Ma)", ha="center", va="bottom", fontsize=7)
    else:
        scale = substitution_scale(maximum)
        end = left + scale / maximum * width
        ax.plot([left, end], [22, 22], color=ink, linewidth=0.7)
        for position in (left, end):
            ax.plot([position, position], [20, 24], color=ink, linewidth=0.7)
        ax.text(left, 9, f"{scale:g} substitutions per site", va="center", fontsize=7)


def draw_block_summary(tree, distance, roots, annotations, state_columns, representative_title, *, dated):
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.font_manager import FontProperties
    from matplotlib.patches import Polygon
    from matplotlib.textpath import TextToPath

    if not roots:
        fig, ax = plt.subplots(figsize=(7.2, 2))
        ax.set_axis_off()
        ax.text(0.5, 0.5, "No phylogenetic blocks", ha="center", va="center",
                transform=ax.transAxes)
        return fig

    ink = "#202020"
    font = FontProperties(family="DejaVu Sans", size=8)
    bold = font.copy()
    bold.set_weight("bold")
    italic = font.copy()
    italic.set_style("italic")
    text_path = TextToPath()

    def text_width(text, style=font):
        return text_path.get_text_width_height_descent(text, style, ismath=False)[0]

    left, tree_width, margin = 26, 200, 12
    tree_end = left + tree_width
    id_width = max(text_width("ID", bold), max(text_width(block, bold) for block in roots))
    id_x = tree_end + 8 + id_width / 2
    column_x = id_x + id_width / 2
    count_columns = []
    for index, (heading, _) in enumerate(state_columns):
        width = max(text_width(heading, bold), max(
            text_width(f"{counts[index]:,}") for _, _, _, counts in annotations.values()
        ))
        column_x += width + 9
        count_columns.append(column_x)
    name_x = column_x + 14
    name_width = max(
        text_width(name, italic if scientific else font) + (3 + text_width(f"({family})") if family else 0)
        for name, scientific, family, _ in annotations.values()
    )
    width = max(174 / 25.4 * 72, name_x + max(name_width, text_width(representative_title, bold)) + margin)
    height = max(95, 69 + 11.4 * len(roots))
    fig = plt.figure(figsize=(width / 72, height / 72))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(0, height))
    ax.set_axis_off()

    maximum = max(distance.values())
    x = {node: left + depth / (maximum or 1) * tree_width for node, depth in distance.items()}
    blocks = {node: block for block, node in roots.items()}
    ordered = [node for node in tree.traverse("preorder") if node in blocks]
    y = {node: 42 + i * 11.4 for i, node in enumerate(ordered)}

    # Suppress branches outside blocks and join through unary nodes without rescaling.
    visible = {}
    segments = []
    for node in tree.traverse("postorder"):
        if node in blocks:
            visible[node] = node
            continue
        children = [visible[child] for child in node.children if child in visible]
        if len(children) == 1:
            visible[node] = children[0]
        elif children:
            low, high = y[children[0]], y[children[-1]]
            segments.append([(x[node], low), (x[node], high)])
            segments.extend([(x[node], y[child]), (x[child], y[child])] for child in children)
            visible[node] = node
            y[node] = (low + high) / 2
    ax.add_collection(LineCollection(segments, colors=ink, linewidths=0.72))
    for node in ordered:
        block = blocks[node]
        name, scientific, family, counts = annotations[block]
        midpoint = y[node]
        if maximum > 0:
            ax.add_patch(Polygon(
                [(x[node], midpoint), (tree_end, midpoint - 2.7), (tree_end, midpoint + 2.7)],
                facecolor=PHYLOGENETIC_BLOCK_BACKGROUND, edgecolor=PHYLOGENETIC_BLOCK_COLOR,
                linewidth=0.56,
            ))
        ax.text(id_x, midpoint, block, ha="center", va="center", color=ink, fontproperties=bold)
        for xpos, (_, color), count in zip(count_columns, state_columns, counts, strict=True):
            ax.text(xpos, midpoint, f"{count:,}", ha="right", va="center", color=color, fontproperties=font)
        name_style = italic if scientific else font
        ax.text(name_x, midpoint, name, va="center", color=ink, fontproperties=name_style)
        if family:
            ax.text(name_x + text_width(name, name_style) + 3, midpoint, f"({family})",
                    va="center", color=ink, fontproperties=font)

    header_y = max(y[node] for node in ordered) + 14
    ax.text(id_x, header_y, "ID", ha="center", va="center", color=ink, fontproperties=bold)
    for xpos, (heading, color) in zip(count_columns, state_columns, strict=True):
        ax.text(xpos, header_y, heading, ha="right", va="center", color=color, fontproperties=bold)
    ax.text(name_x, header_y, representative_title, va="center", color=ink, fontproperties=bold)
    draw_rectangular_scale(ax, left, tree_width, maximum, dated)
    return fig
