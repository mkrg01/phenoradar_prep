"""One-column summary of pair and block coverage among observed samples."""
from collections import Counter
from textwrap import wrap

from contrast_metadata import BLOCK_COLUMN
from figure_colors import CONTRAST_PAIR_COLOR


def membership_counts(rows, trait):
    counts = Counter()
    for row in rows:
        state = row[trait]
        if state:
            category = 0 if row.get("contrast_pair_id") else 1 if row.get(BLOCK_COLUMN) else 2
            counts[state, category] += 1
    return counts


def draw_membership(rows, trait, headings):
    """Use all member rows, never just the representatives shown on the tree."""
    import matplotlib.pyplot as plt
    from matplotlib.font_manager import FontProperties
    from matplotlib.patches import Rectangle
    from matplotlib.textpath import TextToPath

    colors = [CONTRAST_PAIR_COLOR, "#959EA4", "#E5E8EB"]
    groups = ["In a pair", "Block only", "Outside blocks"]
    counts = membership_counts(rows, trait)
    missing = len(rows) - sum(counts.values())
    width = 89 * 72 / 25.4
    start, end = 53, width - 6
    entries = []
    compact = True
    for state, (label, color) in headings.items():
        numbers = [counts[state, k] for k in range(3)]
        total = sum(numbers)
        if not total:
            continue
        cells = []
        for n in numbers:
            fraction = n / total
            pct = f"{100 * fraction:.1f}".removesuffix(".0") + "%"
            if 0 < fraction < .0005:
                pct = "<0.1%"
            elif .9995 < fraction < 1:
                pct = ">99.9%"
            size = (end - start) * fraction
            number = f"{n:,}"
            if size < 4.3 * max(len(number), len(pct)) + 2:
                compact = False
            cells.append((size, number, pct))
        entries.append((wrap(label, width=10), color, total, cells))
    # A common layout across states keeps tiny and zero categories legible.
    heights = [max(32 if compact else 40, 11 + 9 * len(lines)) for lines, *_ in entries]
    height = 22 + sum(heights) + (16 if missing else 3)
    fig = plt.figure(figsize=(width / 72, height / 72))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(height, 0), label="trait_membership")
    ax.set_axis_off()
    if compact:
        # Anchor the last label at the bar edge even if an SVG viewer substitutes fonts.
        font = FontProperties(size=7)
        measure = TextToPath().get_text_width_height_descent
        widths = [10 + measure(name, font, ismath=False)[0] for name in groups]
        gap = (end - start - sum(widths)) / (len(groups) - 1)
        x = start
        for label, color, size in zip(groups, colors, widths):
            ax.add_patch(Rectangle((x, 7), 7, 7, facecolor=color))
            ax.text(x + size, 10.5, label, fontproperties=font, va="center", ha="right")
            x += size + gap
    else:
        for i, (name, color) in enumerate(zip(groups, colors)):
            x = start + (i + .5) * (end - start) / 3
            ax.text(x, 8, name, fontsize=6.5, va="center", ha="center")
            ax.add_patch(Rectangle((x - 29, 14), 58, 3, facecolor=color))
    top = 22
    for (lines, color, total, cells), h in zip(entries, heights):
        center = top + h / 2
        ax.text(start - 6, center - 5, "\n".join(lines), fontsize=7.4,
                va="center", ha="right", color=color)
        ax.text(start - 6, center + 4.5 * len(lines), f"n = {total:,}",
                ha="right", va="center", fontsize=6.5)
        x = start
        for i, (size, number, pct) in enumerate(cells):
            y = center if compact else center - 9
            bar_height = 25 if compact else 12
            if size:
                ax.add_patch(Rectangle((x, y - bar_height / 2), size, bar_height,
                                       facecolor=colors[i], edgecolor="white", lw=.5))
            if compact:
                ax.text(x + size / 2, y, f"{number}\n{pct}", ha="center", va="center",
                        color="white" if i == 0 else "#111820", fontsize=6.5)
            else:
                # Keep the count and percentage in legend order below the bar.
                xtext = start + (i + .5) * (end - start) / 3
                ax.text(xtext, center + 7, f"{number}\n{pct}", ha="center", va="center",
                        fontsize=6.4, color="#21272D")
            x += size
        top += h
    if missing:
        ax.text(6, height - 6, f"Unknown trait state omitted (n = {missing:,})",
                color="#535E66", fontsize=6.5)
    return fig
