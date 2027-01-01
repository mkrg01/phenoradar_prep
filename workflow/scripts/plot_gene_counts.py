"""Matched gene-count histograms for the database and the retained runs.

Database publication runs in the lightweight host environment without Matplotlib.
Use the same small SVG writer for both cohorts, with editable text in points.
"""
from collections import Counter
import math
from pathlib import Path
from xml.etree import ElementTree as ET

from common import atomic_writer, read_tsv, write_tsv
from figure_colors import HISTOGRAM_BAR_COLOR

FIELDS = ("run", "targets", "mapped_targets")
TABLE = "qc/gene_counts.tsv"
FIGURE = "qc/gene_counts.svg"


def database_figures(root, rows):
    """Keep only the two per-run counts needed to reproduce the reference axes."""
    rows = [{key: row[key] for key in FIELDS} for row in rows]
    write_tsv(root / TABLE, FIELDS, rows)
    plot_gene_counts(rows, root / FIGURE, cohort="Database runs")
    return TABLE, FIGURE


def _step(value):
    if value <= 1:
        return 1
    base = 10 ** math.floor(math.log10(value))
    return next(math.ceil(n * base) for n in (1, 2, 2.5, 5, 10) if n * base >= value)


def _pairs(rows):
    return [(int(row["targets"]), int(row["mapped_targets"])) for row in rows]


def plot_gene_counts(rows, destination, *, reference=None, cohort="Retained runs"):
    values = _pairs(rows)
    baseline = _pairs(read_tsv(reference)) if reference else values
    largest = max(max(pair) for pair in baseline + values)
    width = _step(largest / 32)
    # Include the upper endpoint in the last bin, including exact multiples.
    nbins = max(4, 4 * math.ceil(largest / (4 * width)))

    def bins(pairs):
        return [Counter(min(pair[k] // width, nbins - 1) for pair in pairs) for k in (0, 1)]

    observed = bins(values)
    peak = max(max(c.values()) for c in bins(baseline) + observed)
    ystep = _step(peak / 4)
    ticks = math.ceil(peak / ystep)
    ymax = ticks * ystep
    svg = ET.Element("svg", xmlns="http://www.w3.org/2000/svg", width="178mm",
                     height="54mm", viewBox="0 0 504 153", fill="#21272D",
                     style="font-family:Arial, 'Liberation Sans', sans-serif")
    ET.SubElement(svg, "rect", width="504", height="153", fill="white")

    def label(x, y, text, size=7, anchor="middle", **attrs):
        ET.SubElement(svg, "text", x=str(x), y=str(y), **{
            "font-size": str(size), "text-anchor": anchor, **attrs}).text = text

    label(8, 12, f"{cohort} (n = {len(values):,})", 8, "start", **{"font-weight": "bold"})
    for start, counts, title in zip((38, 289), observed, ("No. of genes", "No. of genes assigned to OrthoDB")):
        panel = ET.SubElement(svg, "g", fill=HISTOGRAM_BAR_COLOR)
        for i, n in sorted(counts.items()):
            h = 90 * n / ymax
            ET.SubElement(panel, "rect", x=f"{start + (i + .03) * 198 / nbins:.3f}",
                          y=f"{118 - h:.3f}", width=f"{.94 * 198 / nbins:.3f}", height=f"{h:.3f}")
        path = f"M{start} 24V118h198"
        for i in range(5):
            x = start + 198 * i / 4
            path += f"M{x} 118v2.5"
            label(x, 129, f"{i * nbins * width // 4:,}", 6.6)
        for i in range(ticks + 1):
            y = 118 - 90 * i / ticks
            path += f"M{start} {y}h-2.5"
            label(start - 5, y + 2.2, f"{i * ystep:,}", 6.6, "end")
        ET.SubElement(svg, "path", d=path, fill="none", stroke="#21272D", **{"stroke-width": ".55"})
        label(start + 99, 144, title, 7.5)
        label(0, 0, "No. of runs", 7.5, transform=f"translate({start - 29},72) rotate(-90)")
    with atomic_writer(Path(destination), "wb") as handle:
        ET.ElementTree(svg).write(handle, encoding="utf-8", xml_declaration=True)
