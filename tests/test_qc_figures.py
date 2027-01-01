"""Plots summarize existing QC decisions and never change the selected cohort."""
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from common import read_tsv
from figure_colors import BINARY_TRAIT_COLORS
from plot_gene_counts import database_figures, plot_gene_counts
from plot_membership import draw_membership
from plot_run_retention import plot_retention, retention_rows


def texts(path):
    return [t.text for t in ET.parse(path).iter("{http://www.w3.org/2000/svg}text")]


def test_implicit_zero_steps_and_repeat_ranks(tmp_path):
    audit = [dict(run="a", reason="below_completeness_threshold", tree_qc="not_tested", sequence_screen=""),
             dict(run="b", reason="tree_family;genus", tree_qc="exclude", sequence_screen=""),
             dict(run="c", reason="", tree_qc="retain", sequence_screen="")]
    rows = retention_rows(audit, {"a"}, .45, .7)
    assert rows == [("Before exclusions", 0, 3), ("Marker completeness < 45%", 1, 2),
                    ("Conflict at multiple ranks", 1, 1)]
    plot_retention(rows, tmp_path / "a.svg")
    assert "Outside target species list" not in texts(tmp_path / "a.svg")
    rows = retention_rows(audit[2:], set())
    assert rows == [("Before exclusions", 0, 1)]
    plot_retention(rows, tmp_path / "b.svg")
    assert "Before exclusions" in texts(tmp_path / "b.svg")


def test_shared_gene_count_axes_use_database_limits_even_when_tail_is_excluded(tmp_path):
    reports = [dict(run=f"R{i}", targets=n, mapped_targets=10, orthogroups=3)
               for i, n in enumerate((100, 100, 100, 35000))]
    table, svg = database_figures(tmp_path, reports)
    rows = read_tsv(tmp_path / table)
    assert [int(r["mapped_targets"]) for r in rows] == [10] * 4
    selected = tmp_path / "retained.svg"
    plot_gene_counts(rows[:2], selected, reference=tmp_path / table)
    before, after = texts(tmp_path / svg), texts(selected)
    assert before[0] == "Database runs (n = 4)" and after[0] == "Retained runs (n = 2)"
    assert before[1:] == after[1:]
    assert "No. of genes" in after and "No. of genes assigned to OrthoDB" in after
    assert "Excluded" not in " ".join(before + after)
    groups = ET.parse(selected).findall("{*}g")
    assert len(groups) == 2
    for panel in groups:
        bar, = panel.findall("{*}rect")
        assert float(bar.get("height")) == 45  # Two remaining runs on a four-run axis.


def test_membership_legend_aligns_with_bar_edges():
    rows = [dict(trait="0", contrast_pair_id=pair, phylogenetic_block_id=block)
            for pair, block in [("1", "1"), ("", "1"), ("", "")]]
    fig = draw_membership(rows, "trait", {"0": ("C₃", BINARY_TRAIT_COLORS["0"])})
    try:
        fig.canvas.draw()
        ax = fig.axes[0]
        swatches, bars = ax.patches[:3], ax.patches[3:]
        last = next(t for t in ax.texts if t.get_text() == "Outside blocks")
        assert abs(swatches[0].get_window_extent().x0 - bars[0].get_window_extent().x0) < 1
        assert abs(last.get_window_extent().x1 - bars[-1].get_window_extent().x1) < 1
    finally:
        plt.close(fig)


def test_membership_includes_nonrepresentatives_and_prints_tiny_and_empty_cells():
    rows = [dict(trait="0", contrast_pair_id="1", phylogenetic_block_id="1",
                 is_representative="0") for _ in range(999)]
    rows += [dict(trait="0", contrast_pair_id="", phylogenetic_block_id="1"), dict(trait="")]
    fig = draw_membership(rows, "trait", {"0": ("C₃", BINARY_TRAIT_COLORS["0"])})
    try:
        labels = [t.get_text() for t in fig.axes[0].texts]
        assert {"999\n99.9%", "1\n0.1%", "0\n0%", "n = 1,000", "C₃"} <= set(labels)
        assert "Unknown trait state omitted (n = 1)" in labels
        fig.canvas.draw()
        boxes = [t.get_window_extent() for t in fig.axes[0].texts]
        for i, box in enumerate(boxes):
            assert fig.bbox.contains(box.x0, box.y0) and fig.bbox.contains(box.x1, box.y1)
            assert not any(box.overlaps(other) for other in boxes[:i])
    finally:
        plt.close(fig)
