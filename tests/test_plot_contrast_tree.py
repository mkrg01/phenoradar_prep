"""Trait legends preserve labels, colors, and layout across contrast subsets."""
import json
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_hex
from matplotlib.figure import Figure
import pytest

from common import write_json, write_tsv
from plot_contrast_tree import paired_clades, plot, tip_identity, use_dated_lengths


@pytest.mark.parametrize("trait,states,state_order,expected_colors", [
    ("C4", ["0", "1"], None, ["#252b37", "#00a878"]),
    ("carnivory", ["0", "1"], None, ["#252b37", "#00a878"]),
    ("carnivory", ["1"], None, ["#00a878"]),
    ("habit", ["herbaceous", "woody"], ["herbaceous", "woody"], ["#252b37", "#00a878"]),
    ("habit", ["woody"], ["herbaceous", "woody"], ["#00a878"]),
    ("A long descriptive trait name " * 4,
     ["absence of the focal phenotype " * 4, "presence of the focal phenotype " * 4],
     None, ["#252b37", "#00a878"]),
])
def test_trait_legend_matches_tip_colors_and_fits_above_labels(
        tmp_path, monkeypatch, trait, states, state_order, expected_colors):
    tree = tmp_path / "tree.nwk"
    tree.write_text("((A:1,B:1):1,(C:1,D:1):1);")
    metadata = tmp_path / "metadata.tsv"
    write_tsv(metadata, ["species", "is_representative", trait, "n_species_in_group", "group", "contrast_pair_id"],
              [dict(species=name, is_representative="1", **{trait: states[i % len(states)]},
                    n_species_in_group="1", group=str(i + 1), contrast_pair_id="")
               for i, name in enumerate("ABCD")])
    summary = tmp_path / "summary.json"
    info = {"trait": trait, "summary_species": 4}
    if state_order is not None:
        info["state_order"] = state_order
    write_json(summary, info)
    original = {path: path.read_bytes() for path in [tree, metadata, summary]}
    checked = []
    close = plt.close

    def check_and_close(figure=None):
        try:
            if isinstance(figure, Figure) and figure.axes[0].get_aspect() == "auto":
                figure.canvas.draw()
                ax = figure.axes[0]
                legend = ax.get_legend()
                if legend is None:
                    return
                assert [text.get_text() for text in legend.get_texts()] == [
                    f"{trait} = {state}" for state in states]
                assert [to_hex(text.get_color()) for text in legend.get_texts()] == expected_colors
                expected = dict(zip(states, expected_colors))
                bounds = legend.get_window_extent()
                assert bounds.x0 >= 0 and bounds.x1 <= figure.bbox.x1
                assert bounds.y1 <= figure.bbox.y1
                names = [text for text in ax.texts if text.get_text() in "ABCD"]
                assert [to_hex(name.get_color()) for name in names] == [
                    expected[states[i % len(states)]] for i in range(4)]
                assert bounds.y0 > max(text.get_window_extent().y1 for text in names)
                for text in ax.texts:
                    assert text.get_window_extent().x1 <= figure.bbox.x1
                checked.append(True)
        finally:
            close(figure)

    monkeypatch.setattr(plt, "close", check_and_close)
    plot(tree, metadata, summary, tmp_path)
    assert checked == [True]
    assert (tmp_path / "phylogenetic_block_tree.pdf").read_bytes().startswith(b"%PDF")
    svg = (tmp_path / "phylogenetic_block_tree.svg").read_text()
    assert "C₃" not in svg and "C₄" not in svg
    assert {path: path.read_bytes() for path in original} == original


def test_empty_tree_reports_configured_trait(tmp_path):
    tree = tmp_path / "tree.nwk"
    tree.write_text("")
    metadata = tmp_path / "metadata.tsv"
    write_tsv(metadata, ["species", "is_representative", "carnivory"], [])
    summary = tmp_path / "summary.json"
    write_json(summary, {"trait": "carnivory", "summary_species": 0, "state_order": ["0", "1"]})
    plot(tree, metadata, summary, tmp_path)
    assert "No species with observed carnivory" in (tmp_path / "phylogenetic_block_tree.svg").read_text()
    assert (tmp_path / "phylogenetic_block_tree.pdf").read_bytes().startswith(b"%PDF")
    assert "No species with observed carnivory" in (tmp_path / "phylogenetic_block_tree_circular.svg").read_text()
    assert json.loads(summary.read_text())["state_order"] == ["0", "1"]


def test_dated_figures_keep_representatives_and_draw_in_millions_of_years(tmp_path):
    from ete4 import Tree

    tree = tmp_path / "tree.nwk"
    tree.write_text("((A:3,B:4):2,(C:2,D:3):1);")
    dated = tmp_path / "dated.nwk"
    dated.write_text("((D:4,C:4):6,((B:2,A:2):8,X:10):0);")
    summary = tmp_path / "summary.json"
    write_json(summary, {"trait": "C4", "summary_species": 4, "pair_ids_follow_tree": True})
    metadata = tmp_path / "metadata.tsv"
    write_tsv(metadata, ["species", "is_representative", "C4", "n_species_in_trait_clade"],
              [dict(species=name, is_representative="1" if name != "X" else "0", C4=str(i % 2),
                    n_species_in_trait_clade="1") for i, name in enumerate("ABCDX")])
    expected = Tree(tree.read_text(), parser=0)
    use_dated_lengths(expected, dated)
    assert [(tip.name, tip.dist) for tip in expected.leaves()] == [("A", 2), ("B", 2), ("C", 4), ("D", 4)]
    assert all(expected.get_distance(expected, tip) == 10 for tip in expected.leaves())
    plot(tree, metadata, summary, tmp_path, dated_tree=dated)
    for suffix in ("", "_circular"):
        svg = (tmp_path / f"phylogenetic_block_tree{suffix}.svg").read_text()
        assert "Age (Ma)" in svg
        assert "substitutions per site" not in svg
        assert ">X<" not in svg
        assert (tmp_path / f"phylogenetic_block_tree{suffix}.pdf").read_bytes().startswith(b"%PDF")
    root = ET.fromstring(svg)
    ns = "{http://www.w3.org/2000/svg}"
    axis = root.find(f".//*[@id='circular_age_axis']/{ns}path").get("d").split()
    branch = root.find(f".//*[@id='horizontal_tip_branch']/{ns}path").get("d").split()
    oldest = root.find(f".//*[@id='age_tick_10']/{ns}text")
    assert float(oldest.get("y")) < float(axis[2]) == float(axis[5]) < float(branch[2]) == float(branch[5])
    assert tree.read_text() == "((A:3,B:4):2,(C:2,D:3):1);"


@pytest.mark.parametrize("dated_text,message", [
    ("((A:1,B:1):1,C:2);", "every display representative"),
    ("((A:1,C:1):1,(B:1,D:1):1);", "different rooted topologies"),
    ("((A:2,B:1):1,(C:1,D:1):1);", "ultrametric"),
])
def test_incompatible_dated_tree_is_rejected(tmp_path, dated_text, message):
    from ete4 import Tree

    dated = tmp_path / "dated.nwk"
    dated.write_text(dated_text)
    tree = Tree("((A:1,B:1):1,(C:1,D:1):1);", parser=0)
    with pytest.raises(ValueError, match=message):
        use_dated_lengths(tree, dated)


@pytest.mark.parametrize("state_labels", [None, {0: "C₃", 1: "C₄"}])
def test_tree_labels_keep_accessions_upright_and_label_each_block_once(tmp_path, monkeypatch, state_labels):
    tree = tmp_path / "tree.nwk"
    tree.write_text("((sample_A:1,sample_B:1):1,(sample_C:1,sample_D:1):1);")
    metadata, samples, summary = [tmp_path / name for name in ["metadata.tsv", "samples.tsv", "summary.json"]]
    names = ["Cyperus fuscus", "Cyperus esculentus", "Panicum miliaceum", "Panicum miliaceum"]
    endings = [")", ")", "; run = SRR_C_01)", "; run = SRR_D_01)"]
    write_tsv(samples, ["species", "scientific_name", "run"],
              [dict(species=f"sample_{tip}", scientific_name=name, run=f"SRR_{tip}_01")
               for tip, name in zip("ABCD", names)])
    write_tsv(metadata, ["species", "is_representative", "C4", "n_species_in_group", "group", "contrast_pair_id",
                         "phylogenetic_block_id"],
              [dict(species=f"sample_{tip}", is_representative="1", C4=str(i % 2),
                    n_species_in_group="7" if i == 0 else "1", group=str(i + 1),
                    contrast_pair_id="9" if i < 2 else "", phylogenetic_block_id="9")
               for i, tip in enumerate("ABCD")])
    write_json(summary, {"trait": "C4", "summary_species": 3})
    original = {path: path.read_bytes() for path in [tree, metadata, samples, summary]}
    figures = []
    close = plt.close

    def check_and_close(figure=None):
        try:
            if not isinstance(figure, Figure) or figure.axes[0].get_aspect() != "auto":
                return
            figure.canvas.draw()
            ax = figure.axes[0]
            texts = ax.texts
            if ax.get_label() == "trait_membership":
                assert [t.get_text() for t in texts].count("1\n50%") == 4
                return
            if any(text.get_text() == "ID" for text in texts):
                return
            assert [text.get_text() for text in texts if text.get_fontstyle() == "italic"] == names
            prefixes = [text for text in texts if text.get_text().startswith("Clade ")]
            suffixes = [text for text in texts if text.get_text().endswith(")")]
            labels = [text for text in texts if text.get_text().startswith(("Pair ", "Block "))]
            assert [text.get_text() for text in labels] == ["Block 9"]
            assert [text.get_text() for text in prefixes] == [
                "Clade 1 (n = 7; ", "Clade 2 (n = 1; ", "Clade 3 (n = 1; ", "Clade 4 (n = 1; ",
            ]
            assert all(text.get_fontstyle() == "normal" for text in prefixes + suffixes)
            assert labels[0].get_window_extent().x0 > max(text.get_window_extent().x1 for text in suffixes)
            assert labels[0].get_position()[1] == 63.5
            assert not {"Species", "n", "Group", "Pair"} & {text.get_text() for text in texts}
            assert [text.get_text() for text in suffixes] == endings
            tree_lines = [line for line in ax.lines if len(line.get_xdata()) == 2]
            pair_lines = [line for line in tree_lines if to_hex(line.get_color()) == "#be5a27"]
            assert len(pair_lines) == 3  # Two descendant edges and their joining vertical line.
            assert all(max(line.get_ydata()) < 70 for line in pair_lines)
            for text in texts:
                bounds = text.get_window_extent()
                assert bounds.x0 >= 0 and bounds.x1 <= figure.bbox.x1
                assert bounds.y0 >= 0 and bounds.y1 <= figure.bbox.y1
            figures.append(True)
        finally:
            close(figure)

    monkeypatch.setattr(plt, "close", check_and_close)
    plot(tree, metadata, summary, tmp_path, samples=samples, trait_state_labels=state_labels)
    assert figures == [True]
    expected = ("C₃", "C₄") if state_labels else ("C4 = 0", "C4 = 1")
    membership = (tmp_path / "trait_membership.svg").read_text()
    assert all(f">{label}<" in membership for label in expected)
    assert all(color in membership for color in ("#252b37", "#00a878"))
    assert (tmp_path / "trait_membership.pdf").read_bytes().startswith(b"%PDF")
    summary_svg = (tmp_path / "phylogenetic_block_tree_summary.svg").read_text()
    assert all(color in summary_svg for color in ("#777777", "#f3f3f3"))
    assert f">Representative ({expected[1]})<" in summary_svg
    assert all(f">{label}<" in summary_svg for label in expected)
    ns = "{http://www.w3.org/2000/svg}"
    for layout in ("", "_circular"):
        svg = (tmp_path / f"phylogenetic_block_tree{layout}.svg").read_text()
        assert all(color in svg for color in ("#be5a27", "#777777", "#f3f3f3", "#252b37", "#00a878"))
        assert all(f">{label}<" in svg for label in expected)
        assert svg.count(">Block 9<") == 1
        assert ">Contrasting sister-clade pair<" in svg
        assert ">Contrast pair<" not in svg
        assert "substitutions per site" in svg and "Age (Ma)" not in svg
        root = ET.fromstring(svg)
        labels = [label for label in root.iter(ns + "text") if (label.text or "").startswith("Clade ")]
        assert len(labels) == len(names)
        assert sum("text-anchor: end" in label.get("style") for label in labels) == (2 if layout else 0)
        for label, name, ending in zip(labels, names, endings, strict=True):
            species, = label.findall(ns + "tspan")
            assert label.text.endswith("; ")
            assert label.get("{http://www.w3.org/XML/1998/namespace}space") == "preserve"
            assert species.text == name and species.get("font-style") == "italic"
            assert species.tail == ending and "font-style: italic" not in label.get("style")
            assert "x" not in species.attrib and "y" not in species.attrib
    assert {path: path.read_bytes() for path in original} == original


@pytest.mark.parametrize("dated", [False, True])
def test_block_summary_uses_trait_labels_and_counts_all_assigned_samples(tmp_path, dated):
    tree = tmp_path / "tree.nwk"
    tree.write_text("((A:1,B:1):1,(C:1,D:1):1);")
    metadata, samples, summary, tips = [tmp_path / name for name in
                                       ["metadata.tsv", "samples.tsv", "summary.json", "tips.tsv"]]
    fields = ["species", "is_representative", "habit", "trait_clade_id", "n_species_in_trait_clade",
              "contrast_pair_id", "phylogenetic_block_id"]
    write_tsv(metadata, fields, [
        dict(species=tip, is_representative=str(int(tip in "ABCD")), habit=state,
             trait_clade_id=group, n_species_in_trait_clade="1", contrast_pair_id=pair,
             phylogenetic_block_id=block)
        for tip, state, group, pair, block in [
            ("A", "woody", "1", "1", "1"), ("B", "herbaceous", "2", "1", "1"),
            ("C", "woody", "3", "2", "2"), ("D", "herbaceous", "4", "2", "2"),
            ("E", "woody", "1", "1", "1"), ("F", "herbaceous", "2", "", "1"),
            ("G", "herbaceous", "2", "", "1"), ("H", "woody", "", "", ""),
        ]
    ])
    write_tsv(samples, ["species", "scientific_name"], [
        dict(species=tip, scientific_name=name)
        for tip, name in zip("ABCD", ["Acer campestre", "Poa annua", "Salix alba", "Carex nigra"])
    ])
    write_tsv(tips, ["species", "family"], [dict(species="B", family="Poaceae")])
    write_json(summary, {"trait": "habit", "summary_species": 4, "pair_ids_follow_tree": True,
                         "state_order": ["woody", "herbaceous"], "trait_labels": {"herbaceous": "herb"}})
    plot(tree, metadata, summary, tmp_path, samples=samples, expanded=True,
         dated_tree=tree if dated else None, taxonomy_tips=tips if dated else None)

    stem = tmp_path / "phylogenetic_block_tree_summary"
    assert stem.with_suffix(".pdf").read_bytes().startswith(b"%PDF")
    svg = ET.parse(stem.with_suffix(".svg"))
    labels = svg.findall(".//{http://www.w3.org/2000/svg}text")
    text = {"".join(label.itertext()) for label in labels}
    assert {"ID", "habit = woody", "habit = herb", "Representative (habit = herb)",
            "Poa annua", "Carex nigra"} <= text
    assert ("(Poaceae)" in text) == dated
    assert ("Age (Ma)" in text) == dated
    assert any(label.endswith("substitutions per site") for label in text) == (not dated)
    assert "Acer campestre" not in text and "Salix alba" not in text
    for color, expected in [("#252b37", ["2", "1"]), ("#00a878", ["3", "1"])]:
        counts = [label.text for label in labels
                  if (label.text or "").isdigit() and color in label.get("style", "")]
        assert counts == expected


@pytest.mark.parametrize("members,message", [(["A"], "exactly two"), (["A", "B", "C"], "exactly two"),
                                           (["A", "C"], "not a summary-tree clade")])
def test_invalid_pair_does_not_color_unrelated_tips(members, message):
    from ete4 import Tree
    rows = {name: {"contrast_pair_id": "1" if name in members else ""} for name in "ABCD"}
    with pytest.raises(ValueError, match=message):
        paired_clades(Tree("((A,B),(C,D));", parser=9), rows)


def test_legacy_labels_do_not_guess_species_or_split_run_ids():
    assert tip_identity({"species": "opaque_SRR_01"}, {}) == ("opaque_SRR_01", False, "")
    row = {"species": "Cyperus_fuscus_SRR_01", "species_id": "Cyperus_fuscus"}
    assert tip_identity(row, {}) == ("Cyperus fuscus", True, "")
    rows = [{**row, "scientific_name": "Cyperus fuscus", "run": run} for run in ["SRR_01", "SRR_02"]]
    assert tip_identity(row, {row["species"]: rows}) == ("Cyperus fuscus", True, "SRR_01, SRR_02")
