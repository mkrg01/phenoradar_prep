"""Fixed contrast anchors expand to disjoint clades and retain full sample identity."""
import json
from pathlib import Path

import pytest
from ete4 import Tree

from common import file_record, read_tsv, sha256, write_json, write_tsv
from consumer_metadata import validate as validate_consumer
from expanded_pair_clades import COLUMN, annotate, export_analysis, validate_result

NEWICK = "(O:1,(((A:1,B:1):1,X:1):1,((C:1,D:1):1,Y:1):1):1,Z:1);"


def metadata():
    rows = []
    for name in "ABXCDYOZ":
        rows.append(dict(species=name, species_id=name, C4="1" if name in "BDY" else "0",
                         role="observed", trait_clade_id=name, representative=name, is_representative="1",
                         n_species_in_trait_clade="2" if name == "B" else "1", n_samples_in_trait_clade="2" if name in "AB" else "1",
                         contrast_pair_id="1" if name in "AB" else "2" if name in "CD" else ""))
    rows += [{**rows[0], "species": "A_run2", "is_representative": "0"},
             {**rows[1], "species": "B2", "species_id": "B2", "is_representative": "0"},
             dict(species="U", species_id="U", C4="", role="missing_trait", trait_clade_id="", representative="",
                  is_representative="0", n_species_in_trait_clade="", n_samples_in_trait_clade="", contrast_pair_id="")]
    return rows


@pytest.mark.parametrize("newick", [NEWICK, "(Z:1,((Y:1,(D:1,C:1):1):1,(X:1,(B:1,A:1):1):1):1,O:1);"])
def test_maximal_disjoint_membership_preserves_pairs_traits_and_biological_counts(newick):
    source = metadata()
    original = [dict(row) for row in source]
    rows, clades, report = annotate(Tree(newick, parser=0), source, "C4")
    assert source == original
    assert {r["species"]: r[COLUMN] for r in rows} == {
        **dict.fromkeys(["A", "B", "X", "A_run2", "B2"], "1"),
        **dict.fromkeys(["C", "D", "Y"], "2"), **dict.fromkeys(["O", "Z", "U"], "")}
    assert all({k: v for k, v in row.items() if k != COLUMN} == before for row, before in zip(rows, original))
    assert report["expanded_pair_clades"] == 2 and report["expanded_pair_species"] == 7
    assert report["expanded_pair_samples"] == 8
    assert clades[0]["n_samples"] == 5 and clades[0]["n_species"] == 4
    assert clades[0]["n_species_a"] == clades[0]["n_species_b"] == 2
    assert clades[0]["n_representatives"] == 3


def test_blocks_on_full_tree_match_saved_summary_membership_without_representatives():
    source = metadata()
    expected, clades, report = annotate(Tree(NEWICK, parser=0), source, "C4")
    full = NEWICK.replace("A:1", "(A:0.5,A_run2:0.5):0.5").replace("B:1", "(B:0.5,B2:0.5):0.5")
    rows = [{k: v for k, v in row.items() if k not in {"representative", "is_representative"}}
            for row in source]
    mapping = {r["species"]: r["species"] for r in rows if r["C4"]}
    actual, actual_clades, actual_report = annotate(Tree(full, parser=0), rows, "C4", tip_for_species=mapping)
    assert {r["species"]: r[COLUMN] for r in actual} == {r["species"]: r[COLUMN] for r in expected}
    assert actual_clades == clades and actual_report == report


@pytest.mark.parametrize("pair_count", [0, 1])
def test_zero_pairs_stay_empty_and_one_pair_can_expand_to_the_root(pair_count):
    source = metadata()
    for row in source:
        if not pair_count or row["contrast_pair_id"] == "2":
            row["contrast_pair_id"] = ""
    rows, clades, _ = annotate(Tree(NEWICK, parser=0), source, "C4")
    assert len(clades) == pair_count
    assert {r[COLUMN] for r in rows if r["C4"]} == {"1" if pair_count else ""}
    assert rows[-1][COLUMN] == ""
    empty, clades, report = annotate(None, [source[-1]], "C4")
    assert empty[0][COLUMN] == "" and not clades and report["expanded_pair_species"] == 0


def test_legacy_saved_block_table_and_metadata_remain_verifiable(tmp_path):
    from contrast_metadata import read_blocks

    rows, clades, report = annotate(Tree(NEWICK, parser=0), metadata(), "C4")
    legacy = {"phylogenetic_block_id": "expanded_pair_clade_id", "trait_clade_id": "group",
              "n_species_in_trait_clade": "n_species_in_group", "n_samples_in_trait_clade": "n_samples_in_group"}
    def earlier(records):
        return [{legacy.get(key, key): value for key, value in row.items()} for row in records]
    (tmp_path / "summary_tree.nwk").write_text(NEWICK)
    old_rows, old_clades = earlier(rows), earlier(clades)
    write_tsv(tmp_path / "species_metadata.tsv", list(old_rows[0]), old_rows)
    write_tsv(tmp_path / "expanded_pair_clades.tsv", list(old_clades[0]), old_clades)
    write_tsv(tmp_path / "contrast_pairs.tsv", ["contrast_pair_id", "representative_a", "representative_b"],
              [dict(contrast_pair_id="1", representative_a="A", representative_b="B"),
               dict(contrast_pair_id="2", representative_a="C", representative_b="D")])
    write_json(tmp_path / "summary.json", {"trait": "C4", **report})
    before = {p: p.read_bytes() for p in tmp_path.iterdir()}
    assert validate_result(tmp_path, "C4") == report
    assert {p: p.read_bytes() for p in before} == before
    changed = read_blocks(tmp_path)
    changed[0]["n_samples"] = "999"
    write_tsv(tmp_path / "phylogenetic_blocks.tsv", list(changed[0]), changed)
    with pytest.raises(ValueError, match="conflicting phylogenetic block tables"):
        validate_result(tmp_path, "C4")


@pytest.mark.parametrize("problem", ["non_clade", "one_tip", "unknown_representative", "missing_trait", "duplicate"])
def test_invalid_anchors_or_membership_are_rejected(problem):
    rows = metadata()
    if problem == "non_clade":
        rows[1]["contrast_pair_id"] = ""
        rows[2]["contrast_pair_id"] = "1"
    elif problem == "one_tip": rows[1]["contrast_pair_id"] = ""
    elif problem == "unknown_representative": rows[-2]["representative"] = "unknown"
    elif problem == "missing_trait": rows[-2]["C4"] = ""
    else: rows.append(dict(rows[0]))
    with pytest.raises(ValueError): annotate(Tree(NEWICK, parser=0), rows, "C4")


@pytest.fixture(params=["summary_tree.nwk", "trait_clade_tree.nwk"])
def saved_analysis(tmp_path, request):
    source = tmp_path / "analysis"
    rows = metadata()
    write_json(source / "analysis.json", {"pipeline": {"trait": "C4", "phylogeny": {
        "trees": ["representatives"], "contrast_pairs": {"enabled": True}}}})
    write_json(source / "completed.json", {"historical": "unchanged"})
    write_tsv(source / "metadata/species_metadata.tsv", ["species", "C4", "contrast_pair_id", "family"],
              [{**{k: r[k] for k in ["species", "C4", "contrast_pair_id"]}, "family": "Plant family"} for r in rows])
    write_tsv(source / "metadata/samples.tsv", ["species", "scientific_name", "run"],
              [dict(species=r["species"], scientific_name=f"Plant {r['species']}", run=f"Run_{r['species']}") for r in rows])
    contrast = source / "phylogeny/representatives/contrast"
    write_tsv(contrast / "species_metadata.tsv", list(rows[0]), rows)
    (contrast / request.param).write_text(NEWICK)
    write_tsv(contrast / "contrast_pairs.tsv", ["contrast_pair_id", "representative_a", "representative_b"],
              [dict(contrast_pair_id="1", representative_a="A", representative_b="B"),
               dict(contrast_pair_id="2", representative_a="C", representative_b="D")])
    write_json(contrast / "summary.json", {"trait": "C4", "summary_species": 8, "contrast_pairs": 2})
    return source


def test_saved_analysis_export_is_atomic_preserves_sources_and_validates_provenance(saved_analysis):
    original = {path: path.read_bytes() for path in saved_analysis.rglob("*") if path.is_file()}
    output = saved_analysis.parent / "export"
    result = export_analysis(saved_analysis, output)
    assert result["branches"]["representatives"]["expanded_pair_species"] == 7
    ready = validate_consumer(output / "metadata/species_metadata.tsv")
    assert sum(bool(r[COLUMN]) for r in ready) == 8
    assert sum(bool(r["contrast_pair_id"]) for r in ready) == 6
    assert all(r["family"] == "Plant family" for r in ready)
    contrast = output / "phylogeny/representatives/contrast"
    assert (contrast / "trait_clade_tree.nwk").read_text() == NEWICK
    assert validate_result(contrast, "C4") == result["branches"]["representatives"]
    assert (contrast / "phylogenetic_block_tree.pdf").read_bytes().startswith(b"%PDF")

    assert (contrast / "phylogenetic_block_tree_summary.pdf").read_bytes().startswith(b"%PDF")
    assert "Representative (C4 = 1)" in (contrast / "phylogenetic_block_tree_summary.svg").read_text()
    assert "Phylogenetic block" in (contrast / "phylogenetic_block_tree.svg").read_text()
    assert not list(contrast.glob("*_tree_id.*"))
    info = json.loads((output / "provenance.json").read_text())
    assert info["reestimated"] is info["pairs_reselected"] is False
    assert all(file_record(r["path"]) == r for r in info["sources"])
    assert all(not Path(r["path"]).is_absolute() and sha256(output / r["path"]) == r["sha256"] for r in info["outputs"])
    assert {path: path.read_bytes() for path in original} == original
    with pytest.raises(ValueError, match="already exists"): export_analysis(saved_analysis, output)


def test_saved_export_uses_frozen_figure_labels(saved_analysis):
    path = saved_analysis / "analysis.json"
    manifest = json.loads(path.read_text())
    manifest["pipeline"]["trait_state_labels"] = {"0": "Absent", "1": "Present"}
    write_json(path, manifest)
    output = saved_analysis.parent / "named"
    export_analysis(saved_analysis, output)
    summary = output / "phylogeny/representatives/contrast/phylogenetic_block_tree_summary.svg"
    assert "Representative (Present)" in summary.read_text()


def test_failed_saved_export_publishes_nothing(saved_analysis):
    path = saved_analysis / "phylogeny/representatives/contrast/contrast_pairs.tsv"
    path.write_text(path.read_text().replace("\tA\tB", "\tA\tX"))
    with pytest.raises(ValueError, match="representative differs"):
        export_analysis(saved_analysis)
    assert not (saved_analysis / "phylogenetic_blocks").exists()
    assert not list(saved_analysis.glob(".expanded-pairs-*"))
