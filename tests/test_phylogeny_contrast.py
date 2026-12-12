"""Pairs on completed molecular trees, including exclusion-only recomputation."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest
import yaml

from common import read_tsv, sha256, write_json, write_tsv
from contrast_pairs import from_tree, trait_clade_pairs
from filter_species import discover, export
from plot_contrast_tree import plot

ROOT = Path(__file__).resolve().parents[1]
SPECIES = ["O", "A", "A2", "B", "C", "D", "E", "U"]
KNOWN = SPECIES[1:-1]
TREE = "(O:1,(((A:1,A2:1)0.9:1,B:1)0.9:1,(C:1,(D:1,E:1)0.9:1)0.9:1,U:1)0.9:1);"


@pytest.fixture(autouse=True)
def pinned_nwkit():
    nwkit = pytest.importorskip("nwkit")
    assert nwkit.__version__ == "0.46.11", "requires workflow/envs/dating.yaml"


@pytest.fixture
def molecular_snapshot(tmp_path):
    source = tmp_path / "completed"
    rows = [dict(species=s, scientific_name=s, taxid=i+1, odb_species=s,
                 run=f"R{i}", cds="unavailable", busco_percent=70 if s == "A2" else 95)
            for i, s in enumerate(SPECIES)]
    rows.append({**rows[1], "run": "replicate_A"})
    write_tsv(source / "metadata/samples.tsv", list(rows[0]), rows)
    write_tsv(source / "metadata/metadata_high_busco.tsv", list(rows[0]), rows)
    traits = tmp_path / "traits.tsv"
    write_tsv(traits, ["species", "C4", "other"],
              [dict(species=s, C4="" if s in {"O", "U"} else int(s in {"B", "D"}),
                    other="" if s == "B" else int(s == "D")) for s in SPECIES])
    full = source / "phylogeny/all"
    full.mkdir(parents=True)
    (full / "species_tree.nwk").write_text(TREE + "\n")
    write_json(full / "species_tree.json", {"species": len(SPECIES), "outgroup": "O"})
    observed = source / "phylogeny/phenotyped"
    write_tsv(observed / "selection/samples.tsv", list(rows[0]), [r for r in rows if r["species"] in KNOWN])
    (observed / "species_tree.nwk").write_text("(A:1,((A2:1,B:1)0.9:1,(C:1,(D:1,E:1)0.9:1)0.9:1)0.9:1);\n")
    write_json(observed / "species_tree.json", {"species": len(KNOWN), "outgroup": "A"})
    # This legacy representative result must never be read, pruned or rerun.
    (source / "phylogeny/representatives/contrast").mkdir(parents=True)
    (source / "phylogeny/representatives/contrast/contrast_pairs.tsv").write_text("historical NCBI representative result\n")
    return source, traits


def inputs(source, traits, branch="phylogeny/all"):
    samples = source / ("metadata/samples.tsv" if branch == "phylogeny/all" else f"{branch}/selection/samples.tsv")
    return dict(tree=source / branch / "species_tree.nwk", tree_qc=source / branch / "species_tree.json",
                samples=samples, metadata=source / "metadata/metadata_high_busco.tsv", traits=traits)


def state(folder):
    return {str(p.relative_to(folder)): (sha256(p), p.stat().st_mtime_ns)
            for p in folder.rglob("*") if p.is_file()}


def pair_members(out):
    return {frozenset([r["representative_a"], r["representative_b"]])
            for r in read_tsv(out / "contrast_pairs.tsv")}


def test_direct_membership_uses_molecular_tree_and_inherits_root(molecular_snapshot, tmp_path):
    from ete4 import Tree
    source, traits = molecular_snapshot
    before = state(source)
    out = tmp_path / "pairs"
    report = from_tree(**inputs(source, traits), outdir=out)
    assert pair_members(out) == {frozenset(["A", "B"]), frozenset(["D", "E"])}
    meta = {r["species"]: r for r in read_tsv(out / "species_metadata.tsv")}
    assert set(meta) == set(SPECIES)
    assert meta["A2"]["representative"] == "A" and meta["A"]["n_species_in_trait_clade"] == "2"
    assert meta["A2"]["contrast_pair_id"] == meta["B"]["contrast_pair_id"]
    assert meta["C"]["contrast_pair_id"] == ""
    assert all(meta[n]["contrast_pair_id"] == meta[n]["trait_clade_id"] == "" for n in ["O", "U"])
    assert report["outgroup"] == ["O"] and report["outgroup_in_observed_tree"] is False
    assert report["rooting"] == "source_root_inherited" and report["reestimated"] is False
    display = Tree((out / "trait_clade_tree.nwk").read_text(), parser=0)
    ids = [meta[name]["trait_clade_id"] for name in reversed(list(display.leaf_names()))]
    assert ids == [str(i) for i in range(1, len(ids) + 1)]
    for pair in read_tsv(out / "contrast_pairs.tsv"):
        for side in ("a", "b"):
            assert pair[f"group_{side}"] == meta[pair[f"representative_{side}"]]["trait_clade_id"]
    for table in ("trait_clade_tree.all.tsv", "trait_clade_tree.sampled.tsv", "contrastive.all.tsv",
                  "contrastive.sampled.tsv"):
        assert all(row["group"] == meta[row["leaf_name"]]["trait_clade_id"] for row in read_tsv(out / table))
    old, new = Tree(TREE, parser=0), Tree((out / "observed_tree.nwk").read_text(), parser=0)
    assert set(new.leaf_names()) == set(KNOWN)
    for a in KNOWN:
        for b in KNOWN:
            assert old.get_distance(a, b) == pytest.approx(new.get_distance(a, b))
    assert state(source) == before


def test_pair_ids_and_blocks_do_not_depend_on_display_representatives(tmp_path):
    """Changing the displayed tips must not renumber pairs or reassign blocks."""
    from ete4 import Tree
    from expanded_pair_clades import validate_result

    source = tmp_path / "input"
    names = ["O", "A", "Z", "B", "Y", "C", "X", "D", "W", "E", "U"]
    rows = [dict(species=n, busco_percent=95 if n in "ABCD" else 70) for n in names]
    write_tsv(source / "samples.tsv", ["species"], [{"species": n} for n in names])
    write_tsv(source / "metadata.tsv", list(rows[0]), rows)
    write_tsv(source / "traits.tsv", ["species", "C4"],
              [{"species": n, "C4": "" if n in {"O", "U"} else int(n in "BYDW")} for n in names])
    # Removing U contracts the parent of the first block.
    block_a = "(((A:1,Z:1):1,(B:1,Y:1):1):1,E:1):1"
    block_b = "((C:1,X:1):1,(D:1,W:1):1):1"
    newick = f"(O:1,(({block_a},U:1):1,{block_b}):1);"
    (source / "tree.nwk").write_text(newick)
    write_json(source / "tree.json", {"species": len(names), "outgroup": "O"})
    args = dict(tree=source / "tree.nwk", tree_qc=source / "tree.json",
                samples=source / "samples.tsv", metadata=source / "metadata.tsv", traits=source / "traits.tsv")
    first, second = tmp_path / "first", tmp_path / "second"
    from_tree(**args, outdir=first)
    for row in rows:
        row["busco_percent"] = 100 if row["species"] in "ZYXW" else 70
    write_tsv(source / "metadata.tsv", list(rows[0]), rows)
    from_tree(**args, outdir=second, seed=7)

    before = {r["species"]: r for r in read_tsv(first / "species_metadata.tsv")}
    after = {r["species"]: r for r in read_tsv(second / "species_metadata.tsv")}
    assert before["A"]["representative"] == "A" and after["A"]["representative"] == "Z"
    assert before["B"]["representative"] == "B" and after["B"]["representative"] == "Y"
    assert {n: (r["contrast_pair_id"], r["phylogenetic_block_id"]) for n, r in before.items()} == {
        n: (r["contrast_pair_id"], r["phylogenetic_block_id"]) for n, r in after.items()}
    assert {n for n, r in after.items() if r["contrast_pair_id"] == "1"} == set("CXDW")
    assert {n for n, r in after.items() if r["contrast_pair_id"] == "2"} == set("AZBY")
    assert after["E"]["contrast_pair_id"] == "" and after["E"]["phylogenetic_block_id"] == "2"
    assert all(after[n]["phylogenetic_block_id"] == "" for n in ["O", "U"])
    assert read_tsv(first / "phylogenetic_blocks.tsv") == read_tsv(second / "phylogenetic_blocks.tsv")
    for out in [first, second]:
        source_order = list(Tree(newick, parser=0).leaf_names())
        for filename in ["observed_tree.nwk", "trait_clade_tree.nwk"]:
            tips = list(Tree((out / filename).read_text(), parser=0).leaf_names())
            assert tips == [tip for tip in source_order if tip in tips]
        validate_result(out, "C4")
        plot(out / "trait_clade_tree.nwk", out / "species_metadata.tsv", out / "summary.json", out, expanded=True)
        svg = (out / "phylogenetic_block_tree.svg").read_text()
        assert all(color in svg for color in ["#be5a27", "#6f4896", "#f1ecf7"])


@pytest.mark.parametrize("newick,first_pair", [
    ("((((A,F),B),E),(C,D));", "CD"), ("((D,C),(E,(B,(F,A))));", "ABF"),
])
def test_pair_membership_depends_on_topology_and_ids_follow_tip_order(newick, first_pair):
    from ete4 import Tree

    rows = [{"leaf_name": n, "trait": "1" if n in "BC" else "0"} for n in "ABCDEF"]
    tree = Tree(newick, parser=9)
    grouped, pairs, unresolved = trait_clade_pairs(tree, rows)
    names = {group: set(part["leaf_name"]) for group, part in grouped.groupby("group")}
    membership = [(names[pair["group_a"]], names[pair["group_b"]]) for pair in pairs]
    assert {(frozenset(a), frozenset(b)) for a, b in membership} == {
        (frozenset("AF"), frozenset("B")), (frozenset("D"), frozenset("C"))}
    assert membership[0][0] | membership[0][1] == set(first_pair)
    assert [pair["contrast_pair_id"] for pair in pairs] == [1, 2]
    assert not unresolved


def test_exclusion_reforms_pairs_and_does_not_just_remove_rows(molecular_snapshot, tmp_path):
    source, traits = molecular_snapshot
    out = tmp_path / "pairs"
    from_tree(**inputs(source, traits), outdir=out, exclude_species=["E"])
    assert pair_members(out) == {frozenset(["A", "B"]), frozenset(["C", "D"])}
    assert "E" not in {r["species"] for r in read_tsv(out / "species_metadata.tsv")}
    from_tree(**inputs(source, traits), outdir=out)
    assert frozenset(["D", "E"]) in pair_members(out)


@pytest.mark.parametrize("keep", [{"A", "A2", "C", "E", "O", "U"}, {"A", "O"}, {"B", "D", "O"}, {"O", "U"}, set()])
def test_degenerate_subsets_clear_pairs_and_render(molecular_snapshot, tmp_path, keep):
    source, traits = molecular_snapshot
    out = tmp_path / "pairs"
    from_tree(**inputs(source, traits), outdir=out)
    report = from_tree(**inputs(source, traits), outdir=out, exclude_species=sorted(set(SPECIES) - keep))
    assert report["contrast_pairs"] == 0 and pair_members(out) == set()
    assert report["state_order"] == ["0", "1"]
    meta = read_tsv(out / "species_metadata.tsv")
    assert {r["species"] for r in meta} == keep
    assert all(r["contrast_pair_id"] == "" for r in meta)
    plot(out / "trait_clade_tree.nwk", out / "species_metadata.tsv", out / "summary.json", out,
         samples=source / "metadata/samples.tsv")
    assert (out / "phylogenetic_block_tree.pdf").read_bytes().startswith(b"%PDF")
    assert (out / "phylogenetic_block_tree.svg").is_file()


def test_phenotyped_scope_and_different_pair_trait(molecular_snapshot, tmp_path):
    source, traits = molecular_snapshot
    out = tmp_path / "pairs"
    report = from_tree(**inputs(source, traits, "phylogeny/phenotyped"), outdir=out, trait="other", exclude_species=["A", "O"])
    meta = {r["species"]: r for r in read_tsv(out / "species_metadata.tsv")}
    assert set(meta) == set(KNOWN) - {"A"}
    assert meta["B"]["trait_clade_id"] == meta["B"]["contrast_pair_id"] == ""
    assert report["excluded_species"] == ["A"] and report["outgroup_in_observed_tree"] is False


def test_text_states_keep_source_order_after_exclusion(molecular_snapshot, tmp_path):
    source, traits = molecular_snapshot
    rows = read_tsv(traits)
    for row in rows:
        row["habit"] = {"0": "herbaceous", "1": "woody", "": ""}[row["C4"]]
    write_tsv(traits, list(rows[0]), rows)
    out = tmp_path / "pairs"
    report = from_tree(**inputs(source, traits), outdir=out, trait="habit",
                       exclude_species=["A", "A2", "C", "E"])
    assert report["states"] == ["woody"]
    assert report["state_order"] == ["herbaceous", "woody"]
    assert report["contrast_pairs"] == 0
    plot(out / "trait_clade_tree.nwk", out / "species_metadata.tsv", out / "summary.json", out)
    assert "woody" in (out / "phylogenetic_block_tree.svg").read_text()


def test_legacy_encoded_traits_round_trip_through_contrast_subset_and_validation(molecular_snapshot):
    from analysis_validation import validate
    from phenoradar_metadata import prepare
    source, traits = molecular_snapshot
    trait_rows = read_tsv(traits)
    write_tsv(traits, ["species", "carnivory"],
              [dict(species=row["species"], carnivory={"0": "absent", "1": "present", "": ""}[row["C4"]])
               for row in trait_rows])
    metadata = source / "metadata/metadata_high_busco.tsv"
    rows = read_tsv(metadata)
    for row in rows:
        row["family"] = "Testaceae"
    write_tsv(metadata, list(rows[0]), rows)
    normalized, encoding = source / "metadata/species_trait.tsv", source / "metadata/trait_encoding.json"
    write_tsv(normalized, ["species", "carnivory"],
              [dict(species=row["species"], carnivory=row["C4"]) for row in trait_rows])
    write_json(encoding, {"trait": "carnivory", "mapping": {"absent": 0, "present": 1}})
    labels = {"0": "absent", "1": "present"}
    prepare(source / "metadata/samples.tsv", metadata, normalized,
            source / "metadata/species_metadata.tsv", trait="carnivory")
    out = source / "phylogeny/all/contrast"
    report = from_tree(**inputs(source, normalized), outdir=out, trait="carnivory", trait_labels=labels)
    assert report["trait_labels"] == labels
    plot(out / "trait_clade_tree.nwk", out / "species_metadata.tsv", out / "summary.json", out)
    assert "present" in (out / "phylogenetic_block_tree.svg").read_text()
    validate(source, trait="carnivory")
    assert (source / "phylogeny/all/contrast/phylogenetic_block_tree.pdf").is_file()
    assert {row["carnivory"] for row in read_tsv(source / "metadata/species_metadata.tsv")} == {"", "0", "1"}
    before = state(source)
    export(source, ["E"], traits=traits, contrast_trait="carnivory")
    after = state(source)
    assert {name: after[name] for name in before} == before
    validate(source, exclusions=["E"], trait="carnivory")
    published = source / "filtered"
    assert (published / "metadata/trait_encoding.json").read_bytes() == encoding.read_bytes()
    subset = json.loads((source / "filtered/phylogeny/all/contrast/summary.json").read_text())
    assert subset["trait_labels"] == report["trait_labels"]
    assert "run = R1, replicate_A" in (published / "phylogeny/all/contrast/phylogenetic_block_tree.svg").read_text()
    assert (published / "phylogeny/all/contrast/phylogenetic_block_tree.pdf").is_file()


@pytest.mark.parametrize("damage", ["duplicate_tip", "missing_tip", "wrong_root", "wrong_qc", "missing_score", "conflicting_score"])
def test_invalid_source_is_rejected(molecular_snapshot, tmp_path, damage):
    source, traits = molecular_snapshot
    args = inputs(source, traits)
    if damage == "duplicate_tip":
        args["tree"].write_text(TREE.replace("A2:", "A:") + "\n")
    elif damage == "missing_tip":
        args["tree"].write_text(TREE.replace(",U:1", "") + "\n")
    elif damage == "wrong_root":
        write_json(args["tree_qc"], {"species": len(SPECIES), "outgroup": "A"})
    elif damage == "wrong_qc":
        write_json(args["tree_qc"], {"species": 99, "outgroup": "O"})
    else:
        rows = read_tsv(args["metadata"])
        if damage == "missing_score":
            rows = [r for r in rows if r["species"] != "A"]
        else:
            rows[-1]["busco_percent"] = "80"
        write_tsv(args["metadata"], list(rows[0]), rows)
    with pytest.raises(ValueError):
        from_tree(**args, outdir=tmp_path / "pairs")


def test_filter_recomputes_both_completed_trees_without_inference(molecular_snapshot, tmp_path):
    source, traits = molecular_snapshot
    selected = source / 'metadata/metadata_high_busco.tsv'
    rows = [{**r, 'family': 'Plantaceae', 'order': 'Plantales'} for r in read_tsv(selected)]
    write_tsv(selected, list(rows[0]), rows)
    before = state(source)
    out = tmp_path / "filtered"
    report = export(source, ["E"], out, traits)
    for branch in ["phylogeny/all", "phylogeny/phenotyped"]:
        assert report["sections"][f"{branch}_contrast"]["status"] == "ready"
        assert frozenset(["C", "D"]) in pair_members(out / branch / "contrast")
        assert not (out / branch / "species_tree.nwk").exists()
        assert not (out / branch / "gene_trees.nwk").exists()
    from consumer_metadata import validate
    metadata = validate(out / 'metadata/species_metadata.tsv')
    assert all(r['family'] == 'Plantaceae' and r['order'] == 'Plantales' and r['contrast_pair_id'] == '' for r in metadata)
    for branch in ['all', 'phenotyped']:
        pairs = {r['species']: r['contrast_pair_id'] for r in read_tsv(out / f'phylogeny/{branch}/contrast/species_metadata.tsv')}
        assert all(r[f'contrast_pair_id_{branch}'] == pairs.get(r['species'], '') for r in metadata)
    assert not (out / "phylogeny/representatives").exists()
    assert state(source) == before
    assert all(sha256(out / r["path"]) == r["sha256"] for r in report["outputs"])
    export(source, [], out, traits)
    assert frozenset(["D", "E"]) in pair_members(out / "phylogeny/all/contrast")
    export(source, KNOWN, out, traits)
    assert read_tsv(out / "phylogeny/phenotyped/contrast/species_metadata.tsv") == []
    assert read_tsv(out / "phylogeny/all/contrast/contrast_pairs.tsv") == []
    assert state(source) == before


def test_filter_inventory_tracks_new_trees_but_not_legacy_pairs(molecular_snapshot):
    source, traits = molecular_snapshot
    original = discover(source, traits)
    assert not any("/contrast/" in p for p in original["files"])
    (source / "phylogeny/representatives/contrast/contrast_pairs.tsv").write_text("changed history\n")
    assert discover(source, traits) == original
    (source / "phylogeny/phenotyped/species_tree.nwk").unlink()
    changed = discover(source, traits)
    assert changed != original and changed["sections"]["phylogeny/phenotyped_contrast"]["status"] == "incomplete"


def test_full_snakefile_exclusions_never_request_inference(molecular_snapshot, workflow_project, command_environment):
    snakemake = os.environ.get("SNAKEMAKE_BIN") or shutil.which("snakemake")
    if not snakemake:
        pytest.skip("Snakemake required")
    source, traits = molecular_snapshot
    project = workflow_project
    target = project / "results/test"
    target.parent.mkdir()
    shutil.copytree(source, target)
    before = state(target)
    cfg = project / "override.yaml"
    (project / "input").mkdir()
    shutil.copyfile(traits, project / "input/species_trait.tsv")
    environment = command_environment({"python": sys.executable})
    argv = [snakemake, "--snakefile", str(ROOT / "workflow/Snakefile"), "--configfile", str(cfg), "--cores", "1", "--"]
    def run(excluded, target_name="contrast_pairs"):
        cfg.write_text(yaml.safe_dump({"run_name": "test", "exclude_species": excluded,
                                      "phylogeny": {"trees": ["all", "phenotyped"], "contrast_pairs": {"enabled": True}}}))
        process = subprocess.run(argv + [target_name], cwd=project, env=environment, text=True,
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        assert process.returncode == 0, process.stdout + "\n" + "\n".join(p.read_text() for p in (project / "logs").rglob("*.log"))
        return process.stdout
    run(["E"])
    out = target / "filtered"
    assert frozenset(["C", "D"]) in pair_members(out / "phylogeny/all/contrast")
    assert "Nothing to be done" in run(["E"])
    run(["A"], "filter_species")
    assert frozenset(["A2", "B"]) in pair_members(out / "phylogeny/all/contrast")
    assert "Nothing to be done" in run(["A"])
    assert {p: v for p, v in state(target).items() if not p.startswith("filtered/")} == before
    assert not list(target.rglob("gene_trees.nwk"))


def test_missing_figure_runs_only_plot_rule_on_frozen_inputs(molecular_snapshot, workflow_project, command_environment):
    snakemake = os.environ.get("SNAKEMAKE_BIN") or shutil.which("snakemake")
    if not snakemake:
        pytest.skip("Snakemake required")
    source, traits = molecular_snapshot
    source_pairs = source / "phylogeny/all/contrast"
    from_tree(**inputs(source, traits), outdir=source_pairs)
    target = workflow_project / "results/test"
    target.parent.mkdir()
    shutil.copytree(source, target)
    before = state(target)
    cfg = workflow_project / "override.yaml"
    cfg.write_text(yaml.safe_dump({"run_name": "test", "phylogeny": {
        "trees": ["all"], "contrast_pairs": {"enabled": True}}}))
    environment = command_environment({"python": sys.executable})
    argv = [snakemake, "--snakefile", str(ROOT / "workflow/Snakefile"), "--configfile", str(cfg),
            "--cores", "1", "--allowed-rules", "contrast_pairs", "plot_expanded_pair_tree", "--", "contrast_pairs"]

    def run():
        process = subprocess.run(argv, cwd=workflow_project, env=environment, text=True,
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        assert process.returncode == 0, process.stdout
        return process.stdout

    out = target / "phylogeny/all/contrast"
    for ext in ["pdf", "svg"]:
        (out / f"phylogenetic_block_tree_id.{ext}").write_text("legacy detailed view")
    run()
    for ext in ["pdf", "svg"]:
        assert (out / f"phylogenetic_block_tree.{ext}").is_file()
        assert (out / f"phylogenetic_block_tree_circular.{ext}").is_file()
        assert not (out / f"phylogenetic_block_tree_id.{ext}").exists()
    assert not list(out.glob("contrast_pair_tree*"))
    assert "run = R1, replicate_A" in (out / "phylogenetic_block_tree.svg").read_text()
    assert "Nothing to be done" in run()
    (out / "phylogenetic_block_tree.pdf").unlink()
    assert "plot_expanded_pair_tree" in run()
    assert (out / "phylogenetic_block_tree.pdf").is_file()
    (out / "phylogenetic_block_tree_circular.svg").unlink()
    assert "plot_expanded_pair_tree" in run()
    assert (out / "phylogenetic_block_tree_circular.svg").is_file()
    block_summary = out / "phylogenetic_block_tree_summary.svg"
    assert "Representative (C4 = 1)" in block_summary.read_text()
    assert block_summary.with_suffix(".pdf").is_file()
    block_summary.unlink()
    assert "plot_expanded_pair_tree" in run()
    assert "substitutions per site" in block_summary.read_text()
    assert "substitutions per site" in (out / "phylogenetic_block_tree.svg").read_text()
    dated = target / "phylogeny/all/dating/species_tree.dated.nwk"
    dated.parent.mkdir()
    dated.write_text("(O:6,(((A:1,A2:1):1,B:2):3,(C:4,(D:1,E:1):3):1,U:5):1);\n")
    run()
    for stem in ["phylogenetic_block_tree", "phylogenetic_block_tree_circular", "phylogenetic_block_tree_summary"]:
        assert "Age (Ma)" in (out / f"{stem}.svg").read_text()
    assert {path: state(target)[path] for path in before} == before
