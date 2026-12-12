"""Root selection and contrast membership, using the pinned nwkit implementation."""
import json
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys

import pytest
import yaml

from common import RANDOM_SEED, read_tsv, write_tsv
from species_traits import read_species_traits
from phylogeny_root import anchor_clade, ncbi_tree, prepare_root, root_species_tree
from contrast_pairs import prepare, summarize, skim
from plot_contrast_tree import plot
from nwkit_runtime import nwkit_backend

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(autouse=True)
def pinned_nwkit():
    nwkit = pytest.importorskip("nwkit")
    assert nwkit.__version__ == "0.46.11", "requires workflow/envs/dating.yaml"


def test_nwkit_backend_rejects_a_different_installed_version(monkeypatch):
    from types import SimpleNamespace
    monkeypatch.setitem(sys.modules, "nwkit", SimpleNamespace(__version__="0.27.0"))
    with pytest.raises(ValueError, match=r"nwkit 0\.46\.11.*envs/dating.yaml"):
        nwkit_backend()


def test_traits_normalize_names_and_reject_collisions(tmp_path):
    path = tmp_path / "traits.tsv"
    path.write_text("species\tC4\nPlant alpha\t0\nPlant_beta\t1\nPlant gamma\t\n")
    assert read_species_traits(path) == {"Plant_alpha": "0", "Plant_beta": "1", "Plant_gamma": ""}
    path.write_text("species\tC4\nPlant alpha\t0\nPlant_alpha\t0\n")
    with pytest.raises(ValueError, match="duplicate"):
        read_species_traits(path)
    path.write_text("species\tC4\nPlant alpha\t2\n")
    assert read_species_traits(path) == {"Plant_alpha": "2"}  # Encoding is validated before analysis.


def test_ncbi_guide_uses_only_frozen_sqlite(tmp_path, tiny_inputs, monkeypatch):
    import nwkit.util
    monkeypatch.setattr(nwkit.util, "_download_ete_taxdump", lambda *a: pytest.fail("unexpected download"))
    monkeypatch.setattr(nwkit.util, "_find_existing_ete_taxonomy_assets",
                        lambda *a, **k: pytest.fail("unexpected taxonomy cache discovery"))
    samples = tmp_path / "samples.tsv"
    write_tsv(samples, ["species", "taxid", "cds"],
              [{"species": n, "taxid": t, "cds": "unused"} for n, t in [("Alpha_plant", 42), ("Beta_sp-X", 43), ("Gamma_plant", 44)]])
    original = Path(tiny_inputs["taxonomy_db"]).read_bytes()
    ncbi_tree(samples, tiny_inputs["taxonomy_db"], tmp_path / "tree.nwk", tmp_path / "taxids.tsv")
    from ete4 import Tree
    assert set(Tree((tmp_path / "tree.nwk").read_text(), parser=9).leaf_names()) == {"Alpha_plant", "Beta_sp-X", "Gamma_plant"}
    assert Path(tiny_inputs["taxonomy_db"]).read_bytes() == original


def test_anchor_prefers_the_smallest_ncbi_lineage():
    from ete4 import Tree
    scores = {"O": 80, "A": 95, "B": 100, "C": 90, "D": 97}
    taxa = {name: name for name in scores}
    clade, record = anchor_clade(Tree("(O,(A,B),(C,D));", parser=9), scores, taxa)
    assert clade == ["O"] and record["basal_species_counts"] == [1, 2, 2]
    clade, _ = anchor_clade(Tree("((A,B),(C,D));", parser=9), scores, taxa)
    assert clade == ["A", "B"]


def contrast_inputs(tmp_path):
    source = tmp_path / "input"
    source.mkdir()
    species = ["O", "A", "A2", "B", "C", "D", "E", "U"]
    write_tsv(source / "samples.tsv", ["species", "cds", "taxid"],
              [{"species": n, "cds": "unused", "taxid": i + 1} for i, n in enumerate(species)])
    # Deliberately wrong metadata traits must never enter the grouping.
    write_tsv(source / "metadata.tsv", ["species", "busco_percent", "C4"],
              [{"species": n, "busco_percent": 90 if n != "A2" else 70, "C4": 1} for n in species])
    write_tsv(source / "traits.tsv", ["species", "C4"],
              [{"species": n, "C4": "" if n == "U" else int(n in {"B", "D"})} for n in species])
    (source / "ncbi.nwk").write_text("(O,(((A,A2),B),(C,D),E,U));\n")
    (source / "outgroup.txt").write_text("O\n")
    prepare(source / "samples.tsv", source / "metadata.tsv", source / "traits.tsv", source / "ncbi.nwk",
            tmp_path / "selection")
    assert json.loads((tmp_path / "selection/selection.json").read_text())["nwkit"] == nwkit_backend().__version__
    return source


def test_root_is_selected_within_skim_representatives_without_adding_species(tmp_path):
    source = contrast_inputs(tmp_path)
    traits = read_tsv(source / "traits.tsv")
    next(r for r in traits if r["species"] == "O")["C4"] = ""
    write_tsv(source / "traits.tsv", ["species", "C4"], traits)
    (source / "ncbi.nwk").write_text("(O,(E,(((A,A2),B),(C,D),U)));\n")
    selection = tmp_path / "selection"
    prepare(source / "samples.tsv", source / "metadata.tsv", source / "traits.tsv", source / "ncbi.nwk", selection)
    original = (selection / "samples.tsv").read_bytes()
    selected = {r["species"] for r in read_tsv(selection / "samples.tsv")}
    assert selected == {r["leaf_name"] for r in read_tsv(selection / "ncbi_skim.sampled.tsv")}
    assert "O" not in selected
    prepare_root(selection / "samples.tsv", source / "metadata.tsv", source / "outgroup.txt", source / "root.json",
                 tree=selection / "ncbi_skim.nwk")
    assert (source / "outgroup.txt").read_text().strip() == "E"
    assert json.loads((source / "root.json").read_text())["candidate_species_count"] == len(selected)
    assert (selection / "samples.tsv").read_bytes() == original
    with pytest.raises(ValueError, match="absent from inference species"):
        prepare_root(selection / "samples.tsv", source / "metadata.tsv", source / "outgroup.txt", source / "root.json",
                     outgroup="O")


def test_two_skims_compose_all_species_membership_and_plot(tmp_path):
    source = contrast_inputs(tmp_path)
    selected = {r["species"] for r in read_tsv(tmp_path / "selection/samples.tsv")}
    assert selected == {"O", "A", "B", "C", "D", "E"}
    tree = source / "inferred.nwk"
    tree.write_text("(O:1,(((A:1,C:1)0.95:1,B:1)0.98:1,(D:1,E:1)0.97:1)1:1);\n")
    out = tmp_path / "out"
    summarize(tree, tmp_path / "selection", source / "outgroup.txt", out)
    assert json.loads((out / "summary.json").read_text())["state_order"] == ["0", "1"]
    assert json.loads((out / "summary.json").read_text())["nwkit"] == nwkit_backend().__version__
    pairs = read_tsv(out / "contrast_pairs.tsv")
    assert len(pairs) == 2
    meta = {r["species"]: r for r in read_tsv(out / "species_metadata.tsv")}
    assert {meta[n]["trait_clade_id"] for n in ["A", "A2", "C"]} == {meta["A"]["trait_clade_id"]}
    assert meta["A"]["n_species_in_trait_clade"] == "3"
    assert meta["A"]["contrast_pair_id"] == meta["B"]["contrast_pair_id"]
    assert meta["D"]["contrast_pair_id"] == meta["E"]["contrast_pair_id"]
    assert meta["A"]["contrast_pair_id"] != meta["D"]["contrast_pair_id"]
    assert meta["U"]["C4"] == meta["U"]["contrast_pair_id"] == ""
    assert meta["O"]["role"] == "outgroup" and meta["O"]["contrast_pair_id"] == ""
    assert meta["O"]["C4"] == "0" and meta["O"]["trait_clade_id"] != ""
    assert meta["O"]["is_representative"] == "1"
    plot(out / "trait_clade_tree.nwk", out / "species_metadata.tsv", out / "summary.json", out)
    assert (out / "phylogenetic_block_tree.pdf").read_bytes().startswith(b"%PDF")
    svg = (out / "phylogenetic_block_tree.svg").read_text()
    assert svg.count(">Block 1<") == svg.count(">Block 2<") == 1
    assert "pair = " not in svg


def test_polytomy_is_not_arbitrarily_split_into_pairs(tmp_path):
    source = contrast_inputs(tmp_path)
    tree = source / "inferred.nwk"
    tree.write_text("(O:1,(A:1,B:1,C:1,D:1,E:1):1);\n")
    out = tmp_path / "out"
    summarize(tree, tmp_path / "selection", source / "outgroup.txt", out)
    assert read_tsv(out / "contrast_pairs.tsv") == []
    assert len(json.loads((out / "summary.json").read_text())["unresolved_contrastive_clades"]) == 1
    assert all(r["contrast_pair_id"] == "" for r in read_tsv(out / "species_metadata.tsv"))


def test_empty_contrastive_result_and_deterministic_ties(tmp_path):
    from ete4 import Tree
    rows = [{"leaf_name": n, "trait": "0", "busco_percent": 90} for n in "ABCD"]
    _, a = skim(Tree("((A,B),(C,D));", parser=9), rows, tmp_path / "a", 13, topology_only=True)
    # An intervening job with another seed must not consume a shared RNG stream.
    _, other = skim(Tree("((A,B),(C,D));", parser=9), rows, tmp_path / "other", 17, topology_only=True)
    _, b = skim(Tree("((A,B),(C,D));", parser=9), rows[::-1], tmp_path / "b", 13, topology_only=True)
    assert a == b
    assert a != other
    _, c = skim(Tree("((A,B),(C,D));", parser=9), rows, tmp_path / "c", 13, contrastive=True)
    assert not c and (tmp_path / "c.nwk").read_text() == ""
    assert read_tsv(tmp_path / "c.sampled.tsv") == []


def test_both_workflow_branches_infer_with_automatic_root(tmp_path, command_environment, workflow_project, seed_taxonomy):
    from test_phylogeny import phylogeny_inputs, trimal_binary
    snakemake = os.environ.get("SNAKEMAKE_BIN") or shutil.which("snakemake")
    famsa = os.environ.get("FAMSA_BIN") or shutil.which("famsa")
    vft = os.environ.get("VERYFASTTREE_BIN") or shutil.which("VeryFastTree")
    if not all([snakemake, famsa, vft]) or not (ROOT / "resources/phylogeny_tools/bin/astral4_int128").exists():
        pytest.skip("real inference tools required")
    source, species = phylogeny_inputs(tmp_path)
    import sqlite3
    with sqlite3.connect(source / "taxa.sqlite") as db:
        db.execute("INSERT INTO species VALUES (3,2,'Ingroup','','no rank','3,2,1')")
        db.execute("INSERT INTO species VALUES (4,3,'Inner clade','','no rank','4,3,2,1')")
        for i in range(1, len(species)):
            parent, track = (3, "3,2,1") if i == 1 else (4, "4,3,2,1")
            db.execute("UPDATE species SET parent=?, track=? WHERE taxid=?", (parent, f"{42+i},{track}",42+i))
    traits = source / "species_trait.tsv"
    seed_taxonomy(source / "taxa.sqlite")
    write_tsv(traits, ["species", "C4"], [{"species": n.replace("_", " "), "C4": "" if i == 0 else i % 2}
                                         for i, n in enumerate(species)])
    cfg = {"run_name": "test",
           "phylogeny": {"trees": ["representatives"], "contrast_pairs": {"enabled": False},
                         "outgroup": "auto", "max_markers": 3}}
    config = tmp_path / "config.yaml"
    config.write_text(yaml.safe_dump(cfg))
    env = command_environment({"python": sys.executable, "famsa": famsa, "trimal": trimal_binary(), "VeryFastTree": vft})
    argv = [snakemake, "--snakefile", str(ROOT / "workflow/Snakefile"), "--configfile", str(config),
            "--cores", "2", "--resources", "mem_mb=8000",
            "--set-threads", "align_busco_marker=1", "infer_busco_gene_tree=1", "infer_busco_species_tree=2",
            "--set-resources", "infer_busco_species_tree:mem_mb=4000"]
    conda_prefix = os.environ.get("PHYLOGENY_CONDA_PREFIX")
    if conda_prefix:
        argv += ["--use-conda", "--conda-prefix", conda_prefix]
        env.pop("PYTHONPATH", None)
    def run(targets):
        result = subprocess.run(argv + ["--", *targets], cwd=workflow_project, env=env, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        assert result.returncode == 0, result.stdout + "\n" + "\n".join(
            p.read_text()[-3000:] for p in (tmp_path / "logs").rglob("*.log"))
        return result.stdout
    # A representative tree is an independent phylogeny, even without pairs.
    log = run(["phylogeny"])
    assert "Phylogeny plan: trait=C4; trees=representatives; contrast_pairs=False" in log
    assert "Phylogeny inference species: phylogeny/representatives = " in log
    result = tmp_path / "results/test"
    representative_tree = result / "phylogeny/representatives/species_tree.nwk"
    representative_mtime = representative_tree.stat().st_mtime_ns
    assert not (result / "phylogeny/representatives/contrast").exists()
    cfg["phylogeny"]["contrast_pairs"]["enabled"] = True
    config.write_text(yaml.safe_dump(cfg))
    run(["contrast_pairs"])
    assert representative_tree.stat().st_mtime_ns == representative_mtime
    assert not (result / "phylogeny/all/species_tree.nwk").exists()
    assert not (result / "phylogeny/all/gene_trees.nwk").exists()
    assert (result / "phylogeny/representatives/rooting/outgroup.txt").read_text().strip() == species[1]
    assert json.loads((result / "phylogeny/representatives/species_tree.json").read_text())["outgroup"] == [species[1]]
    selected = {r["species"] for r in read_tsv(result / "phylogeny/representatives/selection/samples.tsv")}
    for path in ["phylogeny/representatives/selection/selection.json", "phylogeny/representatives/contrast/summary.json"]:
        assert json.loads((result / path).read_text())["seed"] == RANDOM_SEED
    assert selected == {r["leaf_name"] for r in read_tsv(result / "phylogeny/representatives/selection/ncbi_skim.sampled.tsv")}
    assert species[0] not in selected and species[1] in selected
    assert "Nothing to be done" in run(["contrast_pairs"])
    cfg["phylogeny"]["trees"] = ["all"]
    config.write_text(yaml.safe_dump(cfg))
    run(["phylogeny"])
    assert (result / "phylogeny/all/rooting/outgroup.txt").read_text().strip() == species[0]
    assert json.loads((result / "phylogeny/all/species_tree.json").read_text())["outgroup"] == [species[0]]
    full_tree = result / "phylogeny/all/species_tree.nwk"
    full_mtime = full_tree.stat().st_mtime_ns
    contrast_tree = result / "phylogeny/representatives/species_tree.nwk"
    contrast_mtime = contrast_tree.stat().st_mtime_ns
    # The post-inference target uses the completed full tree, with no NCBI
    # representative selection. Selecting additional runs retains old outputs.
    run(["contrast_pairs"])
    full_pairs = result / "phylogeny/all/contrast/contrast_pairs.tsv"
    full_pair_mtime = full_pairs.stat().st_mtime_ns
    assert {r["species"] for r in read_tsv(full_pairs.parent / "species_metadata.tsv")} == set(species)
    assert json.loads((full_pairs.parent / "summary.json").read_text())["seed"] == RANDOM_SEED
    assert "Nothing to be done" in run(["contrast_pairs"])
    cfg["phylogeny"]["trees"] = ["phenotyped"]
    config.write_text(yaml.safe_dump(cfg))
    run(["contrast_pairs"])
    observed = result / "phylogeny/phenotyped"
    assert {r["species"] for r in read_tsv(observed / "contrast/species_metadata.tsv")} == set(species[1:])
    observed_mtime = (observed / "species_tree.nwk").stat().st_mtime_ns
    cfg["phylogeny"]["trees"] = ["all", "phenotyped"]
    config.write_text(yaml.safe_dump(cfg))
    assert "Nothing to be done" in run(["contrast_pairs"])
    assert full_pairs.stat().st_mtime_ns == full_pair_mtime
    (full_pairs.parent / "phylogenetic_block_tree.pdf").unlink()
    run(["contrast_pairs"])
    assert full_pairs.stat().st_mtime_ns == full_pair_mtime
    assert full_tree.stat().st_mtime_ns == full_mtime
    assert contrast_tree.stat().st_mtime_ns == contrast_mtime
    assert (observed / "species_tree.nwk").stat().st_mtime_ns == observed_mtime
    cfg["phylogeny"]["trees"] = ["representatives"]
    config.write_text(yaml.safe_dump(cfg))
    (result / "phylogeny/representatives/contrast/phylogenetic_block_tree.pdf").unlink()
    run(["contrast_pairs"])
    assert contrast_tree.stat().st_mtime_ns == contrast_mtime
    assert full_tree.stat().st_mtime_ns == full_mtime
    # Change trait labels while keeping the representative set: rebuild contrast
    # membership, and leave the full inference completely unchanged.
    rows = read_tsv(traits)
    rows[1]["C4"] = "0"
    write_tsv(traits, ["species", "C4"], rows)
    run(["contrast_pairs", "phylogeny"])
    assert full_tree.stat().st_mtime_ns == full_mtime
    assert not (result / "orthogroups/expression").exists() and not (result / "orthogroups/mapping").exists()


def test_anchor_counts_biological_species():
    from ete4 import Tree
    scores = {"O_r1": 90, "O_r2": 99, "A": 90, "B": 90, "C": 90}
    taxa = {n: "O" if n.startswith("O_") else n for n in scores}
    tips, detail = anchor_clade(Tree("((O_r1,O_r2),(A,(B,C)));", parser=9), scores, taxa)
    assert tips == ["O_r1", "O_r2"] and detail["basal_species_counts"] == [1, 3]
    tips, detail = anchor_clade(Tree("((O_r1,O_r2),A,(B,C));", parser=9), scores, taxa)
    assert tips == ["O_r1", "O_r2"] and detail["basal_species_counts"] == [1, 1, 2]


@pytest.mark.parametrize("selector", ["Out_species", "Out species", "Out_species_run_one", "auto"])
def test_prepare_outgroup_expands_species_without_adding_samples(tmp_path, selector):
    names = ["Out_species_run_one", "Out_species_run_two", "A", "B", "C"]
    samples, metadata = tmp_path / "samples.tsv", tmp_path / "metadata.tsv"
    write_tsv(samples, ["species", "species_id", "taxid", "cds"], [
        dict(species=n, species_id="Out_species" if n.startswith("Out_") else n,
             taxid=1 if n.startswith("Out_") else i, cds="unused") for i, n in enumerate(names, 2)])
    write_tsv(metadata, ["species", "busco_percent"], [dict(species=n, busco_percent=90) for n in names])
    guide = tmp_path / "guide.nwk"
    guide.write_text("((Out_species_run_one,Out_species_run_two),(A,(B,C)));")
    output, qc = tmp_path / "outgroup.txt", tmp_path / "outgroup.json"
    prepare_root(samples, metadata, output, qc, selector, guide)
    assert output.read_text().splitlines() == names[:2]
    report = json.loads(qc.read_text())
    assert report["outgroup"] == names[:2] and report["outgroup_species"] == ["Out_species"]
    assert report["candidate_species_count"] == 4 and report["candidate_sample_count"] == 5


def test_root_validator_accepts_complete_clade_and_rejects_nonmonophyly(tmp_path):
    from contrast_pairs import rooted_tree
    path = tmp_path / "tree.nwk"
    names = ["O1", "O2", "A", "B", "C"]
    path.write_text("((O1:1,O2:2)1:3,(A:1,(B:1,C:1)1:1)1:3);")
    rooted_tree(path, names, ["O1", "O2"])
    for invalid in (["O1"], ["O1", "A"], names, ["O1", "missing"]):
        with pytest.raises(ValueError, match="outgroup"):
            rooted_tree(path, names, invalid)


@pytest.mark.parametrize(("selector", "guide_text", "method"), [
    ("O", "(O,A,(B,C));", "astral_anchor"),
    ("auto", "(O,(A,B,C));", "astral_anchor"),
    ("auto", "(O,A,(B,C));", "nwkit_taxonomy"),
])
def test_singleton_astral_root_is_preserved(tmp_path, monkeypatch, selector, guide_text, method):
    names = ["O", "A", "B", "C"]
    samples, metadata, guide, anchor, anchor_qc = [
        tmp_path / name for name in ("samples.tsv", "metadata.tsv", "guide.nwk", "anchor.txt", "anchor.json")]
    write_tsv(samples, ["species", "taxid", "cds"],
              [dict(species=name, taxid=i, cds="unused") for i, name in enumerate(names, 1)])
    write_tsv(metadata, ["species", "busco_percent"],
              [dict(species=name, busco_percent=100 - i) for i, name in enumerate(names)])
    guide.write_text(guide_text)
    prepare_root(samples, metadata, anchor, anchor_qc, outgroup=selector, tree=guide, for_anchor=True)
    assert anchor.read_text() == "O\n"
    raw, raw_qc, output, qc, outgroup, rooting_qc = [
        tmp_path / name for name in ("astral.nwk", "astral.json", "rooted.nwk", "rooted.json",
                                     "outgroup.txt", "outgroup.json")]
    raw.write_bytes(b"(O:2.000,((A:4,B:5)0.8000:7,C:6)1.00:2);\n")
    raw_qc.write_text(json.dumps({"astral_root_anchor": "O"}))
    lookups = []

    def lookup(*args):
        lookups.append(True)
        return ["O"], {"source": "nwkit", "method": "nwkit_taxonomy"}

    monkeypatch.setattr("phylogeny_root.taxonomy_split", lookup)
    monkeypatch.setattr("phylogeny_root.root_on_outgroup",
                        lambda *args: pytest.fail("ASTRAL split should be preserved"))
    root_species_tree(samples, raw, raw_qc, anchor_qc, output, qc, outgroup, rooting_qc)
    assert len(lookups) == int(method == "nwkit_taxonomy")
    assert output.read_bytes() == raw.read_bytes()
    assert outgroup.read_text() == "O\n"
    assert json.loads(rooting_qc.read_text())["method"] == method


@pytest.mark.parametrize("source", ["ncbi", "opentree", "timetree", "failure"])
def test_automatic_anchor_and_multispecies_root_are_independent(tmp_path, tiny_inputs, monkeypatch, source):
    from ete4 import Tree
    from itertools import combinations
    from common import write_json
    from phylogeny_outgroup import validate_root
    from nwkit import root as nwkit_root

    samples, metadata, guide, anchor, anchor_qc = [
        tmp_path / name for name in ["samples.tsv", "metadata.tsv", "guide.nwk", "anchor.txt", "anchor.json"]]
    scores = {"O1": 95, "O2": 90, "A": 98, "B": 100, "C": 99}
    taxonomy_db = tiny_inputs["taxonomy_db"]
    with sqlite3.connect(taxonomy_db) as db:
        for taxid, name in enumerate(("Outgroup", "Ingroup"), 3):
            db.execute("INSERT INTO species VALUES (?,2,?,'','family',?)",
                       (taxid, name, f"{taxid},2,1"))
        for taxid, name in enumerate(scores, 100):
            parent = (3 if name.startswith("O") else 4) if source == "ncbi" else 2
            track = f"{taxid},{parent},2,1" if parent != 2 else f"{taxid},2,1"
            db.execute("INSERT INTO species VALUES (?,?,?,'','species',?)",
                       (taxid, parent, f"Plant {name}", track))
    write_tsv(samples, ["species", "species_id", "scientific_name", "taxid", "cds"], [
        {"species": name, "species_id": f"Plant_{name}", "scientific_name": f"Plant {name}",
         "taxid": i, "cds": "unused"} for i, name in enumerate(scores, 100)])
    write_tsv(metadata, ["species", "busco_percent"], [
        {"species": name, "busco_percent": score} for name, score in scores.items()])
    guide.write_text("((O1,O2),(A,(B,C)));\n")
    prepare_root(samples, metadata, anchor, anchor_qc, tree=guide, for_anchor=True)
    assert anchor.read_text() == "O1\n"
    assert json.loads(anchor_qc.read_text())["outgroup"] == ["O1", "O2"]

    raw, raw_qc, output, qc, outgroup, rooting_qc = [
        tmp_path / name for name in
        ["astral.nwk", "astral.json", "species_tree.nwk", "species_tree.json", "outgroup.txt", "outgroup.json"]]
    raw.write_text("(O1:2,(O2:3,(A:4,(B:5,C:6)0.8:7)0.9:8):2);\n")
    write_json(raw_qc, {"astral_root_anchor": "O1", "outgroup": ["O1"], "branch_length_method": "CASTLES-II"})
    attempts = []

    def external_guide(reference):
        def lookup(tree, args):
            attempts.append(reference)
            names, _, _ = nwkit_root._get_timetree_name_mapping(tree, args)
            assert set(names) == {f"Plant {name}" for name in scores}
            if source != reference:
                raise ValueError(f"no {reference} guide")
            return {"O1", "O2"}, set(scores), set()
        return lookup

    monkeypatch.setattr(nwkit_root, "_build_opentree_reference_tree", external_guide("opentree"))
    monkeypatch.setattr(nwkit_root, "_build_timetree_reference_tree", external_guide("timetree"))
    args = (samples, raw, raw_qc, anchor_qc, output, qc, outgroup, rooting_qc)
    if source == "failure":
        with pytest.raises(ValueError, match=r"Specify phylogeny\.outgroup.*ncbi:.*opentree:.*timetree:"):
            root_species_tree(*args, taxonomy_db=taxonomy_db)
        assert attempts == ["opentree", "timetree"] and not output.exists()
        prepare_root(samples, metadata, anchor, anchor_qc, outgroup=["O1", "O2"], for_anchor=True)
        root_species_tree(*args)
        assert attempts == ["opentree", "timetree"]
        assert outgroup.read_text().splitlines() == ["O1", "O2"]
        return
    root_species_tree(*args, taxonomy_db=taxonomy_db)
    assert attempts == {"ncbi": [], "opentree": ["opentree"], "timetree": ["opentree", "timetree"]}[source]
    assert outgroup.read_text().splitlines() == ["O1", "O2"]
    report = json.loads(qc.read_text())
    assert report["astral_root_anchor"] == "O1" and report["outgroup"] == ["O1", "O2"]
    assert report["branch_length_method"] == "CASTLES-II"
    assert json.loads(rooting_qc.read_text())["method"] == "nwkit_taxonomy"
    assert json.loads(rooting_qc.read_text())["nwkit_version"] == nwkit_backend().__version__
    assert json.loads(rooting_qc.read_text())["taxonomy_source"] == source
    initial = Tree(raw.read_text(), parser=0)
    final = Tree(output.read_text(), parser=0)
    validate_root(final, ["O1", "O2"])
    assert final.common_ancestor(["B", "C"]).support == pytest.approx(0.8)
    assert all(final.get_distance(a, b) == pytest.approx(initial.get_distance(a, b))
               for a, b in combinations(scores, 2))
