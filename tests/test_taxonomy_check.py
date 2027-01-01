"""Unrooted split screening, cohort selection and pruning."""
import json
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys
import xml.etree.ElementTree as ET

import pytest
import yaml

from common import read_tsv, sha256, write_json, write_tsv
from taxonomy_check import Taxonomy, check, parse_tree, plot_rank, spread_labels, validate_settings

ROOT = Path(__file__).resolve().parents[1]
NAMES = ["A_one", "A_query", "A_three", "A_two", "B_five", "B_four", "B_one", "B_three", "B_two", "Outgroup"]
WRONG = "(Outgroup:1,(((A_one:1,A_two:1):1,A_three:1):1,((B_one:1,A_query:1):1,((B_two:1,B_three:1):1,(B_four:1,B_five:1):1):1):1):1);"
RIGHT = "(Outgroup:1,(((A_one:1,A_two:1):1,(A_three:1,A_query:1):1):1,((B_one:1,B_two:1):1,(B_three:1,(B_four:1,B_five:1):1):1):1):1);"


@pytest.fixture
def check_inputs(tmp_path):
    folder = tmp_path / "source"
    folder.mkdir(parents=True)
    taxonomy = folder / "taxa.sqlite"
    with sqlite3.connect(taxonomy) as db:
        db.executescript("""
            CREATE TABLE species(taxid INTEGER PRIMARY KEY, spname TEXT, rank TEXT, track TEXT);
            CREATE TABLE merged(taxid_old INTEGER, taxid_new INTEGER);
            INSERT INTO species VALUES (1,'root','no rank','1');
            INSERT INTO species VALUES (5,'OrderX','order','5,1');
            INSERT INTO species VALUES (10,'FamilyA','family','10,5,1');
            INSERT INTO species VALUES (20,'FamilyB','family','20,5,1');
            INSERT INTO species VALUES (30,'FamilyO','family','30,5,1');
            INSERT INTO merged VALUES (999,101);
        """)
        for i, name in enumerate(NAMES):
            family = 10 if name.startswith("A_") else 20 if name.startswith("B_") else 30
            db.execute("INSERT INTO species VALUES (?,?,?,?)", (100+i, name, "species", f"{100+i},{family},5,1"))
    samples = folder / "samples.tsv"
    rows = [dict(species=name, scientific_name=name.replace("_", " "), taxid=100+i, run=f"SRR{i+1}") for i, name in enumerate(NAMES)]
    rows.append({**rows[1], "run": "SRR99"})
    write_tsv(samples, list(rows[0]), rows)
    tree = folder / "species_tree.nwk"
    tree.write_text(WRONG + "\n")
    # Its recorded inference input deliberately does not exist: no gene-tree dependency.
    write_json(folder / "species_tree.json", {"species": len(NAMES), "outgroup": "Outgroup",
               "input": {"path": "/absent/gene_trees.nwk", "sha256": "0" * 64}})
    return dict(tree=tree, tree_qc=folder/"species_tree.json", samples=samples, taxonomy=taxonomy)


@pytest.mark.parametrize("labels", [None, {"0": "C₃", "1": "C₄"}])
def test_dated_tree_legend_matches_tip_labels_and_preserves_states(check_inputs, tmp_path, labels):
    from plot_dated_tree import plot

    tree, ages, traits = [tmp_path / name for name in ("dated.nwk", "ages.tsv", "traits.tsv")]
    tree.write_text("((A_one:1,A_two:1)X:1,(B_one:1,B_two:1)Y:1)Root;")
    ages.write_text("node\tage_ma\nRoot\t2\nX\t1\nY\t1\n")
    traits.write_text("species\tC4\nA_one\t0\nA_two\t1\nB_one\t1\nB_two\t\n")
    plot(tree, ages, check_inputs["samples"], check_inputs["taxonomy"], traits, "C4", tmp_path,
         trait_state_labels=labels)
    rows = read_tsv(tmp_path / "species_tree.dated.tips.tsv")
    assert [row["trait_state"] for row in rows] == ["0", "1", "1", ""]
    expected = {**(labels or {"0": "0", "1": "1"}), "": "Missing"}
    assert {row["trait_state"]: row["trait_label"] for row in rows} == expected
    svg = (tmp_path / "species_tree.dated.svg").read_text()
    assert all(f">{label}<" in svg for label in expected.values())
    assert all(color in svg for color in ("#252b37", "#00a878", "#cbd0d6"))


def run_check(inputs, out, **settings):
    return check(**inputs, outdir=out, settings={"ranks": ["family"], **settings})


def test_label_spacing_centers_clusters_and_preserves_order():
    assert spread_labels([], 100, 10) == []
    assert spread_labels([10, 50, 90], 100, 10) == [10, 50, 90]
    assert spread_labels([0, 1, 49, 51, 99, 100], 100, 10) == [5, 15, 45, 55, 85, 95]


@pytest.mark.parametrize("number", [0, 4, 80])
def test_rank_track_preserves_all_tips_and_separates_flagged_names(tmp_path, number):
    from ete4 import Tree

    names = [f"tip{i}" for i in range(512)]
    tree = Tree("(" + ",".join(names) + ");", parser=9)
    samples = {name: dict(scientific_name=f"Plant {i // 2}", run=f"Run{i}") for i, name in enumerate(names)}
    events = [{"species": name} for name in names[:number:2]]
    protected = [{"protected_tips": ";".join(names[1:number:2])}] if number else []
    path = tmp_path / "family"
    plot_rank(tree, set(names[:100]), events, protected, path, samples=samples)
    svg = ET.parse(path / "tree.svg")
    labels = [el.text for el in svg.findall(".//{*}text")]
    assert {"Family", f"Isolated mismatch ({number // 2})", f"Clustered mismatch ({number // 2})",
            f"Not flagged ({100 - number})", "Unassigned (412)"} <= set(labels)
    assert [s for s in labels if s.startswith("Run")] == [f"Run{i}" for i in range(number)]
    assert [s for s in labels if s.startswith("Plant")] == [f"Plant {i // 2}" for i in range(number)]
    assert svg.find(".//*[@id='taxonomy_status']") is not None
    positions = [float(svg.find(f".//*[@id='taxon_{i}']/{{*}}text").get("y")) for i in range(number)]
    assert all(b - a >= 10 for a, b in zip(positions, positions[1:]))
    height = float(svg.getroot().get("viewBox").split()[-1])
    assert all(34 < y < height - 10 for y in positions)
    assert (path / "tree.pdf").read_bytes().startswith(b"%PDF")


def test_roles_and_report_replacement(check_inputs, tmp_path):
    before = {k: sha256(v) for k, v in check_inputs.items()}
    out = tmp_path / "check"
    result = run_check(check_inputs, out, plots=True)
    assert result["candidate_species"] == result["excluded_samples"] == 1
    assert result["method"] == "nearest_split_isolated"
    assert {(r["species"], r["role"], r["focal_taxon"], r["run_ids"])
            for r in read_tsv(out / "candidates.tsv")} == {
        ("A_query", "outlier", "FamilyA", "SRR2;SRR99")}
    # Family B ties between losing B_one and gaining A_query.
    b = next(r for r in read_tsv(out / "taxon_results.tsv") if r["focal_taxon"] == "FamilyB")
    assert (b["tied_splits"], b["common_mismatches"]) == ("2", "0")
    assert len(read_tsv(out / "excluded_samples.tsv")) == 2
    assert (out / "ranks/family/tree.pdf").stat().st_size > 1000
    assert (out / "ranks/family/tree.svg").stat().st_size > 1000
    texts = [el.text for el in ET.parse(out / "ranks/family/tree.svg").findall(".//{*}text")]
    assert "A query" in texts and "A one" not in texts
    assert "Isolated mismatch (1)" in texts and "Not flagged (9)" in texts
    run_check(check_inputs, out, exclude_ranks=[])
    assert not read_tsv(out / "excluded_samples.tsv")
    assert not (out / "ranks").exists()
    assert before == {k: sha256(v) for k, v in check_inputs.items()}
    check_inputs["tree"].write_text(RIGHT)
    assert run_check(check_inputs, out)["candidate_species"] == 0


def test_missing_rank_is_not_an_intruder(check_inputs, tmp_path):
    with sqlite3.connect(check_inputs["taxonomy"]) as db:
        db.execute("UPDATE species SET track='101,5,1' WHERE taxid=101")
    out = tmp_path / "check"
    assert run_check(check_inputs, out)["candidate_species"] == 0
    assert next(r for r in read_tsv(out / "rank_status.tsv") if r["species"] == "A_query")["status"] == "missing"


def test_grouped_intruders_are_recorded_but_not_excluded(check_inputs, tmp_path):
    check_inputs["tree"].write_text(
        "(Outgroup:1,((A_one:1,A_two:1):1,(((B_one:1,B_two:1):1,(B_three:1,(A_query:1,A_three:1):1):1):1,"
        "(B_four:1,B_five:1):1):1):1);")
    out = tmp_path / "check"
    run_check(check_inputs, out)
    saved = read_tsv(out / "protected_groups.tsv")
    assert [g["members"] for g in saved] == ["A_query;A_three"]
    assert not read_tsv(out / "excluded_samples.tsv")


def test_rank_with_one_annotated_tip_is_reported_without_native_assessment(check_inputs, tmp_path):
    with sqlite3.connect(check_inputs["taxonomy"]) as db:
        db.execute("INSERT INTO species VALUES (11,'SubfamilyA','subfamily','11,10,5,1')")
        db.execute("UPDATE species SET track='101,11,10,5,1' WHERE taxid=101")
    out = tmp_path / "check"
    summary = run_check(check_inputs, out, ranks=["subfamily"])
    assert summary["candidate_species"] == 0
    groups = read_tsv(out / "taxon_results.tsv")
    assert len(groups) == 1 and groups[0]["status"] == "no_comparison"
    assert not read_tsv(out / "excluded_samples.tsv")


def test_failed_validation_preserves_report(check_inputs, tmp_path):
    out = tmp_path / "check"
    run_check(check_inputs, out)
    before = {p.relative_to(out): sha256(p) for p in out.rglob("*") if p.is_file()}
    report = json.loads(check_inputs["tree_qc"].read_text())
    report["outgroup"] = "A_one"
    write_json(check_inputs["tree_qc"], report)
    with pytest.raises(ValueError, match="root does not match"):
        run_check(check_inputs, out)
    assert {p.relative_to(out): sha256(p) for p in out.rglob("*") if p.is_file()} == before
    with pytest.raises(ValueError, match="overlaps"):
        check(**check_inputs, outdir=check_inputs["tree"].parent)


def test_manifest_conflicts_fail(check_inputs, tmp_path):
    rows = read_tsv(check_inputs["samples"])
    rows[-1]["taxid"] = "9999"
    write_tsv(check_inputs["samples"], list(rows[0]), rows)
    with pytest.raises(ValueError, match="conflicting species"):
        check(**check_inputs, outdir=tmp_path / "check")


def test_frozen_taxonomy_merged_ids(check_inputs):
    taxonomy = Taxonomy(check_inputs["taxonomy"])
    try:
        assert taxonomy.lineage(999)["family"] == (10, "FamilyA")
        assert taxonomy.lineage(999999) == {}
    finally:
        taxonomy.db.close()


@pytest.mark.parametrize("text", [WRONG.replace("A_two", "A_one"), WRONG.replace("A_two", "Unknown"),
                                   WRONG + WRONG, WRONG.replace("A_two:1", "A_two:-1")])
def test_invalid_tree_inputs(text):
    with pytest.raises(ValueError):
        parse_tree(text, NAMES, exact=True)


@pytest.mark.parametrize("settings", [{"min_reference_species": 2}, {"max_plot_species": 24}, {"mem_gb": 8},
    {"ranks": ["family", "family"]}, {"enabled": "false"}, {"outlierlevel": 1.1},
    {"outlierlevel": True}, {"outlierlevel": float("nan")}, {"ranks": ["no rank"]},
    {"exclude_ranks": ["family", "family"]}, {"exclude_ranks": ["order"]}, {"plots": 1}, {"exclude_species": ["A_query"]}, None, []])
def test_invalid_or_obsolete_settings(settings):
    with pytest.raises(ValueError):
        validate_settings(settings)


def qc_workflow(project, includes):
    """Keep tree inference external so the tests require no reference downloads."""
    wrapper = project / "workflow/CheckSnakefile"
    for name in ["scripts", "rules", "envs"]:
        (wrapper.parent / name).symlink_to(ROOT / "workflow" / name, target_is_directory=True)
    wrapper.write_text("\n".join(
        line for line in (ROOT / "workflow/Snakefile").read_text().splitlines()
        if not line.startswith("include:") or any(f'"rules/{name}.smk"' in line for name in includes)
    ) + "\n")
    return wrapper


def test_snakemake_reuses_species_tree_without_gene_inputs(check_inputs, workflow_project, command_environment):
    snakemake = os.environ.get("SNAKEMAKE_BIN") or shutil.which("snakemake")
    if not snakemake:
        pytest.skip("Snakemake required")
    project = workflow_project
    metadata = project / "results/test/metadata/before_taxonomy"
    metadata.mkdir(parents=True)
    shutil.copyfile(check_inputs["samples"], metadata / "samples.tsv")
    inputs = [dict(r, selected=True, busco_percent=95) for r in read_tsv(metadata / "samples.tsv")]
    write_tsv(metadata / "metadata_all.tsv", list(inputs[0]), inputs)
    write_json(metadata / "selection.json", {})
    taxdir = project / "resources/taxonomy"
    taxdir.mkdir(parents=True)
    shutil.copyfile(check_inputs["taxonomy"], taxdir / "taxa.sqlite")
    originals = [metadata / "samples.tsv", taxdir / "taxa.sqlite"]
    (project / "results/test/run.json").write_text("{}\n")
    for branch in ["phylogeny/all", "phylogeny/phenotyped"]:
        folder = project / "results/test" / branch
        if branch == "phylogeny/all":
            folder = folder / "before_taxonomy"
            write_json(folder / "rooting/outgroup.json", {"outgroup": ["Outgroup"]})
        folder.mkdir(parents=True, exist_ok=True)
        for key in ["tree", "tree_qc"]:
            dest = folder / check_inputs[key].name
            shutil.copyfile(check_inputs[key], dest)
            originals.append(dest)
        (folder / "species_coverage.tsv").write_text("species\tgene_trees\n")
        if branch == "phylogeny/phenotyped":
            (folder / "selection").mkdir()
            shutil.copyfile(check_inputs["samples"], folder / "selection/samples.tsv")
    before = {p: (sha256(p), p.stat().st_mtime_ns) for p in originals}
    override = project / "override.yaml"
    cfg = {"run_name": "test", "phylogeny": {"trees": ["all"], "taxonomy_check": {"enabled": True, "ranks": ["family"]}}}
    environment = command_environment({"python": sys.executable})
    wrapper = qc_workflow(project, ["taxonomy_check"])
    argv = [snakemake, "--snakefile", str(wrapper), "--configfile", str(override), "--cores", "1", "--"]
    def run():
        override.write_text(yaml.safe_dump(cfg))
        process = subprocess.run(argv + ["taxonomy_check"], cwd=project, env=environment, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        assert process.returncode == 0, process.stdout + "\n" + "\n".join(p.read_text() for p in (project/"logs").rglob("*.log"))
        return process.stdout
    full = project / "results/test/phylogeny/all/taxonomy_check"
    phenotyped = project / "results/test/phylogeny/phenotyped/taxonomy_check"
    run()
    assert json.loads((full/"summary.json").read_text())["candidate_species"] == 1
    assert not phenotyped.exists()
    assert "Nothing to be done" in run()
    final = parse_tree((full.parent / "species_tree.nwk").read_text(), NAMES)
    assert set(final.leaf_names()) == set(NAMES) - {"A_query"}
    assert {r["species"] for r in read_tsv(metadata.parent / "samples.tsv")} == set(final.leaf_names())
    assert len(read_tsv(metadata.parent / "sample_qc.tsv")) == len(inputs)
    cfg["phylogeny"]["taxonomy_check"]["exclude_ranks"] = []
    run()
    assert json.loads((full/"summary.json").read_text())["excluded_samples"] == 0
    assert (full.parent / "species_tree.nwk").read_text() == WRONG + "\n"
    assert read_tsv(metadata.parent / "samples.tsv") == read_tsv(metadata / "samples.tsv")
    full_times = {p: p.stat().st_mtime_ns for p in full.rglob("*") if p.is_file()}
    cfg["phylogeny"]["trees"] = ["phenotyped"]
    run()
    assert phenotyped.is_dir()
    assert {p: p.stat().st_mtime_ns for p in full.rglob("*") if p.is_file()} == full_times
    assert {p: (sha256(p), p.stat().st_mtime_ns) for p in originals} == before
    assert not list((project / "results").rglob("gene_trees.nwk"))
    assert not (project / "results/test/phylogeny/representatives").exists()


def test_replicates_do_not_meet_species_minima():
    from ete4 import Tree
    from taxonomy_splits import assess

    tree = Tree("(((A,B),C),((D,(E,F)),(G,(H,I))));", parser=1)
    names = list(tree.leaf_names())
    tags = {n: (1, "X") if n in "ABCE" else (2, "Y") for n in names}
    species = {n: n for n in names}
    groups, events, _ = assess(tree, "family", tags, species)
    assert any(r["species"] == "E" and r["role"] == "outlier" for r in events)
    species["B"] = "A"
    groups, events, _ = assess(tree, "family", tags, species)
    assert groups[0]["min_matching_species"] == 2
    assert not any(r["role"] == "outlier" for r in events)

    tree = Tree("(O,((A,B),(((C,D),(E,(F,G))),(H,I))));", parser=1)
    tags = {n: (1, "X") if n in "ABFG" else (2, "Y") for n in names}
    tags["O"], species["O"] = (3, "Z"), "O"
    assert assess(tree, "family", tags, species)[2][0]["members"] == "F;G"
    species["G"] = "F"
    _, events, protected = assess(tree, "family", tags, species)
    assert not protected
    assert {r["species"] for r in events} == {"F", "G"}


def test_root_invariance_and_no_jaccard_filter():
    from ete4 import Tree
    from taxonomy_splits import assess

    tree = Tree(WRONG, parser=1)
    labels = {n: (n[0], n[0]) for n in NAMES}
    ids = {n: n for n in NAMES}
    original = assess(tree, "family", labels, ids)
    tree.set_outgroup(tree["B_four"])
    assert assess(tree, "family", labels, ids) == original
    # A low Jaccard score alone cannot veto a unique closest split.
    tree = Tree("((((a,b),c),x),((d,(y,z)),(e,(p,q))),(f,(u,v)));", parser=1)
    tips = list(tree.leaf_names())
    labels = {n: (1, "X") if n in "abcdef" else (2, "Y") for n in tips}
    groups, events, _ = assess(tree, "family", labels, {n: n for n in tips})
    assert groups[0]["min_jaccard"] == 0.5
    assert {r["species"] for r in events if r["focal_taxid"] == 1} == {"d", "e", "f"}


def test_pruning_lost_root_does_not_invent_an_outgroup(check_inputs, tmp_path):
    from taxonomy_cohort import publish_tree
    from phylogeny_outgroup import root_on_outgroup
    from ete4 import Tree

    tree = Tree(WRONG, parser=1)
    root_on_outgroup(tree, ["A_query"])
    check_inputs["tree"].write_text(tree.write(parser=1))
    source = check_inputs["tree"].parent
    write_json(check_inputs["tree_qc"], {"species": len(NAMES), "outgroup": ["A_query"]})
    write_json(source / "rooting/outgroup.json", {"outgroup": ["A_query"]})
    out = tmp_path / "report"
    run_check(check_inputs, out)
    final = tmp_path / "cohort"
    publish_tree(source, out, final)
    qc = json.loads((final / "species_tree.json").read_text())
    assert qc["outgroup"] == [] and qc["taxonomy_qc"]["requires_root_review"]
    assert not qc["taxonomy_qc"]["reestimated"]
    retained = Tree((final / "species_tree.nwk").read_text().strip(), parser=1)
    assert set(retained.leaf_names()) == set(NAMES) - {"A_query"}


def test_audit_keeps_previous_exclusions_without_traits(check_inputs, tmp_path):
    from taxonomy_cohort import select
    from analysis_reports import write_qc_history
    from dataset_assets import record

    source = check_inputs["samples"].parent
    samples = read_tsv(check_inputs["samples"])[:-1]
    write_tsv(source / "samples.tsv", list(samples[0]), samples)
    pre = [dict(r, selected=True, busco_percent=95) for r in samples]
    write_tsv(source / "metadata_all.tsv", list(pre[0]), pre)
    write_json(source / "selection.json", {})
    screen = source / "provenance/taxonomy_summary.tsv"
    write_tsv(screen, ["run", "status", "rank", "comparable_loci", "registered_support"],
              [dict(run="K1", status="discordant", rank="genus", comparable_loci=100, registered_support=0.03)])
    history = tmp_path / "history.tsv"
    counts = dict(busco_cds_single=95, busco_cds_duplicated=0, busco_cds_total=100)
    data = dict(products={r["species"]: dict(row=r, counts=counts) for r in samples}, input=str(source),
                taxonomy_filter=True, files=[record(screen)], excluded_runs=[
                    dict(species="Low", run="M1", reason="below_completeness_threshold"),
                    dict(species="Kew", run="K1", reason="angiosperms353_discordant")])
    write_qc_history(history, data, [dict(species=r["species"], reason="") for r in samples])
    report = tmp_path / "report"
    run_check(check_inputs, report)
    out = tmp_path / "metadata"
    select(source, report, out, history)
    results = {r["run"]: r for r in read_tsv(out / "sample_qc.tsv")}
    assert results["M1"]["tree_qc"] == results["K1"]["tree_qc"] == "not_tested"
    assert results["K1"]["registered_support"] == "0.03"
    assert results["SRR2"]["reason"] == "tree_family"
    assert len(read_tsv(out / "samples.tsv")) == 9
    figure = (out / "run_retention.svg").read_text()
    assert "Conflicting family placement" in figure and "Low support for registered taxon" in figure
    assert "Outside target species list" not in figure
    assert [int(r["retained_runs"]) for r in read_tsv(out / "qc_summary.tsv")] == [11, 10, 10, 9]

    # A screen stored in the build leaves the discordant run in metadata_all.
    data.pop("taxonomy_filter")
    data["excluded_runs"] = data["excluded_runs"][:1]
    extra = dict(pre[0], species="Kew", run="K1", selected=False)
    data["products"]["Kew"] = dict(row=extra, counts=counts)
    write_tsv(source / "metadata_all.tsv", list(extra), [*pre, extra])
    plan = [dict(species=r["species"], reason="") for r in samples]
    plan.append(dict(species="Kew", reason="sequence_screen", sequence_screen="discordant",
                     screen_rank="genus", comparable_loci=100, registered_support=0.03))
    write_qc_history(history, data, plan)
    select(source, report, out, history)
    assert [int(r["retained_runs"]) for r in read_tsv(out / "qc_summary.tsv")] == [11, 10, 10, 9]
    assert next(r for r in read_tsv(out / "sample_qc.tsv") if r["run"] == "K1")["reason"] == "sequence_screen"


def test_workflow_builds_trait_free_metadata_from_retained_tips(
        check_inputs, workflow_project, command_environment):
    """Run the real checkpoints with a fixed tree instead of scheduling inference."""
    import gzip
    snakemake = os.environ.get("SNAKEMAKE_BIN") or shutil.which("snakemake")
    if not snakemake:
        pytest.skip("Snakemake required")
    project = workflow_project
    source = project / "input"
    out = project / "results/test"
    raw = out / "phylogeny/all/before_taxonomy"
    write_json(raw / "rooting/outgroup.json", {"outgroup": ["Outgroup"]})
    for k in ["tree", "tree_qc"]:
        shutil.copyfile(check_inputs[k], raw / check_inputs[k].name)
    db = project / "resources/taxonomy/taxa.sqlite"
    db.parent.mkdir(parents=True)
    shutil.copyfile(check_inputs["taxonomy"], db)
    with sqlite3.connect(db) as connection:
        connection.executescript("CREATE TABLE stats (version INTEGER); INSERT INTO stats VALUES (2);")
    rows = read_tsv(check_inputs["samples"])[:-1]
    counts = []
    (source / "cds").mkdir(parents=True)
    for row in rows:
        key = row.pop("species")
        run = row["run"]
        with gzip.open(source / "cds" / f"{key}_longestCDS.fa.gz", "wt") as handle:
            handle.write(f">{key}_g1\nATGAAATAA\n")
        write_tsv(source / "quant" / key / run / f"{run}_abundance.tsv",
                  ["target_id", "tpm"], [dict(target_id=f"{key}_g1", tpm=1)])
        counts.append(dict(Species=row["scientific_name"], busco_cds_single=6, busco_cds_duplicated=0,
                           busco_cds_fragmented=0, busco_cds_missing=4, busco_cds_total=10))
    write_tsv(source / "metadata.tsv", list(rows[0]), rows)
    write_tsv(source / "busco/summary.tsv", list(counts[0]), counts)
    config = project / "config.yaml"
    config.write_text(yaml.safe_dump(dict(run_name="test", phylogeny=dict(
        trees=["all"], taxonomy_check=dict(enabled=True)))))
    wrapper = qc_workflow(project, ["taxonomy_check", "metadata", "odb"])
    cmd = [snakemake, "--snakefile", str(wrapper), "--configfile", str(config),
           "--cores", "2", "--", "taxonomy_check", "results/test/metadata/species_metadata.tsv"]
    tools = {"python": sys.executable}
    if shutil.which("seqkit"):
        tools["seqkit"] = shutil.which("seqkit")
        cmd.append("proteins")
    process = subprocess.run(cmd, cwd=project, env=command_environment(tools),
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    assert process.returncode == 0, process.stdout + "\n".join(
        p.read_text() for p in (project / "logs").rglob("*.log"))
    rows = read_tsv(out / "metadata/species_metadata.tsv")
    assert {r["species"] for r in rows} == set(NAMES) - {"A_query"}
    assert all(not r["C4"] for r in rows)
    if "seqkit" in tools:
        assert {p.name.removesuffix("_protein.fa.gz") for p in (out / "proteins").glob("*_protein.fa.gz")} == (
            set(NAMES) - {"A_query"})
    from analysis_validation import validate_tree_selection
    final_runs = {r["run"]: r["species"] for r in read_tsv(out / "metadata/samples.tsv")}
    validate_tree_selection(out, final_runs)
    with pytest.raises(ValueError, match="tree QC records"):
        validate_tree_selection(out, {**final_runs, "SRR2": "A_query"})
