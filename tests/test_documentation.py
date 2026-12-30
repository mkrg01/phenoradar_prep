"""Check local documentation and the public examples without fetching reads."""
from pathlib import Path
import re
import shutil
import subprocess

import pytest

import analysis
from common import read_tsv, write_tsv
from normalize_traits import normalize
from phase_config import read_yaml
from sample_processing import FIELDS

ROOT = Path(__file__).resolve().parents[1]


def test_local_markdown_links():
    pages = [*ROOT.glob("*.md"), *(ROOT / "docs").rglob("*.md"),
             *(ROOT / "datasets").rglob("README.md")]
    errors = []
    for page in pages:
        source = page.read_text()
        assert len(re.findall(r"^```", source, flags=re.M)) % 2 == 0, page
        body = re.sub(r"^```.*?^```", "", source, flags=re.M | re.S)
        for link in re.findall(r"\]\(([^\s)]+)\)", body):
            if re.match(r"^[a-z]+:", link):
                continue
            path, _, anchor = link.partition("#")
            target = page.parent / path if path else page
            if not target.exists():
                errors.append(f"{page.relative_to(ROOT)} -> {link}")
            elif anchor and target.suffix == ".md":
                headings = re.findall(r"^#+ (.+)$", target.read_text(), flags=re.M)
                slugs = {re.sub(r"[^\w -]", "", h.lower()).replace(" ", "-") for h in headings}
                if anchor not in slugs:
                    errors.append(f"{page.relative_to(ROOT)} -> {link}")
    assert not errors, "\n".join(errors)


def test_sample_processing_fields_are_documented():
    reference = (ROOT / "docs/reference/outputs.md").read_text()
    section = reference.split("## Sample processing table\n", 1)[1].split("\n## ", 1)[0]
    columns = re.findall(r"^\| ([^|]+) \|", section, flags=re.M)
    documented = {name for column in columns for name in re.findall(r"`(\w+)`", column)}
    assert documented == set(FIELDS)


@pytest.mark.parametrize("example, size", [("minimal", 1), ("phylogeny", 6)])
def test_example_build_plan(tmp_path, example, size):
    for directory in ("config", "examples"):
        shutil.copytree(ROOT / directory, tmp_path / directory)
    (tmp_path / "workflow").mkdir()
    shutil.copy(ROOT / "workflow/pipeline_defaults.yaml", tmp_path / "workflow")
    subprocess.run([ROOT / "run_build.sh", "plan", "--root", tmp_path,
                    "--metadata", f"examples/{example}/metadata.tsv"], check=True)
    rows = read_tsv(tmp_path / "reports/plan/plan.tsv")
    assert len(rows) == size
    assert {r["action"] for r in rows} == {"new"}


def test_quickstart_build_uses_selected_leaf_runs(tmp_path):
    for path in ("examples/cleome/metadata.yaml", "datasets/angiosperm_leaf/select_rules.tsv",
                 "config/build.yaml", "config/excluded_accessions.tsv", "workflow/pipeline_defaults.yaml"):
        (tmp_path / path).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(ROOT / path, tmp_path / path)
    curated = tmp_path / "curated.tsv"
    curated.write_text(
        "scientific_name\trun\ttaxid\tbioproject\tsample_group\texclusion\ttotal_bases\n"
        "Cleome africana\tRUN1\t860685\tPRJNA542714\tleaf\tno\t100\n"
        "Cleome africana\tRUN2\t860685\tPRJNA542714\tleaf\tno\t200\n"
        "Cleome africana\tRUN3\t860685\tPRJNA542714\tleaf\tlow_nspots\t300\n"
        "Cleome arabica\tRUN4\t511509\tPRJNA542714\tleaf\tno\t150\n"
    )
    subprocess.run([ROOT / "run_metadata.sh", "update", "--root", tmp_path,
                    "--config", "examples/cleome/metadata.yaml", "--metadata", curated], check=True)
    subprocess.run([ROOT / "run_build.sh", "plan", "--root", tmp_path,
                    "--metadata", "work/cleome/metadata.tsv"], check=True)
    rows = read_tsv(tmp_path / "reports/plan/plan.tsv")
    assert sorted(r["run"] for r in rows) == ["RUN2", "RUN4"]


def mock_completed_build(monkeypatch, samples):
    build = read_yaml(ROOT / "config/build.yaml")
    counts = {"busco_cds_single": 1, "busco_cds_duplicated": 0, "busco_cds_total": 1}
    products = {r["scientific_name"].replace(" ", "_") + "_" + r["run"]:
                {"row": r, "counts": counts} for r in samples}
    # Only replace the database lookup. Use the normal config merge and validators.
    monkeypatch.setattr(analysis, "completion_path", lambda path: path / "database/manifest.json")
    monkeypatch.setattr(analysis, "load_complete", lambda path: {
        "products": products, "translation": build["translation"], "lineage": build["busco"]["lineage"],
        "odb": {"node": build["odb"]["ncbi_tax_id"], "version": build["odb"]["version"]}})


def test_quickstart_tree_and_traits(tmp_path, monkeypatch):
    example = ROOT / "examples/cleome"
    for path in ("config/analysis.yaml", "workflow/pipeline_defaults.yaml"):
        (tmp_path / path).parent.mkdir(parents=True)
        shutil.copy(ROOT / path, tmp_path / path)
    labels = read_tsv(example / "traits.tsv")
    samples = [{"scientific_name": row["species"], "run": f"RUN{i}",
                "species_id": row["species"].replace(" ", "_")} for i, row in enumerate(labels)]
    mock_completed_build(monkeypatch, samples)
    cfg, tree, *_ = analysis.settings(tmp_path, example / "tree.yaml", "results/cleome")
    analysis.validate_analysis(tree, ["taxonomy_check"])
    assert cfg["inputs"]["species_trait"] is None
    assert not tree["phylogeny"]["contrast_pairs"]["enabled"]
    assert tree["phylogeny"]["outgroup"] == "Croton_tiglium"
    assert tree["phylogeny"]["outgroup"] in {r["species_id"] for r in samples}

    traits = tmp_path / "work/cleome/traits.tsv"
    traits.parent.mkdir(parents=True)
    shutil.copy(example / "traits.tsv", traits)
    cfg, final, *_ = analysis.settings(tmp_path, example / "analysis.yaml", "results/cleome")
    analysis.validate_analysis(final, ["all"])
    for key in ("trees", "outgroup", "taxonomy_check"):
        assert final["phylogeny"][key] == tree["phylogeny"][key]
    assert final["phylogeny"]["contrast_pairs"]["enabled"] and final["alignment"]["enabled"]
    write_tsv(tmp_path / "samples.tsv", list(samples[0]), samples)
    normalize(tmp_path / "samples.tsv", tmp_path / "states.tsv", tmp_path / "report.json",
              traits=tmp_path / cfg["inputs"]["species_trait"], trait=cfg["trait"])
    states = read_tsv(tmp_path / "states.tsv")
    assert {r[cfg["trait"]] for r in states} == {"0", "1", ""}


@pytest.mark.parametrize("example", ["minimal", "phylogeny", "trait_analysis"])
def test_example_analysis_settings(monkeypatch, example):
    examples = ROOT / "examples"
    source = "phylogeny" if example == "trait_analysis" else example
    samples = read_tsv(examples / source / "metadata.tsv")
    mock_completed_build(monkeypatch, samples)
    cfg, resolved, *_, report = analysis.settings(ROOT, examples / example / "analysis.yaml", "results/demo")
    assert all(row["selected"] for row in report)
    phylogeny = resolved["phylogeny"]
    assert not resolved["alignment"]["enabled"] and not resolved["kegg"]["enabled"]
    assert not phylogeny["dating"]["enabled"]
    assert phylogeny["trees"] == ([] if example == "minimal" else ["all"])
    assert phylogeny["contrast_pairs"]["enabled"] == (example == "trait_analysis")
    if example != "minimal":
        assert phylogeny["taxonomy_check"]["enabled"]
        assert phylogeny["taxonomy_check"]["exclude_ranks"] == []
        assert phylogeny["outgroup"] in {r["scientific_name"].replace(" ", "_") for r in samples}
    if example == "trait_analysis":
        traits = read_tsv(ROOT / cfg["inputs"]["species_trait"])
        assert {r["species"] for r in traits} == {r["scientific_name"] for r in samples}
        assert {r[cfg["trait"]] for r in traits} == {"0", "1", "NA"}
    else:
        assert cfg["inputs"]["species_trait"] is None
