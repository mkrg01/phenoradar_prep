"""Exercise KEGG's real workflow graph with a test-only KofamScan substitute."""
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from common import read_tsv, write_tsv
from test_datasets import dataset_project
from prepare_kegg_reference import prepare as prepare_reference
from publish_kegg_reference import publish
from verify_kegg_reference import verify


ROOT = Path(__file__).resolve().parents[1]


def small_reference(tmp_path):
    source = tmp_path / "kofam_source"
    source.mkdir()
    (source / "eukaryote.hal").write_text("K00001.hmm\nK00002.hmm\nK00003.hmm\n")
    for ko in ["K00001", "K00002", "K00003", "K00004"]:
        (source / f"{ko}.hmm").write_text(f"HMMER3/f\nNAME  {ko}\nALPH  amino\n//\n")
    ko_list = tmp_path / "ko_list"
    header = ["knum", "threshold", "score_type", "profile_type", "F-measure", "nseq", "nseq_used",
              "alen", "mlen", "eff_nseq", "re/pos", "definition"]
    ko_list.write_text("\t".join(header) + "\n" + "".join(
        f"{ko}\t10\tfull\tall\t1\t10\t10\t100\t100\t10\t1\ttest\n"
        for ko in ["K00001", "K00002", "K00003", "K00004"]))
    modules, pathways = tmp_path / "module_links", tmp_path / "pathway_links"
    modules.write_text("ko:K00001\tmd:M00001\nko:K00002\tmd:M00001\n")
    pathways.write_text("ko:K00001\tpath:ko00010\nko:K00003\tpath:map00020\n")
    root = tmp_path / "kegg_reference"
    prepare_reference(source, ko_list, root, modules, pathways, release="test-fixture")
    return root


def fake_kofam_command(tmp_path):
    command = tmp_path / "fake_exec_annotation"
    command.write_text('''#!/usr/bin/env python3
import os, sys
from pathlib import Path
args = sys.argv[1:]
if '--help' in args:
    print('fake KofamScan for workflow tests')
    raise SystemExit(0)
profile = Path(args[args.index('-p') + 1])
assert profile.name == 'eukaryote.hal' and profile.is_file()
assert 'K00004.hmm' not in profile.read_text()
assert (profile.parent / 'K00004.hmm').is_file()
output = Path(args[args.index('-o') + 1])
query = Path(args[-1])
genes = [line[1:].split()[0] for line in query.read_text().splitlines() if line.startswith('>')]
with open(os.environ['FAKE_KOFAM_LOG'], 'a') as log:
    log.write(genes[0] + '\\n')
lines = ['#\\tgene name\\tKO\\tthrshld\\tscore\\tE-value\\tKO definition\\n']
for gene in genes:
    if gene == 'OG1':
        lines.append('*\\t' + gene + '\\tK00001\\t10.00\\t20.0\\t1e-8\\t"unique"\\n')
    elif gene == 'OG2':
        for ko in ['K00002', 'K00003']:
            lines.append('*\\t' + gene + '\\t' + ko + '\\t10.00\\t20.0\\t1e-8\\t"ambiguous"\\n')
    else:
        lines.append('\\t' + gene + '\\tK00001\\t10.00\\t5.0\\t0.01\\t"weak"\\n')
output.write_text(''.join(lines))
''')
    command.chmod(0o755)
    return command


def test_publish_preserves_frozen_reference(tmp_path):
    reference = small_reference(tmp_path)
    original = verify(reference / "reference.json")["reference_id"]
    output = tmp_path / "published"
    publish(reference / "reference.json", output / "qc.json", output / "modules.tsv", output / "pathways.tsv")
    qc = json.loads((output / "qc.json").read_text())
    assert qc["reference_id"] == original
    assert qc["profile_subset"] == "eukaryote"
    assert qc["searched_profiles"] == 3
    with pytest.raises(ValueError, match="frozen reference"):
        publish(reference / "reference.json", reference / "extra.json", output / "modules.tsv", output / "pathways.tsv")
    with pytest.raises(ValueError, match="distinct"):
        publish(reference / "reference.json", output / "same", output / "same", output / "pathways.tsv")
    assert verify(reference / "reference.json")["reference_id"] == original


def test_kegg_standalone_incremental_and_opt_in_full(tiny_inputs, fake_odb, frozen_reference, tmp_path, command_environment, workflow_project, seed_taxonomy):
    snakemake = os.environ.get("SNAKEMAKE_BIN") or shutil.which("snakemake")
    seqkit = os.environ.get("SEQKIT_BIN") or shutil.which("seqkit")
    if not snakemake or not seqkit:
        pytest.skip("set SNAKEMAKE_BIN and SEQKIT_BIN for workflow integration")
    reference = small_reference(tmp_path)
    kegg_reference = workflow_project / "resources/kegg/snapshot_v1"
    kegg_reference.parent.mkdir(parents=True)
    reference.rename(kegg_reference)
    odb_reference = workflow_project / "resources/orthodb/v12_3193"
    odb_reference.parent.mkdir(parents=True)
    odb_reference.symlink_to(frozen_reference, target_is_directory=True)
    command = fake_kofam_command(tmp_path)
    seed_taxonomy(tiny_inputs["taxonomy_db"])
    config = {
        "run_name": "test",
        "kegg": {"enabled": False},
    }
    configfile = tmp_path / "config.yaml"
    configfile.write_text(yaml.safe_dump(config))
    events = tmp_path / "kofam_events.txt"
    odb_events = tmp_path / "odb_events.txt"
    env = {**command_environment({"python": sys.executable, "seqkit": seqkit,
                                 "ODB-mapper": fake_odb, "exec_annotation": command}),
           "FAKE_KOFAM_LOG": str(events), "FAKE_ODB_LOG": str(odb_events)}
    base = [snakemake, "--snakefile", str(ROOT / "workflow/Snakefile"), "--configfile", str(configfile),
            "--cores", "2", "--resources", "mem_mb=16000",
            "--set-threads", "odb_map=1", "annotate_kofam=1",
            "--set-resources", "odb_map:mem_mb=3000", "annotate_kofam:mem_mb=2000"]

    def execute(options=(), targets=("kegg",)):
        result = subprocess.run(base + list(options) + ["--"] + list(targets), cwd=workflow_project, env=env,
                                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if result.returncode:
            logs = "\n".join(f"{p}:\n{p.read_text()}" for p in (tmp_path / "logs").rglob("*.log"))
            pytest.fail(result.stdout + "\n" + logs)
        return result.stdout

    # Legacy standalone inputs must choose one run per computational sample.
    metadata = read_tsv(tiny_inputs["metadata"])
    write_tsv(tiny_inputs["metadata"], list(metadata[0]), [r for r in metadata if r["run"] != "A2"])
    execute()
    out = tmp_path / "results/test/kegg"
    assert len(odb_events.read_text().splitlines()) == 1  # Representatives require ODB groups.
    assert len(events.read_text().splitlines()) == 1  # two OGs, one representative batch
    benchmarks = list((workflow_project / "logs/test/kegg/benchmarks").glob("batch_*.tsv"))
    assert len(benchmarks) == 1
    assert all(float(read_tsv(path)[0]["s"]) >= 0 for path in benchmarks)
    rows = read_tsv(out / "ko_tpm_sum.tsv.gz")
    assert {(r["species"], r["ko"]): float(r["tpm_sum"]) for r in rows} == {
        (run, ko): value for run, unique, multi in [("Alpha_plant", 400000, 600000), ("Beta_sp-X", 400000, 600000)]
        for ko, value in [("K00001", unique), ("K00002", multi), ("K00003", multi)]}
    assert len(read_tsv(out / "orthogroups.tsv")) == 2
    representatives = read_tsv(out / "representatives/representatives.tsv")
    assert [row["member_count"] for row in representatives] == ["2", "2"]
    assert [row["representative_gene_id"] for row in representatives] == ["Alpha_plant_g1", "Alpha_plant_g2"]
    assert {r["assignment_status"] for r in read_tsv(out / "orthogroups.tsv")} == {"unique", "ambiguous"}
    qc = {r["run"]: r for r in read_tsv(out / "mapping_qc.tsv")}
    assert qc["A1"]["ambiguity"] == "duplicate"
    assert float(qc["A1"]["retained_tpm_fraction"]) == 0.5
    assert float(qc["A1"]["retained_tpm"]) == 50
    assert float(qc["A1"]["retained_normalized_tpm"]) == 1000000
    assert float(qc["A1"]["ko_tpm_sum"]) == 1600000
    assert len(read_tsv(out / "ko_support.tsv.gz")) == 6
    assert read_tsv(out / "ko_modules.tsv")[0] == {"ko": "K00001", "module": "M00001"}
    assert "Nothing to be done" in execute(["--dry-run"])

    abundance = Path(tiny_inputs["quant_dir"]) / "Alpha_plant/A1/A1_abundance.tsv"
    values = read_tsv(abundance)
    values[0]["tpm"] = 40
    write_tsv(abundance, list(values[0]), values)
    dry = execute(["--dry-run"])
    assert "rule merge_kegg:" in dry
    assert "rule annotate_kofam:" not in dry
    execute()
    assert len(events.read_text().splitlines()) == 1
    assert float(next(r for r in read_tsv(out / "ko_tpm_sum.tsv.gz")
                      if r["species"] == "Alpha_plant" and r["ko"] == "K00001")["tpm_sum"]) == pytest.approx(40 / 70 * 1e6)

    # Aggregation policy changes reuse the representative annotations.
    annotation_times = {p: p.stat().st_mtime_ns for p in (out / "annotation").glob("*/provenance.json")}
    for ambiguity, expected_kos in [("drop", {"K00001"}), ("duplicate", {"K00001", "K00002", "K00003"})]:
        config["kegg"]["ambiguity"] = ambiguity
        configfile.write_text(yaml.safe_dump(config))
        dry = execute(["--dry-run"])
        assert "rule merge_kegg:" in dry
        assert "rule annotate_kofam:" not in dry
        execute()
        assert {r["ko"] for r in read_tsv(out / "ko_tpm_sum.tsv.gz")} == expected_kos
        assert len(events.read_text().splitlines()) == 1
        assert all(p.stat().st_mtime_ns == timestamp for p, timestamp in annotation_times.items())

    subset = workflow_project / "input/species_list.txt"
    subset.write_text("Beta_sp-X\n")
    config["selection"] = {"species_list": True}
    configfile.write_text(yaml.safe_dump(config))
    execute()
    assert [r["species"] for r in read_tsv(out / "ko_tpm_sum.tsv.gz")] == ["Beta_sp-X"] * 3
    assert {r["representative_species"] for r in read_tsv(out / "orthogroups.tsv")} == {"Beta_sp-X"}
    assert len(events.read_text().splitlines()) == 1

    config["kegg"]["enabled"] = True
    configfile.write_text(yaml.safe_dump(config))
    execute(targets=())
    assert [r["species"] for r in read_tsv(out.parent / "orthogroups/expression/tpm.tsv.zst")] == ["Beta_sp-X", "Beta_sp-X"]
    assert len(odb_events.read_text().splitlines()) == 2  # Legacy mapping reran for the smaller sample set.
    assert "Nothing to be done" in execute(["--dry-run"], targets=())


@pytest.mark.parametrize("settings,message", [
    ({"enabled": "yes"}, "kegg.enabled must be true or false"),
    ({"threads": 0}, "unknown configuration settings: kegg.threads"),
    ({"mem_gb": True}, "unknown configuration settings: kegg.mem_gb"),
    ({"ambiguity": "split"}, "kegg.ambiguity must be duplicate, drop, or error"),
    ({"command": ""}, "unknown configuration settings: kegg.command"),
])
def test_invalid_kegg_config_is_rejected(tmp_path, settings, message):
    snakemake = os.environ.get("SNAKEMAKE_BIN") or shutil.which("snakemake")
    if not snakemake:
        pytest.skip("Snakemake is unavailable")
    configfile = tmp_path / "config.yaml"
    configfile.write_text(yaml.safe_dump({"kegg": settings}))
    result = subprocess.run([snakemake, "--snakefile", str(ROOT / "workflow/Snakefile"),
                             "--configfile", str(configfile), "--dry-run"], cwd=ROOT, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            env={**os.environ, "XDG_CACHE_HOME": str(tmp_path / "cache")})
    assert result.returncode != 0
    assert message in result.stdout


@pytest.mark.parametrize("target,overrides,rule,reference", [
    ("kegg_references", {}, "prepare_kegg_reference", "resources/kegg/snapshot_v1/reference.json"),
    ("references", {"odb": {"ncbi_tax_id": 33090}}, "prepare_odb_reference", "work/run001/orthogroups/mapping/reference-ready.json"),
])
def test_missing_references_are_scheduled_without_assemblies(workflow_project, target, overrides, rule, reference):
    snakemake = os.environ.get("SNAKEMAKE_BIN") or shutil.which("snakemake")
    if not snakemake:
        pytest.skip("Snakemake is unavailable")
    configfile = workflow_project / "override.yaml"
    configfile.write_text(yaml.safe_dump(overrides))
    result = subprocess.run([snakemake, "--snakefile", str(ROOT / "workflow/Snakefile"),
                             "--configfile", str(configfile), "--cores", "1", "--dry-run", "--", target],
                            cwd=workflow_project, text=True, capture_output=True, timeout=60,
                            env={**os.environ, "XDG_CACHE_HOME": str(workflow_project / ".cache")})
    assert result.returncode == 0, result.stdout + result.stderr
    assert f"rule {rule}:" in result.stdout
    assert reference in result.stdout
    assert not (workflow_project / "resources").exists()


def test_kegg_reuses_completed_database_without_mapping_or_translation(
        dataset_project, tmp_path, command_environment):
    import analysis
    import dataset
    from build_products import complete, load_complete
    from test_datasets import imported

    root = dataset_project
    snakemake = shutil.which("snakemake")
    if not snakemake:
        pytest.skip("Snakemake required")
    imported(root)
    taxonomy = root / "resources/taxonomy/taxa.sqlite"
    taxonomy.parent.mkdir(parents=True)
    shutil.copy2(root / "input/taxa.sqlite", taxonomy)
    reference = small_reference(tmp_path)
    destination = root / "resources/kegg/snapshot_v1"
    destination.parent.mkdir(parents=True)
    reference.rename(destination)
    command = fake_kofam_command(tmp_path)
    events = tmp_path / "kofam_events.txt"
    env = {**command_environment({"python": sys.executable, "exec_annotation": command}),
           "FAKE_KOFAM_LOG": str(events)}

    def execute(run, target, dry=False):
        cmd = [snakemake, "--snakefile", str(root / "workflow/Snakefile"),
               "--configfile", str(run / "pipeline.yaml"), "--cores", "2",
               "--resources", "mem_mb=16000", "--set-threads", "annotate_kofam=1"]
        if dry:
            cmd.append("--dry-run")
        result = subprocess.run([*cmd, "--", target], cwd=root, env=env,
                                capture_output=True, text=True, timeout=120)
        logs = "\n".join(f"{p}: {p.read_text()[-3000:]}" for p in run.rglob("*.log"))
        assert result.returncode == 0, result.stdout + result.stderr + logs
        output = result.stdout + result.stderr
        if target != "database":
            assert "rule odb_map:" not in output and "rule translate_cds:" not in output
        return output

    # Produce a schema-5 database with saved OG expression using cached mappings.
    build = dataset.prepare(root, "kegg_base", root / "config/build.yaml")
    dataset.materialize(build)
    execute(build, "database")
    receipt = complete(build)
    before = receipt.read_bytes()
    assert load_complete(build)["schema_version"] == 6
    cfg = yaml.safe_load((root / "config/analysis.yaml").read_text())
    cfg["inputs"]["species_trait"] = None
    cfg["alignment"]["enabled"] = False
    cfg["phylogeny"]["trees"] = []
    cfg["phylogeny"]["contrast_pairs"]["enabled"] = False
    cfg["kegg"]["enabled"] = True
    config = root / "kegg_analysis.yaml"
    config.write_text(yaml.safe_dump(cfg))
    run = analysis.prepare(root, "median_ko", config, build)
    execute(run, "all")
    reps = read_tsv(run / "kegg/representatives/representatives.tsv")
    assert len(reps) == 2
    assert {r["member_count"] for r in reps} == {"2"}
    assert len(events.read_text().splitlines()) == 1
    assert (run / "orthogroups/expression/runs/A1.tsv.gz").samefile(
        build / "database/expression/runs/A1.tsv.gz")
    values = {(r["species"], r["ko"]): float(r["tpm_sum"])
              for r in read_tsv(run / "kegg/ko_tpm_sum.tsv.gz")}
    assert values["Alpha_plant_A1", "K00001"] == 400000
    assert values["Beta_sp-X_B1", "K00002"] == values["Beta_sp-X_B1", "K00003"] == 600000
    from analysis_validation import validate
    validate(run)
    assert not (run / "phenoradar_inputs").exists()
    assert "Nothing to be done" in execute(run, "all", dry=True)
    assert receipt.read_bytes() == before
