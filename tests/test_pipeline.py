import gzip
import json
import os
import shutil
import sqlite3
import subprocess
import sys
from pathlib import Path

import pytest

from aggregate_tpm import aggregate
from common import file_record, read_tsv, write_json, write_tsv
from incremental_odb import plan as plan_odb
from make_manifests import make
from mapping_tables import annotation_pairs, collect as collect_odb
from mapping_fixtures import make_mapping, edit_mapping
from merge_tpm import merge as merge_tpm
from prepare_metadata import prepare
from prepare_odb_reference import prepare as prepare_odb_reference
from run_odb_chunk import run as run_odb
from snapshot_taxonomy import snapshot
from verify_odb_reference import verify

ROOT = Path(__file__).resolve().parents[1]


def test_selection_and_explicit_run_paths(tiny_inputs, tmp_path):
    out = tmp_path / "metadata"
    prepare(**tiny_inputs, outdir=out)
    plot = (out / "busco_completeness.svg").read_text()
    assert ">Marker completeness (%)<" in plot and ">No. of runs<" in plot
    assert ">n = 4<" in plot and ">50% threshold<" in plot
    assert "fill: #596d80" in plot and "stroke: #ac421c" in plot
    rows = read_tsv(out / "samples.tsv")
    assert [r["run"] for r in rows] == ["A1", "A2", "B1"]
    assert rows[-1]["species"] == "Beta_sp-X"
    assert rows[-1]["odb_species"] == "Beta_sp_X"
    assert all(Path(r["abundance"]).is_file() for r in rows)
    assert {r["kingdom"] for r in read_tsv(out / "metadata_high_busco.tsv")} == {"Plants"}
    assert json.loads((out / "selection.json").read_text())["selected_species"] == 2
    subset = tmp_path / "subset.txt"
    subset.write_text("Beta_sp-X\n")
    prepare(**tiny_inputs, outdir=out, species_list=subset)
    assert [r["run"] for r in read_tsv(out / "samples.tsv")] == ["B1"]


@pytest.mark.parametrize("threshold", [0.5, 0.8])
def test_species_list_selects_candidates_before_busco(tiny_inputs, tmp_path, threshold):
    subset = tmp_path / "subset.txt"
    subset.write_text("Alpha_plant\nGamma_plant\n")
    # Beta is outside the list; Gamma is listed but below the threshold.
    # Neither excluded species needs sequence, abundance, or taxonomy records.
    for species in ["Beta_sp-X", "Gamma_plant"]:
        (Path(tiny_inputs["cds_dir"]) / f"{species}_longestCDS.fa.gz").unlink()
        shutil.rmtree(Path(tiny_inputs["quant_dir"]) / species)
    with sqlite3.connect(tiny_inputs["taxonomy_db"]) as db:
        db.execute("DELETE FROM species WHERE taxid IN (43, 44)")
    out = tmp_path / "metadata"
    prepare(**tiny_inputs, outdir=out, species_list=subset, threshold=threshold)
    assert [r["run"] for r in read_tsv(out / "samples.tsv")] == ["A1", "A2"]
    assert (out / "species_high_busco.txt").read_text() == "Alpha_plant\n"
    all_rows = read_tsv(out / "metadata_all.tsv")
    assert len(all_rows) == 4
    assert {r["species"] for r in all_rows if r["selected"] == "False"} == {"Beta_sp-X", "Gamma_plant"}
    report = json.loads((out / "selection.json").read_text())
    assert report["requested_species"] == ["Alpha_plant", "Gamma_plant"]
    assert report["input_species"] == 3
    assert report["selected_species"] == 1
    assert report["unknown_taxids"] == []


def test_species_list_rejects_unknown_ids(tiny_inputs, tmp_path):
    subset = tmp_path / "subset.txt"
    subset.write_text("Beta_sp-X\nUnknown_plant\n")
    with pytest.raises(ValueError, match="requested species absent from metadata:.*Unknown_plant"):
        prepare(**tiny_inputs, outdir=tmp_path / "out", species_list=subset)


@pytest.mark.parametrize("content", ["", "\n", "Beta_sp-X\n\n", "Beta_sp-X\nBeta_sp-X\n"])
def test_species_list_rejects_empty_or_duplicate_ids(tiny_inputs, tmp_path, content):
    subset = tmp_path / "subset.txt"
    subset.write_text(content)
    with pytest.raises(ValueError, match="unique nonempty species IDs"):
        prepare(**tiny_inputs, outdir=tmp_path / "out", species_list=subset)


@pytest.mark.parametrize("missing_busco", [False, True])
def test_species_list_with_no_passing_candidates_fails(tiny_inputs, tmp_path, missing_busco):
    subset = tmp_path / "subset.txt"
    subset.write_text("Gamma_plant\n")
    if missing_busco:
        rows = read_tsv(tiny_inputs["busco"])[:-1]
        write_tsv(tiny_inputs["busco"], list(rows[0]), rows)
    with pytest.raises(ValueError, match="no species passed selection"):
        prepare(**tiny_inputs, outdir=tmp_path / "out", species_list=subset)


def test_selected_species_require_taxonomy(tiny_inputs, tmp_path):
    subset = tmp_path / "subset.txt"
    subset.write_text("Alpha_plant\nGamma_plant\n")
    with sqlite3.connect(tiny_inputs["taxonomy_db"]) as db:
        db.execute("DELETE FROM species WHERE taxid = 42")
    out = tmp_path / "metadata"
    with pytest.raises(ValueError, match="taxids absent from frozen taxonomy:.*42"):
        prepare(**tiny_inputs, outdir=out, species_list=subset)
    assert not out.exists()


@pytest.mark.parametrize("threshold", [0, 0.5])
def test_missing_busco_species_are_filtered_and_recorded(tiny_inputs, tmp_path, threshold):
    rows = read_tsv(tiny_inputs["busco"])[1:]  # Alpha plant has two runs.
    write_tsv(tiny_inputs["busco"], list(rows[0]), rows)
    # Excluded species must not require CDS, abundance, or taxonomy records.
    (Path(tiny_inputs["cds_dir"]) / "Alpha_plant_longestCDS.fa.gz").unlink()
    shutil.rmtree(Path(tiny_inputs["quant_dir"]) / "Alpha_plant")
    with sqlite3.connect(tiny_inputs["taxonomy_db"]) as db:
        db.execute("DELETE FROM species WHERE taxid = 42")
    out = tmp_path / "metadata"
    prepare(**tiny_inputs, outdir=out, threshold=threshold)
    plot = (out / "busco_completeness.svg").read_text()
    assert ">n = 2<" in plot and f">{100 * threshold:g}% threshold<" in plot
    assert [r["run"] for r in read_tsv(out / "samples.tsv")] == (["B1", "G1"] if threshold == 0 else ["B1"])
    all_rows = read_tsv(out / "metadata_all.tsv")
    assert len(all_rows) == 4
    excluded = [r for r in all_rows if r["species"] == "Alpha_plant"]
    assert len(excluded) == 2
    assert all(r["selected"] == "False" and r["busco_percent"] == "" for r in excluded)
    report = json.loads((out / "selection.json").read_text())
    assert report["input_species"] == 3
    assert report["missing_busco_species"] == ["Alpha plant"]
    assert report["missing_busco_runs"] == 2
    assert report["unknown_taxids"] == []
    # A listed candidate without BUSCO data is excluded, even at threshold zero.
    subset = tmp_path / "subset.txt"
    subset.write_text("Alpha_plant\nBeta_sp-X\n")
    prepare(**tiny_inputs, outdir=out, species_list=subset, threshold=threshold)
    assert [r["run"] for r in read_tsv(out / "samples.tsv")] == ["B1"]
    report = json.loads((out / "selection.json").read_text())
    assert report["requested_species"] == ["Alpha_plant", "Beta_sp-X"]
    assert report["missing_busco_species"] == ["Alpha plant"]
    assert report["missing_busco_runs"] == 2


def test_no_species_with_busco_still_fails_selection(tiny_inputs, tmp_path):
    rows = read_tsv(tiny_inputs["busco"])
    for row in rows:
        row["Species"] = "Unmatched " + row["Species"]
    write_tsv(tiny_inputs["busco"], list(rows[0]), rows)
    with pytest.raises(ValueError, match="no species passed selection"):
        prepare(**tiny_inputs, outdir=tmp_path / "metadata")


@pytest.mark.parametrize("problem", ["duplicate_run", "zero_total", "missing_quant", "missing_taxonomy"])
def test_bad_inputs_fail_early(tiny_inputs, tmp_path, problem):
    if problem == "duplicate_run":
        rows = read_tsv(tiny_inputs["metadata"])
        rows[1]["run"] = rows[0]["run"]
        write_tsv(tiny_inputs["metadata"], list(rows[0]), rows)
    elif problem == "zero_total":
        rows = read_tsv(tiny_inputs["busco"])
        rows[0]["busco_cds_total"] = 0
        write_tsv(tiny_inputs["busco"], list(rows[0]), rows)
    elif problem == "missing_quant":
        next(Path(tiny_inputs["quant_dir"]).rglob("A1_abundance.tsv")).unlink()
    else:
        Path(tiny_inputs["taxonomy_db"]).unlink()
    with pytest.raises(ValueError):
        prepare(**tiny_inputs, outdir=tmp_path / "out")


def test_snapshot_is_offline_and_does_not_overwrite(tiny_inputs, tmp_path):
    out = tmp_path / "snapshot.sqlite"
    snapshot(tiny_inputs["taxonomy_db"], out)
    with sqlite3.connect(out) as db:
        assert db.execute("SELECT count(*) FROM species").fetchone()[0] == 5
    with pytest.raises(ValueError, match="already exists"):
        snapshot(tiny_inputs["taxonomy_db"], out)


def test_annotation_variants(tmp_path):
    path = tmp_path / "annotations"
    path.write_text("# comment\n#query\tODB_OG\tevalue\ngene1\tOG1\t0\n")
    assert list(annotation_pairs(path)) == [("gene1", "OG1")]
    path.write_text("#cluster_id\tgene_id\tscore\nOG1\tgene1\t99\n")
    assert list(annotation_pairs(path)) == [("gene1", "OG1")]
    path.write_text("# No data found with taxids from example\n")
    assert list(annotation_pairs(path)) == []
    path.write_text("unknown\theader\ngene1\tOG1\n")
    with pytest.raises(ValueError):
        list(annotation_pairs(path))


def test_reference_checksum_detects_same_size_change(frozen_reference):
    marker = frozen_reference / "reference.json"
    verify(marker)
    data = frozen_reference / "odbmapper/v12/data/tiny.db"
    data.write_text("X" * data.stat().st_size)
    with pytest.raises(ValueError, match="checksum mismatch"):
        verify(marker)


@pytest.mark.parametrize("query", ["unrecognized_id", "Beta_sp-X_g1"])
def test_merge_rejects_queries_outside_chunk(tmp_path, query):
    proteins = tmp_path / "proteins"
    proteins.mkdir()
    rows = []
    for species in ["Alpha_plant", "Beta_sp-X"]:
        odb_species = species.replace("-", "_")
        rows.append({"species": species, "odb_species": odb_species})
        (proteins / f"{odb_species}_protein.fa").write_text(f">{species}_g1\nMK*\n")
    samples = tmp_path / "samples.tsv"
    write_tsv(samples, list(rows[0]), rows)
    manifests = tmp_path / "manifests"
    make(samples, proteins, manifests, chunk_size=1)
    chunks = tmp_path / "chunks"
    for i, value in enumerate([query, "Beta_sp-X_g1"]):
        label = f"chunk_{i:03d}"
        root = chunks / label
        root.mkdir(parents=True)
        annotated = root / f"{label}.og.annotations"
        annotated.write_text(f"#query\tODB_OG\n{value}\tOG1\n")
        write_json(root / "provenance.json", {"results": [file_record(annotated)],
                   "identity":{"version":"v12", "node":3193, "reference":{"sha256":"0"*64}}})
    with pytest.raises(ValueError, match="does not belong"):
        collect_odb(samples, manifests / "chunks.json", chunks, proteins,
                  tmp_path / "mapping", tmp_path / "cache")


def test_aggregation_ambiguity_and_run_preservation(tiny_inputs, tmp_path):
    meta = tmp_path / "metadata"
    prepare(**tiny_inputs, outdir=meta)
    database = tmp_path / 'mapping/snapshot.json'
    genes = [(f'{name}_g{i}', name) for name in ['Alpha_plant','Beta_sp-X'] for i in [1,2,3]]
    pairs = [(f'{name}_g{i}', f'OG{i}') for name in ['Alpha_plant','Beta_sp-X'] for i in [1,2]]
    make_mapping(database, genes, pairs)
    runs = tmp_path / "runs"
    for run in ["A1", "A2", "B1"]:
        aggregate(meta / "samples.tsv", run, database, runs / f"{run}.tsv", runs / f"{run}.qc.json")
    rows = read_tsv(runs / "A1.tsv")
    assert [float(r["tpm_sum"]) for r in rows] == [20, 30]
    assert [float(r["tpm"]) for r in rows] == [400000, 600000]
    report = json.loads((runs / "A1.qc.json").read_text())
    assert report["mapped_tpm_fraction"] == 0.5
    with pytest.raises(ValueError, match="multiple runs per sample key"):
        merge_tpm(meta / "samples.tsv", runs, tmp_path / "final")
    selected = read_tsv(meta / "samples.tsv")
    write_tsv(meta / "samples.tsv", list(selected[0]), [row for row in selected if row["run"] != "A2"])
    merge_tpm(meta / "samples.tsv", runs, tmp_path / "final")
    assert sorted({r["species"] for r in read_tsv(tmp_path / "final/tpm.tsv.zst")}) == ["Alpha_plant", "Beta_sp-X"]
    edit_mapping(database, pairs=lambda rows: rows + [('Alpha_plant_g1','OG3')])
    with pytest.raises(ValueError, match="multiple OGs"):
        aggregate(meta / "samples.tsv", "A1", database, runs / "x.tsv", runs / "x.json")
    assert not (runs / "x.tsv").exists()
    assert not (runs / "x.json").exists()


def test_odb_resume_is_bound_to_input_contents(fake_odb, frozen_reference, tmp_path, monkeypatch):
    protein = tmp_path / "protein.fa"
    protein.write_text(">Alpha_plant_g1\nMK*\n")
    manifest = tmp_path / "chunk_000.fs"
    manifest.write_text(str(protein) + "\n")
    fail = tmp_path / "fail_once"
    fail.touch()
    events = tmp_path / "events.txt"
    monkeypatch.setenv("FAKE_ODB_FAIL_ONCE", str(fail))
    monkeypatch.setenv("FAKE_ODB_LOG", str(events))
    args = dict(manifest=manifest, reference=frozen_reference / "reference.json", output_dir=tmp_path / "out",
                work_dir=tmp_path / "work", label="chunk_000", command=str(fake_odb), jobs=1,
                batch_size=1, keep_intermediates=True)
    with pytest.raises(subprocess.CalledProcessError):
        run_odb(**args)
    run_odb(**args)
    old = json.loads((tmp_path / "out/provenance.json").read_text())["fingerprint"]
    assert len(set(events.read_text().splitlines())) == 1  # failed work resumed
    work = tmp_path / "work/chunk_000" / old
    assert (work / "completed.json").is_file()  # successful work is also retained
    retained = work / "retained_step.txt"
    retained.write_text("completed internal step\n")
    original_mtime = retained.stat().st_mtime_ns
    # Re-running the rule keeps the same internal work even after success.
    (tmp_path / "out/chunk_000.og.annotations").unlink()
    run_odb(**args)
    assert (tmp_path / "out/chunk_000.og.annotations").is_file()
    assert retained.stat().st_mtime_ns == original_mtime
    assert len(set(events.read_text().splitlines())) == 1
    assert "OP_SAVE_JOBLOG=1" in (tmp_path / "out/orthologer_conf.sh").read_text()
    # A failed attempt must not leave a stale completion marker in reused work.
    fail.touch()
    (tmp_path / "out/chunk_000.og.annotations").unlink()
    with pytest.raises(subprocess.CalledProcessError):
        run_odb(**args)
    assert retained.is_file()
    assert not (work / "completed.json").exists()
    run_odb(**args)
    assert (work / "completed.json").is_file()
    assert len(set(events.read_text().splitlines())) == 1
    protein.write_text(">Alpha_plant_g1\nMKQ*\n")
    run_odb(**args)
    new = json.loads((tmp_path / "out/provenance.json").read_text())["fingerprint"]
    assert old != new
    assert len(set(events.read_text().splitlines())) == 2
    assert retained.is_file()  # earlier inputs' work remains available


@pytest.mark.parametrize("filesystem", ["ext4", "nfs"])
def test_odb_reference_and_mapping_leave_storage_policy_to_user(fake_odb, tmp_path, monkeypatch, filesystem):
    # Simulate either filesystem with no free space reported, while allowing
    # the tiny fixture files to be written on the real test filesystem.
    from types import SimpleNamespace
    check_output = subprocess.check_output
    def storage_probe(command, *args, **kwargs):
        if command[0] == "findmnt":
            return filesystem + "\n"
        return check_output(command, *args, **kwargs)
    monkeypatch.setattr(subprocess, "check_output", storage_probe)
    monkeypatch.setattr(shutil, "disk_usage", lambda path: SimpleNamespace(free=0))
    reference = tmp_path / "reference"
    prepare_odb_reference(reference, command=str(fake_odb))
    marker = reference / "reference.json"
    original = marker.read_bytes(), marker.stat().st_mtime_ns
    prepare_odb_reference(reference, command=str(fake_odb))
    assert (marker.read_bytes(), marker.stat().st_mtime_ns) == original
    protein = tmp_path / "protein.fa"
    protein.write_text(">Alpha_plant_g1\nMK*\n")
    manifest = tmp_path / "chunk_000.fs"
    manifest.write_text(str(protein) + "\n")
    run_odb(manifest, marker, tmp_path / "out", tmp_path / "work", "chunk_000",
            command=str(fake_odb), jobs=1, batch_size=1)
    assert (tmp_path / "out/provenance.json").is_file()


@pytest.fixture
def cached_odb(tmp_path):
    root = tmp_path / "resources/odb_cache/v12_3193/completed"
    root.mkdir(parents=True)
    proteins = tmp_path / "original_proteins"
    proteins.mkdir()
    records, annotations = [], ["#query\tODB_OG\n"]
    for species in ["Alpha_plant", "Beta_sp-X"]:
        odb_species = species.replace("-", "_")
        protein = proteins / f"{odb_species}_protein.fa"
        protein.write_text("".join(f">{species}_g{i}\nMK*\n" for i in [1, 2, 3]))
        records.append({"species": species, "odb_species": odb_species, **file_record(protein)})
        for i in [1, 2]:
            annotations.extend([f"{species}_g{i}\tOG{i}\n"] * 2)
    annotation = root / "annotations.tsv"
    annotation.write_text("".join(annotations))
    write_json(root / "snapshot.json", {"schema_version": 1, "version": "v12", "node": 3193,
               "proteins": records, "annotations": {**file_record(annotation), "path": "annotations.tsv"}})
    return root, proteins


@pytest.mark.parametrize("problem,message", [
    ("protein", "protein changed after ODB planning"), ("annotation", "result changed"),
    ("node", "version/node differs"), ("version", "version/node differs"),
    ("schema_version", "schema/version/node differs"),
    ("species", "missing selected species"), ("duplicate", "duplicate or missing"),
    ("odb_species", "protein differs"), ("path", "must contain annotations.tsv"),
    ("query", "does not belong"),
])
def test_cached_odb_rejects_incompatible_inputs(cached_odb, tmp_path, problem, message):
    root, proteins = cached_odb
    snapshot = json.loads((root / "snapshot.json").read_text())
    rows = [{k: r[k] for k in ["species", "odb_species"]} for r in snapshot["proteins"]]
    samples = tmp_path / "samples.tsv"
    write_tsv(samples, list(rows[0]), rows)
    planned = tmp_path / "plan"
    plan_odb(samples, proteins, planned, tmp_path / "resources/odb_cache")
    if problem == "protein":
        path = proteins / "Alpha_plant_protein.fa"
        path.write_text(path.read_text().replace("MK*", "MQ*"))
    elif problem in {"annotation", "query"}:
        path = root / "annotations.tsv"
        path.write_text(path.read_text() + "unknown_gene\tOG1\n")
        if problem == "query":
            snapshot["annotations"]["sha256"] = file_record(path)["sha256"]
    elif problem in {"node", "version", "schema_version"}:
        snapshot[problem] = "wrong"
    elif problem == "duplicate":
        snapshot["proteins"].append(snapshot["proteins"][0])
    elif problem == "odb_species":
        snapshot["proteins"][0]["odb_species"] = "Wrong_species"
    elif problem == "path":
        snapshot["annotations"]["path"] = "../annotations.tsv"
    else:
        snapshot["proteins"].pop()
    write_json(root / "snapshot.json", snapshot)
    # Check invalid snapshot contents even when the plan records their current hash.
    source_plan = json.loads((planned / "plan.json").read_text())
    source_plan["sources"][0]["snapshot_sha256"] = file_record(root / "snapshot.json")["sha256"]
    write_json(planned / "plan.json", source_plan)
    with pytest.raises(ValueError, match=message):
        collect_odb(samples, "unused", "unused", proteins, tmp_path / "mapping", tmp_path / "cache", source_plan=planned / "plan.json")
    assert not (tmp_path / "mapping/snapshot.json").exists()


@pytest.mark.parametrize("reuse", [False, True])
def test_snakemake_end_to_end_and_incremental_rerun(tiny_inputs, fake_odb, frozen_reference, cached_odb, tmp_path, reuse, command_environment, workflow_project, seed_taxonomy):
    snakemake = os.environ.get("SNAKEMAKE_BIN") or shutil.which("snakemake")
    seqkit = os.environ.get("SEQKIT_BIN") or shutil.which("seqkit")
    if not snakemake or not seqkit:
        pytest.skip("set SNAKEMAKE_BIN and SEQKIT_BIN to run the workflow integration test")
    import yaml
    # Legacy standalone sample keys must identify one run each. Independent
    # assemblies of the same species are covered by test_sample_identity.py.
    metadata = read_tsv(tiny_inputs["metadata"])
    write_tsv(tiny_inputs["metadata"], list(metadata[0]), [row for row in metadata if row["run"] != "A2"])
    taxonomy = seed_taxonomy(tiny_inputs["taxonomy_db"])
    taxonomy_before = file_record(taxonomy), taxonomy.stat().st_mtime_ns
    config = {"run_name": "test"}
    # A pilot list must not silently filter normal runs while the flag is false.
    subset = workflow_project / "input/species_list.txt"
    subset.write_text("Beta_sp-X\n")
    configfile = tmp_path / "config.yaml"
    if reuse:
        config["odb"] = {"incremental": True}
        # Cache reuse must work without the reference or ODB executable.
    else:
        reference = workflow_project / "resources/orthodb/v12_3193"
        reference.parent.mkdir(parents=True)
        reference.symlink_to(frozen_reference, target_is_directory=True)
    configfile.write_text(yaml.safe_dump(config))
    # Supply standard command names as the rule environments do in production.
    env = command_environment({"python": sys.executable, "seqkit": seqkit,
                               "ODB-mapper": tmp_path / "absent_odb_command" if reuse else fake_odb})
    env["FAKE_ODB_LOG"] = str(tmp_path / "events.txt")
    base = [snakemake, "--snakefile", str(ROOT / "workflow/Snakefile"), "--configfile", str(configfile),
            "--cores", "2", "--resources", "mem_mb=16000",
            "--set-threads", "odb_map=1", "--set-resources", "odb_map:mem_mb=3000"]
    def execute(extra=()):
        result = subprocess.run(base + list(extra), cwd=workflow_project, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if result.returncode:
            logs = "\n".join(f"{p}:\n{p.read_text()}" for p in (tmp_path / "logs").rglob("*.log"))
            pytest.fail(result.stdout + "\n" + logs)
        return result.stdout
    # Resolve the selection checkpoint so the resource plan can be inspected.
    execute(["--", "results/test/metadata/samples.tsv"])
    if reuse:
        execute(["--", "results/test/orthogroups/mapping/incremental_plan"])
    defaults = subprocess.run(base[:base.index("--cores")] + [
        "--cores", "64", "--resources", "mem_mb=384000", "--dry-run", "--printshellcmds"],
        cwd=workflow_project, env=env, text=True, capture_output=True, timeout=60)
    assert defaults.returncode == 0, defaults.stdout + defaults.stderr
    assert defaults.stdout.count("threads: 16") == (0 if reuse else 1)
    assert defaults.stdout.count("mem_mb=128000") == (0 if reuse else 1)
    assert defaults.stdout.count("--jobs 16 --batch-size 64") == (0 if reuse else 1)
    # The workflow uses only the fixed snapshot, without a source configuration.
    Path(tiny_inputs["taxonomy_db"]).unlink()
    plan = execute(["--dry-run"])
    assert "rule prepare_taxonomy:" not in plan
    assert plan.count("rule odb_map:") == (0 if reuse else 1)
    # Imported references still need a per-run validation receipt before mapping.
    assert plan.count("rule prepare_odb_reference:") == (0 if reuse else 1)
    assert plan.count("mem_mb=3000") == (0 if reuse else 1)
    if reuse:
        # Nested checkpoints can retain display placeholders during dry-run.
        cached_plan = json.loads((workflow_project / "results/test/orthogroups/mapping/incremental_plan/plan.json").read_text())
        assert cached_plan["mapped_species"] == []
        assert cached_plan["reused_species"] == ["Alpha_plant", "Beta_sp-X"]
    else:
        assert not any("<TBD>" in line for line in plan.splitlines() if "input:" in line)
    execute()
    out = tmp_path / "results/test"
    batches = list((out / 'orthogroups/expression/batches').glob('batch_*/receipt.json'))
    assert len(batches) == 1
    assert set(json.loads(batches[0].read_text())['runs']) == {'A1', 'B1'}
    run = json.loads((out / "run.json").read_text())
    assert run["container_image"] is None
    assert "container_image" not in run["config"]
    assert len(read_tsv(out / "metadata/species_metadata.tsv")) == 2
    manifest_dir = "incremental_plan" if reuse else "manifests"
    assert (out / "orthogroups/mapping" / manifest_dir / "chunks.json").is_file()
    assert len({r["species"] for r in read_tsv(out / "orthogroups/expression/tpm.tsv.zst")}) == 2
    events = tmp_path / "events.txt"
    assert (len(events.read_text().splitlines()) if events.exists() else 0) == (0 if reuse else 1)
    assert json.loads((out / "orthogroups/mapping/snapshot.json").read_text())["qc"]["duplicate_pairs_removed"] == 4
    completed_work = {p: p.stat().st_mtime_ns for p in
                      (tmp_path / "work/test/orthogroups/mapping").glob("chunk_*/*/completed.json")}
    assert not completed_work  # successful scratch is removed after publication
    if not reuse:
        cleanup = tmp_path / "work/test/orthogroups/mapping/chunk_000/cleanup.json"
        assert json.loads(cleanup.read_text())["state"] == "complete"
    assert "Nothing to be done" in execute()
    assert all(p.stat().st_mtime_ns == stamp for p, stamp in completed_work.items())
    assert (len(events.read_text().splitlines()) if events.exists() else 0) == (0 if reuse else 1)
    assert "Nothing to be done" in execute(["--dry-run"])
    abundance = Path(tiny_inputs["quant_dir"]) / "Alpha_plant/A1/A1_abundance.tsv"
    rows = read_tsv(abundance)
    rows[0]["tpm"] = 40
    write_tsv(abundance, list(rows[0]), rows)
    dry = execute(["--dry-run"])
    assert "rule aggregate_tpm" in dry
    assert "rule odb_map:" not in dry
    assert "rule collect_odb:" not in dry
    execute()
    assert (len(events.read_text().splitlines()) if events.exists() else 0) == (0 if reuse else 1)
    # Shrinking selection must rebuild the checkpoint DAG and omit stale runs/chunks.
    subset.write_text("Beta_sp-X\nGamma_plant\n")  # Gamma remains below the BUSCO threshold.
    config["selection"] = {"species_list": True}
    configfile.write_text(yaml.safe_dump(config))
    execute()
    assert {r["species"] for r in read_tsv(out / "orthogroups/expression/tpm.tsv.zst")} == {"Beta_sp-X"}
    assert json.loads((out / "metadata/selection.json").read_text())["requested_species"] == ["Beta_sp-X", "Gamma_plant"]
    assert (len(events.read_text().splitlines()) if events.exists() else 0) == (0 if reuse else 2)
    if reuse:
        qc = json.loads((out / "orthogroups/mapping/snapshot.json").read_text())["qc"]
        assert qc["mode"] == "existing"
        assert qc["excluded_annotation_rows"] == 4
        assert qc["duplicate_pairs_removed"] == 2
        assert not (workflow_project / "resources/orthodb").exists()
    assert (file_record(taxonomy), taxonomy.stat().st_mtime_ns) == taxonomy_before


@pytest.mark.parametrize("memory,message", [
    ({"mem_gb": 0}, "unknown configuration settings: odb.mem_gb"),
    ({"mem_gb": True}, "unknown configuration settings: odb.mem_gb"),
    ({"threads": 16}, "unknown configuration settings: odb.threads"),
    ({"mem_mb": 256000}, "unknown configuration settings: odb.mem_mb"),
])
def test_invalid_memory_config_fails_before_work(tmp_path, memory, message):
    snakemake = os.environ.get("SNAKEMAKE_BIN") or shutil.which("snakemake")
    if not snakemake:
        pytest.skip("Snakemake is not available")
    import yaml
    configfile = tmp_path / "memory.yaml"
    configfile.write_text(yaml.safe_dump({"odb": memory}))
    env = os.environ.copy()
    env["XDG_CACHE_HOME"] = str(tmp_path / "cache")
    result = subprocess.run([snakemake, "--snakefile", str(ROOT / "workflow/Snakefile"),
                             "--configfile", str(configfile), "--cores", "1", "--dry-run"],
                            cwd=ROOT, env=env, capture_output=True, text=True, timeout=30)
    assert result.returncode != 0
    assert message in result.stdout + result.stderr


@pytest.mark.skipif(sys.platform != "linux", reason="ODB shell runner requires Linux")
def test_mapper_todo_sort_does_not_modify_frozen_reference(fake_odb, frozen_reference, tmp_path):
    # Orthologer 3.8.1 check_todo sorts with cp -f, following file symlinks.
    data = frozen_reference / 'odbmapper/v12/data'
    todo = data / 'eukaryota/todo/g3193_n8ssc.todo'
    todo.parent.mkdir(parents=True)
    todo.write_text('beta\nalpha\n')
    original = todo.read_bytes()
    fake_odb.write_text(fake_odb.read_text().replace("elif action == 'MAP':", """elif action == 'MAP':
    todo = root / 'data/eukaryota/todo/g3193_n8ssc.todo'
    todo.write_text(''.join(sorted(todo.read_text().splitlines(keepends=True))))
"""))
    protein = tmp_path / 'protein.fa'; protein.write_text('>Alpha_plant_g1\nMK*\n')
    manifest = tmp_path / 'proteins.fs'; manifest.write_text(str(protein) + '\n')
    for label in ('chunk_000', 'chunk_001'):
        run_odb(manifest, frozen_reference / 'reference.json', tmp_path / label,
                tmp_path / 'work', label, command=str(fake_odb), jobs=1,
                batch_size=1, keep_intermediates=True)
        assert todo.read_bytes() == original
    copies = list((tmp_path / 'work').glob('chunk_*/*/reference-data/eukaryota/todo/*.todo'))
    assert len(copies) == 2
    assert all(p.read_text() == 'alpha\nbeta\n' and not p.samefile(todo) for p in copies)
