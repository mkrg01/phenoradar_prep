"""Group TPM, CDS identifiers, early filtering and cross-build reuse."""
import os
from pathlib import Path
import shutil
import subprocess

import pytest
import yaml

import dataset
from build_products import complete, load_complete
from common import read_tsv, text_open
from mintx_run import convert, quant_diagnostics
from test_datasets import dataset_project, new_dataset, native_events
from test_portable_build import execute


@pytest.mark.parametrize("error", ["duplicate", "missing", "negative", "nan", "noncoding"])
def test_representative_id_validation(tmp_path, error):
    cds = tmp_path / "raw.fa"
    quant = tmp_path / "groups.tsv"
    lines = {"duplicate": "tx1\t0\ntx1\t2", "missing": "tx2\t1", "negative": "tx1\t-1",
             "nan": "tx1\tnan", "noncoding": "tx1\t12"}
    cds.write_text(">tx1\n" + ("AT" if error == "noncoding" else "ATG"))
    quant.write_text("Name\tTPM\n" + lines[error] + "\n")
    with pytest.raises(ValueError):
        convert(cds, quant, "New_plant_SRR1", tmp_path)


def test_em_limit_requires_an_explicit_point_fit_warning(capsys):
    from read_processing import em_summary
    lines = ["mintx quant: 4 of 5 fragments assigned, 12000 EM iterations\n",
             "warning: bootstrap EM reached its iteration limit before convergence in 1 of 20 replicates\n"]
    assert quant_diagnostics(lines) == {"em_iterations": 12000, "em_limit_warning": 0}
    assert capsys.readouterr().err == "".join(lines)
    assert quant_diagnostics([]) == {}
    assert em_summary({}) == {"em_iterations": "", "em_limit_warning": ""}


def test_screen_before_mapping_and_reuse_when_cutoff_changes(dataset_project, monkeypatch):
    root = dataset_project
    config = root / "config/build.yaml"
    cfg = yaml.safe_load(config.read_text())
    cfg["mintx"]["completeness_threshold"] = 0.5
    config.write_text(yaml.safe_dump(cfg))
    build = new_dataset(root, ("Plant one", "Plant two"))
    dataset.submit(build, until="quant", dry_run=True)
    monkeypatch.setenv("FAKE_MINTX_EM_LIMIT", "1")
    dataset.worker(build, 1)
    monkeypatch.delenv("FAKE_MINTX_EM_LIMIT")
    monkeypatch.setenv("FAKE_MINTX_LOW_BUSCO", "1")
    monkeypatch.setenv("FAKE_MINTX_NO_FULL", "1")
    dataset.worker(build, 2)
    monkeypatch.delenv("FAKE_MINTX_NO_FULL")
    attempts = [e["args"] for e in native_events(build) if e["species"].endswith("_SRR2")]
    assert ["--sra-lite" in a for a in attempts] == [False, True]
    inputs = dataset.materialize(build)
    assert [r["run"] for r in read_tsv(inputs / "metadata.tsv")] == ["SRR1"]
    assert [r["passed"] for r in read_tsv(build / "qc/completeness.tsv")] == ["1", "0"]
    def em(path):
        return [(r["em_iterations"], r["em_limit_warning"]) for r in read_tsv(path / "qc/completeness.tsv")]
    assert em(build) == [("12000", "1"), ("82", "0")]
    qc = read_tsv(build / "qc/completeness.tsv")
    assert [(r["read_source"], r["read_format"], r["read_fallback_reason"]) for r in qc] == [
        ("NCBI", "SRA_Full", "none"), ("NCBI", "SRA_Lite", "no_full_source")]
    assert [r["read_acquisition_method"] for r in qc] == ["public_sra", "public_sra_lite"]
    assert all(r["read_checksums"].startswith("md5:") for r in qc)
    assert qc[0]["read_checksums"] != qc[1]["read_checksums"]
    assert not list((inputs / "cds").glob("*SRR2*"))
    data = dataset.load(build)
    for item in data["items"]:
        products = dataset.item_products(data, item)
        tpm, = read_tsv(products["quant"]["abundance"]["path"])
        assert tpm == {"target_id": item["species"] + "_g1", "tpm": "1000000"}
        assert products["reference"]["provenance"]["processing"]["compatibility"]["tpm"] == "group"
    cfg = yaml.safe_load(config.read_text())
    cfg.update(reuse_from="auto")
    cfg["mintx"]["completeness_threshold"] = 0
    config.write_text(yaml.safe_dump(cfg))
    second = dataset.prepare(root, "relaxed", config, "input/new.tsv")
    assert not dataset.submit(second, until="quant", dry_run=True)
    assert len(read_tsv(dataset.materialize(second) / "metadata.tsv")) == 2
    assert em(second) == em(build)
    from read_processing import INPUT_FIELDS
    for new, old in zip(read_tsv(second / "qc/completeness.tsv"), qc, strict=True):
        assert all(new[k] == old[k] for k in INPUT_FIELDS)
    assert not native_events(second)


def test_screened_products_survive_portable_publication(dataset_project, fake_odb, frozen_reference,
                                                       command_environment, monkeypatch):
    if not shutil.which("snakemake") or not shutil.which("seqkit"):
        pytest.skip("Snakemake and seqkit required")
    root = dataset_project
    from test_datasets import fake_mintx
    fake_mintx(root)
    config = root / "config/build.yaml"
    cfg = yaml.safe_load(config.read_text())
    cfg["mintx"]["completeness_threshold"] = 0.5
    config.write_text(yaml.safe_dump(cfg))
    build = dataset.prepare(root, "screen", config)
    dataset.submit(build, until="quant", dry_run=True)
    for i in (1, 2):
        if i == 2:
            monkeypatch.setenv('FAKE_MINTX_NO_FULL', '1')
        dataset.worker(build, i)
    monkeypatch.setenv("FAKE_MINTX_LOW_BUSCO", "1")
    dataset.worker(build, 3)
    monkeypatch.delenv('FAKE_MINTX_NO_FULL')
    dataset.materialize(build)
    taxonomy = root / "resources/taxonomy/taxa.sqlite"
    taxonomy.parent.mkdir(parents=True)
    shutil.copy2(root / "input/taxa.sqlite", taxonomy)
    reference = root / "resources/orthodb/v12_3193"
    reference.parent.mkdir(parents=True)
    reference.symlink_to(frozen_reference, target_is_directory=True)
    env = command_environment({"python": os.sys.executable, "seqkit": shutil.which("seqkit"), "ODB-mapper": fake_odb})
    execute(root, build, "database", env, mapping=True)
    complete(build)
    db = load_complete(build)
    table = read_tsv(build / 'database/sample_processing.tsv')
    assert {r['em_iterations'] for r in table} == {'82'}
    assert {r['read_format'] for r in table} == {'SRA_Full', 'SRA_Lite'}
    assert all(r['read_source'] == 'NCBI' and r['input_records'] == '10000' for r in table)
    from sample_processing import write_summary
    write_summary(root / 'export.tsv', db)
    assert read_tsv(root / 'export.tsv') == table
    assert set(db["screened"]) == {"Gamma_plant_G1"}
    assert len(db["products"]) == 2
    check_taxonomy_filter_after_completeness(root, build / "database")
    from build_reports import progress, read_context, verify_progress
    report = progress(build, read_context(build))
    verify_progress(build, report)
    assert [row["verification"] for row in report["samples"]] == ["verified"] * 3
    screened = db["screened"]["Gamma_plant_G1"]["products"]
    for stage, field in [("reference", "cds"), ("busco", "full"), ("quant", "abundance")]:
        path = Path(screened[stage][field]["path"])
        moved = path.with_suffix(".missing")
        path.rename(moved)
        try:
            verify_progress(build, report)
            assert [r["species"] for r in report["samples"] if r["verification"] == "failed"] == ["Gamma_plant_G1"]
        finally:
            moved.rename(path)
    cfg["mintx"]["completeness_threshold"] = 0
    cfg["reuse_from"] = "auto"
    config.write_text(yaml.safe_dump(cfg))
    second = dataset.prepare(root, "reuse_screened", config)
    assert not dataset.submit(second, until="quant", dry_run=True)
    assert len(read_tsv(dataset.materialize(second) / "metadata.tsv")) == 3
    assert [r['read_format'] for r in read_tsv(second / 'qc/completeness.tsv')] == [
        'SRA_Full', 'SRA_Lite', 'SRA_Lite']

def check_taxonomy_filter_after_completeness(root, source):
    from angiosperms353 import database_panel
    from analysis_reports import write_qc_history
    from common import write_tsv, write_json
    from dataset_assets import record
    from taxonomy_screen_filter import filter_database

    rows, manifest = database_panel(source)
    evidence = root / "evidence"
    write_tsv(evidence / "summary.tsv", ["run", "status"], [
        dict(run=row["run"], status="discordant" if row["run"] == "A1" else "no_discordance") for row in rows])
    write_tsv(evidence / "excluded.tsv", ["accession", "reason"], [dict(accession="A1", reason="discordant")])
    screen = evidence / "screen.json"
    write_json(screen, dict(kind="angiosperms353_qc", schema_version=3, database_manifest=manifest,
                           settings=dict(restricted_loci=False, omit_same_species=False, min_loci=50,
                                         max_registered_support="0.1"),
                           summary=record(evidence / "summary.tsv"), exclusion_candidates=record(evidence / "excluded.tsv"),
                           samples={r["run"]: dict(taxid=str(r["taxid"]), cds=r["cds"]) for r in rows}))
    output = root / "filtered_database"
    filter_database(source, screen, output)
    filtered = load_complete(output)
    assert set(filtered["screened"]) == {"Gamma_plant_G1"}
    assert set(filtered["products"]) == {"Beta_sp-X_B1"}
    assert [r["run"] for r in read_tsv(output / "qc/gene_counts.tsv")] == ["B1"]
    assert "Database runs (n = 1)" in (output / "qc/gene_counts.svg").read_text()
    write_qc_history(root / "history.tsv", filtered, [dict(species="Beta_sp-X_B1", reason="")])
    history = {r["run"]: r for r in read_tsv(root / "history.tsv")}
    assert history["G1"]["reason"] == "below_completeness_threshold"
    assert history["A1"]["sequence_screen"] == "discordant"
    assert history["B1"]["sequence_screen"] == "no_discordance"
