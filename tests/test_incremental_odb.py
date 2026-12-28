"""Cached ODB products map only missing species and survive dataset removal/readdition."""
import gzip
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from common import file_record, read_tsv, write_json, write_tsv
from incremental_odb import plan
from mapping_tables import collect, load_tables, read_species
from translate_cds import translate

ROOT = Path(__file__).resolve().parents[1]


def snapshot(root, proteins, species, compressed=False):
    root.mkdir(parents=True)
    annotation = root / ("annotations.tsv.gz" if compressed else "annotations.tsv")
    opener = gzip.open if compressed else open
    with opener(annotation, "wt") as handle:
        handle.write("#query\tODB_OG\n" + "".join(f"{s}_g1\tOG1\n{s}_g2\tOG2\n" for s in species))
    write_json(root / "snapshot.json", {"schema_version": 1, "version": "v12", "node": 3193,
        "proteins": [{"species": s, "odb_species": s.replace("-", "_"),
                      **file_record(proteins / (s.replace("-", "_") + "_protein.fa"))} for s in species],
        "annotations": dict(file_record(annotation), path=annotation.name)})


def test_plan_and_merge_do_not_leak_other_species_from_cache(tmp_path):
    proteins = tmp_path / "proteins"
    proteins.mkdir()
    names = ["Alpha_plant", "Beta_plant", "Removed_plant"]
    for s in names: (proteins / f"{s}_protein.fa").write_text(f">{s}_g1\nMK\n>{s}_g2\nMP\n")
    old = tmp_path / "cache/v12_3193/completed"
    snapshot(old, proteins, names)
    samples = tmp_path / "samples.tsv"
    rows = [{"species": s, "odb_species": s} for s in names[:2]]
    write_tsv(samples, list(rows[0]), rows)
    out = tmp_path / "plan"
    result = plan(samples, proteins, out, tmp_path / "cache")
    assert result["mapped_species"] == []
    collect(samples, out / 'chunks.json', tmp_path / 'chunks', proteins, tmp_path / 'mapping',
            tmp_path / 'cache', source_plan=out / 'plan.json')
    data = load_tables(tmp_path / 'mapping/snapshot.json')
    assert set(data['tables']) == set(names[:2])
    assert data['qc']['excluded_annotation_rows'] == 2
    assert not list(tmp_path.rglob('*.sqlite'))


@pytest.mark.parametrize("compressed_snapshot", [False, True], ids=["plain", "gzip"])
def test_mixed_mapping_and_cross_run_reuse(tiny_inputs, fake_odb, frozen_reference,
                                          command_environment, workflow_project, seed_taxonomy,
                                          compressed_snapshot):
    snakemake = os.environ.get("SNAKEMAKE_BIN") or shutil.which("snakemake")
    seqkit = os.environ.get("SEQKIT_BIN") or shutil.which("seqkit")
    if not snakemake or not seqkit: pytest.skip("Snakemake and seqkit required")
    root = workflow_project
    # Legacy sample keys identify one run, as in the standalone workflow test.
    metadata = read_tsv(tiny_inputs["metadata"])
    write_tsv(tiny_inputs["metadata"], list(metadata[0]), [row for row in metadata if row["run"] != "A2"])
    seed_taxonomy(tiny_inputs["taxonomy_db"])
    original_proteins = root / "original_proteins"
    original_proteins.mkdir()
    translate(str(Path(tiny_inputs["cds_dir"]) / "Alpha_plant_longestCDS.fa.gz"),
              original_proteins / "Alpha_plant_protein.fa", original_proteins / "Alpha_plant.json", seqkit=seqkit)
    old = root / "resources/odb_cache/v12_3193/completed"
    snapshot(old, original_proteins, ["Alpha_plant"], compressed=compressed_snapshot)
    reference = root / "resources/orthodb/v12_3193"
    reference.parent.mkdir(parents=True)
    reference.symlink_to(frozen_reference, target_is_directory=True)
    events = root / "events.txt"
    env = command_environment({"python": sys.executable, "seqkit": seqkit, "ODB-mapper": fake_odb})
    env["FAKE_ODB_LOG"] = str(events)
    config = {"run_name": "first", "odb": {"incremental": True, "chunk_size": 1}}
    override = root / "override.yaml"
    def execute():
        override.write_text(yaml.safe_dump(config))
        cmd = [snakemake, "--snakefile", str(ROOT / "workflow/Snakefile"), "--configfile", str(override),
               "--cores", "2", "--resources", "mem_mb=16000", "--set-threads", "odb_map=1",
               "--set-resources", "odb_map:mem_mb=3000"]
        result = subprocess.run(cmd, cwd=root, env=env, capture_output=True, text=True, timeout=120)
        logs = "\n".join(str(p) + ": " + p.read_text()[-3000:] for p in (root / "logs").rglob("*.log"))
        assert result.returncode == 0, result.stdout + result.stderr + logs
        return root / "results" / config["run_name"]
    first = execute()
    assert len(events.read_text().splitlines()) == 1
    assert json.loads((first / "orthogroups/mapping/snapshot.json").read_text())["qc"]["mode"] == "mixed"
    assert len(list((root / "resources/odb_cache/v12_3193").glob("*/snapshot.json"))) == 2
    config["run_name"] = "same_species_new_run"
    second = execute()
    assert all(json.loads(p.read_text())["reused"] for p in (second / "proteins").glob("*_protein.json"))
    assert len(events.read_text().splitlines()) == 1
    assert json.loads((second / "orthogroups/mapping/snapshot.json").read_text())["qc"]["mode"] == "existing"
    metadata = root / "input/metadata.tsv"
    all_rows = read_tsv(metadata)
    write_tsv(metadata, list(all_rows[0]), [r for r in all_rows if r["scientific_name"] == "Beta sp-X"])
    config["run_name"] = "removed_alpha"
    removed = execute()
    assert {r["species"] for r in read_tsv(removed / "orthogroups/expression/tpm.tsv.zst")} == {"Beta_sp-X"}
    assert not (removed / "proteins/Alpha_plant_protein.fa").exists()
    assert len(events.read_text().splitlines()) == 1
    write_tsv(metadata, list(all_rows[0]), all_rows)
    config["run_name"] = "restored"
    execute()
    assert len(events.read_text().splitlines()) == 1
