"""Protect Mercator result import and resumable annotation of saved representatives."""
import hashlib
import json
from pathlib import Path
import sys
import zipfile

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
import annotate_mapman as mapman
from common import read_tsv, write_tsv


@pytest.fixture
def representatives(tmp_path):
    reps = tmp_path / "representatives"
    (reps / "batches").mkdir(parents=True)
    fasta = reps / "batches/batch_00000.faa"
    fasta.write_text(">og1\nMAAAAA\n>og2\nMCCCCC\n>og4\nMDDDDD\n")
    (reps / "provenance.json").write_text(json.dumps({"odb_version": "v12.2"}))
    write_tsv(
        reps / "representatives.tsv", ["orthogroup", "selection_status", "batch", "sequence_sha256"],
        [
            {
                "orthogroup": og, "selection_status": "selected", "batch": "batch_00000",
                "sequence_sha256": hashlib.sha256(seq.encode()).hexdigest(),
            }
            for og, seq in [("og1", "MAAAAA"), ("og2", "MCCCCC"), ("og4", "MDDDDD")]
        ] + [{"orthogroup": "og3", "selection_status": "no_valid_representative"}],
    )
    return reps, fasta


@pytest.fixture
def mercator_files(tmp_path):
    tree = tmp_path / "tree.json"
    tree.write_text(json.dumps({"code": "0", "name": "Mercator v9.0", "children": [
        {"code": "3", "name": "metabolism", "children": [
            {"code": "3.1", "name": "process", "children": [
                {"code": "3.1.1", "name": "enzyme A"}, {"code": "3.1.2", "name": "enzyme B"},
            ]}, {"code": "3.2", "name": "other process"},
        ]}, {"code": "50", "name": "Uncharacterised context"},
    ]}))
    table = tmp_path / "table.zip"
    with zipfile.ZipFile(table, "w") as archive:
        archive.writestr("test_mercator_v9.0_table.tsv", "Sequence\tCategory code\tCategory name\n"
                         "og1\t3.1.1\tenzyme A\nog1\t3.1.2\tenzyme B\nog1\t3.2\tother process\n"
                         "og1\t3.1.1\tenzyme A\nog2\t99.2\tnot annotated\nog4\t50\tUncharacterised context\n")
    return tree, table


def check_bundle(out):
    rows = read_tsv(out / "og_mapman.tsv")
    assert [(r["orthogroup"], r["bin_id"], r["assignment_status"]) for r in rows] == [
        ("og1", "3.1.1", "assigned"), ("og1", "3.1.2", "assigned"), ("og1", "3.2", "assigned"),
        ("og2", "", "unassigned"), ("og3", "", "no_representative"), ("og4", "", "unassigned"),
    ]
    assert {r["bin_id"] for r in read_tsv(out / "bins.tsv")} == {"3", "3.1", "3.1.1", "3.1.2", "3.2"}
    provenance = json.loads((out / "provenance.json").read_text())
    assert provenance["schema_version"] == 2
    assert provenance["mercator_version"] == "v9.0"
    assert provenance["status_counts"] == {"assigned": 1, "unassigned": 2, "no_representative": 1}
    assert provenance["assigned_memberships"] == 3
    for item in provenance["results"]:
        assert hashlib.sha256((out / item["path"]).read_bytes()).hexdigest() == item["sha256"]
    assert not (out / "cookies.txt").exists()
    return provenance


def test_import_saved_representatives(tmp_path, representatives, mercator_files):
    reps, fasta = representatives
    tree, table = mercator_files
    out = tmp_path / "result"
    mapman.import_results(reps, out, table, tree, fasta)
    assert check_bundle(out)["submission"]["mode"] == "import"
    wrong = tmp_path / "wrong.faa"
    wrong.write_text(fasta.read_text().replace("MAAAAA", "MATAAA"))
    with pytest.raises(ValueError, match="submitted FASTA differs"):
        mapman.import_results(reps, tmp_path / "incorrect", table, tree, wrong)


def test_resume_mercator_job(tmp_path, representatives, mercator_files, monkeypatch):
    reps, _ = representatives
    tree, table = mercator_files
    out = tmp_path / "result"
    calls = []
    job = {}

    def fake_curl(stage, url, *options, session=False, submit=False, destination=None):
        calls.append(url)
        if url.endswith("api/config"):
            return {"version": "v9.0"}
        if url.endswith("mercatorTree.json"):
            (stage / destination).write_bytes(tree.read_bytes())
            return None
        if submit:
            assert options == ("--form", "IS_DNA=0", "--form", "SEQUENCE=@queries.faa;type=text/plain",
                               "--form", "Name=" + json.loads((stage / "request.json").read_text())["name"],
                               "--form", "Email=")
            assert session
            job["job_info"] = {"name": options[5].removeprefix("Name="), "job_name": "TEST",
                               "sequence": "3", "sequence_type": "Protein", "job_status": "VALIDATING"}
            return job
        if url.endswith("api/jobs"):
            if job and job["job_info"]["job_status"] == "VALIDATING":
                raise OSError("connection interrupted")
            return {"jobs": [job] if job else []}
        assert url == "https://www.plabipd.de/test.zip"
        (stage / destination).write_bytes(table.read_bytes())
        return None

    monkeypatch.setattr(mapman, "_curl", fake_curl)
    monkeypatch.setattr(mapman.time, "sleep", lambda _: None)
    with pytest.raises(OSError, match="interrupted"):
        mapman.annotate(reps, out)
    assert not out.exists()
    job["job_info"]["job_status"] = "FINISHED"
    job["results"] = {"download_table": "https://www.plabipd.de/test.zip"}
    mapman.annotate(reps, out)
    assert check_bundle(out)["submission"]["job_id"] == "TEST"
    assert calls.count(mapman.SERVICE + "api/config") == 1
    assert not (tmp_path / ".result.mercator").exists()
