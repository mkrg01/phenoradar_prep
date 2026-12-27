import json
import pytest
from common import read_tsv, sha256
from prepare_phenoradar_annotations import prepare


def test_freeze_names(tmp_path):
    src = tmp_path / "3193.tsv"
    src.write_text("cluster_id\tdescription\n1at3193\tSame Name\n2at3193\tSame Name\n3at3193\t-\n4at3193\t\\N\n")
    for kind, key in [("ko", "ko:K00001"), ("module", "md:M00001"), ("pathway", "map00001")]:
        (tmp_path / (kind + ".tsv")).write_text(key + "\tName (A & B)\n")
    out = tmp_path / "annotations"
    prepare(out, src, "v12", tmp_path)
    ogs = list(read_tsv(out / "orthodb/orthogroups.tsv"))
    assert [row["orthodb_name"] for row in ogs] == ["Same Name", "Same Name", "", ""]
    assert ogs[0]["taxid"] == "3193"
    assert list(read_tsv(out / "kegg/module_names.tsv")) == [{"module": "M00001", "name": "Name (A & B)"}]
    info = json.loads((out / "name_provenance.json").read_text())
    for path, digest in info["sha256"].items():
        assert sha256(out / path) == digest
    with pytest.raises(FileExistsError):
        prepare(out, src, "v12")


def test_duplicate_id_does_not_publish(tmp_path):
    src = tmp_path / "3193.tsv"
    src.write_text("cluster_id\tdescription\n1at3193\tA\n1at3193\tB\n")
    with pytest.raises(ValueError, match="duplicate"):
        prepare(tmp_path / "out", src, "v12")
    assert not (tmp_path / "out/orthodb/orthogroups.tsv").exists()
