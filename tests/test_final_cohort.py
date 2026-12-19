import json

import pytest

from common import write_tsv
from final_cohort import cohort_paths, record_products


def samples(path, names):
    rows = [dict(species=name, scientific_name=name, run=name, odb_species=name, taxid="3193")
            for name in names]
    write_tsv(path / "metadata/samples.tsv", list(rows[0]), rows)


def test_final_cohort_records_new_products_without_changing_other_records(tmp_path):
    source = tmp_path / "source"
    cohort = source / "filtered"
    samples(source, ["A", "B"])
    samples(cohort, ["B"])
    assert cohort_paths(cohort, source) == (str(cohort), str(source))
    samples(cohort, ["C"])
    with pytest.raises(ValueError, match="does not match original"):
        cohort_paths(cohort, source)
    samples(cohort, ["B"])
    marker = cohort / "manifest.json"
    marker.write_text(json.dumps({"report_type": "species_filter", "outputs": [
        {"path": "orthogroups/alignments/old.faa", "sha256": "old"},
        {"path": "metadata/samples.tsv", "sha256": "metadata"}], "sections": {}, "policies": {}}))
    alignment = cohort / "orthogroups/alignments/new.faa.gz"
    alignment.parent.mkdir(parents=True)
    alignment.write_bytes(b"new alignment")
    result = cohort / "final_cohort.json"
    record_products(cohort, source, ["alignments"], result)
    updated = json.loads(marker.read_text())
    assert {r["path"] for r in updated["outputs"]} == {
        "metadata/samples.tsv", "orthogroups/alignments/new.faa.gz"}
    assert json.loads(result.read_text())["products"] == ["alignments"]
