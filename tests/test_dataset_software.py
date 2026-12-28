"""The native executable lock and the user-facing configuration."""
import pytest

from dataset_software import resolve, validate
from test_datasets import dataset_project, fake_mintx


@pytest.mark.parametrize("setting", [
    {"reads": "file"}, {"version": "0.7.8"}, {"executable": "relative/path"},
    {"sra_roots": "dir"}, {"sra_roots": ["relative"]}, {"max_reads": 0},
    {"max_reads": False}, {"max_reads": 1.5}, {"completeness_threshold": 1.1},
    {"completeness_threshold": -0.01}, {"completeness_threshold": True}, {"threads": 8},
])
def test_invalid_config(setting):
    with pytest.raises(ValueError):
        validate({"version": "0.7.9", **setting})


def test_resolve_installed_tools(dataset_project):
    fake_mintx(dataset_project)
    config = {"version": "0.7.9", "executable": str(dataset_project / "mintx")}
    resolved, records, lock = resolve(config)
    assert lock["engine"] == "mintx" and lock["files"] == records
    assert len(records) == 2 and all(x["sha256"] for x in records)
    assert resolved["reads"] == "auto" and resolved["completeness_threshold"] == 0.5
    (dataset_project / "mintx").write_text("#!/bin/sh\necho mintx 0.8.0\n")
    with pytest.raises(ValueError, match="expected"):
        resolve(config)


def test_missing_command():
    with pytest.raises(ValueError, match="missing"):
        resolve({"version": "0.7.9", "executable": "no-mintx-here"})
