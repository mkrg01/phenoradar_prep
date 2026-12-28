"""Native MinTx indexes must match the frozen lineage and estimator."""
from pathlib import Path
import pytest

from busco_reference import prepare, settings
from dataset_assets import UncachedVerification
from test_datasets import dataset_project, fake_mintx


def test_prepare_and_check_pin(dataset_project):
    fake_mintx(dataset_project)
    config = {"lineage": "embryophyta_odb12"}
    settings(dataset_project, config)
    tool = {"executable": str(dataset_project / "mintx")}
    assert Path(config["cache_dir"]).is_absolute()
    with pytest.raises(UncachedVerification):
        prepare(config, tool, cached_only=True)
    index = prepare(config, tool)
    assert prepare(config, tool, expected=index, cached_only=True) == index
    assert index["markers"] == 2
    with pytest.raises(ValueError, match="snapshot"):
        prepare(config, tool, expected=dict(index, sha256="b"*64))
    with pytest.raises(ValueError, match="snapshot"):
        prepare(dict(config, source_sha256="b"*64), tool)


@pytest.mark.parametrize("overrides", [{"lineage": "../a"}, {"lineage": "line age"},
                                       {"source_sha256": "x"}, {"download": True}])
def test_bad_reference_spec(tmp_path, overrides):
    with pytest.raises(ValueError):
        settings(tmp_path, {"lineage": "embryophyta_odb12", **overrides})
