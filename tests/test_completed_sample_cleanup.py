"""Worker scratch is disposable. Registered products and private reads are not."""
from pathlib import Path
import pytest
import yaml

from dataset import load, worker, workspace, prepare, submit, item_products, cleanup_mintx
from test_datasets import dataset_project, new_dataset


@pytest.mark.parametrize("keep", [True, False])
def test_retention(dataset_project, keep):
    config = dataset_project / "config/build.yaml"
    cfg = yaml.safe_load(config.read_text())
    cfg["storage"]["keep_intermediates"] = keep
    config.write_text(yaml.safe_dump(cfg))
    build = new_dataset(dataset_project)
    submit(build, until="quant", dry_run=True)
    worker(build, 1)
    data = load(build)
    item = data["items"][0]
    work = workspace(build, data, item)
    assert (work / "scratch").exists() == keep
    assert all(item_products(data, item)[k] for k in ("reference","quant","busco"))
    cleanup_mintx(build, data, item, "sample", {}, discard_reads=True)
    assert not (work / "scratch").exists()
    assert (work / "products/cds.fa.gz").is_file()


def test_linked_scratch_rejected(dataset_project):
    build = new_dataset(dataset_project)
    submit(build, until="quant", dry_run=True)
    data = load(build)
    item = data["items"][0]
    work = workspace(build, data, item)
    (work / "scratch").symlink_to(dataset_project / "input")
    with pytest.raises(ValueError, match="unsafe"):
        cleanup_mintx(build, data, item, "sample", {})
    assert (dataset_project / "input/metadata.tsv").is_file()
