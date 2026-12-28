import gzip
import json

import h5py
import numpy as np
import pytest

from common import read_tsv, sha256
import prepare_cell_type_cpm as cpm


def atlas(tmp_path, encoding="dense", layer=False, categorical=True):
    src = tmp_path / "atlas.h5ad"
    counts = np.array([[1, 3, 6], [2, 1, 7], [0, 1, 4], [0, 0, 0],
                       [50, 0, 0], [30, 1, 1]], dtype=np.float32)
    with h5py.File(src, "w") as f:
        var = f.create_group("var")
        var.attrs["_index"] = "gene"
        var["gene"] = ["001", "gene2", "background"]
        obs = f.create_group("obs")
        if categorical:
            label = obs.create_group("custom")
            label.attrs["encoding-type"] = "categorical"
            label["categories"] = ["B", " A ", "Empty", "UnKnOwn"]
            label["codes"] = [1, 1, 0, 2, 3, -1]
        else:
            obs["custom"] = [" A ", "A", "B", "Empty", "UnKnOwn", ""]
        path = "layers/counts" if layer else "X"
        if layer:
            f["X"] = np.log1p(counts)
        if encoding == "dense":
            f[path] = counts
        else:
            group = f.create_group(path)
            group.attrs["encoding-type"] = encoding
            group.attrs["shape"] = counts.shape
            axis = counts if encoding == "csr_matrix" else counts.T
            i, j = np.nonzero(axis)
            group["data"] = axis[i, j]
            group["indices"] = j
            group["indptr"] = np.r_[0, np.cumsum(np.count_nonzero(axis, axis=1))]
    mapping = tmp_path / "map.tsv.gz"
    with gzip.open(mapping, "wt") as f:
        f.write("gene_id\torthogroup\n001\tOG_A\n001\tOG_A\ngene2\tOG_A\n"
                "001\tOG_B\nabsent\tOG_absent\n")
    return src, mapping


@pytest.mark.parametrize("encoding", ["dense", "csr_matrix", "csc_matrix"])
@pytest.mark.parametrize("layer", [False, True])
def test_pool_counts_before_normalization(tmp_path, monkeypatch, encoding, layer):
    # Force batches to split both sparse rows and columns.
    monkeypatch.setattr(cpm, "BATCH_VALUES", 2)
    src, mapping = atlas(tmp_path, encoding, layer, categorical=not layer)
    out = tmp_path / "out"
    cpm.prepare(src, mapping, out, cell_type_col="custom", counts_layer="counts" if layer else None)
    rows = read_tsv(out / "cell_type_cpm.tsv")
    assert [(r["orthogroup"], r["cell_type"], float(r["cpm"])) for r in rows] == [
        ("OG_A", "A", 350000), ("OG_A", "B", 200000),
        ("OG_B", "A", 150000), ("OG_B", "B", 0),
    ]
    qc = read_tsv(out / "cell_type_summary.tsv")
    assert [(r["cell_type"], r["n_obs"], r["library_size"], r["mapped_counts"], r["included"])
            for r in qc] == [("A", "2", "20", "7", "1"), ("B", "1", "5", "1", "1"),
                             ("Empty", "1", "0", "0", "0")]
    info = json.loads((out / "cell_type_provenance.json").read_text())
    assert info["n_mapped_genes"] == 2 and info["n_gene_og_pairs"] == 3
    assert info["sources"]["h5ad"]["sha256"] == sha256(src)
    assert info["sources"]["gene_to_orthogroup"]["sha256"] == sha256(mapping)
    for name, digest in info["sha256"].items():
        assert sha256(out / name) == digest
    with pytest.raises(FileExistsError):
        cpm.prepare(src, mapping, out, cell_type_col="custom")


def test_explicit_selection_and_plain_mapping(tmp_path):
    src, _ = atlas(tmp_path)
    mapping = tmp_path / "genes.tsv"
    mapping.write_text("orthogroup\tgene_id\nOG\t001\n")
    out = tmp_path / "result"
    cpm.prepare(src, mapping, out, cell_type_col="custom", cell_types=["B", "UnKnOwn", "A"])
    rows = read_tsv(out / "cell_type_cpm.tsv")
    assert [(r["cell_type"], float(r["cpm"])) for r in rows] == [
        ("B", 0), ("UnKnOwn", 1000000), ("A", 150000),
    ]


@pytest.mark.parametrize("labels", [["Missing"], ["A", " A "], [""], ["Empty"]])
def test_invalid_selection_does_not_publish(tmp_path, labels):
    src, mapping = atlas(tmp_path)
    with pytest.raises(ValueError):
        cpm.prepare(src, mapping, tmp_path / "out", cell_type_col="custom", cell_types=labels)
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("value", [-1, 0.5, np.nan, np.inf])
def test_require_raw_counts_including_unmapped_genes(tmp_path, value):
    src, mapping = atlas(tmp_path)
    with h5py.File(src, "r+") as f:
        f["X"][0, 2] = value
    with pytest.raises(ValueError, match="raw counts"):
        cpm.prepare(src, mapping, tmp_path / "out", cell_type_col="custom")
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("broken", ["duplicate genes", "mapping", "shape", "index", "pointer", "codes"])
def test_reject_inconsistent_inputs(tmp_path, broken):
    src, mapping = atlas(tmp_path, "csr_matrix")
    with h5py.File(src, "r+") as f:
        if broken == "duplicate genes":
            f["var/gene"][1] = "001"
        elif broken == "mapping":
            with gzip.open(mapping, "wt") as dst:
                dst.write("gene_id\torthogroup\nabsent\tOG\n")
        elif broken == "shape":
            f["X"].attrs["shape"] = (3, 6)
        elif broken == "index":
            f["X/indices"][0] = -1
        elif broken == "pointer":
            f["X/indptr"][0] = 2
        else:
            f["obs/custom/codes"][2] = -2
    with pytest.raises(ValueError):
        cpm.prepare(src, mapping, tmp_path / "out", cell_type_col="custom")
    assert not (tmp_path / "out").exists()


def test_nullable_strings_and_missing_inputs(tmp_path):
    src, mapping = atlas(tmp_path)
    with h5py.File(src, "r+") as f:
        labels = f["obs"].create_group("cell_type")
        labels.attrs["encoding-type"] = "nullable-string-array"
        labels["values"] = ["A", "A", "B", "Empty", "unused", "unused"]
        labels["mask"] = [False, False, False, False, True, True]
    out = tmp_path / "result"
    with pytest.raises(ValueError, match="obs column"):
        cpm.prepare(src, mapping, out, cell_type_col="bad")
    with pytest.raises(ValueError, match="layers/counts"):
        cpm.prepare(src, mapping, out, counts_layer="counts")
    cpm.prepare(src, mapping, out)
    assert [r["cell_type"] for r in read_tsv(out / "cell_type_summary.tsv")] == ["A", "B", "Empty"]
