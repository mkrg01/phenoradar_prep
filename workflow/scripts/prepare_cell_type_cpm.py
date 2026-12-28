#!/usr/bin/env python3
"""Pool raw H5AD counts by cell type and export OG CPM for PhenoRadar."""

import argparse
import csv
from pathlib import Path
import sys
import tempfile

try:
    import h5py
    import numpy as np
except ImportError as exc:
    if __name__ == "__main__":
        sys.exit(f"Cell-type preparation requires h5py and numpy ({exc}).")
    raise

from common import now, sha256, text_open, write_json, write_tsv


# Bound dense slices and the temporary indices for sparse entries independently
# of atlas size. Only the cell type by gene totals persist between batches.
BATCH_VALUES = 1_000_000


def _column(node):
    """Decode an obs column or the var index, including AnnData missing labels."""
    if isinstance(node, h5py.Dataset) and node.ndim == 1:
        if h5py.check_string_dtype(node.dtype):
            return node.asstr()[:]
        if node.dtype.kind in "iuf":
            x = node[:]
            return np.where(np.isfinite(x), x.astype(str), "")
    elif node.attrs.get("encoding-type") == "categorical":
        categories = _column(node["categories"])
        codes = node["codes"][:]
        if (codes.ndim != 1 or codes.dtype.kind not in "iu" or
                np.any(codes < -1) or np.any(codes >= len(categories))):
            raise ValueError(f"invalid category codes in {node.name}")
        return np.append(categories, "")[codes]
    elif node.attrs.get("encoding-type") in {"nullable-string-array", "nullable-integer"}:
        values = _column(node["values"])
        values[node["mask"][:]] = ""
        return values
    raise ValueError(f"unsupported H5AD column {node.name}")


def _groups(column, cell_types):
    observed = [s.strip() for s in _column(column)]
    available = dict.fromkeys(observed)
    if cell_types is None:
        labels = [s for s in available if s and s.casefold() != "unknown"]
    else:
        labels = [s.strip() for s in cell_types]
        if "" in labels or len(set(labels)) != len(labels):
            raise ValueError("selected cell types must be distinct and nonempty")
        missing = [s for s in labels if s not in available]
        if missing:
            raise ValueError(f"cell types absent from the atlas: {', '.join(missing)}")
    if not labels:
        raise ValueError("no selected cell types")
    lookup = {label: i for i, label in enumerate(labels)}
    codes = np.fromiter((lookup.get(s, -1) for s in observed), dtype=np.intp)
    return labels, codes


def _mapping(path, genes):
    index = {gene: i for i, gene in enumerate(genes)}
    if len(index) != len(genes) or any(not g.strip() for g in index):
        raise ValueError("atlas var index must contain unique, nonempty gene IDs")
    groups = {}
    with text_open(path, "rt", newline="", encoding="utf-8-sig") as src:
        reader = csv.DictReader(src, delimiter="\t")
        fields = reader.fieldnames or []
        if any(fields.count(k) != 1 for k in ("gene_id", "orthogroup")):
            raise ValueError("mapping requires gene_id and orthogroup columns")
        for row in reader:
            gene, og = row["gene_id"], row["orthogroup"]
            if gene is None or og is None or None in row:
                raise ValueError(f"malformed mapping row {reader.line_num}")
            if gene in index and og.strip():
                groups.setdefault(og.strip(), set()).add(index[gene])
    if not groups:
        raise ValueError("no mapped genes match the atlas var index")
    return {og: sorted(groups[og]) for og in sorted(groups)}


def _counts(values):
    if (values.dtype.kind not in "iuf" or np.any(values < 0) or
            (values.dtype.kind == "f" and
             (not np.isfinite(values).all() or np.any(values != np.floor(values))))):
        raise ValueError("expected finite, nonnegative raw counts (integers)")
    return values


def _pool(matrix, codes, n_types, n_genes):
    shape = (len(codes), n_genes)
    totals = np.zeros((n_types, n_genes), dtype=np.float64)
    if isinstance(matrix, h5py.Dataset):
        if matrix.shape != shape:
            raise ValueError("count matrix shape does not match obs and var")
        step = max(1, BATCH_VALUES // n_genes)
        for start in range(0, len(codes), step):
            batch = _counts(matrix[start:start + step])
            group = codes[start:start + step]
            for i in np.unique(group[group >= 0]):
                totals[i] += batch[group == i].sum(axis=0, dtype=np.float64)
        return totals

    kind = matrix.attrs.get("encoding-type")
    if kind not in ("csr_matrix", "csc_matrix"):
        raise ValueError("expected a dense, CSR or CSC count matrix")
    if tuple(matrix.attrs["shape"]) != shape:
        raise ValueError("count matrix shape does not match obs and var")
    data, indices, ptr = matrix["data"], matrix["indices"], matrix["indptr"][:]
    csr = kind == "csr_matrix"
    major, minor = shape if csr else shape[::-1]
    if (data.ndim != 1 or data.shape != indices.shape or indices.dtype.kind not in "iu"
            or ptr.shape != (major + 1,) or ptr.dtype.kind not in "iu"
            or ptr[0] != 0 or ptr[-1] != len(data) or np.any(ptr[1:] < ptr[:-1])):
        raise ValueError("invalid sparse count matrix indices or indptr")
    for start in range(0, len(data), BATCH_VALUES):
        values = _counts(data[start:start + BATCH_VALUES])
        j = indices[start:start + len(values)]
        if np.any(j < 0) or np.any(j >= minor):
            raise ValueError("sparse count matrix index out of bounds")
        # A block may start inside a row (CSR) or column (CSC).
        i = np.searchsorted(ptr[1:], np.arange(start, start + len(values)), side="right")
        rows, cols = (i, j) if csr else (j, i)
        group = codes[rows]
        keep = group >= 0
        np.add.at(totals, (group[keep], cols[keep]), values[keep])
    return totals


def _cpm_rows(groups, labels, totals, sizes):
    valid = np.flatnonzero(sizes > 0)
    for og, indices in groups.items():
        counts = totals[:, indices].sum(axis=1)
        for i in valid:
            yield dict(orthogroup=og, cell_type=labels[i], cpm=counts[i] / sizes[i] * 1e6)


def prepare(h5ad, gene_to_orthogroup, out, *, cell_type_col="cell_type",
            counts_layer=None, cell_types=None):
    h5ad, mapping, out = map(Path, (h5ad, gene_to_orthogroup, out))
    if out.exists() or out.is_symlink():
        raise FileExistsError(f"choose a new output directory: {out}")
    matrix = "X" if counts_layer is None else f"layers/{counts_layer}"
    with h5py.File(h5ad, "r") as atlas:
        obs, var = atlas["obs"], atlas["var"]
        if cell_type_col not in obs:
            raise ValueError(f"missing obs column {cell_type_col!r}")
        if matrix not in atlas:
            raise ValueError(f"missing count matrix {matrix!r}")
        labels, codes = _groups(obs[cell_type_col], cell_types)
        genes = _column(var[var.attrs["_index"]])
        groups = _mapping(mapping, genes)
        totals = _pool(atlas[matrix], codes, len(labels), len(genes))

    # Library sizes deliberately include genes outside the mapping. Count each
    # gene once for mapping coverage even when several OGs reference it.
    sizes = totals.sum(axis=1)
    assigned = sorted({i for indices in groups.values() for i in indices})
    mapped = totals[:, assigned].sum(axis=1)
    if not np.isfinite(sizes).all() or not np.any(mapped > 0):
        raise ValueError("no usable mapped counts or nonfinite library size")
    n_obs = np.bincount(codes[codes >= 0], minlength=len(labels))
    summary = []
    for i, label in enumerate(labels):
        if sizes[i] == 0:
            print(f"Skipping {label!r}: zero library size", file=sys.stderr)
        summary.append(dict(cell_type=label, n_obs=n_obs[i], library_size=int(sizes[i]),
                            mapped_counts=int(mapped[i]), included=int(sizes[i] > 0)))

    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as work:
        tmp = Path(work) / "result"
        tmp.mkdir()
        cpm, qc = tmp / "cell_type_cpm.tsv", tmp / "cell_type_summary.tsv"
        write_tsv(cpm, ["orthogroup", "cell_type", "cpm"], _cpm_rows(groups, labels, totals, sizes))
        write_tsv(qc, list(summary[0]), summary)
        write_json(tmp / "cell_type_provenance.json", {
            "created_at": now(),
            "sources": {role: {"file": path.name, "sha256": sha256(path)}
                        for role, path in [("h5ad", h5ad), ("gene_to_orthogroup", mapping)]},
            "cell_type_col": cell_type_col, "matrix": matrix, "cell_types": labels,
            "n_obs": len(codes), "n_vars": len(genes), "n_mapped_genes": len(assigned),
            "n_orthogroups": len(groups), "n_gene_og_pairs": sum(map(len, groups.values())),
            "sha256": {f.name: sha256(f) for f in (cpm, qc)},
        })
        tmp.rename(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5ad", required=True, type=Path, help="count atlas")
    parser.add_argument("--gene-to-orthogroup", required=True, type=Path,
                        help="TSV or TSV.gz with gene_id and orthogroup")
    parser.add_argument("--cell-type-col", default="cell_type", help="obs column (default: cell_type)")
    parser.add_argument("--counts-layer", help="raw count layer name (default: use X)")
    parser.add_argument("--cell-type", action="append", dest="cell_types",
                        help="repeat to select labels in order (default: omit blank and unknown)")
    parser.add_argument("--out", required=True, type=Path, help="new output directory")
    args = parser.parse_args()
    try:
        prepare(**vars(args))
    except (KeyError, ValueError, OSError) as exc:
        parser.error(str(exc))
    print(args.out / "cell_type_cpm.tsv")
