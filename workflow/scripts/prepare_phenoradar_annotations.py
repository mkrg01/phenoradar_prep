#!/usr/bin/env python3
"""Freeze display names independently of model fitting and functional assignments."""
import argparse
import csv
from pathlib import Path
import re
import tempfile

from common import now, sha256, text_open, write_json, write_tsv
from prepare_kegg_reference import download_links

KINDS = {"ko": ("K", "ko"), "module": ("M", "md"), "pathway": ("map", "path")}


def odb_names(path, release):
    if not release or not release.strip():
        raise ValueError("supply the ODB-mapper reference release")
    seen = set()
    with text_open(path, "rt", newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        if not {"cluster_id", "description"} <= set(reader.fieldnames or ()):
            raise ValueError("expected ODB-mapper cluster_id and description")
        for row in reader:
            og, name = row["cluster_id"], row["description"]
            match = re.fullmatch(r"[0-9]+at([0-9]+)", og)
            if not match or name is None or None in row or og in seen:
                raise ValueError(f"invalid or duplicate ODB-mapper row {reader.line_num}: {og}")
            seen.add(og)
            yield dict(orthogroup=og, taxid=match[1], orthodb_release=release,
                       orthodb_name="" if name.strip() in {"-", r"\N"} else name)
    if not seen:
        raise ValueError("empty ODB-mapper descriptions")


def kegg_names(path, kind):
    prefix, namespace = KINDS[kind]
    seen = set()
    with text_open(path, "rt", encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            key, _, name = line.rstrip("\r\n").partition("\t")
            key = key.removeprefix(namespace + ":")
            if (not re.fullmatch(prefix + r"[0-9]{5}", key) or key in seen
                    or not name.strip() or "\t" in name):
                raise ValueError(f"invalid or duplicate KEGG {kind} row {number}: {key}")
            seen.add(key)
            yield {kind: key, "name": name}
    if not seen:
        raise ValueError(f"empty KEGG {kind} list")


def prepare(out, odb_descriptions=None, orthodb_release=None, kegg_lists=None,
            download_kegg_names=False):
    if not (odb_descriptions or kegg_lists or download_kegg_names):
        raise ValueError("provide ODB-mapper descriptions or KEGG lists")
    if bool(odb_descriptions) != bool(orthodb_release):
        raise ValueError("supply both --odb-descriptions and --orthodb-release")
    if download_kegg_names and kegg_lists:
        raise ValueError("choose one KEGG name source")
    out = Path(out)
    products = []
    if odb_descriptions:
        products.append("orthodb/orthogroups.tsv")
    if kegg_lists or download_kegg_names:
        products.extend(f"kegg/{kind}_names.tsv" for kind in KINDS)
    manifest = "name_provenance.json"
    for file in [*products, manifest]:
        if (out / file).exists():
            raise FileExistsError(out / file)
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out) as work:
        tmp = Path(work)
        sources = {}
        if odb_descriptions:
            sources["orthodb"] = {"sha256": sha256(odb_descriptions), "release": orthodb_release}
            write_tsv(tmp / products[0], ["orthogroup", "taxid", "orthodb_release", "orthodb_name"],
                      odb_names(odb_descriptions, orthodb_release))
        if kegg_lists or download_kegg_names:
            for kind in KINDS:
                if download_kegg_names:
                    path = tmp / f"{kind}.tsv"
                    source = download_links(f"https://rest.kegg.jp/list/{kind}", path)
                else:
                    path = Path(kegg_lists) / f"{kind}.tsv"
                    source = {"file": path.name}
                sources[kind] = dict(source, sha256=sha256(path))
                write_tsv(tmp / f"kegg/{kind}_names.tsv", [kind, "name"], kegg_names(path, kind))
        write_json(tmp / manifest, {"created_at": now(), "sources": sources,
                                    "sha256": {p: sha256(tmp / p) for p in products}})
        for file in [*products, manifest]:
            (out / file).parent.mkdir(parents=True, exist_ok=True)
            (tmp / file).rename(out / file)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="annotation directory")
    parser.add_argument("--odb-descriptions", type=Path, help="og_descriptions_tsv/<node>.tsv")
    parser.add_argument("--orthodb-release", help="release recorded by the mapper")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--kegg-lists", type=Path, help="folder of raw KEGG ko, module and pathway TSVs")
    group.add_argument("--download-kegg-names", action="store_true", help="use KEGG REST list")
    prepare(**vars(parser.parse_args()))
