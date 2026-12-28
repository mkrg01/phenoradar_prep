#!/usr/bin/env python3
"""Record the resolved configuration, code checksums, and Python environment."""
import argparse
import json
import platform
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

from common import file_record, now, write_json


def record(config_json, selection, workflow_dir, output, container_image=None):
    root = Path(workflow_dir)
    packages = {}
    for name in ["pandas", "ete4", "matplotlib", "zstandard"]:
        try:
            packages[name] = version(name)
        except PackageNotFoundError:
            packages[name] = None
    code = sorted(p for p in root.rglob("*") if p.is_file() and
                  (p.suffix in {".py", ".sh", ".smk", ".yaml"} or p.name == "Snakefile"))
    image_manifest = Path("/opt/phenoradar/container.json")
    image = json.loads(image_manifest.read_text()) if image_manifest.is_file() else None
    config = json.loads(config_json)
    contract = {"version": 2, "sample_key": "species", "metadata": "metadata/species_metadata.tsv",
                "orthogroup_expression": "orthogroups/expression/tpm.tsv.zst",
                "normalization": "rescaled_over_mapped_targets",
                "alignments": "orthogroups/alignments/{orthogroup}.faa.zst",
                "sequence_weight": "tpm", "weight_source": "original_target_tpm"}
    write_json(output, {"created_at": now(), "config": config, "phenoradar_inputs": contract,
                        "container": image, "container_image": container_image,
                        "python": platform.python_version(), "packages": packages,
                        "selection": file_record(selection), "workflow_files": [file_record(p) for p in code]})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ["config-json", "selection", "workflow-dir", "output"]:
        parser.add_argument(f"--{flag}", required=True)
    parser.add_argument("--container-image", help="resolved workflow image for provenance")
    record(**vars(parser.parse_args()))
