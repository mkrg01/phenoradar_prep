"""Read-only integrity checks for native analysis outputs and filtered subsets."""
import csv
import gzip
import json
import math
import sys
from pathlib import Path

from common import existing_product, read_tsv, sha256, species_from_gene_id
from dataset_assets import digest, record, stat_identity
from filter_species import fasta_records, manifest, safe_name, table, validate_exclusions
from phenoradar_metadata import read_base, with_pairs
from sample_identity import expression_run, sample_run_map
from layout import (ORTHOGROUP_MAPPING, ORTHOGROUP_EXPRESSION, ORTHOGROUP_ALIGNMENTS,
                    PHYLOGENY_BRANCHES, REPRESENTATIVES, SEQUENCE_EXPRESSION, CONSUMER_METADATA, BASE_METADATA)
from verification_cache import active_cache


# Include transitive row-validation helpers and the Python parser/runtime.
_EXPRESSION_VALIDATOR_SHA = digest({name: sha256(Path(__file__).with_name(name)) for name in
    ('analysis_validation.py', 'filter_species.py', 'sample_identity.py', 'common.py')})


def discover(source, exclusions=()):
    """Freeze existing files as absolute inputs, without requesting producers."""
    exclusions = validate_exclusions(list(exclusions))
    original = Path(source).resolve()
    _, original_samples, original_species, _ = manifest(original / "metadata/samples.tsv")
    if set(exclusions) - set(original_species):
        raise ValueError("exclude_species contains species outside the original samples")
    source, filtered = original, None
    files = {original / "metadata/samples.tsv"}
    if exclusions:
        source = original / "filtered"
        marker = source / "manifest.json"
        if not marker.is_file():
            raise ValueError("run filter_species with the current exclude_species before verification")
        filtered = json.loads(marker.read_text())
        retained = set(original_species) - set(exclusions)
        retained_runs = {r["run"] for r in original_samples if r["species"] in retained}
        if (filtered.get("report_type") != "species_filter" or filtered.get("source") != str(original)
                or filtered.get("exclude_species") != exclusions
                or set(filtered.get("retained_species", [])) != retained
                or set(filtered.get("retained_runs", [])) != retained_runs or not retained):
            raise ValueError("filtered snapshot does not match the current source/exclude_species; rerun filter_species")
        files.add(marker)
    for name in ["metadata/samples.tsv", "metadata/species_metadata.tsv"]:
        path = source / name
        if not path.is_file():
            raise ValueError(f"missing required workflow output: {path}")
        files.add(path)

    sections, artifacts, hashes, trees, contrasts = {}, {}, {}, {}, []

    def include(relative):
        path = existing_product(source / relative)
        if path.is_file():
            files.add(path)
            artifacts[relative] = path

    def folder(relative, recursive=False):
        root = source / relative
        for path in sorted(root.rglob("*") if recursive else root.glob("*")):
            if path.is_file() and not any(p.startswith(".") for p in path.relative_to(root).parts):
                include(str(path.relative_to(source)))

    def branch(name, required):
        present = [p for p in required if existing_product(source / p).is_file()]
        status = "ready" if len(present) == len(required) else "incomplete" if present else "absent"
        sections[name] = status
        files.update(existing_product(source / p) for p in present)
        return status == "ready"

    folder("metadata", recursive=True)
    include("run.json")
    if branch("sequence_expression", [SEQUENCE_EXPRESSION]):
        include(SEQUENCE_EXPRESSION)
    if branch("orthogroups", [f"{ORTHOGROUP_EXPRESSION}/tpm.tsv", f"{ORTHOGROUP_EXPRESSION}/mapping_qc.tsv"]):
        folder(ORTHOGROUP_EXPRESSION)
        for name in ('tpm', 'mapping_qc'):
            include(f'{ORTHOGROUP_EXPRESSION}/{name}.tsv')
    if branch("mapping", [f"{ORTHOGROUP_MAPPING}/{name}" for name in
                          ["snapshot.json"]]):
        folder(ORTHOGROUP_MAPPING, recursive=True)
    og_kegg = any((source / "kegg" / name).is_file() for name in
                  ["orthogroups.tsv", "og_kos.tsv", "annotation_provenance.json"])
    if branch("kegg", ["kegg/ko_tpm_sum.tsv", "kegg/mapping_qc.tsv", "kegg/ko_support.tsv"]):
        for name in ["ko_tpm_sum.tsv", "ko_tpm_sum_wide.tsv", "ko_support.tsv", "mapping_qc.tsv",
                     "orthogroups.tsv", "og_kos.tsv",
                     "annotation_provenance.json", "provenance.json", "source_provenance.json",
                     "filter_qc.json"]:
            include("kegg/" + name)
        if og_kegg:
            from og_kegg import load_og_annotations
            load_og_annotations(source / "kegg")
            for name in ["representatives.tsv", "provenance.json"]:
                include("kegg/representatives/" + name)
        else:
            for name in ["genes.tsv", "gene_kos.tsv"]:
                include("kegg/" + name)
    for group in ["module", "pathway"]:
        relative = f"kegg/ko_{group}s.tsv"
        if branch(f"kegg_{group}s", [relative, "kegg/reference_qc.json"]):
            include(relative)
            include("kegg/reference_qc.json")
            record = json.loads((source / "kegg/reference_qc.json").read_text())
            maps = {Path(r["path"]).name: r["sha256"] for r in record.get("results", [])}
            if Path(relative).name not in maps:
                raise ValueError("KO membership is not recorded in KEGG reference completion: " + relative)
            hashes[str(source / relative)] = maps[Path(relative).name]

    completion = f"{ORTHOGROUP_ALIGNMENTS}/filter_qc.json" if filtered else f"{ORTHOGROUP_ALIGNMENTS}/provenance.json"
    if branch("alignments", [completion]):
        report = json.loads((source / completion).read_text())
        seen = set()
        for record in report["alignments"]:
            og = safe_name(record["orthogroup"])
            if og in seen:
                raise ValueError("duplicate OG in alignment completion record: " + og)
            seen.add(og)
            if filtered and record["after"] == 0:
                continue
            relative = f"{ORTHOGROUP_ALIGNMENTS}/{og}.faa"
            path = existing_product(source / relative)
            if not path.is_file():
                raise ValueError("completed alignment is missing: " + str(path))
            include(relative)
            if not filtered:
                hashes[str(path)] = record["alignment"]["sha256"]
        for path in (source / ORTHOGROUP_ALIGNMENTS).glob("*"):
            if not path.name.endswith(('.faa', '.faa.gz', '.faa.zst')):
                include(str(path.relative_to(source)))
    elif any(p.name.endswith(('.faa', '.faa.gz', '.faa.zst')) for p in (source / ORTHOGROUP_ALIGNMENTS).glob('*.faa*')):
        sections["alignments"] = "incomplete"

    # Species/run identity comes from the selected manifest, never stale files.
    _, samples, _, _ = manifest(source / "metadata/samples.tsv")
    for name in sorted({r["odb_species"] for r in samples}):
        protein = str(existing_product(source / f"proteins/{name}_protein.fa").relative_to(source))
        report = f"proteins/{name}_protein.json"
        if branch(f"proteins/{name}", [protein] if filtered else [protein, report]):
            include(protein)
            include(report)
            if not filtered:
                hashes[str(source / protein)] = json.loads((source / report).read_text())["protein"]["sha256"]
        relative = f"kegg/species/{name}"
        if not og_kegg and branch(relative, [f"{relative}/{n}" for n in ["genes.tsv", "gene_kos.tsv", "detail.tsv", "provenance.json"]]):
            folder(relative)

    for relative in [*PHYLOGENY_BRANCHES.values(), REPRESENTATIVES]:
        if filtered and branch(relative, [f"{relative}/pruning.json"]):
            folder(relative, recursive=True)
            tree = source / relative / "species_tree.pruned.nwk"
            if tree.is_file():
                trees[str(tree)] = False
            dated = source / relative / "dating/species_tree.dated.pruned.nwk"
            if dated.is_file():
                trees[str(dated)] = False
        else:
            for name, marker in [("species_tree.nwk", "species_tree.json"),
                                 ("gene_trees.nwk", "gene_trees.json")]:
                if branch(f"{relative}/{name}", [f"{relative}/{name}", f"{relative}/{marker}"]):
                    include(f"{relative}/{name}")
                    include(f"{relative}/{marker}")
                    include(f"{relative}/species_coverage.tsv")
                    if name == "species_tree.nwk":
                        trees[str(source / relative / name)] = relative != PHYLOGENY_BRANCHES["all"]
                    else:
                        record = json.loads((source / relative / marker).read_text())
                        for locus in record.get("retained", []):
                            og = safe_name(locus["marker"])
                            for directory in ["markers", "alignments", "alignments/raw", "gene_trees"]:
                                for suffix in [".faa", ".nwk", ".json", ".columns.tsv"]:
                                    include(f"{relative}/{directory}/{og}{suffix}")
            folder(f"{relative}/before_taxonomy", recursive=True)
            rooting_marker = ("anchor.json" if (source / relative / "rooting/anchor.json").is_file()
                              else "outgroup.json")
            for directory, marker in [("selection", "selection.json"), ("plan", "provenance.json"),
                                      ("rooting", rooting_marker), ("angiocal", "provenance.json"),
                                      ("timetree", "provenance.json"),
                                      ("dating", "provenance.json"), ("taxonomy_check", "summary.json")]:
                required = [f"{relative}/{directory}/{marker}"]
                if directory == "dating":
                    required.append(f"{relative}/dating/species_tree.dated.nwk")
                if branch(f"{relative}/{directory}", required):
                    folder(f"{relative}/{directory}", recursive=directory == "taxonomy_check")
                    if directory == "dating":
                        trees[str(source / relative / "dating/species_tree.dated.nwk")] = relative != PHYLOGENY_BRANCHES["all"]
            # Completed sequence/alignment steps are useful even before tree inference.
            if (source / relative / "plan/provenance.json").is_file():
                for directory, field, plan, suffix in [
                    ("species", "species", "species", ".faa"),
                    ("alignments/raw", "marker", "markers", ".faa"),
                    ("alignments", "marker", "markers", ".faa"),
                    ("gene_trees", "marker", "markers", ".nwk"),
                ]:
                    plan_path = source / relative / "plan" / f"{plan}.tsv"
                    if not plan_path.is_file():
                        continue
                    for row in read_tsv(plan_path):
                        stem = f"{relative}/{directory}/{safe_name(row[field])}"
                        if all((source / (stem + ext)).is_file() for ext in [suffix, ".json"]):
                            for ext in [suffix, ".json", ".columns.tsv"]:
                                include(stem + ext)
                if (source / relative / "markers/.snakemake_timestamp").is_file():
                    files.add(source / relative / "markers/.snakemake_timestamp")
                    plan_path = source / relative / "plan/markers.tsv"
                    if plan_path.is_file():
                        for row in read_tsv(plan_path):
                            include(f"{relative}/markers/{safe_name(row['marker'])}.faa")
        contrast = f"{relative}/contrast"
        if branch(contrast, [f"{contrast}/species_metadata.tsv", f"{contrast}/summary.json"]):
            folder(contrast)
            contrasts.append(source / contrast / "species_metadata.tsv")

    for directory in ["", "orthogroups", ORTHOGROUP_MAPPING]:
        for suffix in [".tsv", ".tsv.gz"]:
            include(str(Path(directory) / ("orthogroup_annotations" + suffix)))
    return dict(source=str(source), files=sorted(str(p) for p in files), artifacts=artifacts,
                sections=sections, filtered=filtered, contrasts=contrasts, hashes=hashes, trees=trees,
                original_runs={r["run"]: r["species"] for r in original_samples if r["species"] not in exclusions})


def validate_expression(path, runs, feature, value, *, collect_features=True):
    """Cache successful row checks by verified content and the complete contract."""
    cache = active_cache()
    if cache is None or cache.connection is None:
        return _validate_expression(path, runs, feature, value, collect_features=collect_features)
    path = Path(path)
    source = record(path)
    context = digest(dict(validator=_EXPRESSION_VALIDATOR_SHA, python=list(sys.version_info),
                          runs=sorted(runs.items()), feature=feature, value=value,
                          collect_features=collect_features, encoding=path.suffix))
    indexed = cache.validation('expression-v1', source['sha256'], context)
    features = indexed.get('features') if indexed is not None else None
    valid = (isinstance(features, list) and all(isinstance(v, str) for v in features)
             and features == sorted(set(features)) and (collect_features or not features))
    if not valid:
        features = sorted(_validate_expression(path, runs, feature, value,
                                               collect_features=collect_features))
    if stat_identity(path) != source['stat']:
        raise ValueError(f'expression changed during verification: {path}')
    if not valid:
        cache.remember_validation('expression-v1', source['sha256'], context, {'features': features})
    return set(features)


def _validate_expression(path, runs, feature, value, *, collect_features=True):
    """Validate run-level values without choosing or combining biological replicates."""
    samples = sample_run_map(dict(species=sample, run=run) for run, sample in runs.items())
    reader = table(path, ["species", feature, value])
    fields = next(reader)
    if feature == "sequence_id" and fields != ["species", "sequence_id", "tpm"]:
        raise ValueError(f"sequence expression requires exactly species, sequence_id, tpm: {path}")
    seen, features, current_features = set(), set(), set()
    current = None
    for row in reader:
        run = expression_run(row, samples)
        if run != current:
            if run in seen:
                raise ValueError(f"duplicate/discontiguous run block in expression: {path}: {run}")
            seen.add(run)
            current, current_features = run, set()
        name = safe_name(row[feature])
        if name in current_features:
            raise ValueError(f"duplicate run/feature coordinate: {path}: {run}/{name}")
        current_features.add(name)
        if feature == "sequence_id" and species_from_gene_id(name) != row["species"]:
            raise ValueError(f"sequence_id belongs to a different sample: {path}: {name}")
        if collect_features:
            features.add(name)
        try:
            number = float(row[value])
        except ValueError as error:
            raise ValueError(f"invalid numeric expression: {path}: {row[value]!r}") from error
        if not math.isfinite(number) or number < 0:
            raise ValueError(f"expression must be finite and nonnegative: {path}")
    if seen != set(runs):
        raise ValueError(f"expression lacks selected runs: {path}: {sorted(set(runs) - seen)}")
    return features


def validate_qc(path, runs):
    reader = table(path, ["species", "run"])
    next(reader)
    seen = set()
    for row in reader:
        run = row["run"]
        if run in seen or runs.get(run) != row["species"]:
            raise ValueError("expression QC run/species differs from samples: " + str(path))
        seen.add(run)
    if seen != set(runs):
        raise ValueError("expression QC lacks selected runs: " + str(path))


def validate_groups(path, group):
    reader = table(path, ["ko", group])
    next(reader)
    seen = set()
    for row in reader:
        pair = (safe_name(row["ko"]), safe_name(row[group]))
        if pair in seen:
            raise ValueError("duplicate KO/group membership: " + str(path))
        seen.add(pair)


def validate_alignment(path, species):
    seen, width = set(), None
    for header, sequence in fasta_records(path):
        gene = header.split()[0]
        if path.suffix == ".zst":
            weights = [part[4:] for part in header.split()[1:] if part.startswith("tpm=")]
            if len(weights) != 1 or not math.isfinite(float(weights[0])) or float(weights[0]) < 0:
                raise ValueError(f"missing or invalid alignment TPM for {gene}")
        if species_from_gene_id(gene) not in species or gene in seen:
            raise ValueError("unexpected species or duplicate gene in alignment: " + str(path))
        seen.add(gene)
        if width is not None and len(sequence) != width:
            raise ValueError("unequal alignment lengths: " + str(path))
        width = len(sequence)
    if not seen:
        raise ValueError("empty alignment: " + str(path))


def tree_validator():
    try:
        from ete4 import Tree
    except ImportError as error:
        raise ValueError(
            "Tree validation requires ete4 in the host Python environment; "
            "update the active environment from environment.yaml before submitting or resuming."
        ) from error
    return Tree


def check_dependencies(pipeline, target='all'):
    """Reject missing host dependencies before starting a whole-analysis run."""
    if target in {'all', 'review'} and pipeline.get('phylogeny', {}).get('trees'):
        tree_validator()


def validate_tree_selection(source, runs):
    """Check both sides of the cohort boundary before publishing final results."""
    directory = source / "phylogeny/all/taxonomy_check"
    audit = read_tsv(source / "metadata/sample_qc.tsv")
    assessed = read_tsv(directory / "samples.tsv")
    before = read_tsv(source / "metadata/before_taxonomy/samples.tsv")
    removed = read_tsv(directory / "excluded_samples.tsv")

    def mapping(rows):
        return {r["run"]: r["species"] for r in rows}

    if (any(len(mapping(rows)) != len(rows) for rows in (audit, assessed, before, removed))
            or mapping(before) != mapping(assessed)
            or mapping(r for r in audit if r["selected"] == "True") != runs
            or mapping(r for r in assessed if r["decision"] == "retain") != runs
            or mapping(removed) != mapping(r for r in assessed if r["decision"] == "exclude")
            or len(before) != len(runs) + len(removed)):
        raise ValueError("tree QC records disagree with the final sample manifest")
    tree_qc = json.loads((directory.parent / "species_tree.json").read_text())["taxonomy_qc"]
    if (set(tree_qc["excluded"]) != set(mapping(removed).values()) or tree_qc["reestimated"]
            or tree_qc["source_tree"]["sha256"] != sha256(directory.parent / "before_taxonomy/species_tree.nwk")):
        raise ValueError("tree QC and pruning provenance disagree")


def validate_tree(path, species, subset=False):
    Tree = tree_validator()
    text = path.read_text().strip()
    if text.count(";") != 1:
        raise ValueError("expected one Newick species tree")
    tree = Tree(text, parser=1)
    names = list(tree.leaf_names())
    if (len(names) != len(set(names)) or not names or not set(names) <= species
            or (not subset and set(names) != species)):
        raise ValueError("tree species differ from selected metadata; use the matching full/pruned tree")
    for node in tree.traverse():
        if node.dist is not None and (not math.isfinite(node.dist) or node.dist < 0):
            raise ValueError("tree branch lengths must be finite and nonnegative when present")


def validate_annotations(path, orthogroups):
    matched = set()
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if len(row) != 3 or not row[0] or not row[1].isdigit():
                raise ValueError("OG annotations require headerless OG/taxid/description rows: " + str(path))
            if row[0] in orthogroups:
                if row[0] in matched:
                    raise ValueError("duplicate annotation for selected OG: " + row[0])
                matched.add(row[0])
    if orthogroups and not matched:
        raise ValueError("OG annotations do not match expression IDs; check the OrthoDB reference version")


def validate(source, exclusions=(), trait="C4"):
    """Verify existing outputs in place; never create files or launch producers."""
    inventory = discover(source, exclusions)
    source = Path(inventory["source"])
    paths = [Path(p) for p in inventory["files"]]
    stats = {p: (p.stat().st_size, p.stat().st_mtime_ns, p.stat().st_ino) for p in paths}
    expected_hashes = dict(inventory["hashes"])
    filtered = inventory["filtered"]
    if filtered:
        recorded = {r["path"]: r["sha256"] for r in filtered["outputs"]}
        for path in paths:
            if path.is_relative_to(source) and path != source / "manifest.json":
                relative = str(path.relative_to(source))
                if relative not in recorded:
                    raise ValueError("input is not recorded in completed filtered snapshot: " + relative)
                if str(path) in expected_hashes and expected_hashes[str(path)] != recorded[relative]:
                    raise ValueError("filtered checksum differs from original completion: " + relative)
                expected_hashes[str(path)] = recorded[relative]
    for path, expected in expected_hashes.items():
        if record(path)['sha256'] != expected:
            raise ValueError("completed input checksum mismatch: " + path)
    _, samples, by_species, runs = manifest(source / "metadata/samples.tsv")
    species = set(by_species)
    if not filtered and (source / "metadata/sample_qc.tsv").is_file():
        validate_tree_selection(source, runs)
    if filtered and species != set(filtered["retained_species"]):
        raise ValueError("filtered samples differ from recorded retained species")
    if filtered and {r["run"]: r["species"] for r in samples} != inventory["original_runs"]:
        raise ValueError("filtered runs differ from the current original samples; rerun filter_species")
    metadata = read_base(source / "metadata/species_metadata.tsv", trait)
    if {r["species"] for r in metadata} != species:
        raise ValueError("PhenoRadar metadata species differ from samples")
    consumer = source / CONSUMER_METADATA
    if (source / BASE_METADATA).exists() or consumer.with_suffix('.json').exists():
        from consumer_metadata import validate as validate_consumer
        ready = validate_consumer(consumer, trait)
        if {r["species"] for r in ready} != species:
            raise ValueError("consumer metadata species differ from samples")
    for pairs in inventory["contrasts"]:
        with_pairs(metadata, pairs, trait)
        summary = json.loads((pairs.parent / "summary.json").read_text())
        if "expanded_pair_policy" in summary:
            from expanded_pair_clades import validate_result
            validate_result(pairs.parent, trait)
    artifacts, orthogroups = inventory["artifacts"], set()
    if SEQUENCE_EXPRESSION in artifacts:
        validate_expression(artifacts[SEQUENCE_EXPRESSION], runs, "sequence_id", "tpm",
                            collect_features=False)
    for dest, feature, value, qc in [(f"{ORTHOGROUP_EXPRESSION}/tpm.tsv", "orthogroup", "tpm", f"{ORTHOGROUP_EXPRESSION}/mapping_qc.tsv"),
                                    ("kegg/ko_tpm_sum.tsv", "ko", "tpm_sum", "kegg/mapping_qc.tsv")]:
        if dest in artifacts:
            features = validate_expression(artifacts[dest], runs, feature, value)
            validate_qc(source / qc, runs)
            if feature == "orthogroup":
                orthogroups = features
    for dest, path in artifacts.items():
        if dest.startswith(f"{ORTHOGROUP_ALIGNMENTS}/") and path.name.endswith(('.faa', '.faa.gz', '.faa.zst')):
            validate_alignment(path, species)
        elif dest in {"kegg/ko_modules.tsv", "kegg/ko_pathways.tsv"}:
            validate_groups(path, "module" if "modules" in dest else "pathway")
        elif str(path) in inventory["trees"]:
            validate_tree(path, species, subset=inventory["trees"][str(path)])
        elif path.name.startswith("orthogroup_annotations."):
            validate_annotations(path, orthogroups)
    for path, expected in stats.items():
        stat = path.stat()
        if (stat.st_size, stat.st_mtime_ns, stat.st_ino) != expected:
            raise ValueError("source changed during verification: " + str(path))
    return dict(source=str(source), samples=len(samples), sections=inventory["sections"],
                files=inventory["files"])
