#!/usr/bin/env python3
"""Build reusable species products from manual metadata through ODB mapping."""
import argparse
import copy
import csv
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import yaml

from common import existing_product, file_record, now, read_tsv, write_json, write_tsv
from configuration import validate_analysis, validate_keys
from accession_exclusions import partition, read_exclusions
from phase_config import read_yaml
from layout import run_layout
from read_processing import EM_FIELDS, INPUT_FIELDS, em_summary, input_summary
from sample_identity import select_samples
from dataset_software import resolve as resolve_software, validate as validate_software
from build_versioning import metadata_fetch, metadata_history, naming_mode, timestamp_directory
from verification_cache import active_cache, verification_cache
from dataset_assets import (COUNTS, SAFE, ProductIntegrityError, digest, identities, link_file, locked,
                            normalize_private_paths, record, register_busco, register_quant, register_reference, resolve, stage_file, stat_identity, verify)

STAGES = ("assembly", "busco", "quant")
UNTIL = ("quant", "mapping", "database")


def absolute(root, value):
    path = Path(value)
    return path.resolve() if path.is_absolute() else (Path(root) / path).resolve()


def inside(root, path):
    path = Path(path).resolve()
    if not path.is_relative_to(Path(root).resolve()):
        raise ValueError(f"dataset storage must be inside the project for container mounts: {path}")
    return path


def settings(root, config, analysis_config=None, name=None):
    from phase_config import execution_config, taxonomy_screen_settings, validate_slurm
    root = Path(root).resolve()
    cfg = read_yaml(config)
    if analysis_config is not None:
        raise ValueError("build does not accept analysis overrides; use run_analysis.sh")
    unknown = set(cfg) - {"name", "name_mode", "metadata", "metadata_provenance", "metadata_selection",
                          "taxonomy_screen", "reuse_from", "rebuild_samples", "translation", "busco",
                          "taxonomy", "odb", "mintx", "slurm", "execution", "excluded_accessions", "storage"}
    if unknown: raise ValueError(f"unknown build settings: {sorted(unknown)}; use config/build.yaml for build settings")
    if 'taxonomy_screen' in cfg:
        cfg['taxonomy_screen'] = taxonomy_screen_settings(cfg['taxonomy_screen'])
    cfg['name_mode'] = naming_mode(cfg)
    rebuild = cfg.setdefault('rebuild_samples', [])
    if not isinstance(rebuild, list) or any(not isinstance(s, str) or not s.strip() for s in rebuild):
        raise ValueError('rebuild_samples must be a list of sample IDs or run accessions')
    provenance = cfg.get('metadata_provenance')
    if provenance is not None and (not isinstance(provenance, str) or not provenance.strip()):
        raise ValueError('metadata_provenance must be null or a JSON path')
    cfg['metadata_provenance'] = str(absolute(root, provenance)) if provenance is not None else None
    excluded = cfg.get("excluded_accessions")
    if excluded is not None and (not isinstance(excluded, str) or not excluded.strip()):
        raise ValueError("excluded_accessions must be null or a TSV path")
    cfg["excluded_accessions"] = str(absolute(root, excluded)) if excluded is not None else None
    analysis = read_yaml(root / "workflow/pipeline_defaults.yaml")
    cfg.setdefault("storage", {"keep_intermediates": False})
    analysis["storage"] = cfg["storage"]
    analysis["translation"] = cfg["translation"]
    from busco_reference import settings as busco_settings
    busco_settings(root, cfg['busco'])
    from taxonomy_reference import settings as taxonomy_settings
    taxonomy_settings(root, cfg.setdefault('taxonomy', {}))
    if set(cfg["odb"]) - {"ncbi_tax_id", "chunk_size", "version"}:
        raise ValueError("unknown build.odb settings")
    cfg["odb"].setdefault("version", analysis["odb"]["version"])
    analysis["odb"].update(cfg["odb"], incremental=True)
    analysis["phylogeny"]["lineage"] = cfg["busco"]["lineage"]
    analysis["phylogeny"]["trees"] = []
    for key in ("contrast_pairs", "dating", "taxonomy_check"):
        analysis["phylogeny"][key]["enabled"] = False
    analysis["selection"] = {"species_list": False, "completeness_threshold": 0}
    analysis["exclude_species"] = []
    validate_keys(analysis); validate_analysis(analysis)
    cfg["storage"].setdefault("keep_intermediates", False)
    if type(analysis["translation"].get("table")) is not int or analysis["translation"]["table"] < 1:
        raise ValueError("translation.table must be a positive integer")
    validate_software(cfg["mintx"], root)
    execution = execution_config(cfg)
    cfg.pop('execution', None)
    cfg['slurm'] = validate_slurm(execution)
    from database_reuse import normalize
    cfg["reuse_from"] = normalize(root, cfg.get("reuse_from"), cfg)
    build_name = name or (cfg.get("name") if cfg['name_mode'] == 'fixed' else None)
    cache = build_directory(root, build_name, config) / "work/cache" if build_name else root / "results/.plan/work/cache"
    cfg["store"] = str(cache / "products")  # Internal, frozen stage receipts; not a user setting.
    analysis["translation_cache"] = str(cache / "proteins")
    analysis["expression_cache"] = str(cache / "expression")
    analysis["odb"]["cache_dir"] = str(cache / "odb")
    cfg["conditions"] = stage_conditions(cfg)
    return cfg, analysis


def stage_conditions(cfg):
    from sample_processing import scientific_conditions
    identity = scientific_conditions(cfg)
    return {stage: digest({"stage": stage, **identity}) for stage in STAGES}


def check_conditions(products, conditions):
    if not conditions: return
    complete = all(products[key] for key in ('reference', 'busco', 'quant'))
    for stage, key in zip(STAGES, ("reference", "busco", "quant")):
        product = products[key]
        provenance = product.get('provenance', {}) if product else {}
        previous = provenance.get('accepted_condition', provenance.get('condition'))
        if previous and previous != conditions[stage]:
            raise ValueError(f"{stage} settings differ from registered product; set reuse_from: null and choose a new build name for a deliberate rebuild")
        if (product and not complete and provenance.get('accepted_condition')
                and provenance.get('condition') != conditions[stage]):
            raise ProductIntegrityError('incomplete reused sample requires a complete restart under the current MinTx software')
    if complete:
        from sample_processing import native_processing
        native_processing(products)


def inspect_items(store, items, analysis, requested=None, conditions=None, reusable=None, errors=None, resolved=None,
                  verify_files=True, rebuilds=None):
    result = []
    for item in items:
        try:
            if item["species"] in (errors or {}):
                raise ValueError(errors[item["species"]])
            if item['species'] in (rebuilds or {}):
                result.append({'species': item['species'], 'run': item['row']['run'],
                               **{stage: 'pending' for stage in STAGES}, 'mapping': 'pending_inputs',
                               'reason': rebuilds[item['species']], 'reference_id': '', 'rebuild': True})
                continue
            if item["species"] in (reusable or {}):
                chosen = reusable[item['species']]
                if chosen.get('kind') == 'stages':
                    products = chosen['products']
                    result.append({'species': item['species'], 'run': item['row']['run'],
                                   **{stage: 'reuse' if products[key] else 'pending'
                                      for stage, key in zip(STAGES, ('reference', 'busco', 'quant'))},
                                   'reason': '', 'mapping': 'pending_inputs',
                                   'reference_id': products['reference']['reference_id']})
                    continue
                product = chosen['product']
                result.append({"species": item["species"], "run": item["row"]["run"],
                               **{stage: "reuse" for stage in STAGES}, "reason": "",
                               "mapping": "pending_inputs" if chosen.get('reuse_mapping') is False else "reuse",
                               "reference_id": product['cds']['sha256']})
                continue
            products = resolve(store, item, analysis["phylogeny"]["lineage"], need_full=True, verify_files=verify_files)
            check_conditions(products, conditions)
            if resolved is not None:
                resolved[item["species"]] = products
            status = {stage: "reuse" if products[key] else "pending"
                      for stage, key in zip(STAGES, ("reference", "busco", "quant"))}
            result.append({"species": item["species"], "run": item["row"]["run"], **status,
                           "reason": "", "mapping": "pending_inputs" if not products["reference"] else "check_after_translation", "reference_id": products["reference"]["reference_id"] if products["reference"] else ""})
        except ProductIntegrityError as error:
            if rebuilds is not None and not item['row'].get('reference_id'):
                rebuilds[item['species']] = str(error)
                result.append({'species': item['species'], 'run': item['row']['run'],
                               **{stage: 'pending' for stage in STAGES}, 'mapping': 'pending_inputs',
                               'reason': str(error), 'reference_id': '', 'rebuild': True})
            else:
                result.append({'species': item['species'], 'run': item['row']['run'],
                               **{stage: 'conflict' for stage in STAGES}, 'mapping': 'conflict',
                               'reason': str(error), 'reference_id': ''})
        except (ValueError, OSError, KeyError) as error:
            result.append({"species": item["species"], "run": item["row"]["run"],
                           **{stage: "conflict" for stage in STAGES}, "mapping": "conflict", "reason": str(error), "reference_id": ""})
    return result


def excluded_report(excluded):
    return [{"species": row["species"], "run": row["run"], **{s: "excluded" for s in STAGES},
             "reason": row.get('source', 'excluded_accession') + ': ' + row["reason"], "mapping": "excluded", "reference_id": ""}
            for row in excluded]


def pilot_items(items, count):
    if type(count) is not int or count < 10 or len(items) < count:
        raise ValueError('pilot-size must be at least 10 and not exceed the eligible sample count')
    def volume(item):
        for field in ('total_bases', 'total_spots', 'size'):
            try:
                value = float(item['row'].get(field, ''))
                if value > 0 and value != float('inf'):
                    return value
            except (ValueError, TypeError):
                pass
        return 0
    ordered = sorted(items, key=lambda item: (volume(item), item['row']['run']))
    return [ordered[round(i * (len(ordered) - 1) / (count - 1))] for i in range(count)]


def plan(root, config, metadata=None, analysis_config=None, name=None, verify_files=True, repair=False,
         preview_taxonomy=True, pilot_size=None):
    cfg, analysis = settings(root, config, analysis_config, name)
    metadata = absolute(root, metadata or cfg["metadata"])
    source = record(metadata)
    provenance_record = record(cfg['metadata_provenance']) if cfg['metadata_provenance'] else None
    if provenance_record:
        provenance = json.loads(verify(provenance_record).read_text())
        if not isinstance(provenance, dict) or not isinstance(provenance.get('metadata'), dict) or provenance['metadata'].get('sha256') != source['sha256']:
            raise ValueError('metadata provenance does not match the input metadata; update metadata or use its matching provenance')
        taxdump = metadata_fetch(provenance).get('taxdump')
        if taxdump and not cfg['taxonomy']['database'] and cfg['taxonomy']['missing_taxid'] is not None:
            cfg['taxonomy']['metadata_taxdump_sha256'] = taxdump['sha256']
            if not cfg['taxonomy']['cache_dir']:
                cfg['taxonomy']['cache_dir'] = str(Path(root) / 'resources/taxonomy')
        selected_taxonomy = provenance.get('inputs', {}).get('taxonomy_database')
        if selected_taxonomy:
            from taxonomy_selection import cached_database
            database = cached_database(cfg)
            if database is None or record(database)['sha256'] != selected_taxonomy['sha256']:
                raise ValueError('build taxonomy differs from metadata selection; use the same taxonomy snapshot')
    policy_record = record(cfg["excluded_accessions"]) if cfg["excluded_accessions"] else None
    policy = read_exclusions(cfg["excluded_accessions"])
    fields, items = identities(metadata, source=source)
    items, excluded = partition(items, policy)
    taxonomy_pending = False
    if preview_taxonomy:
        from taxonomy_selection import preview
        items, taxonomy_excluded, taxonomy_pending = preview(cfg, items)
        excluded += taxonomy_excluded
    normalize_private_paths(items, metadata)
    source_samples = len(items)
    if pilot_size is not None:
        items = pilot_items(items, pilot_size)
        cfg['reuse_from'], cfg['rebuild_samples'] = [], []
    verify(source)
    if policy_record: verify(policy_record)
    from database_reuse import select
    rebuilds = {} if repair else None
    aliases = {alias: item for item in items for alias in (item['species'], item['row']['run'])}
    unknown = set(cfg['rebuild_samples']) - aliases.keys()
    if unknown:
        raise ValueError(f'unknown rebuild_samples: {sorted(unknown)}')
    forced = {aliases[alias]['species'] for alias in cfg['rebuild_samples']}
    if any(i['species'] in forced and i['row'].get('reference_id') for i in items):
        raise ValueError('remove reference_id from metadata before rebuilding a pinned sample')
    reusable, errors, sources = select(cfg['reuse_from'], [i for i in items if i['species'] not in forced],
                                      cfg, verify_files=verify_files, rebuilds=rebuilds)
    if forced:
        rebuilds = {**(rebuilds or {}), **dict.fromkeys(forced, 'explicitly requested by rebuild_samples')}
    selection = {"source_metadata": source, "metadata_provenance": provenance_record, "exclusion_policy": policy_record, "excluded": excluded,
                 "reusable": reusable, "reuse_sources": sources, "rebuilds": rebuilds or {}}
    if pilot_size is not None:
        selection['pilot'] = {'requested_samples': pilot_size, 'source_samples': source_samples,
                              'selection': 'read-volume rank strata including both endpoints'}
    report = inspect_items(cfg["store"], items, analysis, conditions=cfg["conditions"],
                           reusable=reusable, errors=errors, verify_files=verify_files,
                           rebuilds=rebuilds) + excluded_report(excluded)
    if taxonomy_pending:
        for row in report:
            if row['mapping'] != 'excluded':
                row['taxonomy'] = 'pending'
    selection['rebuilds'] = rebuilds or {}
    if repair:
        for item, row in zip(items, report):
            if item['row'].get('private_file', '').lower() != 'yes' or not any(
                    row[stage] == 'pending' for stage in ('assembly', 'quant')):
                continue
            try:
                from mintx_reads import private_keys
                for key in private_keys(item['row']):
                    if not item['row'].get(key):
                        raise ValueError(f'private run requires {key}')
                    private_fastq_path(item['row'][key])
            except ValueError as error:
                row.update(**{stage: 'conflict' for stage in STAGES}, mapping='conflict', reason=str(error))
    return cfg, analysis, metadata, fields, items, selection, report


def implementation(root):
    # Bind the batch to code, not mutable branch names. Heavy data are recorded separately.
    paths = [*Path(root, "workflow").rglob("*.py"), *Path(root, "workflow").rglob("*.smk"),
             Path(root, "workflow/Snakefile"), Path(root, "run_pipeline.sh"),
             *Path(root, "workflow").rglob("*.yaml"), *Path(root, "workflow").rglob("*.sh")]
    if Path(root, "VERSION").exists(): paths.append(Path(root, "VERSION"))
    if Path(root, 'workflow/slurm/sbatch').exists(): paths.append(Path(root, 'workflow/slurm/sbatch'))
    return [record(p) for p in sorted(paths)]


def build_directory(root, name, config):
    root = Path(root).resolve()
    if name is None:
        name = read_yaml(config).get("name")
    if name is None:
        raise ValueError("build name is required: set name in build config or pass --name")
    if not isinstance(name, str) or not SAFE.fullmatch(name):
        raise ValueError("build name must be a simple directory name")
    return root / "results" / name


def prepare(root, name, config, metadata=None, analysis_config=None, defer=False, pilot_size=None):
    cfg = read_yaml(config)
    if name is None and naming_mode(cfg) == 'timestamp':
        prefix = build_directory(root, None, config).name
        if pilot_size is not None:
            prefix += '_pilot'
        parent = Path(root).resolve() / 'results'
        with locked(parent / f'.{prefix}.prepare.lock'):
            prepared_at = now()
            target = timestamp_directory(root, prefix, prepared_at)
            return _prepare(root, target.name, config, metadata, analysis_config, prepared_at, defer, pilot_size)
    if pilot_size is not None and name is None:
        name = str(cfg['name']) + '_pilot'
    return _prepare(root, name, config, metadata, analysis_config, defer=defer, pilot_size=pilot_size)


def _prepare(root, name, config, metadata=None, analysis_config=None, prepared_at=None, defer=False, pilot_size=None):
    root = Path(root).resolve()
    from taxonomy_selection import enabled as taxonomy_enabled
    verify_after_prepare = not defer and taxonomy_enabled(settings(root, config, analysis_config, name)[0])
    # Freeze candidates first so taxonomy precedes all product verification/import.
    defer = defer or verify_after_prepare
    prepared_at = prepared_at or now()
    target = build_directory(root, name, config)
    name = target.name
    if target.exists():
        raise ValueError("dataset/run name already exists; resume it or choose a new name")
    cfg, analysis, metadata, fields, items, selection, report = plan(
        root, config, metadata, analysis_config, name, verify_files=not defer, repair=defer,
        preview_taxonomy=False, pilot_size=pilot_size)
    dataset_name = cfg.get('name') if cfg['name_mode'] == 'timestamp' else name
    if pilot_size is not None and cfg['name_mode'] == 'timestamp':
        dataset_name += '_pilot'
    if not isinstance(dataset_name, str) or not SAFE.fullmatch(dataset_name):
        raise ValueError('dataset name must be a simple directory name')
    if cfg['name_mode'] == 'timestamp' and name == f'{dataset_name}_latest':
        raise ValueError('build name is reserved for the latest dataset alias')
    cfg["name"] = name
    if not items: raise ValueError("all metadata runs are excluded; no build was prepared")
    conflicts = [r for r in report if r["assembly"] == "conflict"]
    if conflicts: raise ValueError("resolve conflicts before preparing: " + json.dumps(conflicts))
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=".prepare-", dir=target.parent))
    try:
        frozen = staging / "metadata.tsv"
        # Normalize local FASTQ paths once; do not infer biological metadata.
        for item in items:
            row = item["row"]
            if row.get("private_file", "").lower() == "yes":
                from mintx_reads import private_keys
                required = private_keys(row)
                for key in required:
                    if not row.get(key): raise ValueError(f"private run requires {key}")
                    row[key] = str(absolute(metadata.parent, row[key]))
        write_tsv(frozen, fields, [i["row"] for i in items])
        tool_records, software_lock = [], None
        needs_upstream = any(r[s] == "pending" for r in report for s in STAGES)
        # Pin chosen references so later builds cannot change this dataset's reference.
        for item, state in zip(items, report):
            item["reference_id"] = state["reference_id"]
        raw_records = {}
        for item, state in zip(items, report):
            if item["row"].get("private_file", "").lower() == "yes" and any(state[s] == "pending" for s in ("assembly", "quant")):
                raw_records[item["species"]] = {
                    k: {"path": str(private_fastq_path(item["row"][k]))}
                    for k in ("read1_path", "read2_path") if item["row"].get(k)}
        auxiliary = {}
        for filename, entry in (("source_metadata.tsv", selection["source_metadata"]),
                                ("metadata_provenance.json", selection['metadata_provenance']),
                                ("excluded_accessions.tsv", selection["exclusion_policy"])):
            if entry:
                shutil.copy2(verify(entry), staging / filename)
                copied = record(staging / filename)
                if copied["sha256"] != entry["sha256"]: raise ValueError(f"input changed while freezing: {filename}")
                auxiliary[filename] = dict(copied, path=str(target / filename))
        write_tsv(staging / "excluded_runs.tsv", ["species", "run", "reason"], selection["excluded"])
        auxiliary["excluded_runs.tsv"] = dict(record(staging / "excluded_runs.tsv"), path=str(target / "excluded_runs.tsv"))
        if cfg["excluded_accessions"]: cfg["excluded_accessions"] = str(target / "excluded_accessions.tsv")
        if cfg['metadata_provenance']: cfg['metadata_provenance'] = str(target / 'metadata_provenance.json')
        analysis["run_name"] = name
        relative = target.relative_to(root)
        analysis["output_root"] = str(relative / "work/database")
        analysis["work_root"] = str(relative / "work/mapping")
        analysis["log_root"] = str(relative / "logs/database")
        analysis["input_root"] = str(target / "work/input")
        from taxonomy_selection import enabled as taxonomy_enabled
        if taxonomy_enabled(cfg):
            analysis['taxonomy_db'] = str(target / 'taxonomy.sqlite')
        if defer:
            from build_dispatch import save_candidates
            save_candidates(staging, selection)
            auxiliary['reuse_candidates.json'] = dict(record(staging / 'reuse_candidates.json'),
                                                      path=str(target / 'reuse_candidates.json'))
        else:
            from database_reuse import stage
            stage(staging, target, selection['reusable'], cfg)
        reuse_receipt = {"sources": selection['reuse_sources'],
                         "samples": {s: entry['source'] for s, entry in selection['reusable'].items()}}
        write_json(staging / 'reuse.json', reuse_receipt)
        auxiliary['reuse.json'] = dict(record(staging / 'reuse.json'), path=str(target / 'reuse.json'))
        busco_reference = taxonomy_reference = None
        if needs_upstream and not defer:
            cfg["mintx"], tool_records, software_lock = resolve_software(cfg["mintx"])
            if any(row['busco'] == 'pending' for row in report):
                from busco_reference import prepare as prepare_busco
                busco_reference = prepare_busco(cfg['busco'], cfg['mintx'])
        elif selection['reusable'] and all(entry.get('software_lock') for entry in selection['reusable'].values()):
            # Retain native software evidence when every native stage is reused.
            # These are audit receipts; no upstream software needs to run again.
            software_lock = next(iter(selection['reusable'].values()))['software_lock']
        history = metadata_history(json.loads((staging / 'metadata_provenance.json').read_text())) if selection['metadata_provenance'] else None
        manifest = {"schema_version": 2, "kind": "build", "name": name, "created_at": prepared_at, "root": str(root),
                    "dataset_name": dataset_name, "name_mode": cfg['name_mode'], "prepared_at": prepared_at,
                    "metadata_history": history,
                    "config": cfg, "analysis": analysis, "fields": fields, "items": items,
                    "metadata": dict(record(frozen), path=str(target / "metadata.tsv")),
                    "auxiliary": auxiliary, "excluded": selection["excluded"], "raw_inputs": raw_records, "implementation": implementation(root),
                    "mintx": tool_records, "software_lock": software_lock,
                    "busco_reference": busco_reference, "taxonomy_reference": taxonomy_reference}
        if 'pilot' in selection:
            manifest['pilot'] = selection['pilot']
        from sample_processing import software_version
        manifest['phenoradar_prep_version'] = software_version(root)
        manifest['deferred_verification'] = defer
        from build_snapshot import compact_build
        write_json(staging / "build.json", compact_build(manifest), compact=True)
        from build_reports import write_plan
        write_plan(report, staging, verified=not defer)
        with (staging / "pipeline.yaml").open("w") as handle:
            yaml.safe_dump(analysis, handle, sort_keys=False)
        write_json(staging / "checksums.json", {p.name: record(p)["sha256"] for p in
                                              (staging / "build.json", staging / "pipeline.yaml")})
        from build_reports import save_context
        save_context(staging, manifest, report, deferred=defer)
        os.rename(staging, target)
    finally:
        if staging.exists(): shutil.rmtree(staging)
    if verify_after_prepare:
        from build_dispatch import update_verification, verify_and_stage
        try:
            rebuilds = verify_and_stage(target, load(target))
        except Exception as error:
            update_verification(target, 'failed', error=str(error), location='local')
            raise
        update_verification(target, 'complete', phase='finished', finished_at=now(),
                            rebuilds=rebuilds, location='local')
    return target


def load(path, check_code=False):
    path = Path(path).resolve()
    hashes = json.loads((path / "checksums.json").read_text())
    for name, expected in hashes.items():
        try:
            verify({'path': str(path / name), 'sha256': expected})
        except ProductIntegrityError as error:
            raise ValueError(f"frozen dataset changed: {name}") from error
    from build_snapshot import compact_build, expand_build
    filename = path / 'build.json'
    before = stat_identity(filename)
    cache = active_cache()
    indexed = cache.document(filename, 'prepared-build-v1', before, hashes['build.json']) if cache is not None else None
    if indexed is None:
        indexed = json.loads(filename.read_text())
        if before != stat_identity(filename):
            raise ValueError('frozen dataset changed: build.json')
        if cache is not None and 'row_columns' not in indexed:
            version = indexed['schema_version']
            indexed = dict(compact_build(indexed), schema_version=version)
            cache.remember_document(filename, 'prepared-build-v1', before, hashes['build.json'], indexed)
    manifest = expand_build(indexed)
    from build_dispatch import apply_runtime
    apply_runtime(path, manifest)
    from taxonomy_selection import apply as apply_taxonomy
    apply_taxonomy(path, manifest)
    verify(manifest["metadata"])
    for entry in manifest["auxiliary"].values(): verify(entry)
    if check_code:
        # Retain full historical receipts, but reporting and release labels do
        # not affect the computation being resumed. Applies to old builds too.
        reporting = {Path(manifest['root']) / 'VERSION',
                     Path(manifest['root']) / 'workflow/scripts/build_reports.py'}
        for entry in manifest["implementation"]:
            if Path(entry['path']) not in reporting:
                verify(entry)
        for entry in manifest['mintx']:
            verify(entry)
    return manifest


def item_products(manifest, item):
    bound = copy.deepcopy(item)
    if item.get("reference_id"): bound["row"]["reference_id"] = item["reference_id"]
    products = resolve(manifest["config"]["store"], bound, manifest["analysis"]["phylogeny"]["lineage"], need_full=True)
    check_conditions(products, manifest["config"].get("conditions"))
    return products


def status(path):
    return status_report(path, load(path))


def status_report(path, manifest):
    items = copy.deepcopy(manifest["items"])
    for item in items:
        if item.get("reference_id"): item["row"]["reference_id"] = item["reference_id"]
    resolved = {}
    report = inspect_items(manifest["config"]["store"], items, manifest["analysis"],
                           conditions=manifest["config"].get("conditions"), resolved=resolved)
    for item, row in zip(items, report):
        row["jobs"] = {}
        for stage in STAGES:
            receipt = Path(path) / "jobs/status" / f"{item['species']}.{stage}.json"
            if receipt.exists(): row["jobs"][stage] = json.loads(receipt.read_text())
        sample = Path(path) / 'jobs/status' / f"{item['species']}.sample.json"
        if sample.exists():
            from mintx_run import observation
            row['jobs']['sample'] = json.loads(sample.read_text())
            row['native'] = observation(workspace(path, manifest, item))
            row['stopped_at'] = None
        if row["assembly"] != "conflict":
            product = resolved[item["species"]]
            assessment = product.get("assessment") or product.get("busco")
            if assessment:
                c = assessment["counts"]
                row["busco_complete_fraction"] = (c[COUNTS[0]] + c[COUNTS[1]]) / c[COUNTS[-1]]
    from mintx_run import scheduler_states
    accounting = scheduler_states([r['jobs']['sample'] for r in report if 'sample' in r['jobs']])
    for row in report:
        job = row['jobs'].get('sample')
        if not job: continue
        scheduler = accounting.get(str(job.get('slurm_id') or job.get('job_id')))
        if scheduler:
            job['scheduler'] = scheduler
            if scheduler['state'] in {'OUT_OF_MEMORY', 'TIMEOUT', 'CANCELLED', 'FAILED', 'NODE_FAIL', 'PREEMPTED'}:
                job['state'] = 'failed'
            elif scheduler['state'] == 'COMPLETED' and job['state'] == 'running':
                job['state'] = 'interrupted'
        if job['state'] in {'failed', 'interrupted'}:
            row['stopped_at'] = (job.get('stage') if job.get('phase') == 'publication' else
                                 row['native'].get('current_stage') or job.get('stage')) or next(
                (stage for stage in STAGES if row[stage] == 'pending'), None)
    completion = Path(path) / "completed.json"
    if completion.exists():
        from build_products import load_complete
        load_complete(completion)
        for row in report: row["mapping"] = "reuse"
    else:
        mapping_plan = Path(manifest["root"]) / run_layout(manifest["analysis"])[0] / "orthogroups/mapping/incremental_plan/plan.json"
        if mapping_plan.exists():
            planned = json.loads(mapping_plan.read_text())
            for row in report:
                if row["assembly"] != "conflict":
                    row["mapping"] = "planned_reuse" if row["species"] in planned["reused_species"] else "planned_mapping"
    return report + excluded_report(manifest.get("excluded", []))


def workspace(path, manifest, item=None):
    base = Path(path) / ("work/mintx" if manifest["analysis"].get("output_root") else "mintx")
    return base / item["species"] if item else base


def stage_workspace(path, manifest, indices):
    # Each task has an isolated staging directory.
    for index in indices:
        (workspace(path, manifest, manifest["items"][index - 1])).mkdir(parents=True, exist_ok=True)
    return workspace(path, manifest)


def private_fastq_path(path):
    """Require a local read file without hashing or binding its content."""
    path = Path(path)
    if not path.is_file():
        raise ValueError(f"private FASTQ missing: {path}")
    return path


def cleanup_mintx(path, manifest, item, stage, products, *, apply=True, discard_reads=False):
    from mintx_run import cleanup
    return cleanup(path, manifest, item, apply, discard_reads)


def worker(path, task_id):
    from mintx_run import run
    from taxonomy_selection import require
    path = Path(path).resolve()
    manifest = load(path, check_code=True)
    require(path, manifest)
    if not 1 <= task_id <= len(manifest['items']):
        raise ValueError('invalid task index')
    item = manifest['items'][task_id - 1]
    with locked(Path(manifest['config']['store']) / item['species'] / '.worker.lock') as lock:
        run(path, manifest, item, workspace(path, manifest, item), item_products(manifest, item), lock)


def materialize(path):
    path = Path(path).resolve()
    manifest = load(path, check_code=True)
    from taxonomy_selection import require as require_taxonomy
    require_taxonomy(path, manifest)
    target = Path(manifest["analysis"]["input_root"])
    with locked(path / ".materialize.lock"):
        if (path / "input_receipt.json").exists():
            receipt = json.loads((path / "input_receipt.json").read_text())
            for entry in receipt["files"]: verify(entry)
            return target
        rows, summaries, selected = [], [], []
        excluded = list(manifest.get("excluded", []))
        cutoff = manifest["config"]["mintx"]["completeness_threshold"]
        qc = []
        lineage_digests = set()
        products = {}
        for item in manifest["items"]:
            p = item_products(manifest, item)
            missing = [k for k in ("reference", "busco", "quant") if not p[k]]
            if missing: raise ValueError(f"dataset incomplete: {item['species']}: {', '.join(missing)}")
            marker = p['busco'].get('provenance', {}).get('processing') or {}
            if marker.get('marker_sha256'):
                lineage_digests.add(marker['marker_sha256'])
            if len(lineage_digests) > 1:
                raise ValueError('mixed MinTx lineage snapshots; rebuild the samples using one marker index')
            counts = p['busco']['counts']
            fraction = (counts[COUNTS[0]] + counts[COUNTS[1]]) / counts[COUNTS[-1]]
            qc.append(dict(species=item['species'], run=item['row']['run'], complete=fraction,
                           threshold=cutoff, passed=int(fraction >= cutoff),
                           **em_summary(p['quant'].get('provenance', {}).get('processing')),
                           **input_summary(p['reference'].get('provenance', {}).get('processing'))))
            if fraction < cutoff:
                excluded.append(dict(species=item['species'], run=item['row']['run'],
                                     reason='below_completeness_threshold'))
                continue
            selected.append(item); products[item["species"]] = p
        write_tsv(path / 'qc/completeness.tsv', ['species', 'run', 'complete', 'threshold', 'passed',
                                                 *EM_FIELDS, 'read_acquisition_method', *INPUT_FIELDS], qc)
        if not selected:
            raise ValueError('no samples passed the MinTx completeness threshold, see qc/completeness.tsv')
        target.parent.mkdir(parents=True, exist_ok=True)
        staging = Path(tempfile.mkdtemp(prefix=".input-", dir=target.parent))
        files = []
        def add(entry, relative, stage=stage_file):
            files.append(stage(entry, staging / relative, target / relative))
        try:
            for item in selected:
                species, run = item["species"], item["row"]["run"]
                p = products[species]
                add(p["reference"]["cds"], Path("cds") / f"{species}_longestCDS.fa.gz")
                from product_storage import stage_product
                add(p["quant"]["abundance"], Path("quant") / species / run / f"{run}_abundance.tsv.gz", stage_product)
                if p["busco"].get("full"):
                    source = verify(p["busco"]["full"])
                    dest = staging / "busco/full" / f"{species}.busco.full.tsv"
                    if source.suffix == ".gz":
                        import gzip
                        dest.parent.mkdir(parents=True, exist_ok=True)
                        with gzip.open(source, "rb") as src, dest.open("wb") as dst: shutil.copyfileobj(src, dst)
                        files.append(dict(record(dest), path=str(target / dest.relative_to(staging))))
                    else: add(p["busco"]["full"], dest.relative_to(staging))
                rows.append(item["row"])
                summaries.append({"Species": species, **p["busco"]["counts"]})
            write_tsv(staging / "metadata.tsv", manifest["fields"], rows)
            write_tsv(staging / "busco/summary.tsv", ["Species", *COUNTS], summaries)
            for relative in ("metadata.tsv", "busco/summary.tsv"):
                files.append(dict(record(staging / relative), path=str(target / relative)))
            import build_screen
            if build_screen.enabled(manifest['config']):
                spec = staging / 'taxonomy_screen.json'
                write_json(spec, build_screen.specification(manifest, selected, files), compact=True)
                files.append(dict(record(spec), path=str(target / spec.name)))
            if target.exists(): raise ValueError("unpublished input directory exists; inspect it before retrying")
            os.rename(staging, target)
            receipt = {"created_at": now(), "species": [i["species"] for i in selected], "excluded": excluded,
                       "files": sorted(files, key=lambda entry: entry["path"])}
            write_json(path / "input_receipt.json", receipt)
        finally:
            if staging.exists(): shutil.rmtree(staging)
    return target


def run_mapping(path, execution=None):
    from build_products import complete
    from phase_config import validate_slurm, workflow_jobs, write_profile
    path = Path(path).resolve()
    from scheduler import current_id, resolve as resolve_scheduler, storage_environment
    receipt = path / 'jobs/database.json'
    state = {'state': 'running', 'job_id': current_id(), 'updated_at': now()}
    write_json(receipt, state)
    try:
        manifest = load(path, check_code=True)
        materialize(path)
        root = Path(manifest["root"])
        slurm = load_execution(execution) if execution else manifest["config"]["slurm"]
        slurm = resolve_scheduler(validate_slurm(slurm))
        state['scheduler'] = slurm['scheduler']
        import build_screen
        if build_screen.enabled(manifest['config']) and 'taxonomy_screen' in slurm['stages']:
            for rule in ('plan_taxonomy_screen', 'taxonomy_screen_batch'):
                slurm['rules'].setdefault(rule, slurm['stages']['taxonomy_screen'])
        profile = write_profile(path / "jobs" / (Path(execution).stem if execution else "local") / "profile", slurm,
                                root=root, pipeline=path / 'pipeline.yaml', usage=path / 'jobs/storage')
        command = [str(root / "run_pipeline.sh"), "--cluster", "--profile", str(profile),
                   "--jobs", str(workflow_jobs(slurm)), "--configfile", str(path / "pipeline.yaml")]
        env = dict(os.environ, **storage_environment(path / 'pipeline.yaml', root, path / 'jobs/storage'),
                   PHENORADAR_SCHEDULER=slurm['scheduler'])
        subprocess.run([*command, "--", "database" if manifest["analysis"].get("output_root") else "mapping"], cwd=root, check=True, env=env)
        complete(path)
    except BaseException as error:
        write_json(receipt, dict(state, state='failed', error=str(error), updated_at=now()))
        raise
    write_json(receipt, dict(state, state='complete', updated_at=now()))


def load_execution(path):
    wrapper = json.loads(Path(path).read_text())
    from phase_config import execution_config
    saved = execution_config(wrapper)
    if digest(saved) != wrapper["sha256"]: raise ValueError("submission resources changed")
    return saved


def submit(path, until="database", species=None, dry_run=False, resources=None, defer=False, dispatch_dependency=None,
           prepare_locally=False):
    if until not in UNTIL:
        raise ValueError('partial assembly/BUSCO endpoints were removed; each sample runs through quant')
    path = Path(path).resolve()
    if defer:
        from build_dispatch import submit_verification
        return submit_verification(path, until, species, dry_run, resources, prepare_locally=prepare_locally)
    manifest = load(path, check_code=True)
    from taxonomy_selection import require as require_taxonomy
    require_taxonomy(path, manifest)
    wanted = set(Path(species).read_text().splitlines()) if species else None
    if wanted is not None:
        if not wanted: raise ValueError("pilot species must be present in frozen metadata")
        wanted = select_samples([dict(i["row"], species=i["species"]) for i in manifest["items"]], wanted)
    report = status_report(path, manifest)
    if (path / "completed.json").exists():
        print("Build already complete; all recorded products verified.")
        return []
    if any(r["assembly"] == "conflict" for r in report): raise ValueError("resolve reported input conflicts before submitting")
    pending = {'sample': [index for index, state in enumerate(report, 1)
                         if any(state[stage] == 'pending' for stage in STAGES)
                         and (wanted is None or state['species'] in wanted)]}
    from phase_config import array_concurrency, execution_settings, resolve_array_size, worker_budgets
    from scheduler import resolve as resolve_scheduler, array_size as scheduler_array_size, batch_command, parse_id, storage_prefix
    slurm = resolve_scheduler(execution_settings(manifest["config"]["slurm"], resources))
    backend = slurm['scheduler']
    caps = {stage: array_concurrency(slurm, stage) for stage, indices in pending.items() if indices}
    if until in {"mapping", "database"} and wanted is None: worker_budgets(slurm)
    jobs = path / "jobs"
    jobs.mkdir(exist_ok=True)
    (jobs / "logs").mkdir(exist_ok=True)
    with locked(jobs / ".submit.lock"):
        records = sorted(p for p in jobs.glob("submission_*.json") if not p.name.endswith(".resources.json"))
        if not dry_run:
            from build_dispatch import check_submissions
            check_submissions(jobs, backend)
        array_size = None
        if any(pending.values()):
            array_size = scheduler_array_size(slurm)
            print(f"Using {backend} array limit: {array_size} sample tasks per batch", flush=True)
            stage_workspace(path, manifest, pending['sample'])
        batch_number = 1 + max([int(p.name.split("_")[1].split(".")[0]) for p in jobs.glob("submission_*.resources.json")] + [0])
        execution = jobs / f"submission_{batch_number:04d}.resources.json"
        write_json(execution, {"slurm": slurm, "sha256": digest(slurm),
                               "resolved_array_size": array_size})
        batch = {"created_at": now(), "until": until, "pilot_species": sorted(wanted) if wanted else None, "resources": record(execution), "jobs": []}
        receipt = jobs / f"submission_{batch_number:04d}.json"
        previous = None
        sample_jobs = []
        commands = []
        scheduled = []
        for stage, indices in pending.items():
            if indices:
                for offset in range(0, len(indices), array_size):
                    scheduled.append((stage, indices[offset:offset + array_size], offset))
        if until in {"mapping", "database"} and wanted is None:
            scheduled.append(("mapping", None, 0))
        for stage, indices, offset in scheduled:
            job_resources = slurm["stages"]["controller" if stage == "mapping" else stage]
            label = stage + (f"_{offset + 1}_{offset + array_size}" if offset else "")
            script = jobs / f"{batch_number:04d}_{label}.sh"
            python = str(Path(sys.executable).absolute())
            cli = Path(manifest["root"]) / "workflow/scripts/dataset.py"
            worker_command = [python, str(cli), "mapping" if stage == "mapping" else "worker", "--dataset", str(path)]
            if stage == "mapping":
                worker_command += ["--execution", str(execution)]
                invocation = shlex.join(worker_command)
            else:
                task_map = jobs / f'{batch_number:04d}_{label}.indices.json'
                write_json(task_map, indices)
                task_variable = 'SLURM_ARRAY_TASK_ID' if backend == 'slurm' else 'SGE_TASK_ID'
                invocation = shlex.join([*worker_command, '--indices', str(task_map), '--indices-sha256', record(task_map)['sha256']]) + f' --task-id "${task_variable}"'
            prefix = storage_prefix(path / 'pipeline.yaml', manifest['root'], path / 'jobs/storage', stage)
            if indices:
                task_variable = 'SLURM_ARRAY_TASK_ID' if backend == 'slurm' else 'SGE_TASK_ID'
                sample_map = jobs / f'{batch_number:04d}_{label}.workspaces.json'
                write_json(sample_map, {str(position):
                                       str(workspace(path, manifest, manifest['items'][i - 1]))
                                       for position, i in enumerate(indices, 1)})
                prefix[-1:-1] = ['--sample-map', str(sample_map), '--task-variable', task_variable]
            script.write_text("#!/usr/bin/env bash\nset -euo pipefail\nexport PHENORADAR_SCHEDULER=" + backend + "\nexec " + shlex.join(prefix) + ' ' + invocation + "\n")
            script.chmod(0o755)
            afterok, afterany = [], []
            if stage == 'mapping' and sample_jobs:
                afterok = sample_jobs
            elif previous:
                # Serialize batches to respect the global cap; failures in one
                # batch must not prevent independent samples in the next batch.
                afterany = [previous]
                if dispatch_dependency:
                    afterok = [dispatch_dependency]
            elif dispatch_dependency:
                afterok = [dispatch_dependency]
            cmd = batch_command(slurm, job_resources, manifest['root'], manifest['name'] + '_' + label,
                                f'{jobs}/logs/{batch_number:04d}_{label}_%A_%a.out',
                                f'{jobs}/logs/{batch_number:04d}_{label}_%A_%a.err', script=script,
                                indices=range(1, len(indices) + 1) if indices else None,
                                concurrency=caps.get(stage), afterok=afterok, afterany=afterany)
            commands.append(cmd)
            job = {"stage": stage, "indices": indices, "array_offset": offset, "command": cmd, "job_id": None,
                   "state": "submitting", 'scheduler': backend}
            if indices:
                job['array_index_mode'] = 'dense'
            batch["jobs"].append(job)
            if not dry_run:
                # Record submission intent before invoking sbatch. Preserve already submitted IDs on later failure.
                write_json(receipt, batch)
                try:
                    output = subprocess.check_output(cmd, text=True).strip()
                    identifier = parse_id(output, backend)
                except (OSError, ValueError, subprocess.SubprocessError):
                    job["state"] = "unknown"
                    write_json(receipt, batch)
                    raise
                if not identifier.isdigit():
                    job["state"] = "unknown"
                    write_json(receipt, batch)
                    raise ValueError(f"unrecognized sbatch result; inspect queue before retrying: {output}")
                job["job_id"] = identifier
                job["state"] = "submitted"
                write_json(receipt, batch)
                previous = identifier
            else:
                previous = f"JOB_ID_{label}"
            if stage == 'sample': sample_jobs.append(previous)
        if not dry_run and commands:
            from build_dispatch import save_database_submission
            save_database_submission(path, batch)
        if dry_run:
            for command in commands: print(shlex.join(command))
        elif not commands:
            print("No pending work for this selection and endpoint.")
        return commands


def submit_named(root, name=None, config=None, metadata=None, until="database", species=None, dry_run=False, resources=None,
                 defer=False, prepare_locally=False, pilot_size=None):
    """Freeze a new build, or submit an existing name with its saved conditions."""
    root = Path(root).resolve()
    config = absolute(root, config or "config/build.yaml")
    if name is None and naming_mode(read_yaml(config)) == 'timestamp':
        target = prepare(root, None, config, metadata, defer=defer, pilot_size=pilot_size)
        print(f"Prepared build: {target}. Resume with --build {target}.", flush=True)
        return submit(target, until, absolute(root, species) if species else None, dry_run,
                      absolute(root, resources) if resources else None, defer=defer, prepare_locally=prepare_locally)
    if pilot_size is not None and name is None:
        name = str(read_yaml(config)['name']) + '_pilot'
    target = build_directory(root, name, config)
    with locked(target.parent / f".{target.name}.prepare.lock"):
        if target.exists():
            if pilot_size is not None:
                raise ValueError('pilot build already exists; resume with --build or choose a new --name')
            if not (target / "build.json").is_file():
                raise ValueError(f"existing path is not a prepared build: {target}; choose a new name")
            print(f"Using saved build: {target}. Source edits require a new name.", flush=True)
        else:
            target = prepare(root, target.name, config, metadata, defer=defer, pilot_size=pilot_size)
            print(f"Prepared build: {target}", flush=True)
    return submit(target, until, absolute(root, species) if species else None, dry_run,
                  absolute(root, resources) if resources else None, defer=defer, prepare_locally=prepare_locally)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True,
                               metavar='{plan,submit,status,export-processing,cleanup,compact,fetch-software}')
    for name in ("plan", "prepare", "fetch-software"):
        help_text = {'plan': 'Verify reusable products and preview processing counts',
                     'fetch-software': 'Check the installed MinTx and cdskit versions'}
        command = sub.add_parser(name, **({'help': help_text[name]} if name in help_text else {}))
        command.add_argument("--root", default=".")
        command.add_argument("--config", default="config/build.yaml")
        if name != "fetch-software": command.add_argument("--metadata")
        if name == "prepare": command.add_argument("--name", help="Explicit build name; otherwise follow name/name_mode in the build config")
        if name == 'plan':
            command.add_argument('--pilot-size', type=int, help='Preview an independent storage pilot (at least 10 samples)')
            # Keep the former opt-in flag compatible; plans now always verify.
            command.add_argument('--verify', action='store_true', default=True, help=argparse.SUPPRESS)
            command.add_argument('--outdir', default='reports/plan', help='Directory for detailed TSV reports (default: reports/plan)')
            command.add_argument('--split', action='store_true', help='Also write reports grouped by planned action')
    for name in ("status", "export-processing", "cleanup", "compact", "submit", "materialize", "worker", "mapping", "complete", "dispatch"):
        help_text = {'status': 'Summarize recorded progress', 'cleanup': 'Inspect or remove inactive scratch',
                     'compact': 'Archive successful native diagnostics after database verification',
                     'export-processing': 'Export sample_processing.tsv from a completed database',
                     'submit': 'Save build inputs and submit preparation'}
        command = sub.add_parser(name, **({'help': help_text[name]} if name in help_text else {}))
        command.add_argument("--build", "--dataset", dest="dataset", required=name != "submit",
                             help="Path to an already prepared build")
        if name in {'submit', 'dispatch'}: command.add_argument("--until", choices=UNTIL, default="database")
        if name in {'mapping', 'dispatch'}: command.add_argument("--execution")
        if name == 'export-processing':
            command.add_argument('--outdir', required=True, help='Directory for sample_processing.tsv')
        if name == "status":
            command.add_argument("--storage", action="store_true", help="Include storage measurements and cleanup status")
            command.add_argument('--verify', action='store_true', help='Also verify registered product checksums')
            command.add_argument('--json', action='store_true', help='Print the detailed report as JSON')
            command.add_argument('--outdir', help='Write status.tsv and failed.tsv to this directory')
            command.add_argument('--expected-samples', type=int, help='With --storage, project a verified completed build to this sample count')
        if name == 'dispatch': command.add_argument('--species-list')
        if name == "cleanup": command.add_argument("--apply", action="store_true", help="Delete inactive managed scratch; default is preview")
        if name == 'compact': command.add_argument('--apply', action='store_true', help='Commit verified diagnostic archives; default is preview')
        if name == "submit":
            command.add_argument('--pilot-size', type=int, help='Build an independent storage pilot through OrthoDB (at least 10 samples)')
            command.add_argument("--root", default=".")
            command.add_argument("--config", help="Settings for a new build; default: config/build.yaml")
            command.add_argument("--name", help="Explicit build name; otherwise follow name/name_mode in the build config")
            command.add_argument("--metadata", help="Metadata for a new build")
            command.add_argument("--resources")
            command.add_argument("--species-list")
            command.add_argument("--dry-run", action="store_true")
            command.add_argument('--prepare-locally', action='store_true',
                                 help='Prepare verified cache hits locally; otherwise prepare on the detected scheduler')
        if name == "worker":
            command.add_argument("--task-id", type=int, required=True)
            command.add_argument('--indices')
            command.add_argument('--indices-sha256')
    args = parser.parse_args()
    root = Path(getattr(args, "root", Path(__file__).resolve().parents[2])).resolve()
    with verification_cache(root / ".cache/verification.sqlite"):
        return run_command(args, parser)


def run_command(args, parser):
    if args.command in {"plan", "prepare", "fetch-software"}:
        root = Path(args.root).resolve()
        config = absolute(root, args.config)
        if args.command == "plan":
            from build_reports import print_plan, write_plan
            *_, report = plan(root, config, args.metadata, verify_files=args.verify, repair=True, pilot_size=args.pilot_size)
            directory = absolute(root, args.outdir)
            rows = write_plan(report, directory, verified=args.verify, split=args.split)
            print_plan(rows, directory)
            return int(any(r["assembly"] == "conflict" for r in report))
        if args.command == "prepare":
            print('prepare is deprecated; use submit --dry-run to save a build without submitting.', file=sys.stderr)
            print(prepare(root, args.name, config, args.metadata))
        elif args.command == "fetch-software":
            cfg, _ = settings(root, config)
            resolved, _, software_lock = resolve_software(cfg["mintx"])
            print(json.dumps(software_lock, indent=2))
    elif args.command == "status":
        from build_reports import print_progress, progress, read_context, verify_progress, write_progress
        report = progress(args.dataset, read_context(args.dataset))
        if args.verify:
            verify_progress(args.dataset, report)
        if args.storage:
            from storage_management import run_storage
            report['storage'] = run_storage(args.dataset, 'build')
            from storage_runtime import report as storage_usage
            report['storage']['usage'] = storage_usage(args.dataset, args.expected_samples)
        elif args.expected_samples is not None:
            parser.error('--expected-samples requires --storage')
        if args.outdir:
            write_progress(report, args.outdir)
        if args.json:
            print(json.dumps(report, indent=2))
        else:
            print_progress(report)
            if args.outdir: print(f'Details: {Path(args.outdir) / "status.tsv"}')
            if args.storage: print(f'Storage cleanup: {report["storage"]["state"]}')
            if args.storage:
                usage = report['storage']['usage']
                measured = usage['retained_build']
                print(f"Retained build: {measured['allocated_bytes'] / 1e9:.3f} GB / {measured['inodes']:,} unique inodes")
                if usage['projection']:
                    print(f"Projection for {usage['expected_samples']:,} samples: " + json.dumps(usage['projection']))
                print(f"Storage report: {Path(args.dataset) / 'reports/storage.json'} (sampled peaks are lower bounds)")
        return int(any(r['state'] in {'failed', 'blocked'} or r['verification'] == 'failed'
                       for r in report['samples']) or report['database']['state'] == 'failed'
                   or report['verification'].get('state') == 'failed')
    elif args.command == 'export-processing':
        from build_products import load_complete
        from sample_processing import write_summary
        data = load_complete(args.dataset, verify_files=False)
        output = Path(args.outdir) / 'sample_processing.tsv'
        if output.resolve().is_relative_to(Path(data['bundle_root']).resolve()):
            raise ValueError('export outside the immutable database directory')
        write_summary(output, data)
        print(output)
    elif args.command == "cleanup":
        from storage_management import run_storage
        report = run_storage(args.dataset, 'build', inspect=True, apply=args.apply)
        print(json.dumps(report, indent=2))
        return int(report['state'] == 'pending')
    elif args.command == 'compact':
        from build_compaction import run
        print(json.dumps(run(args.dataset, apply=args.apply), indent=2))
    elif args.command == "submit":
        if args.dataset:
            if any(value is not None for value in (args.name, args.config, args.metadata, args.pilot_size)):
                parser.error("--build cannot be combined with --name, --config, or --metadata; use --resources for retry resources")
            submit(absolute(args.root, args.dataset), args.until,
                   absolute(args.root, args.species_list) if args.species_list else None, args.dry_run,
                   absolute(args.root, args.resources) if args.resources else None, defer=True,
                   prepare_locally=args.prepare_locally)
        else:
            submit_named(args.root, args.name, args.config, args.metadata, args.until,
                         args.species_list, args.dry_run, args.resources, defer=True,
                         prepare_locally=args.prepare_locally, pilot_size=args.pilot_size)
    elif args.command == 'dispatch':
        from build_dispatch import dispatch
        dispatch(args.dataset, args.until, args.species_list,
                 args.execution)
    elif args.command == "materialize": print(materialize(args.dataset))
    elif args.command == "worker":
        task_id = args.task_id
        if args.indices:
            verify({'path': args.indices, 'sha256': args.indices_sha256})
            indices = json.loads(Path(args.indices).read_text())
            if not 1 <= task_id <= len(indices):
                raise ValueError('array task is outside its frozen sample map')
            task_id = indices[task_id - 1]
        worker(args.dataset, task_id)
    elif args.command == "complete":
        from build_products import complete
        print(complete(args.dataset))
    else: run_mapping(args.dataset, execution=args.execution)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        print(f"build: {error}", file=sys.stderr)
        sys.exit(1)
