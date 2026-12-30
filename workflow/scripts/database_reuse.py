"""Select matching completed database products and freeze them in a new build."""
import copy
import json
from pathlib import Path

from common import write_json, content_sha256
from product_storage import stage_product
from dataset_assets import (ProductIntegrityError, counts, product_file,
                            product_json, record, stage_file, stat_identity, verify, verify_many)
from mapping_tables import load_tables, reference_for, relative_file, write_tables
from portable_build import completion_path
from verification_cache import active_cache
from odb_settings import cache_namespace, matches as odb_matches

PRODUCTS = ('cds', 'busco', 'abundance', 'protein', 'translation', 'expression', 'expression_qc')
UPSTREAM = ('cds', 'busco', 'abundance', 'protein', 'translation')
SAMPLE_FIELDS = ('scientific_name', 'taxid', 'species_id', 'analysis_sample_id', 'run',
                 'private_file', 'lib_layout', 'read1_path', 'read2_path')


def indexed_product_json(entry, documents):
    """Reuse verified small JSON files while their full file identity agrees."""
    if documents is None:
        return product_json(entry, verify_files=False)
    try:
        before = stat_identity(entry['path'])
    except OSError as error:
        raise ProductIntegrityError(f'registered file unavailable: {entry["path"]}: {error}') from error
    indexed = documents.get(entry['path'], {})
    if (indexed.get('sha256') == entry['sha256'] and indexed.get('stat') == before
            and isinstance(indexed.get('value'), dict)):
        return indexed['value']
    value = product_json(entry, verify_files=False)
    if before != stat_identity(entry['path']):
        raise ProductIntegrityError(f'registered file changed while reading: {entry["path"]}')
    cache = active_cache()
    # A deferred preview may parse an unchecked file. Persist only values whose
    # bytes have already been verified, in one index per source database.
    if entry.get('stat') == before or (cache is not None and cache.matches(entry['path'], entry['sha256'], before)):
        documents[entry['path']] = {'sha256': entry['sha256'], 'stat': before, 'value': value}
    else:
        documents.pop(entry['path'], None)
    return value


def software_provenance(entry):
    """Index the software pins without repeatedly parsing historical metadata."""
    path = verify(entry)
    before = stat_identity(path)
    cache = active_cache()
    kind = 'build-software-v2'
    indexed = cache.document(path, kind, before, entry['sha256']) if cache is not None else None
    if indexed is None:
        build = json.loads(path.read_text())
        mintx = build.get('config', {}).get('mintx', {})
        indexed = {'pins': {k: mintx.get(k) for k in ('version',)},
                   'config': build.get('config'),
                   'software_lock': build.get('software_lock')}
        if before != stat_identity(path):
            raise ValueError(f'file changed while reading build provenance: {path}')
        if cache is not None:
            cache.remember_document(path, kind, before, entry['sha256'], indexed)
    return indexed


def normalize(root, value, config=None):
    if value is None:
        return []
    if value == 'auto':
        # Resolve discovery now; preparation records these sources and snapshots
        # products locally, so an existing build never changes its reuse inputs.
        from sample_processing import scientific_conditions
        value = []
        for p in sorted(Path(root, 'results').glob('*/build.json')):
            saved = json.loads(p.read_text()).get('config', {})
            if 'mintx' not in saved:
                continue
            if config is not None and scientific_conditions(saved) != scientific_conditions(config):
                continue
            value.append(str(p.parent if (p.parent / 'completed.json').is_file() else p))
    paths = [value] if isinstance(value, str) else value
    if not isinstance(paths, list) or any(not isinstance(p, str) or not p.strip() for p in paths):
        raise ValueError('reuse_from must be null, auto, a build/database path, or a list of paths')
    result = []
    for value in paths:
        path = (Path(root) / value).resolve()
        if not path.is_relative_to(Path(root).resolve()):
            raise ValueError(f'reuse_from must be inside the project for container mounts: {path}')
        if path.name == 'build.json' and path.is_file():
            pass
        elif path.is_dir() and (path / 'build.json').is_file() and not (path / 'completed.json').exists():
            path /= 'build.json'
        else:
            path = completion_path(path)
        if not path.is_relative_to(Path(root).resolve()):
            raise ValueError(f'reuse_from manifest must be inside the project: {path}')
        if str(path) not in result:
            result.append(str(path))
    return result


def validate_conditions(item, product, database, cfg):
    name = item['species']
    if database['translation'] != cfg['translation'] or database['lineage'] != cfg['busco']['lineage']:
        raise ValueError(f'reuse_from genetic code or BUSCO lineage differs: {name}')
    for key in SAMPLE_FIELDS:
        old, new = product['row'].get(key, ''), item['row'].get(key, '')
        if old and new and old != new:
            raise ValueError(f'reuse_from sample metadata differs: {name}: {key}')
    reference = product['cds']['sha256']
    if product.get('reference_id', reference) != reference:
        raise ValueError(f'reuse_from CDS reference identity differs: {name}')
    requested = item['row'].get('reference_id')
    if requested and requested != reference:
        raise ValueError(f'reuse_from reference_id differs: {name}')
    from sample_processing import scientific_conditions
    processing = product.get('processing') or {}
    compatibility = processing.get('compatibility')
    if compatibility != scientific_conditions(cfg) or not compatibility:
        raise ValueError(f'incompatible MinTx product for {name}, rebuild from reads')


def validate_screened(item, sample, database, cfg):
    """Audit the three published MinTx products for a sample excluded before mapping."""
    from sample_processing import native_processing
    stages = sample['products']
    reference = stages['reference']
    validate_conditions(item, dict(row=sample['row'], cds=reference['cds'],
                                   reference_id=reference['reference_id'],
                                   processing=native_processing(stages)), database, cfg)
    counts(stages['busco']['counts'])
    for stage, field in [('reference', 'cds'), ('busco', 'full'), ('quant', 'abundance')]:
        if stages[stage]['reference_id'] != reference['reference_id']:
            raise ValueError(f"screened sample CDS identity differs: {item['species']}")
        verify(stages[stage][field])


def validate_product(item, product, database, tables, cfg, verify_files=True, mapping_root=None,
                     json_documents=None, check_files=True):
    validate_conditions(item, product, database, cfg)
    name, reference = item['species'], product['cds']['sha256']
    if check_files:
        for key in (PRODUCTS if tables is not None else UPSTREAM):
            product_file(product[key], verify_files)
    counts(product['counts'])
    translation = indexed_product_json(product['translation'], json_documents)
    if (translation['cds']['sha256'] != reference or
            translation['protein']['sha256'] != product['protein']['sha256'] or
            translation['translation_table'] != cfg['translation']['table'] or
            product['odb_species'] != item['odb_species']):
        raise ValueError(f'reuse_from translation identity differs: {name}')
    if tables is None:
        return None, translation
    mapping = tables['tables'][name]
    if (mapping['protein_sha256'] != content_sha256(product['protein']) or
            mapping['odb_species'] != item['odb_species']):
        raise ValueError(f'reuse_from translation/mapping identity differs: {name}')
    root = mapping_root if mapping_root is not None else Path(database['mapping']['path']).parent.resolve()
    table = relative_file(root, mapping['table'], resolved_root=root)
    if check_files:
        product_file(table, verify_files)
    qc = indexed_product_json(product['expression_qc'], json_documents)
    if (qc.get('species') != name or qc.get('run') != item['row']['run'] or
            qc.get('multimap') != 'error' or
            qc.get('abundance', {}).get('sha256') != product['abundance']['sha256'] or
            qc.get('mapping_table', {}).get('sha256') != table['sha256'] or
            qc.get('expression', {}).get('sha256') != product['expression']['sha256']):
        raise ValueError(f'reuse_from expression identity differs: {name}')
    return dict(mapping, table=table, reference_sha256=reference_for(tables, name)), translation


def compatible_identity(first, second):
    """Compare shared upstream products before preferring an up-to-date mapping."""
    if any(first[key] != second[key] for key in ('counts', 'conditions')):
        return False
    if any(first['files'][key] != second['files'][key] for key in ('cds', 'busco', 'abundance', 'protein')):
        return False
    if first['mapping'] is not None and second['mapping'] is not None:
        if first['mapping'] != second['mapping'] or first['files']['expression'] != second['files']['expression']:
            return False
    return True


def select(paths, items, cfg, verify_files=True, rebuilds=None):
    """Find completed database products and checkpoints matching the requested samples."""
    from build_products import load_complete
    if not items:
        return {}, {}, []
    wanted = {item['species']: item for item in items}
    selected, errors, sources = {}, {}, []
    stage_paths = [path for path in paths if Path(path).name == 'build.json']
    database_sources = {path: record(path) for path in paths if path not in stage_paths}
    databases = {path: load_complete(path, verify_files=False) for path in database_sources}
    wanted_runs = {item['row']['run'] for item in items}
    candidates_by_path = {}
    for path, data in databases.items():
        matches, seen_runs = [], set()
        for name, product in data['products'].items():
            run = product['row']['run']
            if run not in wanted_runs:
                continue
            if run in seen_runs:
                raise ValueError(f'reuse_from database contains duplicate run: {run}: {path}')
            seen_runs.add(run)
            item = wanted.get(name)
            if item is not None and all(product['row'].get(key) == item['row'].get(key)
                                        for key in SAMPLE_FIELDS[:5]):
                matches.append(name)
        candidates_by_path[path] = sorted(matches)
    relevant = {path: data for path, data in databases.items() if candidates_by_path[path]}
    snapshots = {path: load_tables(verify(data['mapping']), verify_files=False)
                 for path, data in relevant.items() if odb_matches(data['odb'], cfg['odb'])}
    if snapshots:
        if any((table['version'], table['node']) != (cfg['odb'].get('version', 'v12'), cfg['odb']['ncbi_tax_id'])
               for table in snapshots.values()):
            raise ValueError('reuse_from mapping version/node differs from database manifest')
        if any(data['odb'].get('reference_sha256') and snapshots[path].get('reference_sha256s') !=
               [data['odb']['reference_sha256']] for path, data in relevant.items() if path in snapshots):
            raise ValueError('reuse_from reference checksum differs from database manifest')
    for path in paths:
        if path in stage_paths:
            continue
        source = database_sources[path]
        data = databases[path]
        verify(source)
        sources.append(source)
        cache = active_cache()
        json_index_kind = 'reuse-product-json-v1'
        indexed = cache.document(path, json_index_kind, source['stat'], source['sha256']) if cache else None
        json_documents = dict(indexed or {}) if cache else None
        names = candidates_by_path[path]
        if not names:
            continue
        software_lock, source_config = None, None
        provenance = Path(data['bundle_root']) / 'provenance/build.json'
        inventory = {entry['path']: entry for entry in data['files']}
        if str(provenance) in inventory:
            build = software_provenance(inventory[str(provenance)])
            source_config = build.get('config')
            if all(value == cfg['mintx'].get(k) for k, value in build['pins'].items()):
                software_lock = build['software_lock']
        tables = snapshots.get(path)
        mapping_root = Path(data['mapping']['path']).parent.resolve()
        candidates = []
        for name in names:
            if name in errors:
                continue
            try:
                from sample_processing import completed_processing
                product = dict(data['products'][name])
                product['processing'] = completed_processing(product, source_config)
                validate_conditions(wanted[name], product, data, cfg)
                mapping = tables['tables'][name] if tables is not None else None
                if mapping is not None:
                    mapping = dict(mapping, table=relative_file(mapping_root, mapping['table'], resolved_root=mapping_root))
                candidates.append((name, product, mapping))
            except ProductIntegrityError as error:
                if rebuilds is None or wanted[name]['row'].get('reference_id'):
                    errors[name] = str(error)
                else:
                    rebuilds[name] = str(error)
                selected.pop(name, None)
            except (ValueError, OSError, KeyError) as error:
                errors[name] = str(error)
                selected.pop(name, None)
        failures = {}
        if verify_files:
            entries = [(name, entry) for name, product, mapping in candidates
                       for entry in [*(product[key] for key in (PRODUCTS if mapping is not None else UPSTREAM)),
                                     *([mapping['table']] if mapping is not None else [])]]
            for (name, _), error in zip(entries, verify_many(entry for _, entry in entries)):
                if error is not None:
                    failures.setdefault(name, error)
        for name, product, mapping in candidates:
            try:
                if name in failures:
                    raise failures[name]
                mapping, translation = validate_product(wanted[name], product, data, tables if mapping else None, cfg, False,
                                                        mapping_root=mapping_root, json_documents=json_documents,
                                                        check_files=False)
                identity = {'files': {k: content_sha256(product[k]) for k in
                                     (('cds', 'busco', 'abundance', 'protein') if mapping is None else
                                      ('cds', 'busco', 'abundance', 'protein', 'expression'))},
                            'mapping': mapping['table']['sha256'] if mapping else None, 'counts': product['counts'],
                            'conditions': {stage: product.get('conditions', {}).get(stage) for stage in ('assembly', 'busco', 'quant')},
                            'reference': [mapping['reference_sha256']] if mapping and mapping['reference_sha256'] else []}
                previous = selected.get(name)
                if previous and not compatible_identity(previous['identity'], identity):
                    raise ValueError(f'conflicting reuse_from databases for {name}: {previous["source"]["path"]} and {path}')
                if (not previous or (mapping is not None and previous.get('reuse_mapping') is False)
                        or (mapping is not None and not previous['identity']['reference'] and identity['reference'])):
                    selected[name] = {'product': product, 'mapping': mapping, 'translation': translation,
                                      'identity': identity, 'source': source, 'software_lock': software_lock,
                                      'reuse_mapping': mapping is not None}
            except ProductIntegrityError as error:
                if rebuilds is None or wanted[name]['row'].get('reference_id'):
                    errors[name] = str(error)
                else:
                    rebuilds[name] = str(error)
                selected.pop(name, None)
            except (ValueError, OSError, KeyError) as error:
                errors[name] = str(error)
                selected.pop(name, None)
        if cache and json_documents != (indexed or {}):
            cache.remember_document(path, json_index_kind, source['stat'], source['sha256'], json_documents)
    from build_stage_reuse import merge, select as select_stages
    from sample_processing import native_processing, scientific_conditions
    for path, database in databases.items():
        for name, old in database.get('screened', {}).items():
            if name not in wanted or name in errors:
                continue
            if any(old['row'].get(k, '') != wanted[name]['row'].get(k, '') for k in SAMPLE_FIELDS):
                continue
            stages = old['products']
            processing = native_processing(stages)
            if not processing or processing.get('compatibility') != scientific_conditions(cfg):
                continue
            if wanted[name]['row'].get('reference_id') not in ('', None, stages['reference']['reference_id']):
                continue
            for stage, field in [('reference', 'cds'), ('quant', 'abundance'), ('busco', 'full')]:
                product_file(stages[stage][field], verify_files)
            merge(selected, name, dict(kind='stages', products=stages, row=old['row'],
                                       source=database_sources[path], processing=processing))
    select_stages(stage_paths, items, cfg, selected, errors, sources,
                  verify_files=verify_files, rebuilds=rebuilds)
    if rebuilds is not None:
        for name in selected:
            rebuilds.pop(name, None)
    return selected, errors, sources


def stage(staging, target, selected, cfg, progress=None):
    """Snapshot validated products locally so retries do not depend on source databases."""
    from aggregate_tpm import cache_identity
    base = Path(staging) / 'work/cache'
    final = Path(target) / 'work/cache'
    import build_screen
    if build_screen.enabled(cfg):
        build_screen.stage_sources(base, final, cfg)
    tables = {}
    references = set()
    files = {}

    def saved(entry, relative):
        path = base / relative
        save = stage_product if relative.name in ('abundance.tsv.gz', 'protein.fa.gz', 'tpm.tsv.gz') else stage_file
        saved = save(entry, path, final / relative)
        files[name].append(saved)
        return saved

    for index, (name, chosen) in enumerate(selected.items(), 1):
        files[name] = []
        if chosen.get('kind') == 'stages':
            from build_stage_reuse import stage as stage_products
            files[name] = stage_products(staging, target, name, chosen, cfg)
            if progress:
                progress(index, len(selected))
            continue
        product = chosen['product']
        row = product['row']
        refid = product['cds']['sha256']
        prefix = Path('products') / name / refid
        cds = saved(product['cds'], prefix / 'cds.fa.gz')
        full = saved(product['busco'], prefix / ('busco.tsv.gz' if product['busco']['path'].endswith('.gz') else 'busco.tsv'))
        abundance = saved(product['abundance'], prefix / 'abundance.tsv.gz')
        def provenance(stage):
            return {'source': 'database', 'database': chosen['source'],
                    'condition': product.get('conditions', {}).get(stage),
                    'accepted_condition': cfg['conditions'][stage],
                    'processing': copy.deepcopy(product.get('processing')),
                    'raw_inputs': product.get('raw_inputs', {})}
        write_json(base / prefix / 'reference.json', {'schema_version': 2, 'species': name,
                   'taxid': row['taxid'], 'species_id': row['species_id'], 'run': row['run'],
                   'reference_id': refid, 'cds': cds, 'provenance': provenance('assembly')})
        write_json(base / prefix / 'busco.json', {'schema_version': 1, 'reference_id': refid,
                   'lineage': cfg['busco']['lineage'], 'counts': product['counts'], 'full': full,
                   'short': None, 'provenance': provenance('busco')})
        write_json(base / prefix / 'quant' / (row['run'] + '.json'), {'schema_version': 1,
                   'reference_id': refid, 'run': row['run'], 'abundance': abundance,
                   'sample': {k: row.get(k, '') for k in SAMPLE_FIELDS[5:]}, 'provenance': provenance('quant')})
        protein_dir = Path('proteins') / refid / f'table_{cfg["translation"]["table"]}'
        protein = saved(product['protein'], protein_dir / 'protein.fa.gz')
        info = chosen['translation']
        write_json(base / protein_dir / 'receipt.json', {'schema_version': 1, 'cds_sha256': refid,
                   'translation_table': cfg['translation']['table'], 'seqkit': info['seqkit'],
                   'sequences': info['sequences'], 'protein': dict(protein, path='protein.fa.gz')})
        if chosen.get('reuse_mapping') is False:
            for relative in (prefix / 'reference.json', prefix / 'busco.json',
                             prefix / 'quant' / (row['run'] + '.json'), protein_dir / 'receipt.json'):
                files[name].append(dict(record(base / relative), path=str(final / relative)))
            if progress:
                progress(index, len(selected))
            continue
        tables[name] = chosen['mapping']
        references.update(chosen['identity']['reference'])
        identity = cache_identity({'species': name, 'run': row['run']}, abundance, chosen['mapping']['table'])
        expression_dir = Path('expression') / identity
        expression = saved(product['expression'], expression_dir / 'tpm.tsv.gz')
        qc = copy.deepcopy(json.loads(verify(product['expression_qc']).read_text()))
        qc.update(abundance=abundance, expression=expression)
        qc['mapping_table'] = dict(chosen['mapping']['table'],
            path=str(final / 'odb' / cache_namespace(cfg['odb']) / 'reused/species' / (product['odb_species'] + '.tsv.gz')))
        write_json(base / expression_dir / 'qc.json', qc)
        qc_entry = record(base / expression_dir / 'qc.json')
        write_json(base / expression_dir / 'receipt.json', {'identity': identity,
            'files': {'tpm.tsv.gz': dict(expression, path='tpm.tsv.gz'), 'qc.json': dict(qc_entry, path='qc.json')},
            'reused_from': chosen['source']})
        for relative in (prefix / 'reference.json', prefix / 'busco.json', prefix / 'quant' / (row['run'] + '.json'),
                         protein_dir / 'receipt.json', expression_dir / 'qc.json', expression_dir / 'receipt.json'):
            files[name].append(dict(record(base / relative), path=str(final / relative)))
        if progress:
            progress(index, len(selected))
    if tables:
        snapshot = write_tables(base / 'odb' / cache_namespace(cfg['odb']) / 'reused', tables,
                                version=cfg['odb'].get('version', 'v12'), node=cfg['odb']['ncbi_tax_id'], references=references)
        saved_tables = load_tables(snapshot, verify_files=False)
        destination = final / 'odb' / cache_namespace(cfg['odb']) / 'reused'
        for name, table in saved_tables['tables'].items():
            files[name].append(relative_file(destination, table['table']))
    return files
