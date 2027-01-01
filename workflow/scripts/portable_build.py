"""Self-contained completed products with paths relative to their manifest."""
import copy
import json
import os
import shutil
import tempfile
from collections import OrderedDict
from pathlib import Path

from common import write_json, write_tsv, content_sha256, protein_provenance
from plot_gene_counts import TABLE as GENE_COUNTS, database_figures
from product_storage import stage_product
from dataset_assets import digest, record, stage_file, stat_identity, verify, verify_many
from verification_cache import active_cache, compact_rows, expand_rows

PRODUCT_FILES = ('cds', 'busco', 'abundance', 'protein', 'translation', 'expression', 'expression_qc')
_MANIFESTS = OrderedDict()
_INDEX_KIND = 'completed-manifest-v1'


def manifest_data(path, consume=False, validate=False):
    """Reuse the resolver's parsed JSON; consume it before exposing mutable products."""
    path = Path(path).resolve()
    identity = stat_identity(path)
    previous = _MANIFESTS.pop(str(path), None)
    cache = active_cache()
    checked = False
    if previous is not None and previous[0] == identity:
        data = previous[1]
        checked = previous[2]
    else:
        indexed = cache.document(path, _INDEX_KIND, identity) if cache is not None else None
        data = None
        if indexed is not None:
            try:
                data = indexed['data']
                products = list(data['products'].values())
                rows = expand_rows(indexed['columns'], [p['row'] for p in products])
                for product, row in zip(products, rows):
                    product['row'] = row
                checked = True
            except (KeyError, TypeError, IndexError):
                data = None
        if data is None:
            data = json.loads(path.read_text())
            checked = False
        if identity != stat_identity(path):
            raise ValueError(f'file changed while reading database manifest: {path}')
    if validate:
        if data.get('kind') != 'completed_build' or data.get('schema_version') != 6:
            raise ValueError('unsupported database format: expected schema 6; prepare a new build from metadata')
        if not checked:
            if digest({k: v for k, v in data.items() if k != 'sha256'}) != data.get('sha256'):
                raise ValueError('build completion record changed')
            checked = True
            if cache is not None:
                columns, rows = compact_rows(p['row'] for p in data['products'].values())
                compact = dict(data, products={name: dict(product, row=row)
                               for (name, product), row in zip(data['products'].items(), rows)})
                if identity != stat_identity(path):
                    raise ValueError(f'file changed while reading database manifest: {path}')
                cache.remember_document(path, _INDEX_KIND, identity, data['sha256'],
                                        {'columns': columns, 'data': compact})
    if not consume:
        _MANIFESTS[str(path)] = (identity, data, checked)
        while len(_MANIFESTS) > 2:
            _MANIFESTS.popitem(last=False)
    return data


def inside_bundle(root, relative, resolved_root=None):
    relative = Path(relative)
    if relative.is_absolute() or '..' in relative.parts or relative == Path('.'):
        raise ValueError(f'invalid relative product path: {relative}')
    path = (root / relative).resolve()
    if not path.is_relative_to(resolved_root if resolved_root is not None else root.resolve()):
        raise ValueError(f'product path escapes bundle: {relative}')
    return path


def completion_path(path):
    path = Path(path).resolve()
    if path.is_dir():
        if (path / 'manifest.json').is_file():
            path /= 'manifest.json'
        elif (path / 'completed.json').is_file():
            path /= 'completed.json'
        else:
            path /= 'database/manifest.json'
    if not path.is_file():
        raise ValueError(f'build is incomplete: missing {path}; finish build through database first')
    data = manifest_data(path)
    if data.get('kind') == 'completed_build_pointer':
        if data.get('schema_version') != 1 or digest({k:v for k,v in data.items() if k != 'sha256'}) != data.get('sha256'):
            raise ValueError('build completion record changed')
        entry = dict(data['manifest'], path=str(inside_bundle(path.parent, data['manifest']['path'])))
        path = verify(entry)
    return path


def load_products(path, data, verify_files=True):
    """Bind portable paths at read time; the on-disk manifest stays unchanged."""
    root = Path(path).resolve().parent
    # Metadata rows can be large; copy only records whose paths are rebound.
    bound = dict(data)
    bound['files'] = [dict(entry) for entry in data['files']]
    bound['products'] = {species:dict(product) for species,product in data['products'].items()}
    files = {}
    for entry in bound['files']:
        relative = entry['path']
        if relative in files:
            raise ValueError('duplicate product manifest path')
        entry['path'] = str(inside_bundle(root, relative, resolved_root=root))
        files[relative] = entry

    def bind(entry):
        stored = files.get(entry['path'])
        if stored is None or any(entry.get(k) != stored.get(k) for k in ('sha256', 'bytes', 'content_sha256')):
            raise ValueError('product is absent from manifest inventory')
        return copy.deepcopy(stored)

    if data.get('taxonomy_screen'):
        from build_screen import FILES
        if any(f'qc/taxonomy/{name}' not in files for name in FILES):
            raise ValueError('incomplete taxonomy screen in database')
    bound['mapping'] = bind(bound['mapping'])
    bound['screened'] = copy.deepcopy(data.get('screened', {}))
    for species, rejected in bound['screened'].items():
        if species in bound['products'] or rejected['row']['analysis_sample_id'] != species:
            raise ValueError('invalid screened sample identity')
        for stage, field in [('reference', 'cds'), ('quant', 'abundance'), ('busco', 'full')]:
            stage_data = rejected['products'][stage]
            stage_data[field] = bind(stage_data[field])
    for species, product in bound['products'].items():
        from sample_identity import annotate
        product['row'] = dict(product['row'])
        if annotate(product['row']) != product['row'] or product['row']['analysis_sample_id'] != species:
            raise ValueError('product sample identity differs from metadata')
        for key in PRODUCT_FILES:
            if key not in product: raise ValueError(f'incomplete database product: {species}: {key}')
            product[key] = bind(product[key])
    for required in ('metadata.tsv', 'busco/summary.tsv', 'excluded_accessions.tsv', 'excluded_runs.tsv'):
        if required not in files: raise ValueError(f'incomplete product bundle: {required}')
    if data.get('tpm', {}).get('multimap') != 'error':
        raise ValueError('database TPM policy must be error')
    if verify_files:
        for error in verify_many(bound['files']):
            if error is not None:
                raise error
    bound['input'] = str(root)
    bound['bundle_root'] = str(root)
    return bound


def input_entries(completed):
    root = Path(completed['input'])
    for entry in completed['files']:
        path = Path(entry['path'])
        if not path.is_relative_to(root): continue
        relative = path.relative_to(root)
        if str(relative) in {'metadata.tsv', GENE_COUNTS} or relative.parts[0] in {'cds', 'busco', 'quant'}:
            yield entry, relative


def publish_products(build, data):
    """Publish a relocatable bundle after the ordinary completion checks pass."""
    from build_products import load_complete
    build = Path(build).resolve()
    target = build / 'database'
    if target.exists():
        existing = load_complete(target)
        if existing['build_id'] != data['build_id']:
            raise ValueError('existing products belong to a different build')
        if any(existing[key] != data[key] for key in ('lineage', 'translation', 'odb', 'excluded_runs')):
            raise ValueError('existing products have different build settings')
        if existing.get('completeness_threshold') != data.get('completeness_threshold'):
            raise ValueError('existing database has a different completeness threshold')
        if set(existing.get('screened', {})) != set(data.get('screened', {})):
            raise ValueError('existing database has different screened samples')
        for name, sample in data.get('screened', {}).items():
            previous = existing['screened'][name]
            if sample['row'] != previous['row'] or any(
                    content_sha256(sample['products'][key][field]) != content_sha256(previous['products'][key][field])
                    for key, field in [('reference', 'cds'), ('quant', 'abundance'), ('busco', 'full')]):
                raise ValueError('existing screened sample products differ')
        previous = {Path(e['path']).name: e['sha256'] for e in existing['files']
                    if Path(e['path']).parent == target / 'qc/taxonomy'}
        current = {k: v['sha256'] for k, v in data.get('taxonomy_screen', {}).get('entries', {}).items()}
        if previous != current:
            raise ValueError('existing database has different taxonomy evidence')
        if existing.get('tpm') != data.get('tpm'):
            raise ValueError('existing database has a different TPM policy')
        if set(existing['products']) != set(data['products']):
            raise ValueError('existing products differ from completed build')
        for species, product in data['products'].items():
            if any(product.get(key) != existing['products'][species].get(key) for key in ('row', 'conditions')):
                raise ValueError('existing products have different metadata or conditions')
            for key in ('cds', 'busco', 'abundance', 'protein', 'expression'):
                if content_sha256(product[key]) != content_sha256(existing['products'][species][key]):
                    raise ValueError('existing products differ from completed build')
            if product['translation']['sha256'] != existing['products'][species]['source_translation_sha256']:
                raise ValueError('existing translation differs from completed build')
            if product['expression_qc']['sha256'] != existing['products'][species]['source_expression_qc_sha256']:
                raise ValueError('existing expression QC differs from completed build')
        from mapping_tables import load_tables
        old_tables = load_tables(existing['mapping']['path'])['tables']
        new_tables = load_tables(data['mapping']['path'])['tables']
        if {s:e['table']['sha256'] for s,e in old_tables.items()} != {s:e['table']['sha256'] for s,e in new_tables.items()}:
            raise ValueError('existing mapping differs from completed build')
        return target / 'manifest.json'
    staging = Path(tempfile.mkdtemp(prefix='.' + target.name + '-', dir=build))
    files = {}

    def add(entry, relative):
        relative = Path(relative)
        destination = staging / relative
        save = stage_product if relative.parts[0] in {'quant', 'proteins', 'expression'} and relative.suffix == '.gz' else stage_file
        saved = dict(save(entry, destination, target / relative), path=str(relative))
        files[str(relative)] = saved
        return copy.deepcopy(saved)

    def created(relative):
        saved = dict(record(staging / relative), path=str(relative))
        files[str(relative)] = saved
        return copy.deepcopy(saved)

    try:
        for entry, relative in input_entries(data):
            if relative.parts[0] == 'quant' and relative.suffix != '.gz':
                relative = Path(str(relative) + '.gz')
            add(entry, relative)
        for name in ('source_metadata.tsv', 'excluded_accessions.tsv'):
            source = build / name
            if source.exists(): add(record(source), name)
        if 'excluded_accessions.tsv' not in files:
            write_tsv(staging / 'excluded_accessions.tsv', ['accession', 'reason'], [])
            created('excluded_accessions.tsv')
        # Verification can exclude TaxIDs after the prepared report was frozen.
        exclusion_fields = ['species', 'run', 'reason']
        write_tsv(staging / 'excluded_runs.tsv', exclusion_fields,
                  [{key: row.get(key, '') for key in exclusion_fields} for row in data.get('excluded_runs', [])])
        created('excluded_runs.tsv')
        # These are historical records; their original paths are never dereferenced.
        for name in ('build.json', 'pipeline.yaml', 'checksums.json', 'reuse.json', 'metadata_provenance.json',
                     'taxonomy_selection.json', 'taxonomy_selection.tsv', 'taxonomy_excluded_runs.tsv'):
            source = build / name
            if name == 'build.json' and (build / 'runtime.json').is_file():
                from dataset import load
                add(record(source), Path('provenance/prepared_build.json'))
                relative = Path('provenance') / name
                write_json(staging / relative, load(build))
                created(relative)
                add(record(build / 'runtime.json'), Path('provenance/runtime.json'))
            elif name == 'checksums.json' and (build / 'runtime.json').is_file():
                add(record(source), Path('provenance/prepared_checksums.json'))
                hashes = json.loads(source.read_text())
                hashes['build.json'] = files['provenance/build.json']['sha256']
                relative = Path('provenance') / name
                write_json(staging / relative, hashes)
                created(relative)
            elif source.exists():
                add(record(source), Path('provenance') / name)
        pin = build / 'work/mapping/odb_reference_pin.json'
        if pin.is_file():
            add(record(pin), Path('provenance/odb_reference_pin.json'))
        products = copy.deepcopy(data['products'])
        gene_counts = []
        for species, product in products.items():
            for key in ('cds', 'busco', 'abundance'):
                relative = Path(product[key]['path']).relative_to(data['input'])
                if key == 'abundance' and relative.suffix != '.gz':
                    relative = Path(str(relative) + '.gz')
                product[key] = copy.deepcopy(files[str(relative)])
            protein_relative = Path('proteins') / Path(product['protein']['path']).name
            if protein_relative.suffix != '.gz':
                protein_relative = Path(str(protein_relative) + '.gz')
            product['protein'] = add(product['protein'], protein_relative)
            product['source_translation_sha256'] = product['translation']['sha256']
            translation = json.loads(verify(product['translation']).read_text())
            translation['cds'] = {k:v for k,v in product['cds'].items() if k != 'stat'}
            translation['protein'] = {k:v for k,v in product['protein'].items() if k != 'stat'}
            translation_relative = protein_provenance(protein_relative)
            write_json(staging / translation_relative, translation)
            product['translation'] = created(translation_relative)
            run = product['row']['run']
            relative = Path('expression/runs') / f'{run}.tsv.gz'
            product['expression'] = add(product['expression'], relative)
            product['source_expression_qc_sha256'] = product['expression_qc']['sha256']
            qc = json.loads(verify(product['expression_qc']).read_text())
            gene_counts.append({key: qc[key] for key in ('run', 'targets', 'mapped_targets')})
            qc['abundance'] = {k:v for k,v in product['abundance'].items() if k != 'stat'}
            qc['expression'] = {k:v for k,v in product['expression'].items() if k != 'stat'}
            qc['mapping_table']['path'] = f"odb/species/{product['odb_species']}.tsv.gz"
            qc['mapping_table'].pop('stat', None)
            relative = relative.parent / f'{run}.qc.json'
            write_json(staging / relative, qc)
            product['expression_qc'] = created(relative)
        for relative in database_figures(staging, gene_counts):
            created(relative)
        from mapping_tables import load_tables, relative_file, write_tables
        source_mapping = verify(data['mapping'])
        snapshot = load_tables(source_mapping)
        entries = {name:dict(entry, table=relative_file(source_mapping.parent, entry['table']))
                   for name,entry in snapshot['tables'].items()}
        mapping_path = write_tables(staging / 'odb', entries, snapshot['version'], snapshot['node'],
                                    snapshot.get('qc'), snapshot.get('reference_sha256s', []))
        published = load_tables(mapping_path, verify_files=False)
        for entry in published['tables'].values():
            relative = 'odb/' + entry['table']['path']
            files[relative] = dict(entry['table'], path=relative)
        mapping = created('odb/snapshot.json')
        portable = {k:copy.deepcopy(data[k]) for k in
                    ('kind','build_id','created_at','fields','translation','lineage','odb','excluded_runs')}
        for key in ('dataset_name', 'name_mode', 'prepared_at', 'completed_at', 'metadata_history'):
            if key in data:
                portable[key] = copy.deepcopy(data[key])
        if data.get('taxonomy_screen'):
            screen = dict(data['taxonomy_screen'])
            for name, entry in screen.pop('entries').items():
                add(entry, Path('qc/taxonomy') / name)
            portable['taxonomy_screen'] = screen
        portable['tpm'] = copy.deepcopy(data['tpm'])
        if 'completeness_threshold' in data:
            portable['completeness_threshold'] = data['completeness_threshold']
            qc = Path(data.get('bundle_root', build)) / 'qc/completeness.tsv'
            add(record(qc), 'qc/completeness.tsv')
        portable['screened'] = copy.deepcopy(data.get('screened', {}))
        for species, rejected in portable['screened'].items():
            for stage, field in [('reference', 'cds'), ('quant', 'abundance'), ('busco', 'full')]:
                product = rejected['products'][stage]
                entry = product[field]
                suffix = '.gz' if entry['path'].endswith('.gz') else ''
                product[field] = add(entry, Path('screened') / species / (field + suffix))
        from sample_processing import write_summary
        write_summary(staging / 'sample_processing.tsv', dict(data, products=products))
        created('sample_processing.tsv')
        portable.update(schema_version=data["schema_version"], products=products, mapping=mapping, files=list(files.values()))
        portable['sha256'] = digest(portable)
        write_json(staging / 'manifest.json', portable)
        load_complete(staging)
        os.rename(staging, target)
    finally:
        if staging.exists(): shutil.rmtree(staging)
    return target / 'manifest.json'


def publish_pointer(build, manifest):
    build = Path(build).resolve()
    data = {'schema_version':1, 'kind':'completed_build_pointer',
            'manifest':dict(record(manifest), path=str(Path(manifest).relative_to(build)))}
    data['sha256'] = digest(data)
    write_json(build / 'completed.json', data)
    return build / 'completed.json'
