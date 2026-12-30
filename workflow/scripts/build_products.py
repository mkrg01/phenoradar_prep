#!/usr/bin/env python3
"""Publish verified species products and expose selected tables to analyses."""
import argparse
import json
from pathlib import Path

from common import now, read_tsv, write_json, existing_product, protein_provenance, content_sha256
from product_storage import product_record, stage_product
from dataset_assets import locked, record, verify
from mapping_tables import load_tables, protein_record, reference_for, relative_file, subset
from layout import run_layout
from build_versioning import publish_latest
from odb_settings import identity as odb_identity


def load_complete(path, verify_files=True):
    from portable_build import completion_path, load_products, manifest_data
    path = completion_path(path)
    data = manifest_data(path, consume=True, validate=True)
    return load_products(path, data, verify_files=verify_files)


def complete(path):
    from dataset import load, materialize, item_products
    from portable_build import publish_products, publish_pointer
    path = Path(path).resolve()
    with locked(path / '.complete.lock'):
        target = path / 'completed.json'
        if target.exists():
            publish_latest(path, load_complete(target))
            return target
        manifest = load(path, check_code=True)
        inputs = materialize(path)
        results = Path(manifest['root']) / run_layout(manifest['analysis'])[0]
        mapping = results / 'orthogroups/mapping/snapshot.json'
        if not mapping.is_file(): raise ValueError(f'build mapping incomplete: missing {mapping}')
        tables = load_tables(mapping)
        samples = read_tsv(results / 'metadata/samples.tsv')
        input_receipt = json.loads((path / 'input_receipt.json').read_text())
        names = set(input_receipt['species'])
        screened = {}
        if len(samples) != len(names) or {r['species'] for r in samples} != names or set(tables['tables']) != names:
            raise ValueError('build mapping does not cover the complete metadata species set')
        odb = manifest['analysis']['odb']
        if tables['node'] != odb['ncbi_tax_id'] or tables['version'] != odb.get('version', 'v12'):
            raise ValueError('mapping reference differs from build')
        references = tables.get('reference_sha256s', [])
        odb_record = odb_identity(odb)
        if len(references) == 1 and all(reference_for(tables, name) for name in names):
            odb_record['reference_sha256'] = references[0]
        pin = Path(manifest['root']) / run_layout(manifest['analysis'])[1] / 'odb_reference_pin.json'
        if pin.is_file():
            from odb_settings import pin_reference
            pinned = pin_reference(pin, tables['version'], tables['node'])
            if pinned.get('reference_sha256') and pinned['reference_sha256'] not in references:
                raise ValueError('completed mapping differs from pinned OrthoDB reference')
        sample_map = {r['species']:r for r in samples}
        input_files = json.loads((path / 'input_receipt.json').read_text())['files']
        inventory = {entry['path']:entry for entry in input_files}
        products = {}
        from sample_processing import native_processing
        for item in manifest['items']:
            species = item['species']; run = item['row']['run']
            product = item_products(manifest, item)
            if species not in names:
                screened[species] = {'row': item['row'], 'products': product}
                continue
            odb_species = species.replace('-', '_')
            protein = existing_product(results / 'proteins' / f'{odb_species}_protein.fa')
            provenance = protein_provenance(protein)
            translation = json.loads(provenance.read_text())
            protein_entry = protein_record(protein)
            if (translation['cds']['sha256'] != product['reference']['cds']['sha256'] or
                translation['protein']['sha256'] != protein_entry['sha256'] or
                translation['translation_table'] != manifest['analysis']['translation']['table'] or
                content_sha256(protein_entry) != tables['tables'][species]['protein_sha256']):
                raise ValueError(f'build translation differs from reference: {species}')
            if sample_map[species]['run'] != run: raise ValueError(f'mapping run differs: {species}')
            products[species] = {'row':item['row'], 'reference_id':product['reference']['reference_id'],
                'processing': native_processing(product, manifest),
                'odb_species':odb_species, 'counts':product['busco']['counts'],
                'conditions':{stage:product[key].get('provenance', {}).get('condition')
                              for stage,key in [('assembly','reference'),('busco','busco'),('quant','quant')]},
                'raw_inputs':product['quant'].get('provenance', {}).get('raw_inputs', {}),
                'cds':inventory[str(inputs / 'cds' / f'{species}_longestCDS.fa.gz')],
                'busco':inventory[str(inputs / 'busco/full' / f'{species}.busco.full.tsv')],
                'abundance':inventory[str(existing_product(inputs / 'quant' / species / run / f'{run}_abundance.tsv'))],
                'protein':protein_entry, 'translation':record(provenance)}
            expression = existing_product(results / 'orthogroups/expression/runs' / f'{run}.tsv')
            qc_path = expression.parent / f'{run}.qc.json'
            if not expression.is_file() or not qc_path.is_file():
                raise ValueError(f'build expression incomplete: {run}; run the database target before complete')
            expression_entry = product_record(expression)
            qc = json.loads(qc_path.read_text())
            expected_table = tables['tables'][species]['table']
            if (qc.get('species') != species or qc.get('run') != run or
                qc.get('multimap') != 'error' or
                qc.get('abundance', {}).get('sha256') != products[species]['abundance']['sha256'] or
                qc.get('mapping_table', {}).get('sha256') != expected_table['sha256'] or
                qc.get('expression', {}).get('sha256') != expression_entry['sha256']):
                raise ValueError(f'build expression differs from inputs: {species}')
            products[species].update(expression=expression_entry, expression_qc=record(qc_path),
                                     phenoradar_prep_version=qc.get('phenoradar_prep_version', 'unknown'))
        files = [*input_files, record(mapping), record(results / 'metadata/samples.tsv')]
        files.extend(relative_file(mapping.parent, e['table']) for e in tables['tables'].values())
        files.extend(manifest['auxiliary'].values())
        files.extend(record(path / n) for n in ('build.json','pipeline.yaml','checksums.json','metadata.tsv'))
        for p in products.values(): files.extend([p['protein'], p['translation']])
        completed_at = now()
        data = {'schema_version':6, 'kind':'completed_build', 'build_id':manifest['name'], 'created_at':completed_at,
                'dataset_name':manifest.get('dataset_name', manifest['name']),
                'name_mode':manifest.get('name_mode', 'fixed'),
                'prepared_at':manifest.get('prepared_at', manifest['created_at']), 'completed_at':completed_at,
                'metadata_history':manifest.get('metadata_history'),
                'input':str(inputs), 'fields':manifest['fields'],
                'translation':manifest['analysis']['translation'], 'lineage':manifest['analysis']['phylogeny']['lineage'],
                'odb':odb_record,
                'mapping':record(mapping), 'products':products, 'files':files,
                'excluded_runs':input_receipt.get('excluded', []), 'screened':screened,
                'completeness_threshold':manifest['config']['mintx']['completeness_threshold'],
                'tpm':{'multimap':'error', 'representative':'group'}}
        import build_screen
        if build_screen.enabled(manifest['config']):
            taxonomy = manifest['analysis'].get('taxonomy_db') or 'resources/taxonomy/taxa.sqlite'
            data['taxonomy_screen'] = build_screen.completed(
                results / 'qc/taxonomy', inputs / 'taxonomy_screen.json', Path(manifest['root']) / taxonomy, products)
        completed = publish_pointer(path, publish_products(path, data))
        publish_latest(path, load_complete(completed, verify_files=False))
        if not manifest['config'].get('storage', {}).get('keep_intermediates', False):
            from derived_cache_cleanup import retire
            try:
                published = load_complete(completed)
                retire(path, [entry['path'] for entry in published['files']], apply=True)
                if published.get('taxonomy_screen'):
                    from cleanup_work import cleanup
                    cleanup(path, ['work/cache/taxonomy', 'work/mapping/taxonomy_screen'],
                            path / 'jobs/cleanup/taxonomy-screen.json')
            except (OSError, ValueError) as error:
                import warnings
                warnings.warn(f'Completed database retained; derived cache cleanup deferred: {error}', RuntimeWarning)
        return completed


def import_protein(completion, species, protein, provenance, index=None):
    from analysis_build_index import BuildInputs
    source = BuildInputs(completion, index or Path(completion).parent / '.no-index')
    selected = [source.product(species, 'odb_species')]
    if len(selected) != 1: raise ValueError(f'protein absent from completed build: {species}')
    entry = stage_product(selected[0]['protein'], protein)
    info = json.loads(verify(selected[0]['translation']).read_text())
    info['protein'] = entry
    write_json(provenance, info)


def subset_mapping(completion, samples, outdir, index=None):
    from analysis_build_index import BuildInputs
    data = BuildInputs(completion, index or Path(completion).parent / '.no-index').data
    rows = read_tsv(samples); names = {r['species'] for r in rows}
    if not names or names - data['products'].keys(): raise ValueError('analysis species absent from completed build')
    for row in rows:
        product = data['products'][row['species']]
        if row['run'] != product['row']['run']:
            raise ValueError('analysis input differs from completed build')
        verify(dict(product['cds'], path=row['cds']))
    return subset(verify(data['mapping']), names, outdir)


def import_expression(completion, samples, run, output, qc, index=None):
    from analysis_build_index import BuildInputs
    data = BuildInputs(completion, index or Path(completion).parent / '.no-index').data
    if data.get('tpm', {}).get('multimap') != 'error':
        raise ValueError('database TPM policy must be error')
    rows = [row for row in read_tsv(samples) if row['run'] == run]
    if len(rows) != 1: raise ValueError(f'expected exactly one selected sample for {run}')
    row = rows[0]
    product = data['products'].get(row['species'])
    if product is None or product['row']['run'] != run:
        raise ValueError('expression sample is absent from the database')
    verify(dict(product['abundance'], path=row['abundance']))
    entry = stage_product(product['expression'], output)
    report = json.loads(verify(product['expression_qc']).read_text())
    report['expression'] = entry
    write_json(qc, report)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['protein','mapping','expression'])
    parser.add_argument('--completion', required=True)
    parser.add_argument('--index')
    for name in ('species','protein','provenance','samples','outdir','run','output','qc'): parser.add_argument('--' + name)
    args = parser.parse_args()
    if args.action == 'protein': import_protein(args.completion,args.species,args.protein,args.provenance,args.index)
    elif args.action == 'mapping': subset_mapping(args.completion,args.samples,args.outdir,args.index)
    else: import_expression(args.completion,args.samples,args.run,args.output,args.qc,args.index)
