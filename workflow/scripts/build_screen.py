"""Persist sequence taxonomy evidence independently of the analysis cohort."""
import argparse
import csv
from decimal import Decimal
from fractions import Fraction
import json
import os
from pathlib import Path

import angiosperms353 as qc
from common import atomic_writer, numerical_environment, read_tsv, text_open, write_json, write_tsv
from dataset_assets import digest, record, stage_file, verify

FILES = ('summary.tsv', 'loci.tsv.gz', 'provenance.json')
FIELDS = [*qc.SUMMARY_FIELDS, 'registered_vote_fraction', 'screen_key', 'reused_from']
MIN_LOCI = 50


def enabled(config):
    screen = config.get('taxonomy_screen', {})
    return screen.get('enabled', True) and screen.get('on_build', False)


def stage_sources(base, final, config):
    """Keep prior evidence available even after the source database is moved."""
    from portable_build import inside_bundle, manifest_data
    sources = {}
    for path in map(Path, config['reuse_from']):
        if path.name == 'build.json':
            continue
        data = manifest_data(path, validate=True)
        screen = data.get('taxonomy_screen')
        if not screen or screen['method'] != config['taxonomy_screen']['method'] or data['sha256'] in sources:
            continue
        entries = {item['path']: item for item in data['files']}
        saved = {}
        for name in FILES[:2]:
            relative = 'qc/taxonomy/' + name
            entry = dict(entries[relative], path=str(inside_bundle(path.parent, relative)))
            target = Path('taxonomy') / data['sha256'] / name
            saved[name] = stage_file(entry, base / target, final / target)
        sources[data['sha256']] = saved
    write_json(base / 'taxonomy/sources.json', sources)


def specification(manifest, selected, files):
    config = manifest['config']
    root = Path(manifest['analysis']['input_root'])
    inventory = {Path(e['path']).relative_to(root): e for e in files}
    samples = []
    forced = set(config.get('rebuild_samples', []))
    rebuild_runs = []
    for item in selected:
        name, row = item['species'], item['row']
        if name in forced or row['run'] in forced:
            rebuild_runs.append(row['run'])
        samples.append(dict(run=row['run'], taxid=row['taxid'], exclude_accessions=row.get('exclude_accessions') or '',
                            cds=inventory[Path('cds') / f'{name}_longestCDS.fa.gz'],
                            busco=inventory.get(Path('busco/full') / f'{name}.busco.full.tsv'),
                            busco_lineage=config['busco']['lineage']))
    sources = root.parent / 'cache/taxonomy/sources.json'
    return dict(screen=config['taxonomy_screen'], samples=samples, rebuild_runs=rebuild_runs, storage=config['storage'],
                busco=config['busco'], translation=config['translation'], root=manifest['root'],
                sources=json.loads(sources.read_text()) if sources.exists() else {})


def snapshot(plan):
    """Only scientific inputs enter the key. Paths, batch layout and decision cutoff can change."""
    from angiosperms353_reference import BASE_URL, RELEASE
    ref = plan['reference']
    settings = {k: v for k, v in plan['settings'].items() if k not in ('batch_size', 'max_registered_support')}
    tools = {k: v['sha256'] if k == 'blat' else v for k, v in plan['tools'].items()}
    return dict(method=settings.get('method', 'angiosperms353'), settings=settings,
                release=ref.get('release', RELEASE), url=ref.get('url', BASE_URL),
                taxonomy_sha256=plan['taxonomy']['sha256'], tools=tools,
                implementation={Path(e['path']).name: e['sha256'] for e in plan['implementation']},
                assignments_sha256=ref['taxonomy_assignments']['sha256'],
                reference_sha256=digest([e['sha256'] for e in [*ref['manifests'], *ref.get('busco_files', [])]]),
                loci_sha256=digest({k: v['sha256'] for k, v in ref['loci'].items()}))


def sample_key(signature, row):
    return digest([signature, row['run'], row['taxid'], row['cds']['sha256'],
                   row.get('busco', {}).get('sha256'), row['exclude_accessions']])


def prepare(spec_path, taxonomy, destination):
    import taxonomy_screen_jobs as jobs
    spec = json.loads(spec_path.read_text())
    config = spec['screen']
    root = Path(spec['root'])
    protein = config['method'] == 'orthodb'
    cache = root / ('resources/orthodb_screen' if protein else 'resources/angiosperms353')
    options = {}
    if protein:
        from metadata_catalog import orthodb_screen_settings
        options = orthodb_screen_settings(root, config, spec)
    dataset = options.pop('busco_dataset', None)
    settings = jobs.screen_settings(MIN_LOCI, config['max_registered_support'], config['batch_size'], **options)
    source = destination.parent / 'reference'
    source.mkdir(parents=True, exist_ok=True)
    plan = jobs.prepare_plan(source, spec['samples'], cache, taxonomy, None, None, None, root,
                             settings, None, None, busco_dataset=dataset)
    identity = snapshot(plan)
    signature = digest(identity)
    keys = {r['run']: sample_key(signature, r) for r in plan['samples']}
    reused = {}
    forced = set(spec.get('rebuild_runs', []))
    sources = {}
    for checksum, files in spec['sources'].items():
        if len(reused) == len(keys):
            break
        for row in read_tsv(verify(files['summary.tsv'])):
            run = row['run']
            if run not in forced and run not in reused and keys.get(run) == row['screen_key']:
                reused[run] = checksum
                sources[checksum] = files
    pending = [r for r in plan['samples'] if r['run'] not in reused]
    plan.update(id=digest([plan['id'], signature, sorted(reused)]), samples=pending, exact_votes=True,
                snapshot=identity, keys=keys, reused=reused, sources=sources, storage=spec['storage'],
                spec_sha256=record(spec_path)['sha256'])
    plan['batch_count'] = sum(1 for _ in jobs.batches(plan))
    write_json(destination, plan, compact=True)


def rescore(row, cutoff):
    if row['status'] != 'no_reference':
        row['status'] = qc.decision_status(row['rank'], Fraction(row['registered_vote_fraction']),
                                           int(row['comparable_loci']), MIN_LOCI, Decimal(str(cutoff)))
    return row


def evidence(plan, work):
    import taxonomy_screen_jobs as jobs
    for checksum, files in plan['sources'].items():
        rows = [r for r in read_tsv(verify(files['summary.tsv'])) if plan['reused'].get(r['run']) == checksum]
        yield checksum, rows, verify(files['loci.tsv.gz'])
    for index, samples in jobs.batches(plan):
        result = jobs.batch_result(work, index, samples, plan)
        if not result:
            raise ValueError(f'missing taxonomy batch {index}')
        receipt = json.loads((work.parent / 'done' / f'{index}.json').read_text())
        if verify(receipt) != (jobs.batch_path(work, index) / 'completed.json').resolve():
            raise ValueError(f'taxonomy receipt belongs to a different batch: {index}')
        yield '', result['summaries'], verify(result['loci'])


def combine(plan, work, output):
    cutoff = plan['settings']['max_registered_support']
    summaries = {}
    fields = qc.locus_fields(plan['snapshot']['method'] == 'orthodb')
    with atomic_writer(output / 'loci.tsv.gz') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for source, rows, path in evidence(plan, work):
            included = set()
            for row in rows:
                run = row['run']
                if run in summaries or (source and row['screen_key'] != plan['keys'][run]):
                    raise ValueError(f'inconsistent taxonomy evidence for {run}')
                included.add(run)
                summaries[run] = dict(rescore(row, cutoff), screen_key=plan['keys'][run], reused_from=source)
            with text_open(path) as stream:
                reader = csv.DictReader(stream, delimiter='\t')
                if reader.fieldnames != fields:
                    raise ValueError(f'incompatible locus evidence: {path}')
                writer.writerows(r for r in reader if r['run'] in included)
    if summaries.keys() != plan['keys'].keys():
        raise ValueError('taxonomy screen does not cover every eligible run')
    write_tsv(output / 'summary.tsv', FIELDS, [summaries[run] for run in sorted(summaries)])
    write_json(output / 'provenance.json', dict(**plan['snapshot'], spec_sha256=plan['spec_sha256'],
               max_registered_support=cutoff, reused_runs=len(plan['reused']), searched_runs=len(plan['samples']),
               files={name: record(output / name)['sha256'] for name in FILES[:2]}))


def checked_rows(path, products):
    rows = read_tsv(path)
    expected = {p['row']['run']: str(p['row']['taxid']) for p in products.values()}
    if len(rows) != len(products) or {r['run']: r['taxid'] for r in rows} != expected:
        raise ValueError('taxonomy evidence differs from database runs or taxids')
    return rows


def completed(directory, spec, taxonomy, products):
    entries = {name: record(directory / name) for name in FILES}
    provenance = json.loads((directory / 'provenance.json').read_text())
    if (provenance['spec_sha256'] != record(spec)['sha256']
            or provenance['taxonomy_sha256'] != record(taxonomy)['sha256']
            or any(provenance['files'][name] != entries[name]['sha256'] for name in FILES[:2])):
        raise ValueError('taxonomy evidence differs from frozen inputs or search results')
    checked_rows(directory / 'summary.tsv', products)
    return dict(method=provenance['method'], max_registered_support=provenance['max_registered_support'],
                entries=entries)


def decisions(database, config):
    if not isinstance(config, dict) or config.keys() - {'enabled', 'max_registered_support'}:
        raise ValueError('analysis taxonomy_screen accepts enabled and max_registered_support')
    use = config.get('enabled', 'auto')
    if type(use) is not bool and use != 'auto':
        raise ValueError('taxonomy_screen.enabled must be auto, true or false')
    stored = database.get('taxonomy_screen')
    cutoff = config.get('max_registered_support')
    if cutoff is not None:
        if type(cutoff) not in (int, float):
            raise ValueError('taxonomy_screen.max_registered_support must be a fraction or null')
        qc.registered_threshold(MIN_LOCI, cutoff)
    if use is False:
        return {}
    if not stored:
        if use is True or cutoff is not None:
            raise ValueError('database lacks taxonomy evidence; enable taxonomy_screen.on_build and rebuild')
        return {}
    if cutoff is None:
        cutoff = stored['max_registered_support']
    path = Path(database['input']) / 'qc/taxonomy/summary.tsv'
    rows = checked_rows(path, database['products'])
    return {row['run']: rescore(row, cutoff) for row in rows}


def main():
    os.environ.update(numerical_environment())
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    planner = commands.add_parser('plan')
    for key in ('spec', 'taxonomy', 'output'):
        planner.add_argument(key, type=Path)
    worker = commands.add_parser('batch')
    worker.add_argument('plan', type=Path)
    worker.add_argument('index', type=int)
    worker.add_argument('threads', type=int)
    worker.add_argument('memory_mb', type=int)
    worker.add_argument('receipt', type=Path)
    final = commands.add_parser('combine')
    final.add_argument('plan', type=Path)
    final.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.command == 'plan':
        return prepare(args.spec, args.taxonomy, args.output)
    plan = json.loads(args.plan.read_text())
    work = args.plan.parent / plan['id']
    if args.command == 'combine':
        return combine(plan, work, args.output)
    import taxonomy_screen_jobs as jobs
    if args.memory_mb < 4000:
        raise ValueError('taxonomy_screen requires at least 4 GB per batch')
    rows = dict(jobs.batches(plan))[args.index]
    jobs.run_batch(work, plan, args.index, rows, args.threads, min(8, args.memory_mb // 1000 - 2), plan['storage'])
    write_json(args.receipt, record(jobs.batch_path(work, args.index) / 'completed.json'))


if __name__ == '__main__':
    main()
