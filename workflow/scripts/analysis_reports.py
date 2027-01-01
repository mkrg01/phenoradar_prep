"""Compact analysis previews with detailed sample selection in TSV files."""
from collections import Counter
from pathlib import Path

from common import write_tsv


PLAN_FIELDS = ['species', 'selected', 'reason', 'busco_complete_fraction']


def write_plan(rows, directory):
    directory = Path(directory)
    fields = list(rows[0]) if rows else PLAN_FIELDS
    write_tsv(directory / 'plan.tsv', fields, rows)
    write_tsv(directory / 'excluded.tsv', fields,
              [row for row in rows if not row['selected']])


def print_plan(rows, config, build, config_path, directory):
    selected = sum(row['selected'] for row in rows)
    reasons = Counter(row['reason'] for row in rows if not row['selected'])
    print(f'Build: {build}')
    print(f'Config: {config_path}')
    print(f'Samples: {selected} selected; {len(rows) - selected} excluded')
    print(f'BUSCO threshold: {config["selection"]["completeness_threshold"] * 100:g}%')
    for label, reason in [('Explicit exclusions', 'exclude_species'),
                          ('Outside species list', 'outside_species_list'),
                          ('Below BUSCO threshold', 'below_completeness_threshold')]:
        print(f'  {label}: {reasons[reason]}')
    if rows and 'sequence_screen' in rows[0]:
        print(f"  Sequence taxonomy conflicts: {reasons['sequence_screen']}")
    analyses = ['OG expression']
    if config['alignment']['enabled']:
        analyses.append('OG alignments')
    if config['kegg']['enabled']:
        analyses.append('KEGG')
    phylogeny = config['phylogeny']
    if phylogeny['trees']:
        analyses.append('phylogeny')
    for section, label in [('dating', 'dating'), ('taxonomy_check', 'taxonomy check'),
                           ('contrast_pairs', 'contrast pairs')]:
        if phylogeny[section]['enabled']:
            analyses.append(label)
    analyses.append('PhenoRadar inputs')
    print('Analyses (all target): ' + ', '.join(analyses))
    if phylogeny['trees']:
        print('Phylogeny trees: ' + ', '.join(phylogeny['trees']))
    print(f'Details: {Path(directory) / "plan.tsv"}')
    print(f'Excluded: {Path(directory) / "excluded.tsv"}')


def write_qc_history(path, completed, plan):
    """Keep earlier exclusions in the audit even when their sequences are absent."""
    from common import read_tsv
    from dataset_assets import verify
    from sample_identity import species_id

    files = {Path(e['path']): e for e in completed['files']}
    root = Path(completed['input'])

    def table(relative):
        entry = files.get(root / relative)
        return {r['run']: r for r in read_tsv(verify(entry))} if entry else {}

    screen = table('provenance/taxonomy_summary.tsv') if completed.get('taxonomy_filter') else {}
    source = table('source_metadata.tsv') if completed.get('excluded_runs') else {}
    completeness = table('qc/completeness.tsv')
    rows = []

    def add(name, run, reason, row, counts):
        vote = screen.get(run, {})
        fraction = ((counts['busco_cds_single'] + counts['busco_cds_duplicated']) /
                    counts['busco_cds_total']) if counts else None
        if fraction is None and completeness.get(run, {}).get('complete'):
            fraction = float(completeness[run]['complete'])
        rows.append(dict(species=name, run=run, scientific_name=row.get('scientific_name', ''),
                         species_id=species_id(row) if row.get('scientific_name') else '',
                         busco_percent='' if fraction is None else 100 * fraction,
                         build_completeness_threshold=completed.get('completeness_threshold', ''),
                         reason=reason, sequence_screen=vote.get('status', ''),
                         screen_rank=vote.get('rank', ''), comparable_loci=vote.get('comparable_loci', ''),
                         registered_support=vote.get('registered_support', '')))

    for decision in plan:
        name = decision['species']
        product = completed['products'][name]
        add(name, product['row']['run'], decision['reason'], product['row'], product['counts'])
        if 'sequence_screen' in decision:
            for key in ('sequence_screen', 'screen_rank', 'comparable_loci', 'registered_support'):
                rows[-1][key] = decision[key]
    for excluded in completed.get('excluded_runs', []):
        name, run = excluded['species'], excluded['run']
        item = completed.get('screened', {}).get(name, {})
        add(name, run, excluded['reason'], item.get('row') or source.get(run, {}),
            item.get('products', {}).get('busco', {}).get('counts'))
    if len({r['run'] for r in rows}) != len(rows):
        raise ValueError('duplicate run in build selection history')
    write_tsv(path, list(rows[0]), rows)
