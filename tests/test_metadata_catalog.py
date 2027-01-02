"""Representative updates preserve successful runs and remain separate from builds."""
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

import pytest
import yaml

import metadata_catalog as catalog
from common import file_record, read_tsv, write_json, write_tsv
from sample_identity import annotate


FIELDS = ['scientific_name', 'taxid', 'run', 'bioproject', 'sample_group',
          'exclusion', 'total_bases', 'lib_layout']


def row(tid, run, project='P1', bases=100, **extra):
    return dict(scientific_name=f'Plant species{tid}', taxid=str(tid), run=run,
                bioproject=project, sample_group='leaf', exclusion='no',
                total_bases=str(bases), lib_layout='paired', **extra)


@pytest.fixture
def curated_project(tmp_path, monkeypatch):
    # CLI doubles do not depend on the separate AMALGKIT installation.
    monkeypatch.setattr(catalog, 'prepare_metadata_taxonomy',
                        lambda root, build: (root / 'downloads', {'sha256': 'a' * 64}))
    dataset = tmp_path / 'datasets/leaf'
    dataset.mkdir(parents=True)
    (dataset / 'select_rules.tsv').write_text('rule_id\tenabled\nleaf\tyes\n')
    cfg = {'schema_version': 1, 'name': 'leaf', 'build_config': 'datasets/leaf/build.yaml',
           'search_string': 'plants', 'sample_group': 'leaf', 'rule_set': 'plantae',
           'rules': 'datasets/leaf/select_rules.tsv',
           'accepted_samples': 'datasets/leaf/accepted_samples.tsv',
           'previous_metadata': 'datasets/leaf/metadata.tsv',
           'excluded_accessions': 'datasets/leaf/excluded_accessions.tsv',
           'overrides': 'datasets/leaf/overrides.tsv', 'completeness_threshold': 0.5}
    config = dataset / 'selection.yaml'
    config.write_text(yaml.safe_dump(cfg))
    (dataset / 'build.yaml').write_text(yaml.safe_dump({'mintx': {'version': '0.7.9'}}))
    previous = [annotate(row(1, 'OLD1')), annotate(row(2, 'BAD2'))]
    write_tsv(dataset / 'metadata.tsv', list(previous[0]), previous)
    write_tsv(dataset / 'accepted_samples.tsv', catalog.ACCEPTED_FIELDS,
              [dict(taxid='1', run='OLD1', bioproject='P1', scientific_name='Plant species1',
                    busco_complete=80, busco_total=100, source_build='completed')])
    write_tsv(dataset / 'excluded_accessions.tsv', catalog.EXCLUSION_FIELDS,
              [dict(accession='BAD2', taxid='2', bioproject='P1', reason='poor_quality', source_build='old')])
    write_tsv(dataset / 'overrides.tsv', ['taxid', 'run', 'reason'], [])
    cfg = catalog.configuration(tmp_path, config)
    return tmp_path, dataset, cfg


@pytest.fixture
def fresh_project(curated_project):
    root, dataset, cfg = curated_project
    (dataset / 'metadata.tsv').unlink()
    (dataset / 'accepted_samples.tsv').unlink()
    return root, dataset, cfg


def select(project, rows, name='attempt'):
    root, dataset, cfg = project
    source = root / f'{name}-source.tsv'
    fields = list(dict.fromkeys(k for r in rows for k in r))
    write_tsv(source, fields, [{k: r.get(k, '') for k in fields} for r in rows])
    output = root / 'work' / name
    summary = catalog.select_candidates(root, cfg, source, output)
    return summary, output


def test_first_selection_and_acceptance_work_without_placeholder_tables(fresh_project):
    root, dataset, cfg = fresh_project
    exclusions = (dataset / 'excluded_accessions.tsv').read_bytes()
    summary, output = select(fresh_project, [row(1, 'OLD1'), row(1, 'BIG1', bases=5000),
                                            row(2, 'RELATED2'), row(2, 'GOOD2', project='P2')])
    assert summary['decisions'] == {'new': 2}
    assert {r['run'] for r in read_tsv(output / 'metadata.tsv')} == {'BIG1', 'GOOD2'}
    for name in ('metadata.tsv', 'accepted_samples.tsv', 'selection.tsv', 'provenance.json'):
        assert not (dataset / name).exists()
    assert catalog.accept_candidate(root, cfg, output) == {
        'samples': 2, 'retained_success_evidence': 0}
    assert {r['run'] for r in read_tsv(dataset / 'metadata.tsv')} == {'BIG1', 'GOOD2'}
    assert not read_tsv(dataset / 'accepted_samples.tsv')
    assert (dataset / 'excluded_accessions.tsv').read_bytes() == exclusions
    assert not (root / 'results').exists()


@pytest.mark.parametrize('name', ['metadata.tsv', 'accepted_samples.tsv'])
def test_history_created_after_first_selection_requires_regeneration(fresh_project, name):
    root, dataset, cfg = fresh_project
    _, output = select(fresh_project, [row(1, 'NEW1')])
    fields = catalog.ACCEPTED_FIELDS if name == 'accepted_samples.tsv' else FIELDS
    write_tsv(dataset / name, fields, [])
    with pytest.raises(ValueError, match='changed'):
        catalog.accept_candidate(root, cfg, output)
    assert not (dataset / 'provenance.json').exists()


def test_rebuilds_accepted_run_from_new_metadata_without_previous_metadata(curated_project):
    root, dataset, cfg = curated_project
    (dataset / 'metadata.tsv').unlink()
    evidence = (dataset / 'accepted_samples.tsv').read_bytes()
    summary, output = select(curated_project, [row(1, 'OLD1', bases=250, instrument='new instrument'),
                                              row(1, 'BIGGER1', bases=5000), row(2, 'NEW2')])
    selected = {r['taxid']: r for r in read_tsv(output / 'metadata.tsv')}
    assert selected['1']['run'] == 'OLD1'
    assert selected['1']['total_bases'] == '250'
    assert selected['1']['instrument'] == 'new instrument'
    assert selected['1']['analysis_sample_id'] == 'Plant_species1_OLD1'
    assert selected['2']['run'] == 'NEW2'
    assert summary['review_required'] == 0
    assert summary['unresolved_accepted_runs'] == []
    catalog.accept_candidate(root, cfg, output)
    assert (dataset / 'accepted_samples.tsv').read_bytes() == evidence
    assert (dataset / 'metadata.tsv').is_file()


@pytest.mark.parametrize('cached', [False, True])
@pytest.mark.parametrize('change, reason', [
    ({'bioproject': 'P9'}, 'bioproject_changed'),
    ({'taxid': 'invalid'}, 'invalid_taxid'),
    ({'exclusion': 'new_filter'}, 'amalgkit_exclusion'),
])
def test_source_changes_preserve_reviewed_identity_and_are_reported(curated_project, cached, change, reason):
    root, dataset, cfg = curated_project
    if not cached:
        (dataset / 'metadata.tsv').unlink()
    evidence = (dataset / 'accepted_samples.tsv').read_bytes()
    incoming = {**row(1, 'OLD1'), **change}
    incoming['species_id'] = 'untrusted_source_id'
    incoming['analysis_sample_id'] = 'untrusted_source_sample'
    summary, output = select(curated_project, [incoming, row(1, 'BIGGER1', bases=5000)])
    selected = read_tsv(output / 'metadata.tsv')
    assert len(selected) == 1
    assert {key: selected[0][key] for key in ('taxid', 'run', 'bioproject', 'scientific_name')} == {
        'taxid': '1', 'run': 'OLD1', 'bioproject': 'P1', 'scientific_name': 'Plant species1'}
    assert selected[0]['species_id'] == 'Plant_species1'
    assert selected[0]['analysis_sample_id'] == 'Plant_species1_OLD1'
    assert selected[0]['scientific_name_original'] == incoming['scientific_name']
    report = read_tsv(output / 'selection.tsv')[0]
    assert report['review'] == 'yes'
    assert reason in report['reason']
    assert report['source_taxid'] == incoming['taxid']
    assert report['source_bioproject'] == incoming['bioproject']
    assert report['source_scientific_name'] == incoming['scientific_name']
    assert summary['review_required'] == 1
    catalog.accept_candidate(root, cfg, output)
    assert (dataset / 'accepted_samples.tsv').read_bytes() == evidence


@pytest.mark.parametrize('larger', [False, True])
def test_name_change_returns_accepted_run_to_selection(curated_project, larger):
    root, dataset, cfg = curated_project
    evidence = (dataset / 'accepted_samples.tsv').read_bytes()
    incoming = {**row(1, 'OLD1'), 'scientific_name': 'Renamed species'}
    another = row(1, 'BIGGER1', bases=200 if larger else 50)
    _, output = select(curated_project, [incoming, another])
    chosen, = read_tsv(output / 'metadata.tsv')
    assert chosen['run'] == ('BIGGER1' if larger else 'OLD1')
    if not larger:
        assert chosen['analysis_sample_id'] == 'Renamed_species_OLD1'
    report, = [entry for entry in read_tsv(output / 'selection.tsv') if entry['taxid'] == '1']
    assert report['previous_scientific_name'] == 'Plant species1'
    assert report['updated_scientific_name'] == 'Renamed species'
    assert report['identity_change'] == 'scientific_name'
    assert (dataset / 'accepted_samples.tsv').read_bytes() == evidence
    assert catalog.accept_candidate(root, cfg, output)['retained_success_evidence'] == 0
    assert not read_tsv(dataset / 'accepted_samples.tsv')


@pytest.mark.parametrize('confirmed', [False, True])
def test_original_taxid_change_requires_confirmation_and_releases_old_slot(curated_project, monkeypatch, confirmed):
    root, dataset, cfg = curated_project
    evidence = (dataset / 'accepted_samples.tsv').read_bytes()

    def confirm(self, run, taxid, taxonomy):
        assert (run, taxid, taxonomy) == ('OLD1', '9', None)
        if not confirmed:
            raise ValueError('BioSample disagrees')
        return {'run': run, 'taxid': taxid, 'biosample': 'SAMN1'}

    monkeypatch.setattr('ncbi_sample.NCBISamples.confirm', confirm)
    rows = [row(1, 'REPLACEMENT'), row(9, 'OLD1', bases=100), row(9, 'BIGGER9', bases=200)]
    if not confirmed:
        with pytest.raises(ValueError, match='cannot confirm updated TaxID.*BioSample disagrees'):
            select(curated_project, rows)
        assert not (root / 'work/attempt').exists()
        assert (dataset / 'accepted_samples.tsv').read_bytes() == evidence
        return

    _, output = select(curated_project, rows)
    assert {row['taxid']: row['run'] for row in read_tsv(output / 'metadata.tsv')} == {
        '1': 'REPLACEMENT', '9': 'BIGGER9'}
    report, = [entry for entry in read_tsv(output / 'selection.tsv') if entry['taxid'] == '1']
    assert report['updated_taxid'] == '9'
    assert report['identity_change'] == 'taxid,scientific_name'
    assert (dataset / 'accepted_samples.tsv').read_bytes() == evidence
    catalog.accept_candidate(root, cfg, output)
    assert not read_tsv(dataset / 'accepted_samples.tsv')


def test_stale_local_identity_does_not_override_acceptance(curated_project):
    root, dataset, cfg = curated_project
    previous = read_tsv(dataset / 'metadata.tsv')
    previous[0]['run'] = 'STALE1'
    previous[0]['scientific_name'] = 'Stale species'
    write_tsv(dataset / 'metadata.tsv', list(previous[0]), previous)
    _, output = select(curated_project, [row(1, 'OLD1')])
    selected = read_tsv(output / 'metadata.tsv')[0]
    assert selected['run'] == 'OLD1'
    assert selected['scientific_name'] == 'Plant species1'
    assert read_tsv(output / 'selection.tsv')[0]['previous_run'] == 'OLD1'


def test_local_fallback_is_matched_by_accession_after_reviewed_taxid_correction(curated_project):
    root, dataset, cfg = curated_project
    evidence = read_tsv(dataset / 'accepted_samples.tsv')
    evidence[0].update(taxid='9', scientific_name='Corrected species', bioproject='P9')
    write_tsv(dataset / 'accepted_samples.tsv', catalog.ACCEPTED_FIELDS, evidence)
    summary, output = select(curated_project, [row(9, 'BIGGER9', bases=5000)])
    selected = read_tsv(output / 'metadata.tsv')[0]
    assert selected['run'] == 'OLD1'
    assert selected['taxid'] == '9'
    assert selected['bioproject'] == 'P9'
    assert selected['scientific_name'] == 'Corrected species'
    assert selected['analysis_sample_id'] == 'Corrected_species_OLD1'
    assert summary['unresolved_accepted_runs'] == []
    assert summary['review_required'] == 1
    catalog.accept_candidate(root, cfg, output)
    assert read_tsv(dataset / 'accepted_samples.tsv')[0]['taxid'] == '9'


def test_absent_run_without_cache_requires_resolution_before_publication(curated_project):
    root, dataset, cfg = curated_project
    (dataset / 'metadata.tsv').unlink()
    evidence = (dataset / 'accepted_samples.tsv').read_bytes()
    summary, output = select(curated_project, [row(1, 'BIGGER1', bases=5000), row(2, 'NEW2')])
    assert summary['unresolved_accepted_runs'] == ['OLD1']
    assert [r['run'] for r in read_tsv(output / 'metadata.tsv')] == ['NEW2']
    report = read_tsv(output / 'selection.tsv')[0]
    assert report['previous_run'] == 'OLD1'
    assert report['selected_run'] == ''
    assert report['decision'] == 'unresolved'
    assert report['review'] == 'yes'
    for allow_review in (False, True):
        with pytest.raises(ValueError, match='accepted runs lack a usable identity'):
            catalog.accept_candidate(root, cfg, output, allow_review=allow_review)
    assert not (dataset / 'metadata.tsv').exists()
    assert (dataset / 'accepted_samples.tsv').read_bytes() == evidence


@pytest.mark.parametrize('resolution', ['exclude', 'override'])
def test_explicit_resolution_replaces_absent_accepted_run(curated_project, resolution):
    root, dataset, cfg = curated_project
    (dataset / 'metadata.tsv').unlink()
    if resolution == 'exclude':
        write_tsv(dataset / 'excluded_accessions.tsv', ['accession', 'reason'],
                  [{'accession': 'OLD1', 'reason': 'unavailable'}])
    else:
        write_tsv(dataset / 'overrides.tsv', ['taxid', 'run', 'reason'],
                  [{'taxid': '1', 'run': 'REPLACEMENT1', 'reason': 'reviewed replacement'}])
    summary, output = select(curated_project, [row(1, 'REPLACEMENT1')])
    assert summary['unresolved_accepted_runs'] == []
    assert read_tsv(output / 'metadata.tsv')[0]['run'] == 'REPLACEMENT1'
    catalog.accept_candidate(root, cfg, output)
    assert read_tsv(dataset / 'accepted_samples.tsv') == []


def test_duplicate_accepted_accession_is_rejected(curated_project):
    root, dataset, cfg = curated_project
    evidence = read_tsv(dataset / 'accepted_samples.tsv')
    evidence.append({**evidence[0], 'taxid': '2'})
    write_tsv(dataset / 'accepted_samples.tsv', catalog.ACCEPTED_FIELDS, evidence)
    with pytest.raises(ValueError, match='duplicate run'):
        select(curated_project, [row(1, 'OLD1')])


def test_retains_accepted_run_and_excludes_only_listed_accession(curated_project):
    rows = [row(1, 'OLD1'), row(1, 'BIGGER1', bases=1000000),
            row(2, 'BAD2', bases=1000000), row(2, 'SAME_PROJECT2', bases=900000),
            row(2, 'OTHER_PROJECT2', project='P2', bases=300),
            row(3, 'OTHER_TAXID_SAME_PROJECT', bases=900000)]
    old = (curated_project[1] / 'metadata.tsv').read_bytes()
    summary, output = select(curated_project, rows)
    selected = {r['taxid']: r for r in read_tsv(output / 'metadata.tsv')}
    assert selected['1']['run'] == 'OLD1'
    assert selected['2']['run'] == 'SAME_PROJECT2'
    assert selected['3']['run'] == 'OTHER_TAXID_SAME_PROJECT'
    assert summary['decisions'] == {'retained': 1, 'replacement': 1, 'new': 1}
    assert summary['source_rejections'] == {'excluded_run': 1}
    assert (curated_project[1] / 'metadata.tsv').read_bytes() == old
    assert not (curated_project[0] / 'results').exists()
    assert selected['1']['scientific_name'] == 'Plant species1'


def test_ties_are_order_independent_and_missing_bases_are_skipped(curated_project):
    rows = [row(1, 'OLD1'), row(3, 'Z3'), row(3, 'A3'), row(4, 'MISSING4', bases='NA')]
    _, first = select(curated_project, rows, 'first')
    _, second = select(curated_project, list(reversed(rows)), 'second')
    assert (first / 'metadata.tsv').read_bytes() == (second / 'metadata.tsv').read_bytes()
    assert {r['taxid']: r['run'] for r in read_tsv(first / 'metadata.tsv')} == {'1': 'OLD1', '3': 'A3'}
    assert any(r['taxid'] == '4' and r['decision'] == 'no_candidate' for r in read_tsv(first / 'selection.tsv'))


def test_new_exclusion_overrides_previous_success(curated_project):
    root, dataset, cfg = curated_project
    rows = read_tsv(dataset / 'excluded_accessions.tsv')
    rows.append(dict(accession='OLD1', taxid='1', bioproject='P1', reason='misidentified', source_build='old'))
    write_tsv(dataset / 'excluded_accessions.tsv', catalog.EXCLUSION_FIELDS, rows)
    _, output = select(curated_project, [row(1, 'OLD1'), row(1, 'RELATED1', bases=500), row(1, 'GOOD1', project='P2')])
    selected = read_tsv(output / 'metadata.tsv')
    assert [r['run'] for r in selected] == ['RELATED1']
    catalog.accept_candidate(root, cfg, output)
    assert not read_tsv(dataset / 'accepted_samples.tsv')


def test_absent_success_is_preserved_and_reported_without_blocking_update(curated_project):
    root, dataset, cfg = curated_project
    summary, output = select(curated_project, [row(1, 'NEW1', bases=5000)])
    assert summary['review_required'] == 1
    assert read_tsv(output / 'metadata.tsv')[0]['run'] == 'OLD1'
    catalog.accept_candidate(root, cfg, output)
    assert read_tsv(dataset / 'metadata.tsv')[0]['run'] == 'OLD1'


def test_acceptance_keeps_success_evidence_only_for_old_representatives(curated_project):
    root, dataset, cfg = curated_project
    _, output = select(curated_project, [row(1, 'OLD1'), row(2, 'NEW2', project='P2')])
    result = catalog.accept_candidate(root, cfg, output)
    assert result == {'samples': 2, 'retained_success_evidence': 1}
    assert [r['run'] for r in read_tsv(dataset / 'accepted_samples.tsv')] == ['OLD1']
    assert not (root / 'results').exists()
    assert json.loads((dataset / 'provenance.json').read_text())['kind'] == 'accepted_metadata'


@pytest.mark.parametrize('changed', ['select_rules.tsv', 'overrides.tsv', 'metadata.tsv', 'build.yaml'])
def test_inputs_changed_after_selection_cannot_be_accepted(curated_project, changed):
    root, dataset, cfg = curated_project
    _, output = select(curated_project, [row(1, 'OLD1')])
    with (dataset / changed).open('a') as f: f.write('\n')
    with pytest.raises(ValueError, match='changed'):
        catalog.accept_candidate(root, cfg, output)


def test_edited_candidate_requires_regeneration(curated_project):
    root, dataset, cfg = curated_project
    _, output = select(curated_project, [row(1, 'OLD1')])
    with (output / 'metadata.tsv').open('a') as f: f.write('\n')
    with pytest.raises(ValueError, match='candidate metadata changed'):
        catalog.accept_candidate(root, cfg, output)


def test_override_requires_eligible_run_and_keeps_reason(curated_project):
    root, dataset, cfg = curated_project
    write_tsv(dataset / 'overrides.tsv', ['taxid', 'run', 'reason'],
              [dict(taxid='1', run='MANUAL1', reason='verified tissue')])
    _, output = select(curated_project, [row(1, 'OLD1'), row(1, 'MANUAL1', project='P2')])
    assert read_tsv(output / 'metadata.tsv')[0]['run'] == 'MANUAL1'
    assert read_tsv(output / 'selection.tsv')[0]['reason'] == 'verified tissue'
    catalog.accept_candidate(root, cfg, output)
    assert not read_tsv(dataset / 'accepted_samples.tsv')
    write_tsv(dataset / 'overrides.tsv', ['taxid', 'run', 'reason'],
              [dict(taxid='2', run='BAD2', reason='manual')])
    with pytest.raises(ValueError, match='override is absent or excluded'):
        select(curated_project, [row(2, 'BAD2')], 'blocked')


def test_accepted_run_is_retained_independently_of_busco_completeness(curated_project):
    root, dataset, cfg = curated_project
    evidence = read_tsv(dataset / 'accepted_samples.tsv')
    evidence[0]['busco_complete'] = '40'
    write_tsv(dataset / 'accepted_samples.tsv', catalog.ACCEPTED_FIELDS, evidence)
    _, output = select(curated_project, [row(1, 'OLD1'), row(1, 'LARGER1', bases=500)])
    assert read_tsv(output / 'metadata.tsv')[0]['run'] == 'OLD1'


def test_source_duplicates_fail_and_exclusion_context_is_optional(curated_project):
    with pytest.raises(ValueError, match='duplicate source run'):
        select(curated_project, [row(1, 'OLD1'), row(1, 'OLD1')])
    root, dataset, cfg = curated_project
    decisions = read_tsv(dataset / 'excluded_accessions.tsv')
    decisions[0]['bioproject'] = ''
    write_tsv(dataset / 'excluded_accessions.tsv', catalog.EXCLUSION_FIELDS, decisions)
    _, output = select(curated_project, [row(1, 'OLD1'), row(2, 'BAD2'), row(2, 'RELATED2')], 'missing-project')
    assert {r['run'] for r in read_tsv(output / 'metadata.tsv')} == {'OLD1', 'RELATED2'}


@pytest.mark.parametrize('replace', [False, True])
def test_container_rules_export_uses_only_active_file(curated_project, monkeypatch, replace):
    root, dataset, cfg = curated_project
    rules = dataset / 'select_rules.tsv'
    if not replace:
        rules.unlink()
    before = set(dataset.iterdir())
    text = 'rule_id\tenabled\nplantae\tyes\n'
    monkeypatch.setattr(catalog, 'software_identity', lambda *a: ('runtime', Path('image'), {'amalgkit': {'version': 'fixed'}}))
    monkeypatch.setattr(catalog, 'execute', lambda *a, **k: text)
    result = catalog.export_rules(root, cfg, replace=replace)
    assert rules.read_text() == text
    assert result['rules'] == str(rules)
    assert set(dataset.iterdir()) == before | {rules}


def test_container_rules_export_requires_explicit_replacement(curated_project, monkeypatch):
    root, dataset, cfg = curated_project
    rules = dataset / 'select_rules.tsv'
    before = rules.read_bytes()
    def unexpected_container(*args):
        raise AssertionError('existing rules should be checked before resolving software')
    monkeypatch.setattr(catalog, 'software_identity', unexpected_container)
    with pytest.raises(ValueError, match='already exist'):
        catalog.export_rules(root, cfg)
    assert rules.read_bytes() == before


def test_curation_copies_input_and_rules_without_running_builds(curated_project, monkeypatch):
    root, dataset, cfg = curated_project
    source = root / 'source.tsv'
    write_tsv(source, FIELDS, [row(1, 'OLD1')])
    original = source.read_bytes()
    monkeypatch.setattr(catalog, 'software_identity', lambda *a: ('runtime', Path('image'), {'amalgkit': {'version': 'fixed'}}))
    commands = []
    def run(runtime, image, root, arguments, binds=(), **kwargs):
        commands.append(arguments)
        out = Path(arguments[arguments.index('--out_dir') + 1]) / 'metadata'
        out.mkdir()
        (out / 'metadata.tsv').write_bytes(original)
        return ['runtime', *arguments]
    monkeypatch.setattr(catalog, 'execute', run)
    result = catalog.metadata_stage(root, cfg, 'curate', 'work/curation', source)
    assert commands[0][:2] == ['amalgkit', 'select']
    assert '--sample_group' not in commands[0]
    assert source.read_bytes() == original
    assert Path(result['metadata']).is_file()
    assert json.loads((root / 'work/curation/curate/provenance.json').read_text())['status'] == 'complete'
    assert not (root / 'results').exists()


@pytest.mark.parametrize('action', ['fetch', 'curate'])
@pytest.mark.parametrize('allocation_key', ['SLURM_CPUS_PER_TASK', 'NSLOTS'])
def test_metadata_stage_uses_cpu_allocation(curated_project, monkeypatch, action, allocation_key):
    root, dataset, cfg = curated_project
    source = root / 'source.tsv'
    write_tsv(source, FIELDS, [row(1, 'OLD1')])
    monkeypatch.delenv('SLURM_CPUS_PER_TASK', raising=False)
    monkeypatch.setenv(allocation_key, '7')
    monkeypatch.setattr(catalog, 'software_identity', lambda *a: ('runtime', Path('image'), {}))
    def run(runtime, image, root, arguments, binds=(), **kwargs):
        assert arguments[arguments.index('--threads') + 1] == '7'
        out = Path(arguments[arguments.index('--out_dir') + 1]) / 'metadata/metadata.tsv'
        write_tsv(out, FIELDS, [row(1, 'OLD1')])
        return ['runtime', *arguments]
    monkeypatch.setattr(catalog, 'execute', run)
    catalog.metadata_stage(root, cfg, action, 'work/slurm', source)
    provenance = json.loads((root / 'work/slurm' / action / 'provenance.json').read_text())
    assert provenance['arguments'][provenance['arguments'].index('--threads') + 1] == '7'


@pytest.mark.parametrize('cpus', ['', '0', '-1', 'invalid', '1.5'])
def test_invalid_slurm_cpu_allocation_fails_before_metadata_work(curated_project, monkeypatch, cpus):
    root, dataset, cfg = curated_project
    monkeypatch.setenv('SLURM_CPUS_PER_TASK', cpus)
    with pytest.raises(ValueError, match='SLURM_CPUS_PER_TASK must be a positive integer'):
        catalog.metadata_stage(root, cfg, 'fetch', 'work/invalid_allocation')
    assert not (root / 'work').exists()


@pytest.mark.parametrize('location', ['direct', 'submit_directory', 'working_directory'])
@pytest.mark.parametrize('automatic', [False, True])
def test_metadata_launcher_handles_direct_and_slurm_spooled_scripts(curated_project, tmp_path, location, automatic):
    root, dataset, cfg = curated_project
    repository = Path(__file__).resolve().parents[1]
    shutil.copytree(repository / 'workflow/scripts', root / 'workflow/scripts',
                    ignore=shutil.ignore_patterns('__pycache__'))
    launcher = root / 'run_metadata.sh'
    shutil.copy2(repository / 'run_metadata.sh', launcher)
    elsewhere = root / 'elsewhere with spaces'
    elsewhere.mkdir()
    if location != 'direct':
        spool = elsewhere / 'slurm_script'
        shutil.copy2(launcher, spool)
        launcher = spool
    environment = {**os.environ, 'WORKFLOW_PYTHON': sys.executable,
                   'SLURM_SUBMIT_DIR': str(root if location == 'submit_directory' else elsewhere)}
    source = root / 'curated candidates.tsv'
    write_tsv(source, FIELDS, [row(1, 'OLD1'), row(2, 'REPLACEMENT2')])
    arguments = ['bash', str(launcher), 'update', '--config', str(cfg['_path']), '--metadata', str(source)]
    if not automatic:
        arguments += ['--work', 'work/from_launcher']
    result = subprocess.run(arguments,
        cwd=root if location == 'working_directory' else elsewhere,
        env=environment, check=True, capture_output=True, text=True)
    output = json.loads(result.stdout)
    assert output['updated']['samples'] == 2
    work = Path(output['work'])
    assert work.parent == (root / 'work/datasets/leaf' if automatic else root / 'work')
    assert json.loads((work / 'run.json').read_text())['accepted_at'] is not None
    assert f'metadata work: {work}' in result.stderr
    assert [r['run'] for r in read_tsv(dataset / 'metadata.tsv')] == ['OLD1', 'REPLACEMENT2']
    assert not (root / 'results').exists()


def test_spooled_metadata_launcher_reports_missing_repository(tmp_path):
    launcher = tmp_path / 'slurm_script'
    shutil.copy2(Path(__file__).resolve().parents[1] / 'run_metadata.sh', launcher)
    environment = dict(os.environ)
    environment.pop('SLURM_SUBMIT_DIR', None)
    result = subprocess.run(['bash', str(launcher), 'update', '--work', 'work/missing'],
                            cwd=tmp_path, env=environment, capture_output=True, text=True)
    assert result.returncode != 0
    assert 'Metadata repository not found' in result.stderr


def test_failed_acquisition_records_attempt_and_requires_a_new_directory(curated_project, monkeypatch):
    root, dataset, cfg = curated_project
    monkeypatch.setattr(catalog, 'software_identity', lambda *a: ('runtime', Path('image'), {'amalgkit': {'version': 'fixed'}}))
    def fail(*args, **kwargs):
        raise subprocess.CalledProcessError(1, ['amalgkit', 'metadata'])
    monkeypatch.setattr(catalog, 'execute', fail)
    with pytest.raises(ValueError, match='AMALGKIT fetch failed'):
        catalog.metadata_stage(root, cfg, 'fetch', 'work/failed')
    provenance = json.loads((root / 'work/failed/fetch/provenance.json').read_text())
    assert provenance['status'] == 'failed'
    assert provenance['exit_code'] == 1
    assert not (root / 'results').exists()
    with pytest.raises(ValueError, match='stage already exists'):
        catalog.metadata_stage(root, cfg, 'fetch', 'work/failed')


def test_historical_name_cleanup_retains_original_name():
    r = row(1, 'A1'); r['scientific_name'] = '[Elymus] breviaristatus'
    normalized = catalog.normalized_row(r)
    assert normalized['scientific_name'] == 'Elymus breviaristatus'
    assert normalized['scientific_name_original'] == '[Elymus] breviaristatus'
    assert normalized['analysis_sample_id'] == 'Elymus_breviaristatus_A1'


@pytest.mark.parametrize('name', ['Plant sp.', 'Plant sp', 'Plant SP.', 'Plant sp.  '])
def test_selection_excludes_bare_sp_names_and_retains_identifiers(fresh_project, name):
    root, dataset, cfg = fresh_project
    inputs = [dict(row(1, 'BARE'), scientific_name=name),
              dict(row(2, 'CODED'), scientific_name='Plant sp. A1A'), row(3, 'NAMED')]
    exclusions = (dataset / 'excluded_accessions.tsv').read_bytes()
    summary, output = select(fresh_project, inputs)
    assert {r['run'] for r in read_tsv(output / 'metadata.tsv')} == {'CODED', 'NAMED'}
    report = {r['taxid']: r for r in read_tsv(output / 'selection.tsv')}
    assert report['1']['decision'] == 'excluded'
    assert report['1']['reason'] == 'species_name_ends_with_sp'
    assert report['1']['selected_run'] == '' and report['1']['review'] == 'no'
    assert summary['decisions']['excluded'] == 1
    assert (dataset / 'excluded_accessions.tsv').read_bytes() == exclusions


@pytest.mark.parametrize('present,local', [(True, True), (False, True), (False, False)])
def test_bare_sp_policy_withdraws_accepted_runs_even_without_source_or_fallback(
        curated_project, present, local):
    root, dataset, cfg = curated_project
    previous = read_tsv(dataset / 'metadata.tsv')
    fields = list(previous[0])
    for entry in previous:
        if entry['taxid'] == '1':
            entry.update(scientific_name='Plant sp', species_id='Plant_sp',
                         analysis_sample_id='Plant_sp_OLD1')
    if not local:
        previous = [entry for entry in previous if entry['taxid'] != '1']
    write_tsv(dataset / 'metadata.tsv', fields, previous)
    accepted = read_tsv(dataset / 'accepted_samples.tsv')
    accepted[0]['scientific_name'] = 'Plant sp'
    write_tsv(dataset / 'accepted_samples.tsv', catalog.ACCEPTED_FIELDS, accepted)
    incoming = [row(2, 'GOOD2')]
    if present:
        incoming.append(dict(row(1, 'OLD1'), scientific_name='Plant sp.'))
    summary, output = select(curated_project, incoming)
    assert summary['unresolved_accepted_runs'] == []
    assert {r['run'] for r in read_tsv(output / 'metadata.tsv')} == {'GOOD2'}
    report = next(r for r in read_tsv(output / 'selection.tsv') if r['taxid'] == '1')
    assert (report['decision'], report['reason'], report['review']) == (
        'excluded', 'species_name_ends_with_sp', 'no')
    assert catalog.accept_candidate(root, cfg, output)['retained_success_evidence'] == 0
    assert read_tsv(dataset / 'accepted_samples.tsv') == []


def test_override_cannot_bypass_bare_sp_policy(fresh_project):
    root, dataset, cfg = fresh_project
    write_tsv(dataset / 'overrides.tsv', ['taxid', 'run', 'reason'],
              [dict(taxid='1', run='BARE', reason='previous representative')])
    _, output = select(fresh_project, [dict(row(1, 'BARE'), scientific_name='Plant sp.'), row(2, 'GOOD')])
    assert {r['run'] for r in read_tsv(output / 'metadata.tsv')} == {'GOOD'}
    report = next(r for r in read_tsv(output / 'selection.tsv') if r['taxid'] == '1')
    assert (report['decision'], report['reason']) == ('excluded', 'species_name_ends_with_sp')


def test_bare_sp_policy_uses_resolved_species_name(fresh_project, tiny_inputs):
    import sqlite3

    root, dataset, cfg = fresh_project
    taxonomy = root / 'taxa.sqlite'
    shutil.copyfile(tiny_inputs['taxonomy_db'], taxonomy)
    with sqlite3.connect(taxonomy) as db:
        named, = db.execute("SELECT taxid FROM species WHERE spname='Alpha plant'").fetchone()
        db.executemany('INSERT INTO species VALUES (?,?,?,?,?,?)', [
            (9990, 1, 'Bare sp.', '', 'species', ''),
            (9991, 9990, 'Bare sp. A1A', '', 'strain', ''),
            (9992, 1, 'Coded sp. A1A', '', 'species', ''),
        ])
    cfg['taxonomy_database'] = str(taxonomy)
    _, output = select(fresh_project, [
        dict(row(named, 'RESOLVED'), scientific_name='Alpha sp.'),
        dict(row(9991, 'BARE_PARENT'), scientific_name='Bare sp. A1A'),
        dict(row(9992, 'CODED'), scientific_name='Coded sp. A1A'),
    ])
    selected = {r['run']: r for r in read_tsv(output / 'metadata.tsv')}
    assert set(selected) == {'RESOLVED', 'CODED'}
    assert selected['RESOLVED']['scientific_name'] == 'Alpha plant'
    assert selected['CODED']['scientific_name'] == 'Coded sp-A1A'
    report = next(r for r in read_tsv(output / 'selection.tsv') if r['taxid'] == '9990')
    assert (report['scientific_name'], report['reason']) == ('Bare sp', 'species_name_ends_with_sp')


def test_historical_seed_carries_exclusions_without_retaining_old_success(curated_project):
    root, dataset, cfg = curated_project
    source = root / 'historical.tsv'
    write_tsv(source, FIELDS, [row(1, 'OLD1'), row(2, 'BAD2')])
    exclusions = root / 'historical_exclusions.tsv'
    write_tsv(exclusions, ['accession', 'reason'], [dict(accession='BAD2', reason='poor_quality')])
    with pytest.raises(ValueError, match='already exists'):
        catalog.seed_history(root, cfg, source, exclusions)
    result = catalog.seed_history(root, cfg, source, exclusions, 'native_build', replace=True)
    assert result == {'historical_samples': 2, 'accepted_samples': 0, 'exclusions': 1}
    assert not read_tsv(dataset / 'accepted_samples.tsv')
    assert read_tsv(dataset / 'excluded_accessions.tsv') == [
        dict(accession='BAD2', taxid='2', bioproject='P1', reason='poor_quality', source_build='native_build')]
    _, output = select(curated_project, [row(1, 'OLD1'), row(1, 'NEW1', bases=5000),
                                         row(2, 'RELATED2'), row(2, 'GOOD2', project='P2')])
    assert {r['run'] for r in read_tsv(output / 'metadata.tsv')} == {'NEW1', 'GOOD2'}


def test_fresh_initialization_preserves_only_enriched_exclusions(curated_project):
    root, dataset, cfg = curated_project
    exclusions = dataset / 'excluded_accessions.tsv'
    before = exclusions.read_bytes()
    with pytest.raises(ValueError, match='dataset already exists'):
        catalog.initialize_empty(root, cfg, exclusions)
    assert catalog.initialize_empty(root, cfg, exclusions, replace=True) == {
        'samples': 0, 'accepted_samples': 0, 'exclusions': 1}
    assert not read_tsv(dataset / 'metadata.tsv')
    assert not read_tsv(dataset / 'accepted_samples.tsv')
    assert exclusions.read_bytes() == before
    assert json.loads((dataset / 'provenance.json').read_text())['kind'] == 'awaiting_fresh_query'
    summary, output = select(curated_project, [row(1, 'OLD1'), row(1, 'BIG1', bases=5000),
                                              row(2, 'BAD2'), row(2, 'GOOD2', project='P2')])
    assert summary['decisions'] == {'new': 2}
    assert {r['run'] for r in read_tsv(output / 'metadata.tsv')} == {'BIG1', 'GOOD2'}


def test_taxonomy_failure_precedes_sra_retrieval(fresh_project, monkeypatch):
    root, dataset, cfg = fresh_project
    monkeypatch.setattr(catalog, 'software_identity', lambda *a: ('runtime', None, {}))
    monkeypatch.setattr(catalog, 'execute', lambda *a, **kw: pytest.fail('SRA query started'))

    def unavailable(*args):
        raise ValueError('taxonomy unavailable')

    monkeypatch.setattr(catalog, 'prepare_metadata_taxonomy', unavailable)
    with pytest.raises(ValueError, match='taxonomy unavailable'):
        catalog.update_metadata(root, cfg, 'work/failed')
    assert json.loads((root / 'work/failed/run.json').read_text())['status'] == 'failed'
    assert not (root / 'work/failed/fetch').exists()
    assert not (dataset / 'metadata.tsv').exists()


def test_fresh_fetch_uses_ncbi_query_without_historical_input(fresh_project, monkeypatch):
    root, dataset, cfg = fresh_project
    monkeypatch.setattr(catalog, 'software_identity', lambda *a: ('runtime', Path('image'), {'amalgkit': {'version': 'fixed'}}))
    commands = []
    def run(runtime, image, root, arguments, binds=(), **kwargs):
        commands.append(arguments)
        target = Path(arguments[arguments.index('--out_dir') + 1]) / 'metadata/metadata.tsv'
        write_tsv(target, FIELDS, [row(3, 'FRESH3')])
        return ['runtime', *arguments]
    monkeypatch.setattr(catalog, 'execute', run)
    result = catalog.metadata_stage(root, cfg, 'fetch', 'work/new_query')
    assert commands[0][:2] == ['amalgkit', 'metadata']
    assert commands[0][commands[0].index('--download_dir') + 1] == str(root / 'downloads')
    assert commands[0][commands[0].index('--search_string') + 1] == cfg['search_string']
    assert '--metadata' not in commands[0]
    assert read_tsv(result['metadata'])[0]['run'] == 'FRESH3'
    assert not (dataset / 'metadata.tsv').exists()
    assert not (dataset / 'accepted_samples.tsv').exists()
    assert not (root / 'results').exists()


@pytest.fixture
def completed_baseline(curated_project, monkeypatch):
    """Supply completed product evidence; portable manifest validation has its own tests."""
    import build_products
    import portable_build
    root, dataset, cfg = curated_project
    database = root / 'database'
    (database / 'provenance').mkdir(parents=True)
    rows = [row(1, 'OLD1'), row(2, 'BAD2'), row(3, 'LOW3')]
    write_tsv(database / 'metadata.tsv', FIELDS, rows)
    write_tsv(root / 'original.tsv', FIELDS, rows)
    image = root / 'fixed.sif'
    image.write_bytes(b'fixed container test receipt')
    build = {'config': yaml.safe_load((dataset / 'build.yaml').read_text()),
             'software_lock': {'engine': 'mintx', 'version': '0.7.9', 'files': [file_record(image)]}}
    write_json(database / 'provenance/build.json', build)
    manifest = database / 'manifest.json'
    write_json(manifest, {})
    products = {}
    for r in rows:
        complete = 40 if r['taxid'] == '3' else 80
        products[r['run']] = {'row': r, 'counts': {'busco_cds_single': complete,
            'busco_cds_duplicated': 0, 'busco_cds_fragmented': 0,
            'busco_cds_missing': 100 - complete, 'busco_cds_total': 100}}
    def load(*args, **kwargs):
        return {'bundle_root': str(database), 'build_id': 'fixed_build', 'products': products,
                'files': [file_record(database / p) for p in ('metadata.tsv', 'provenance/build.json')]}
    monkeypatch.setattr(build_products, 'load_complete', load)
    monkeypatch.setattr(portable_build, 'completion_path', lambda _: manifest)
    return curated_project, database, build


@pytest.mark.parametrize('problem', ['no_receipt', 'different_engine', 'different_version'])
def test_baseline_rejects_native_or_different_container(completed_baseline, problem):
    (root, dataset, cfg), database, build = completed_baseline
    if problem == 'no_receipt':
        build['software_lock'] = None
    elif problem == 'different_engine':
        build['software_lock']['engine'] = 'other'
    else:
        build['software_lock']['version'] = '0.7.8'
    write_json(database / 'provenance/build.json', build)
    before = (dataset / 'accepted_samples.tsv').read_bytes()
    with pytest.raises(ValueError, match='matching MinTx version receipt'):
        catalog.initialize(root, cfg, database, root / 'original.tsv',
                           dataset / 'excluded_accessions.tsv', replace=True)
    assert (dataset / 'accepted_samples.tsv').read_bytes() == before


@pytest.mark.parametrize('threshold, expected', [
    (0.5, ['OLD1']), (0.4, ['OLD1', 'LOW3']), (0.4001, ['OLD1']),
    (0.4000001, ['OLD1']), (0.9, [])])
def test_baseline_applies_adoption_completeness_threshold(completed_baseline, threshold, expected):
    (root, dataset, cfg), database, build = completed_baseline
    definition = yaml.safe_load(cfg['_path'].read_text())
    definition['completeness_threshold'] = threshold
    cfg['_path'].write_text(yaml.safe_dump(definition))
    cfg = catalog.configuration(root, cfg['_path'])
    original_exclusions = file_record(dataset / 'excluded_accessions.tsv')
    result = catalog.initialize(root, cfg, database, root / 'original.tsv',
                                dataset / 'excluded_accessions.tsv', replace=True)
    excluded = [run for run in ('OLD1', 'LOW3') if run not in expected]
    assert result == {'accepted_samples': len(expected), 'exclusions': 1 + len(excluded),
                      'excluded_runs': excluded}
    accepted = read_tsv(dataset / 'accepted_samples.tsv')
    assert [(r['run'], r['source_build']) for r in accepted] == [(run, 'fixed_build') for run in expected]
    assert [r['run'] for r in read_tsv(dataset / 'metadata.tsv')] == expected
    decisions = {r['accession']: r for r in read_tsv(dataset / 'excluded_accessions.tsv')}
    assert decisions['BAD2']['reason'] == 'poor_quality'
    for run in excluded:
        assert decisions[run]['reason'] == f'busco_completeness_below_{threshold}'
        assert decisions[run]['source_build'] == 'fixed_build'
    provenance = json.loads((dataset / 'provenance.json').read_text())
    assert provenance['original_exclusions'] == original_exclusions


@pytest.mark.parametrize('threshold', [-0.1, 1.1, None, True, '0.5', float('nan'), float('inf')])
def test_invalid_adoption_completeness_threshold_is_rejected(curated_project, threshold):
    root, dataset, cfg = curated_project
    definition = yaml.safe_load(cfg['_path'].read_text())
    definition['completeness_threshold'] = threshold
    cfg['_path'].write_text(yaml.safe_dump(definition))
    with pytest.raises(ValueError, match='completeness_threshold must be'):
        catalog.configuration(root, cfg['_path'])


def test_adoption_completeness_threshold_defaults_to_half(curated_project):
    root, dataset, cfg = curated_project
    definition = yaml.safe_load(cfg['_path'].read_text())
    definition.pop('completeness_threshold')
    cfg['_path'].write_text(yaml.safe_dump(definition))
    assert catalog.configuration(root, cfg['_path'])['completeness_threshold'] == 0.5


@pytest.mark.parametrize('mode', ['omitted', 'null', 'missing_file'])
def test_overrides_are_optional(curated_project, mode):
    root, dataset, cfg = curated_project
    definition = yaml.safe_load(cfg['_path'].read_text())
    if mode == 'omitted': definition.pop('overrides')
    elif mode == 'null': definition['overrides'] = None
    else: (dataset / 'overrides.tsv').unlink()
    cfg['_path'].write_text(yaml.safe_dump(definition))
    cfg = catalog.configuration(root, cfg['_path'])
    _, output = select((root, dataset, cfg), [row(1, 'OLD1')])
    catalog.accept_candidate(root, cfg, output)
    assert read_tsv(dataset / 'metadata.tsv')[0]['run'] == 'OLD1'


def test_single_update_previews_then_publishes_without_success_registration(curated_project):
    root, dataset, cfg = curated_project
    source = root / 'curated.tsv'
    write_tsv(source, FIELDS, [row(1, 'OLD1'), row(2, 'REPLACEMENT2', bases=500)])
    before = (dataset / 'metadata.tsv').read_bytes()
    preview = catalog.update_metadata(root, cfg, 'work/preview', source, dry_run=True)
    assert (dataset / 'metadata.tsv').read_bytes() == before
    assert preview['summary']['samples'] == 2
    catalog.update_metadata(root, cfg, 'work/update', source)
    assert {r['run'] for r in read_tsv(dataset / 'metadata.tsv')} == {'OLD1', 'REPLACEMENT2'}
    assert [r['run'] for r in read_tsv(dataset / 'accepted_samples.tsv')] == ['OLD1']


def test_update_saves_missing_run_review_without_publishing(curated_project):
    root, dataset, cfg = curated_project
    (dataset / 'metadata.tsv').unlink()
    evidence = (dataset / 'accepted_samples.tsv').read_bytes()
    source = root / 'curated.tsv'
    write_tsv(source, FIELDS, [row(1, 'NEW1'), row(2, 'NEW2')])
    result = catalog.update_metadata(root, cfg, 'work/review', source)
    assert result['status'] == 'review_required'
    assert 'updated' not in result
    assert 'accept_command' not in result
    assert result['summary']['unresolved_accepted_runs'] == ['OLD1']
    receipt = json.loads((root / 'work/review/run.json').read_text())
    assert receipt['status'] == 'review_required'
    assert receipt['accepted_at'] is None
    assert Path(result['candidate']).joinpath('selection.tsv').is_file()
    assert not (dataset / 'metadata.tsv').exists()
    assert (dataset / 'accepted_samples.tsv').read_bytes() == evidence


def test_update_rebuilds_and_publishes_missing_local_metadata(curated_project):
    root, dataset, cfg = curated_project
    (dataset / 'metadata.tsv').unlink()
    source = root / 'curated.tsv'
    write_tsv(source, FIELDS, [row(1, 'OLD1'), row(2, 'NEW2')])
    result = catalog.update_metadata(root, cfg, 'work/rebuild', source)
    assert result['updated']['retained_success_evidence'] == 1
    assert {r['run'] for r in read_tsv(dataset / 'metadata.tsv')} == {'OLD1', 'NEW2'}
    assert json.loads((root / 'work/rebuild/run.json').read_text())['status'] == 'complete'


def test_excluding_last_representative_publishes_empty_metadata(curated_project):
    root, dataset, cfg = curated_project
    write_tsv(dataset / 'excluded_accessions.tsv', ['accession', 'reason'],
              [{'accession': 'OLD1', 'reason': 'misidentified'}, {'accession': 'BAD2', 'reason': 'unusable'}])
    source = root / 'curated.tsv'
    write_tsv(source, FIELDS, [row(1, 'OLD1'), row(2, 'BAD2')])
    result = catalog.update_metadata(root, cfg, 'work/empty', source)
    assert result['summary']['samples'] == 0
    assert read_tsv(dataset / 'metadata.tsv') == []
    assert read_tsv(dataset / 'accepted_samples.tsv') == []


def test_update_runs_fetch_and_curation_before_publishing(fresh_project, monkeypatch):
    root, dataset, cfg = fresh_project
    actions = []
    def stage(root, cfg, action, work):
        actions.append(action)
        target = Path(work) / action / 'metadata/metadata.tsv'
        write_tsv(target, FIELDS, [row(3, 'NEW3')])
        return {'metadata': str(target)}
    monkeypatch.setattr(catalog, 'metadata_stage', stage)
    catalog.update_metadata(root, cfg, 'work/full_update')
    assert actions == ['fetch', 'curate']
    assert [r['run'] for r in read_tsv(dataset / 'metadata.tsv')] == ['NEW3']
    assert not read_tsv(dataset / 'accepted_samples.tsv')


def test_automatic_update_records_utc_work_and_later_acceptance(curated_project, monkeypatch, capsys):
    root, dataset, cfg = curated_project
    source = root / 'curated candidates.tsv'
    write_tsv(source, FIELDS, [row(1, 'OLD1'), row(2, 'REPLACEMENT2')])
    before = (dataset / 'metadata.tsv').read_bytes()
    monkeypatch.setattr(catalog, 'now', lambda: '2026-10-02T12:15:00+09:00')
    monkeypatch.setenv('SLURM_JOB_ID', '12345')

    result = catalog.update_metadata(root, cfg, source=source, dry_run=True)
    work = root / 'work/datasets/leaf/20261002T031500Z'
    assert result['work'] == str(work)
    assert result['run_id'] == work.name
    assert (dataset / 'metadata.tsv').read_bytes() == before
    run = json.loads((work / 'run.json').read_text())
    assert run['mode'] == 'reselect' and run['status'] == 'complete'
    assert run['source_metadata'] == file_record(source)
    assert run['source_run'] is None
    assert run['selection_config'] == file_record(cfg['_path'])
    assert run['slurm_job_id'] == '12345'
    assert run['accepted_at'] is None
    assert run['metadata_history']['fetched_at'] is None
    command = shlex.split(result['accept_command'])
    assert command == [str(root / 'run_metadata.sh'), 'accept', '--config', str(cfg['_path']),
                       '--candidate', str(work / 'candidate')]
    assert f'metadata work: {work}' in capsys.readouterr().err

    monkeypatch.setattr(catalog, 'now', lambda: '2026-10-02T04:00:00+00:00')
    catalog.accept_candidate(root, cfg, work / 'candidate')
    accepted = json.loads((work / 'run.json').read_text())
    assert accepted['accepted_at'] == '2026-10-02T04:00:00+00:00'
    assert accepted['metadata_history']['accepted_at'] == accepted['accepted_at']
    assert accepted['finished_at'] == run['finished_at']
    assert json.loads((dataset / 'provenance.json').read_text())['metadata_run'] == {
        'run_id': work.name, 'work': str(work)}


@pytest.mark.parametrize('occupied', ['directory', 'file', 'dangling_symlink'])
def test_automatic_update_collision_fails_before_processing(curated_project, monkeypatch, occupied):
    root, dataset, cfg = curated_project
    monkeypatch.setattr(catalog, 'now', lambda: '2026-10-02T03:15:00+00:00')
    work = root / 'work/datasets/leaf/20261002T031500Z'
    work.parent.mkdir(parents=True)
    if occupied == 'directory':
        work.mkdir()
        (work / 'sentinel').write_text('original')
    elif occupied == 'file':
        work.write_text('original')
    else:
        work.symlink_to('absent')
    monkeypatch.setattr(catalog, 'metadata_stage', lambda *a: pytest.fail('collision must precede NCBI processing'))
    before = (dataset / 'metadata.tsv').read_bytes()
    with pytest.raises(ValueError, match='metadata work directory already exists'):
        catalog.update_metadata(root, cfg)
    assert list(work.parent.iterdir()) == [work]
    assert (dataset / 'metadata.tsv').read_bytes() == before
    if occupied == 'directory':
        assert (work / 'sentinel').read_text() == 'original'
    elif occupied == 'file':
        assert work.read_text() == 'original'
    else:
        assert work.is_symlink() and not work.exists()


def test_concurrent_updates_in_same_second_preserve_the_winning_run(curated_project, monkeypatch):
    from concurrent.futures import ThreadPoolExecutor
    root, dataset, cfg = curated_project
    source = root / 'curated.tsv'
    write_tsv(source, FIELDS, [row(1, 'OLD1')])
    monkeypatch.setattr(catalog, 'now', lambda: '2026-10-02T03:15:00+00:00')
    with ThreadPoolExecutor(max_workers=2) as executor:
        futures = [executor.submit(catalog.update_metadata, root, cfg, source=source, dry_run=True)
                   for _ in range(2)]
    succeeded = [future.result() for future in futures if future.exception() is None]
    errors = [future.exception() for future in futures if future.exception() is not None]
    assert len(succeeded) == len(errors) == 1
    assert isinstance(errors[0], ValueError)
    assert 'already exists' in str(errors[0])
    work = Path(succeeded[0]['work'])
    assert json.loads((work / 'run.json').read_text())['status'] == 'complete'
    assert [row['run'] for row in read_tsv(work / 'candidate/metadata.tsv')] == ['OLD1']
    assert list(work.parent.iterdir()) == [work]


def test_reselection_tracks_original_run_and_fetch_date(fresh_project, monkeypatch):
    root, dataset, cfg = fresh_project
    monkeypatch.setattr(catalog, 'now', lambda: '2026-10-02T03:15:00+00:00')
    monkeypatch.setattr(catalog, 'software_identity', lambda *a: ('runtime', Path('image'), {}))
    def execute(runtime, image, root, arguments, binds=(), **kwargs):
        target = Path(arguments[arguments.index('--out_dir') + 1]) / 'metadata/metadata.tsv'
        write_tsv(target, FIELDS, [row(3, 'NEW3')])
        return ['runtime', *arguments]
    monkeypatch.setattr(catalog, 'execute', execute)
    first = catalog.update_metadata(root, cfg)
    work = Path(first['work'])
    run = json.loads((work / 'run.json').read_text())
    assert run['mode'] == 'refresh' and run['status'] == 'complete'
    assert run['metadata_history']['fetched_at'] == run['started_at']
    from build_versioning import metadata_fetch
    assert metadata_fetch(json.loads((dataset / 'provenance.json').read_text()))['taxdump']['sha256'] == 'a' * 64
    assert run['accepted_at'] is not None

    monkeypatch.setattr(catalog, 'now', lambda: '2026-10-03T03:15:00+00:00')
    monkeypatch.setattr(catalog, 'metadata_stage', lambda *a: pytest.fail('reselection must reuse curated metadata'))
    result = catalog.update_metadata(root, cfg, source=work / 'curate/metadata/metadata.tsv')
    reselected = json.loads((Path(result['work']) / 'run.json').read_text())
    assert reselected['mode'] == 'reselect'
    assert reselected['source_run'] == {'run_id': work.name, 'work': str(work)}
    assert reselected['metadata_history'] == {
        'fetched_at': '2026-10-02T03:15:00+00:00',
        'selected_at': '2026-10-03T03:15:00+00:00',
        'accepted_at': '2026-10-03T03:15:00+00:00'}
    assert not (Path(result['work']) / 'fetch').exists()
    assert not (Path(result['work']) / 'curate').exists()


def test_explicit_work_can_use_prepared_curation_and_cannot_overwrite_run(curated_project):
    root, dataset, cfg = curated_project
    source = root / 'work/custom attempt/curate/metadata/metadata.tsv'
    write_tsv(source, FIELDS, [row(1, 'OLD1')])
    result = catalog.update_metadata(root, cfg, 'work/custom attempt', source, dry_run=True)
    work = Path(result['work'])
    run = (work / 'run.json').read_bytes()
    assert json.loads(run)['source_run'] is None
    assert shlex.split(result['accept_command'])[-1] == str(work / 'candidate')
    with pytest.raises(ValueError, match='already exists'):
        catalog.update_metadata(root, cfg, 'work/custom attempt', source, dry_run=True)
    assert (work / 'run.json').read_bytes() == run


@pytest.mark.parametrize('mode', ['refresh', 'reselect'])
def test_failed_update_preserves_run_history_and_adopted_metadata(curated_project, monkeypatch, mode):
    root, dataset, cfg = curated_project
    monkeypatch.setattr(catalog, 'now', lambda: '2026-10-02T03:15:00+00:00')
    before = (dataset / 'metadata.tsv').read_bytes()
    source = root / 'invalid.tsv' if mode == 'reselect' else None
    if source is not None:
        source.write_text('invalid\n')
        message = 'curated source requires unique columns'
    else:
        def fail(*args):
            raise ValueError('fetch failed')
        monkeypatch.setattr(catalog, 'metadata_stage', fail)
        message = 'fetch failed'
    with pytest.raises(ValueError, match=message):
        catalog.update_metadata(root, cfg, source=source)
    work = root / 'work/datasets/leaf/20261002T031500Z'
    run = json.loads((work / 'run.json').read_text())
    assert run['status'] == 'failed' and run['mode'] == mode
    assert run['finished_at'] is not None and message in run['error']
    assert run['accepted_at'] is None
    assert not (work / 'candidate').exists()
    assert (dataset / 'metadata.tsv').read_bytes() == before


def test_reselection_rejects_work_outside_project_work(curated_project):
    root, dataset, cfg = curated_project
    source = root / 'curated.tsv'
    write_tsv(source, FIELDS, [row(1, 'OLD1')])
    with pytest.raises(ValueError, match='must be under project work'):
        catalog.update_metadata(root, cfg, 'outside', source, dry_run=True)
    assert not (root / 'outside').exists()


def test_acceptance_rejects_mismatched_run_reference_before_publishing(curated_project):
    root, dataset, cfg = curated_project
    source = root / 'curated.tsv'
    write_tsv(source, FIELDS, [row(1, 'OLD1')])
    result = catalog.update_metadata(root, cfg, 'work/preview', source, dry_run=True)
    candidate = Path(result['candidate'])
    provenance = json.loads((candidate / 'provenance.json').read_text())
    provenance['metadata_run']['work'] = str(root / 'unrelated')
    write_json(candidate / 'provenance.json', provenance)
    before = (dataset / 'metadata.tsv').read_bytes()
    with pytest.raises(ValueError, match='does not match its work directory'):
        catalog.accept_candidate(root, cfg, candidate)
    assert (dataset / 'metadata.tsv').read_bytes() == before
    assert not (root / 'unrelated').exists()

def test_species_taxonomy_groups_merged_and_infraspecific_runs(fresh_project, tiny_inputs):
    import sqlite3

    root, dataset, cfg = fresh_project
    taxonomy = root / 'taxa.sqlite'
    shutil.copyfile(tiny_inputs['taxonomy_db'], taxonomy)
    with sqlite3.connect(taxonomy) as db:
        tid, = db.execute("SELECT taxid FROM species WHERE spname='Alpha plant'").fetchone()
        db.execute('INSERT INTO merged VALUES (9998, ?)', (tid,))
        db.execute("INSERT INTO species VALUES (9999, ?, 'Alpha plant subsp. plant', '', 'subspecies', '')", (tid,))
    cfg['taxonomy_database'] = str(taxonomy)
    write_tsv(dataset / 'overrides.tsv', ['taxid', 'run', 'reason'],
              [dict(taxid=tid, run='REUSE', reason='verified historical run')])
    summary, output = select(fresh_project, [row(9998, 'REUSE'), row(9999, 'LARGER', bases=1000)])
    selected, = read_tsv(output / 'metadata.tsv')
    assert summary['samples'] == 1
    assert (selected['run'], selected['taxid'], selected['taxid_original'], selected['scientific_name']) == (
        'REUSE', str(tid), '9998', 'Alpha plant')


def test_confirmed_reassignment_reselects_old_and_new_species(curated_project, tiny_inputs, monkeypatch):
    root, dataset, cfg = curated_project
    taxonomy = root / 'taxa.sqlite'
    shutil.copyfile(tiny_inputs['taxonomy_db'], taxonomy)
    cfg['taxonomy_database'] = str(taxonomy)
    source_rows = read_tsv(tiny_inputs['metadata'])
    old, new = [source_rows[i] for i in (0, 2)]
    adopted = row(old['taxid'], 'MOVED')
    adopted['scientific_name'] = old['scientific_name']
    write_tsv(dataset / 'metadata.tsv', FIELDS, [adopted])
    write_tsv(dataset / 'accepted_samples.tsv', catalog.ACCEPTED_FIELDS,
              [dict({key: adopted[key] for key in catalog.ACCEPTED_FIELDS[:4]},
                    busco_complete=80, busco_total=100, source_build='completed')])
    write_tsv(dataset / 'overrides.tsv', ['taxid', 'run', 'reason'],
              [dict(taxid=new['taxid'], run='VERIFIED', reason='verified database product')])

    def confirm(self, run, species, taxonomy):
        assert run == 'MOVED' and species == new['taxid']
        return dict(run=run, species_taxid=species, biosample='SAMN1')

    monkeypatch.setattr('ncbi_sample.NCBISamples.confirm', confirm)
    summary, output = select(curated_project, [
        row(old['taxid'], 'REPLACEMENT'),
        row(new['taxid'], 'MOVED', bases=1000),
        row(new['taxid'], 'VERIFIED'),
    ])
    selected = read_tsv(output / 'metadata.tsv')
    assert summary['samples'] == 2
    assert {r['taxid']: r['run'] for r in selected} == {
        old['taxid']: 'REPLACEMENT', new['taxid']: 'VERIFIED'}
    provenance = json.loads((output / 'provenance.json').read_text())
    update, = provenance['identity_updates']
    assert update['old']['taxid'] == old['taxid']
    assert update['new']['taxid'] == new['taxid']
    assert update['confirmation']['biosample'] == 'SAMN1'
    assert catalog.accept_candidate(root, cfg, output)['retained_success_evidence'] == 0


@pytest.mark.parametrize('present', [False, True])
def test_frozen_taxonomy_revisits_adopted_merged_id(curated_project, tiny_inputs, present):
    import sqlite3

    root, dataset, cfg = curated_project
    taxonomy = root / 'taxa.sqlite'
    shutil.copyfile(tiny_inputs['taxonomy_db'], taxonomy)
    cfg['taxonomy_database'] = str(taxonomy)
    adopted = {**row(42, 'OLD1'), 'scientific_name': 'Alpha plant'}
    write_tsv(dataset / 'metadata.tsv', FIELDS, [adopted])
    write_tsv(dataset / 'accepted_samples.tsv', catalog.ACCEPTED_FIELDS,
              [dict({key: adopted[key] for key in catalog.ACCEPTED_FIELDS[:4]},
                    busco_complete=80, busco_total=100, source_build='completed')])
    with sqlite3.connect(taxonomy) as db:
        db.execute("UPDATE species SET taxid=9998, spname='Renamed plant' WHERE taxid=42")
        db.execute('INSERT INTO merged VALUES (42, 9998)')
    candidates = [adopted, row(43, 'OTHER')] if present else [row(43, 'OTHER')]
    summary, output = select(curated_project, candidates)
    if present:
        chosen, = [row for row in read_tsv(output / 'metadata.tsv') if row['run'] == 'OLD1']
        assert (chosen['taxid'], chosen['taxid_original'], chosen['scientific_name']) == (
            '9998', '42', 'Renamed plant')
        assert catalog.accept_candidate(root, cfg, output)['retained_success_evidence'] == 0
    else:
        assert summary['unresolved_accepted_runs'] == ['OLD1']
        with pytest.raises(ValueError, match='lack a usable identity'):
            catalog.accept_candidate(root, cfg, output)
        assert read_tsv(dataset / 'accepted_samples.tsv')[0]['taxid'] == '42'
