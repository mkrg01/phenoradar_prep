"""Copied completed builds work without access to their original project."""
import copy
import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

import analysis
import dataset
from build_products import complete, load_complete
from common import read_tsv, write_json, write_tsv
from dataset_assets import digest
from portable_build import completion_path
from test_datasets import dataset_project, imported


def execute(root, path, target, env, mapping=False):
    cmd = [shutil.which('snakemake'), '--snakefile', str(root/'workflow/Snakefile'),
           '--configfile', str(path/'pipeline.yaml'), '--cores','2','--resources','mem_mb=16000']
    if mapping: cmd += ['--set-threads','odb_map=1','--set-resources','odb_map:mem_mb=3000']
    result = subprocess.run([*cmd,'--',target],cwd=root,env=env,capture_output=True,text=True,timeout=120)
    if result.returncode:
        logs = '\n'.join(str(p)+': '+p.read_text()[-1500:] for p in (root/'results').rglob('*.log'))
        pytest.fail(result.stdout+result.stderr+logs)


@pytest.fixture
def completed_project(dataset_project, fake_odb, frozen_reference, command_environment):
    root = dataset_project
    if not shutil.which('snakemake') or not shutil.which('seqkit'):
        pytest.skip('Snakemake and seqkit required')
    imported(root)
    taxonomy = root/'resources/taxonomy/taxa.sqlite'; taxonomy.parent.mkdir(parents=True)
    shutil.copy2(root/'input/taxa.sqlite', taxonomy)
    reference = root/'resources/orthodb/v12_3193'; reference.parent.mkdir(parents=True)
    reference.symlink_to(frozen_reference, target_is_directory=True)
    env = command_environment({'python':os.sys.executable,'seqkit':shutil.which('seqkit'),'ODB-mapper':fake_odb})
    events = root.parent/'events.txt'; env['FAKE_ODB_LOG'] = str(events)
    build = dataset.prepare(root,'base',root/'config/build.yaml')
    dataset.materialize(build)
    execute(root,build,'database',env,mapping=True)
    complete(build)
    return root,build,env,events


def test_quickstart_expression_outputs(completed_project):
    root, build, env, _ = completed_project
    examples = Path(__file__).resolve().parents[1] / "examples/minimal"
    shutil.copytree(examples, root / "examples/minimal")
    run = analysis.prepare(root, "expression", root / "examples/minimal/analysis.yaml", build)
    execute(root, run, "all", env)
    analysis.validate_outputs(run, analysis.load(run))
    for relative in ("metadata/species_metadata.tsv", "orthogroups/expression/tpm.tsv.zst",
                     "orthogroups/expression/mapping_qc.tsv"):
        assert read_tsv(run / relative)
    assert not (run / "expression/sequence_tpm.tsv.gz").exists()
    assert (build / "database/qc/gene_counts.svg").is_file()
    assert read_tsv(build / "database/qc/gene_counts.tsv") == read_tsv(run / "input/qc/gene_counts.tsv")
    assert (run / "orthogroups/expression/gene_counts.svg").is_file()


def test_bundle_relocation_and_analysis(completed_project):
    root,build,env,events = completed_project
    source = build/'database'
    assert (source/'manifest.json').exists()
    assert complete(build) == build/'completed.json'
    # A crash after products publication but before the pointer is recoverable.
    (build/'completed.json').unlink()
    assert complete(build) == build/'completed.json'
    original = json.loads((source/'manifest.json').read_text())
    assert original['schema_version'] == 6
    assert original['tpm'] == {'multimap': 'error', 'representative': 'group'}
    assert (source/'expression/runs/A1.tsv.gz').is_file()
    odb_snapshot = json.loads((source/'odb/snapshot.json').read_text())
    assert odb_snapshot['reference_sha256s'] == []
    assert all(not Path(r['path']).is_absolute() for r in original['files'])
    second = root.parent/'second'; second.mkdir()
    for directory in ['workflow','config']:
        shutil.copytree(root/directory,second/directory)
    shutil.copy2(root/'run_pipeline.sh',second/'run_pipeline.sh')
    # Only products (and an independent taxonomy reference) are transported.
    moved = second/'results/copied/database'
    shutil.copytree(source,moved)
    taxonomy = second/'resources/taxonomy'; taxonomy.mkdir(parents=True)
    shutil.copy2(root/'resources/taxonomy/taxa.sqlite',taxonomy/'taxa.sqlite')
    cfg = yaml.safe_load((second/'config/analysis.yaml').read_text())
    cfg['inputs']['species_trait'] = None
    cfg['phylogeny']['trees'] = []; cfg['phylogeny']['contrast_pairs']['enabled'] = False
    (second/'config/analysis.yaml').write_text(yaml.safe_dump(cfg))
    offline = root.with_name('original-unavailable')
    root.rename(offline)
    try:
        loaded = load_complete(moved)
        assert all(Path(p['path']).is_relative_to(moved) for p in loaded['files'])
        assert completion_path(moved.parent) == moved/'manifest.json'
        run = analysis.prepare(second,'copied',second/'config/analysis.yaml',moved)
        assert run == second/'results/copied/downstream/copied'
        execute(second,run,'all',env)
        analysis.validate_outputs(run, analysis.load(run))
        assert {r['species'] for r in read_tsv(run/'orthogroups/expression/tpm.tsv.zst')} == {'Alpha_plant_A1','Beta_sp-X_B1'}
        assert not (run/'orthogroups/expression/runs/A1.qc.json').samefile(moved/'expression/runs/A1.qc.json')
        assert not events.exists()
    finally:
        offline.rename(root)


def test_bundle_rejects_missing_corrupt_and_escaping_paths(completed_project):
    root,build,_,_ = completed_project
    dest = root.parent/'copied-products'; shutil.copytree(build/'database',dest)
    manifest = dest/'manifest.json'; original = json.loads(manifest.read_text())
    entry = original['products']['Alpha_plant_A1']['protein']
    protein = dest/entry['path']; original_bytes = protein.read_bytes()
    protein.unlink()
    with pytest.raises(ValueError,match='registered file missing'): load_complete(dest)
    protein.write_bytes(original_bytes+b'changed')
    with pytest.raises(ValueError,match='registered file changed'): load_complete(dest)
    protein.write_bytes(original_bytes)
    for replacement in ['../outside.fa','/tmp/outside.fa']:
        bad = copy.deepcopy(original)
        bad['files'][0]['path'] = replacement
        bad['sha256'] = digest({k:v for k,v in bad.items() if k!='sha256'})
        write_json(manifest,bad)
        with pytest.raises(ValueError,match='invalid relative product path'): load_complete(dest,verify_files=False)
    write_json(manifest,original)
    outside = root.parent/'outside.fa'; outside.write_bytes(original_bytes)
    protein.unlink(); protein.symlink_to(outside)
    with pytest.raises(ValueError,match='escapes bundle'): load_complete(dest,verify_files=False)


@pytest.mark.parametrize('schema', [3, 4, 5])
def test_unsupported_database_schema_is_rejected(tmp_path, schema):
    legacy = tmp_path / 'products'
    legacy.mkdir()
    manifest = legacy / 'manifest.json'
    old = {'schema_version': schema, 'kind': 'completed_build'}
    old['sha256'] = digest(old)
    write_json(manifest, old)
    for path in (legacy, manifest):
        with pytest.raises(ValueError, match='unsupported database format: expected schema 6'):
            load_complete(path)
    with pytest.raises(ValueError, match='build is incomplete'):
        load_complete(legacy.parent)


@pytest.mark.parametrize('prepared_report', [True, False])
def test_publication_uses_final_taxonomy_exclusions(dataset_project, tmp_path, prepared_report):
    from portable_build import publish_products
    source = imported(dataset_project)
    data = load_complete(source)
    excluded = dict(species='Removed_plant_D1', run='D1', taxid='999', resolved_taxid='',
                    action='exclude', reason='taxid_unresolved', source='taxonomy')
    data['excluded_runs'] = [excluded]
    build = tmp_path / 'publication'
    build.mkdir()
    if prepared_report:
        write_tsv(build / 'excluded_runs.tsv', ['species', 'run', 'reason'], [])
    write_json(build / 'taxonomy_selection.json', {'rows': [excluded]})
    fields = ['species', 'run', 'taxid', 'resolved_taxid', 'action', 'reason']
    for name in ('taxonomy_selection.tsv', 'taxonomy_excluded_runs.tsv'):
        write_tsv(build / name, fields, [{key: excluded[key] for key in fields}])
    published = publish_products(build, data)
    assert read_tsv(published.parent / 'excluded_runs.tsv') == [
        {key: excluded[key] for key in ('species', 'run', 'reason')}]
    assert load_complete(published)['excluded_runs'] == [excluded]
    for name in ('taxonomy_selection.json', 'taxonomy_selection.tsv', 'taxonomy_excluded_runs.tsv'):
        assert (published.parent / 'provenance' / name).read_bytes() == (build / name).read_bytes()
    if prepared_report:
        assert read_tsv(build / 'excluded_runs.tsv') == []


def test_publishing_preserves_source_verification_after_hard_links(completed_project, tmp_path, monkeypatch):
    import common
    import dataset_assets as assets
    from portable_build import publish_products
    from verification_cache import verification_cache
    _, build, _, _ = completed_project
    before = (build / 'database/manifest.json').read_bytes()
    with verification_cache(tmp_path / 'verification.sqlite') as cache:
        source = load_complete(build)
        entries = [product[key] for product in source['products'].values()
                   for key in ('cds', 'busco', 'abundance', 'protein', 'expression')]
        identities = {tuple(assets.stat_identity(entry['path'])[:2]) for entry in entries}
        hash_file = common.sha256
        def forbid_payload_reads(path):
            stat = Path(path).stat()
            if (stat.st_dev, stat.st_ino) in identities:
                pytest.fail(f'published source payload was rehashed: {path}')
            return hash_file(path)
        monkeypatch.setattr(common, 'sha256', forbid_payload_reads)
        monkeypatch.setattr(assets, 'sha256', forbid_payload_reads)
        new_build = tmp_path / 'new-publication'
        new_build.mkdir()
        published = publish_products(new_build, source)
        for entry in entries:
            assets.verify(entry)
        moved = load_complete(published)
        for species, product in source['products'].items():
            for key in ('cds', 'busco', 'abundance', 'protein', 'expression'):
                old, new = product[key], moved['products'][species][key]
                assert old['sha256'] == new['sha256']
                assert Path(old['path']).samefile(new['path'])
                assert cache.matches(old['path'], old['sha256'], assets.stat_identity(old['path']))
    assert (build / 'database/manifest.json').read_bytes() == before


def test_database_expression_and_policy_are_required(completed_project):
    root, build, _, _ = completed_project
    config = root / 'bad-analysis.yaml'
    config.write_text('tpm:\n  multimap: split\n')
    with pytest.raises(ValueError, match='unknown analysis settings: tpm'):
        analysis.prepare(root, 'bad', config, build)
    database = root.parent / 'incomplete-database'
    shutil.copytree(build / 'database', database)
    manifest = database / 'manifest.json'
    original = json.loads(manifest.read_text())
    for policy in ('drop', 'split'):
        bad = copy.deepcopy(original)
        bad['tpm']['multimap'] = policy
        bad['sha256'] = digest({k:v for k,v in bad.items() if k != 'sha256'})
        write_json(manifest, bad)
        with pytest.raises(ValueError, match='database TPM policy must be error'):
            load_complete(database, verify_files=False)
    write_json(manifest, original)
    product = original['products']['Alpha_plant_A1']
    expression = database / product['expression']['path']
    expression.write_text('corrupt\n')
    with pytest.raises(ValueError, match='registered file changed'):
        load_complete(database)
    bad = copy.deepcopy(original)
    bad['products']['Alpha_plant_A1'].pop('expression')
    bad['sha256'] = digest({k:v for k,v in bad.items() if k != 'sha256'})
    write_json(manifest, bad)
    with pytest.raises(ValueError, match='incomplete database product'):
        load_complete(database, verify_files=False)


def test_downstream_completion_records_outputs_without_its_own_receipt(completed_project, monkeypatch):
    root, build, _, _ = completed_project
    config = root / 'completion-analysis.yaml'
    config.write_text('inputs:\n  species_trait: null\nphylogeny:\n  trees: []\n  contrast_pairs:\n    enabled: false\n')
    downstream = analysis.prepare(root, 'finished', config, build)
    def run_pipeline(command, **kwargs):
        assert command[-1] == 'all'
        write_json(downstream / 'run.json', {'completed': True})
        write_json(downstream / 'metadata/selection.json', {})
        write_tsv(downstream / 'metadata/samples.tsv', ['species', 'run', 'odb_species', 'scientific_name', 'taxid'],
                  [dict(species='Alpha_plant_A1', run='A1', odb_species='Alpha_plant_A1', scientific_name='Alpha plant', taxid=42)])
        write_tsv(downstream / 'metadata/species_metadata_base.tsv', ['species', 'C4', 'contrast_pair_id', 'family'],
                  [dict(species='Alpha_plant_A1', C4='', contrast_pair_id='', family='Plantaceae')])
        write_tsv(downstream / 'orthogroups/expression/tpm.tsv', ['species', 'run', 'orthogroup', 'tpm'],
                  [dict(species='Alpha_plant_A1', run='A1', orthogroup='OG1', tpm=1000000)])
        write_tsv(downstream / 'orthogroups/expression/mapping_qc.tsv', ['species', 'run'],
                  [dict(species='Alpha_plant_A1', run='A1')])
        write_tsv(downstream / 'expression/sequence_tpm.tsv.gz', ['species', 'sequence_id', 'tpm'],
                  [dict(species='Alpha_plant_A1', sequence_id='Alpha_plant_A1_g1', tpm='1000000')])
        write_tsv(downstream / 'metadata/metadata_high_busco.tsv', ['species', 'family', 'order'],
                  [dict(species='Alpha_plant_A1', family='Plantaceae', order='Plantales')])
        from consumer_metadata import create
        create(downstream / 'metadata/species_metadata_base.tsv', downstream / 'metadata/metadata_high_busco.tsv',
               downstream / 'metadata/species_metadata.tsv')
    legacy = downstream / 'phenoradar_inputs/keep.txt'
    legacy.parent.mkdir()
    legacy.write_text('Existing input bundle\n')
    monkeypatch.setattr(analysis.subprocess, 'run', run_pipeline)
    analysis.run(downstream, local=True)
    assert legacy.read_text() == 'Existing input bundle\n'
    assert analysis.status(downstream)['state'] == 'complete'
    receipt = json.loads((downstream / 'completed.json').read_text())
    paths = {Path(entry['path']).relative_to(downstream).as_posix() for entry in receipt['files']}
    assert paths == {'run.json', 'metadata/samples.tsv', 'metadata/selection.json',
                     'orthogroups/expression/tpm.tsv', 'orthogroups/expression/mapping_qc.tsv',
                     'metadata/species_metadata.tsv', 'expression/sequence_tpm.tsv.gz',
                     'metadata/metadata_high_busco.tsv', 'metadata/species_metadata_base.tsv', 'metadata/species_metadata.json'}
    analysis.run(downstream, local=True)
    assert analysis.status(downstream)['state'] == 'complete'
    (downstream / 'orthogroups/expression/tpm.tsv').write_text('changed\n')
    assert not analysis.status(downstream)['verification']['performed']
    with pytest.raises(ValueError, match='registered file changed'):
        analysis.status(downstream, verify_outputs=True)
