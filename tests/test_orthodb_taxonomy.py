import gzip
import json
import sqlite3
import subprocess
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

import pytest

import orthodb_markers as odb
from orthodb_taxonomy import prepare

from common import read_tsv
from dataset_assets import record
from angiosperms353 import screen
from angiosperms353_reference import fasta


@pytest.fixture
def catalogue(tmp_path):
    taxonomy = tmp_path / 'taxonomy.sqlite'
    with sqlite3.connect(taxonomy) as db:
        db.executescript("""
            CREATE TABLE species(taxid INT, spname TEXT, rank TEXT, track TEXT);
            CREATE TABLE merged(taxid_old INT, taxid_new INT);
            INSERT INTO species VALUES (7742,'Vertebrata','subphylum','7742');
            INSERT INTO species VALUES (30,'Order','order','30');
            INSERT INTO species VALUES (20,'Family A','family','20,30'), (21,'Family B','family','21,30');
            INSERT INTO species VALUES (10,'Genus A','genus','10,20,30'),
                (11,'Genus B','genus','11,20,30'), (12,'Genus C','genus','12,21,30');
            INSERT INTO species VALUES (101,'Genus A queried','species','101,10,20,30,7742'),
                (102,'Genus B related','species','102,11,20,30,7742'),
                (103,'Genus C alternative','species','103,12,21,30,7742');
        """)

    lineage = 'vertebrata_odb12.2'
    dataset = tmp_path / lineage
    dataset.mkdir()
    (dataset / 'dataset.cfg').write_text(f'name={lineage}\ndomain=eukaryota\nOrthoDB_version=12.2\nnumber_of_BUSCOs=2\n')
    loci = ['1at7742', '2at7742']
    (dataset / 'scores_cutoff').write_text(''.join(f'{locus}\t20\n' for locus in loci))
    return taxonomy, lineage, dataset, loci


def flat_files(directory, loci):
    with gzip.open(directory / 'odb12v2_OG2genes.tab.gz', 'wt') as groups, \
            gzip.open(directory / 'odb12v2_aa_fasta.gz', 'wt') as proteins:
        for index, locus in enumerate(loci):
            for taxid, aa in [(101, 'F'), (102, 'F'), (103, 'M')]:
                gene = f'{taxid}_0:0{index}'
                groups.write(f'{locus}\t{gene}\n')
                proteins.write(f'>{gene} description\n{aa * 80}\n')
        groups.write(f'{loci[1]}\t101_0:02\n999at10\t103_0:01\n')
        proteins.write('>101_0:02\n' + 'L' * 80 + '\n')


def test_orthodb_screen_reuses_busco_and_selects_rank_with_enough_votes(tmp_path, monkeypatch, catalogue):
    taxonomy, lineage, dataset, loci = catalogue
    flat_files(tmp_path, loci)
    # Extra groups in BUSCO's own search database must not affect the screen.
    with gzip.open(dataset / 'refseq_db.faa.gz', 'wt') as handle:
        handle.write('>50006at3193_88036_0:00739d\nMM\n')
    cds = tmp_path / 'sample.fna'
    cds.write_text('>cds1\n' + 'ATG' * 80 + '\n>cds2\n' + 'ATG' * 80 + '\n')
    table = tmp_path / 'full_table.tsv'
    table.write_text(
        f'# The lineage dataset is: {lineage} (Creation date: 2026-05-13)\n'
        '# Busco id\tStatus\tSequence\tScore\tLength\n'
        + ''.join(f'{locus}\tComplete\tcds{index}:1-240\t80\t80\n'
                  for index, locus in enumerate(loci, start=1)))
    monkeypatch.setattr('taxonomy_screen_jobs.tool_versions', lambda method: {'busco': 'test', 'mmseqs': 'test'})
    run = subprocess.run

    def search(argv, **kwargs):
        assert argv[0] != 'busco', 'the compatible BUSCO table should be reused'
        if argv[0] != 'mmseqs':
            return run(argv, **kwargs)
        assert argv[:2] == ['mmseqs', 'easy-search'] and argv[argv.index('--search-type') + 1] == '1'
        [(query, sequence)] = list(fasta(argv[2]))
        with open(argv[4], 'w') as handle:
            for target, protein in fasta(argv[3]):
                score = sum(a == b for a, b in zip(sequence, protein, strict=True))
                handle.write(f'{query}\t{target}\t{score}\t1\t80\t1\t80\t80M\n')

    monkeypatch.setattr('angiosperms353.subprocess.run', search)
    samples = [dict(run='ERR1', taxid='101', cds=record(cds), busco=record(table), busco_lineage=lineage)]
    output = tmp_path / 'screen'
    options = dict(cache=tmp_path / 'cache', taxonomy=taxonomy, output=output, busco_lineage=lineage,
                   busco_dataset=dataset, min_loci=2, config={'storage': {'temporary_directory': 'workspace'}})
    result = screen(samples, **options, flat_dir=tmp_path, offline=True)
    assert screen(samples, **options) == result
    assert result['statuses'] == {'discordant': 1}
    [summary] = read_tsv(output / 'summary.tsv')
    assert (summary['rank'], summary['alternative'], summary['voted_loci']) == ('family', '21', '2')
    [row] = read_tsv(output / 'taxonomy_summary.tsv')
    assert row['Assessment rank'] == 'family'
    assert not (output / 'taxonomy_by_rank.tsv').exists()
    assert read_tsv(output / 'loci.tsv')[0]['shared_residues'] == '80'
    manifest = json.loads((output / 'screen.json').read_text())
    assert manifest['kind'] == 'orthodb_qc' and manifest['reference']['release'] == '12.2'
    assert read_tsv(output / 'exclusion_candidates.tsv')[0]['reason'].startswith('orthodb_family_discordant')


def test_api_resume_version_scope_and_offline_reuse(tmp_path, monkeypatch, catalogue):
    taxonomy, lineage, dataset, loci = catalogue
    calls, pauses = [], []
    cache = tmp_path / 'cache'

    def fetch(url):
        calls.append(url)
        parsed = urlsplit(url)
        assert parsed.netloc == 'data.orthodb.org'
        if parsed.path == '/v12-2/orthodb_release_id':
            return b'"v12.2"\n'
        assert parsed.path == '/v12-2/fasta'
        args = parse_qs(parsed.query)
        marker = args['id'][0]
        assert args == dict(species=['7742'], id=[marker], seqtype=['protein'])
        if len(calls) == 3:
            raise ValueError('interrupted')
        return (f'>101_0:01 {{"pub_og_id":"{marker}"}}\nMA\nFM\n>102_0:01\nMAFM\n'
                '>101_1:01\nMFFF\n>103_0:01\nMFAA\n>103_0:02\nMAAT\n>999_0:01\nMFAA\n').encode()

    monkeypatch.setattr(odb, 'fetch', fetch)
    monkeypatch.setattr(odb.time, 'sleep', pauses.append)
    with pytest.raises(ValueError, match='interrupted'):
        prepare(cache, lineage, taxonomy, dataset)
    assert pauses == [1]
    panel = prepare(cache, lineage, taxonomy, dataset)
    assert sum('1at7742' in url for url in calls) == 1
    assert sum('2at7742' in url for url in calls) == 2
    assert panel['species'] == 2 and panel['clade'] == 7742
    directory = Path(panel['taxonomy_assignments']['path']).parent
    assert [r['organism'] for r in read_tsv(directory / 'reference_species.tsv')] == ['101_0', '102_0']
    assert [r['selected_species'] for r in read_tsv(directory / 'reference_markers.tsv')] == ['2', '2']
    monkeypatch.setattr(odb, 'fetch', lambda *_: pytest.fail('unexpected network access'))
    assert prepare(cache, lineage, taxonomy, dataset, offline=True) == panel
    with sqlite3.connect(taxonomy) as db:
        db.execute("UPDATE species SET spname='New name' WHERE taxid=101")
    changed = prepare(cache, lineage, taxonomy, dataset, offline=True)
    assert changed['loci'] == panel['loci']
    assert 'New name' in Path(changed['taxonomy_assignments']['path']).read_text()
    Path(panel['loci'][loci[0]]['path']).write_bytes(b'corrupt')
    with pytest.raises(ValueError, match='corrupt OrthoDB'):
        prepare(cache, lineage, taxonomy, dataset, offline=True)


def test_reference_integrity_and_locus_subset(tmp_path, monkeypatch, catalogue):
    taxonomy, lineage, dataset, loci = catalogue
    cache = tmp_path / 'cache'
    with pytest.raises(ValueError, match='offline OrthoDB'):
        prepare(cache, lineage, taxonomy, dataset, offline=True)
    monkeypatch.setattr(odb, 'fetch', lambda _: b'"v12.1"')
    with pytest.raises(ValueError, match='release mismatch'):
        prepare(cache, lineage, taxonomy, dataset)
    with pytest.raises(ValueError, match='missing OrthoDB v12.2'):
        prepare(cache, lineage, taxonomy, dataset, flat_dir=tmp_path)
    with pytest.raises(ValueError, match='nonempty subset'):
        prepare(cache, lineage, taxonomy, dataset, only_loci={'other'})
    raw = iter([b'"v12.2"', b'>101_0:01 {"pub_og_id":"99at7742"}\nMELT\n'])
    monkeypatch.setattr(odb, 'fetch', lambda _: next(raw))
    with pytest.raises(ValueError, match='unexpected OrthoDB group'):
        prepare(cache, lineage, taxonomy, dataset, only_loci={loci[0]})
    raw = iter([b'"v12.2"', b'>101_0:01\nMELT\n'])
    panel = prepare(cache, lineage, taxonomy, dataset, only_loci={loci[0]})
    assert set(panel['loci']) == {loci[0]} and panel['markers'] == loci
    with pytest.raises(ValueError, match='offline OrthoDB'):
        prepare(cache, lineage, taxonomy, dataset, offline=True)


def test_flat_import_rejects_missing_group_members(tmp_path, catalogue):
    taxonomy, lineage, dataset, loci = catalogue
    flat_files(tmp_path, loci)
    with gzip.open(tmp_path / 'odb12v2_OG2genes.tab.gz', 'at') as groups:
        groups.write(f'{loci[0]}\t999_0:01\n')
    with pytest.raises(ValueError, match='members absent'):
        prepare(tmp_path / 'cache', lineage, taxonomy, dataset, flat_dir=tmp_path)
    assert not list((tmp_path / 'cache').rglob('*.faa.gz'))


def test_mintx_manifest_and_offline_cli(tmp_path, catalogue):
    import sys
    from metadata_catalog import orthodb_screen_settings

    taxonomy, lineage, dataset, loci = catalogue
    flat_files(tmp_path, loci)
    build = tmp_path / 'build.json'
    build.write_text(json.dumps(dict(config=dict(busco=dict(lineage=lineage), translation=dict(table=1)),
                                    busco_reference=dict(lineage=lineage, source=str(dataset), markers=2))))
    assert orthodb_screen_settings(tmp_path, {}, {}, build=record(build))['busco_dataset'] == dataset
    cfg = tmp_path / 'config.yaml'
    cfg.write_text(f'busco:\n  lineage: {lineage}\n  directory: {dataset}\ntaxonomy_screen:\n  method: orthodb\n')
    script = Path(__file__).resolve().parents[1] / 'workflow/scripts/metadata_catalog.py'
    cmd = [sys.executable, str(script), 'prepare-taxonomy', '--config', str(cfg), '--root', str(tmp_path),
           '--offline', '--taxonomy', str(taxonomy)]
    first = subprocess.check_output([*cmd, '--orthodb-data', str(tmp_path)], text=True)
    second = subprocess.check_output(cmd, text=True)
    assert first == second
    assert json.loads(first)['species'] == 3


def test_real_mmseqs_with_saved_mintx_calls(tmp_path, catalogue, monkeypatch):
    import random
    import shutil
    from Bio.Data import CodonTable

    if not shutil.which('mmseqs'):
        pytest.skip('requires MMseqs2')
    monkeypatch.setenv('PATH', str(Path(shutil.which('mmseqs')).parent) + ':/usr/bin:/bin')
    taxonomy, lineage, dataset, loci = catalogue
    rng = random.Random(315)
    codons = CodonTable.unambiguous_dna_by_id[1].back_table
    cds, table = tmp_path / 'query.fna', tmp_path / 'full.tsv'
    with cds.open('w') as query, table.open('w') as calls, \
            gzip.open(tmp_path / 'odb12v2_OG2genes.tab.gz', 'wt') as groups, \
            gzip.open(tmp_path / 'odb12v2_aa_fasta.gz', 'wt') as proteins:
        calls.write(f'# The lineage dataset is: {lineage}\n# Busco id\tStatus\tSequence\tScore\tLength\n')
        for i, marker in enumerate(loci):
            aa = ''.join(rng.choices('ACDEFGHIKLMNPQRSTVWY', k=200))
            query.write(f'>gene{i}\n' + ''.join(codons[residue] for residue in aa) + '\n')
            calls.write(f'{marker}\tComplete\tgene{i}\t180\t200\n')
            for taxid, protein in [(101, aa), (103, aa.translate(str.maketrans('LVA', 'HSD')))]:
                groups.write(f'{marker}\t{taxid}_0:0{i}\n')
                proteins.write(f'>{taxid}_0:0{i}\n{protein}\n')
    out = tmp_path / 'results'
    sample = dict(run='SRR1', taxid='101', cds=record(cds), busco=record(table), busco_lineage=lineage)
    result = screen([sample], cache=tmp_path / 'cache', taxonomy=taxonomy, output=out, min_loci=2,
                    busco_lineage=lineage, busco_dataset=dataset, flat_dir=tmp_path, offline=True,
                    threads=1, ram=4, config={'storage': {'temporary_directory': 'workspace'}})
    assert result['statuses'] == {'no_discordance': 1}
    [row] = read_tsv(out / 'summary.tsv')
    assert row['rank'] == 'genus' and row['voted_loci'] == '2'

    # Repeat through the database entry point with only the local OrthoDB cache.
    import build_screen
    import taxonomy_screen_jobs as jobs
    from common import write_json
    from dataset_assets import digest

    monkeypatch.setattr(odb, 'fetch', lambda *_: pytest.fail('unexpected network access'))
    (tmp_path / 'resources').mkdir()
    (tmp_path / 'cache').rename(tmp_path / 'resources/orthodb_screen')
    spec = tmp_path / 'spec.json'
    write_json(spec, dict(root=str(tmp_path), samples=[sample], sources={},
                          screen=dict(method='orthodb', max_registered_support=0.1, batch_size=24),
                          busco=dict(lineage=lineage, directory=str(dataset)), translation=dict(table=1),
                          storage={'temporary_directory': 'workspace'}))
    target = tmp_path / 'db_screen/plan.json'
    build_screen.prepare(spec, taxonomy, target)
    plan = json.loads(target.read_text())
    assert plan['snapshot']['release'] == '12.2'
    assert plan['snapshot']['method'] == 'orthodb'
    assert plan['samples'][0]['busco'] == sample['busco']
    work = target.parent / plan['id']
    jobs.run_batch(work, plan, 1, plan['samples'], 1, 4, plan['storage'])
    write_json(work.parent / 'done/1.json', record(jobs.batch_path(work, 1) / 'completed.json'))
    output = tmp_path / 'combined'
    build_screen.combine(plan, work, output)
    [row] = read_tsv(output / 'summary.tsv')
    assert row['status'] == 'insufficient_comparison'  # The catalogue only has two loci.
    signature = digest(plan['snapshot'])
    original = plan['samples'][0]
    for change in [dict(taxid='103'), dict(cds=record(table)), dict(busco=record(cds))]:
        assert build_screen.sample_key(signature, dict(original, **change)) != row['screen_key']
    plan['reference']['release'] = 'different'
    assert digest(build_screen.snapshot(plan)) != signature
