"""Validate rank voting, reference masking and the DB review boundary."""
from contextlib import contextmanager
from decimal import Decimal
import io
import sqlite3
import sys
from types import SimpleNamespace
import xml.etree.ElementTree as ET

import pytest
import yaml

import angiosperms353 as qc
import angiosperms353_reference as reference
from common import read_tsv, write_json, write_tsv
from dataset_assets import record
import metadata_catalog as catalog
import taxonomy_screen_jobs as jobs
from test_sample_curation import finish, sample_project
from test_datasets import dataset_project


@pytest.mark.parametrize('via_symlink', [False, True])
def test_captus_rejects_unsafe_parent_path_before_extracting_inputs(tmp_path, monkeypatch, via_symlink):
    work = tmp_path / 'parent__with_separator' / 'task'
    work.mkdir(parents=True)
    if via_symlink:
        alias = tmp_path / 'safe_alias'
        alias.symlink_to(work.parent, target_is_directory=True)
        work = alias / 'task'
    source = tmp_path / 'cds.fna'
    source.write_text('>gene\nATGAAATAA\n')
    monkeypatch.setattr(qc.subprocess, 'run', lambda *a, **k: pytest.fail('Captus launched with an unsafe path'))
    with pytest.raises(ValueError, match=r'Captus.*__.*storage\.temporary_directory'):
        qc.extract([{'run': 'A', 'cds': record(source)}], work,
                   threads=1, ram=8, blat='blat', log_dir=tmp_path)
    assert not (work / 'cds').exists()


def test_kew_download_and_names(tmp_path, monkeypatch):
    class Response(io.BytesIO):
        headers = {'Content-Length': '3'}

    monkeypatch.setattr(reference, 'urlopen', lambda *_, **__: Response(b'abc'))
    downloaded = reference.cached_download('https://example.invalid/x', tmp_path / 'marker.gz', compress=True)
    with reference.text_open(downloaded) as handle:
        assert handle.read() == 'abc'
    monkeypatch.setattr(reference, 'urlopen', lambda *_, **__: Response(b'x'))
    with pytest.raises(ValueError, match='incomplete'):
        reference.cached_download('https://example.invalid/x', tmp_path / 'partial.gz', compress=True)
    assert not (tmp_path / 'partial.gz').exists()
    tree = tmp_path / 'tree.nwk'
    tree.write_text('(Order_Family_Genus_species_ERR1_ERR2,Order_Family_Genus_other_ERR3)1;')
    assert reference.kew_families(tree) == ({'Genus_species_ERR1_ERR2': 'Family', 'Genus_other_ERR3': 'Family'},
                                            {'Genus': 'Family'})
    assert reference.accessions('ERR1_ERR2 SRR3 unrelated') == {'ERR1', 'ERR2', 'SRR3'}


@pytest.fixture
def reference_taxonomy(tmp_path):
    db = tmp_path / 'tax.sqlite'
    with sqlite3.connect(db) as connection:
        connection.executescript('''
            CREATE TABLE species(taxid INT, spname TEXT COLLATE NOCASE, rank TEXT, track TEXT);
            CREATE TABLE synonym(taxid INT, spname TEXT COLLATE NOCASE);
            CREATE TABLE merged(taxid_old INT, taxid_new INT);
            INSERT INTO species VALUES (1,'root','no rank','1'),
              (3193,'Embryophyta','clade','3193,1'),
              (2,'Family','family','2,7,3193,1'), (3,'Otheraceae','family','3,7,3193,1'),
              (4,'Genus','genus','4,6,5,2,7,3193,1'),
              (5,'Subfamily','subfamily','5,2,7,3193,1'), (6,'Tribe','tribe','6,5,2,7,3193,1'),
              (7,'Order','order','7,3193,1'), (8,'Genus species','species','8,4,6,5,2,7,3193,1'),
              (9,'Genus second','species','9,4,6,5,2,7,3193,1'),
              (10,'Othergenus','genus','10,2,7,3193,1'),
              (12,'Othergenus third','species','12,10,2,7,3193,1'),
              (13,'Animalgenus','genus','13,30,1'), (14,'Animalgenus species','species','14,13,30,1'),
              (15,'Thirdgenus','genus','15,3,7,3193,1'),
              (16,'Thirdgenus fourth','species','16,15,3,7,3193,1'),
              (18,'Animalgenus other','species','18,13,30,1'),
              (23,'Outsideorder','order','23,3193,1'), (24,'Outsidefamily','family','24,23,3193,1'),
              (25,'Outside','genus','25,24,23,3193,1'),
              (26,'Outside species','species','26,25,24,23,3193,1'),
              (30,'Animalaceae','family','30,1');
            INSERT INTO synonym VALUES (4,'Synonymus'), (2,'Oldaceae'), (11,'Othergenus species'),
              (17,'Othergenus species'), (8,'Animalgenus species'), (8,'Genus'),
              (8,'Ambiguous species'), (9,'Ambiguous species'), (14,'Ambiguous species'),
              (8,'Genus species'), (14,'Genus species'),
              (8,'Crossgenus species'), (12,'Crossgenus species'),
              (8,'Crossfamily species'), (16,'Crossfamily species'),
              (4,'Sharedgenus'), (10,'Sharedgenus'), (2,'Sharedaceae'), (3,'Sharedaceae');
            INSERT INTO merged VALUES (11,8), (17,11);
        ''')
    tax = reference.ReferenceTaxonomy(db)
    try:
        yield tax, db
    finally:
        tax.db.close()


def test_reference_names_resolve_mergers_and_filter_nonplant_homonyms(reference_taxonomy):
    tax, _ = reference_taxonomy
    assert tax.name_ids('  OTHERGENUS_species  ', 'species') == (8,)
    assert tax.name_ids('Genus', 'genus') == (4,)
    assert tax.name_ids('Animalgenus', 'genus') == ()
    for name in ['Genus_species', 'Othergenus_species', 'Animalgenus_species']:
        assignment = tax.resolve_reference(name, 'Otheraceae')
        assert assignment['method'] == 'species' and assignment['taxid'] == 8
        assert assignment['ranks'][qc.RANKS.index('genus')] == 4
        assert assignment['candidates'] == (8,)


@pytest.mark.parametrize('species,family,method,taxid', [
    ('Genus_species', 'Unknownaceae', 'species', 8),
    ('Genus_unlisted', 'Unknownaceae', 'genus', 4),
    ('Genus_unlisted', 'Otheraceae', 'genus', 4),
    ('Synonymus_unlisted', None, 'genus', 4),
    ('Unknown_species', 'Oldaceae', 'family', 2),
    ('Animalgenus_other', 'Family', 'family', 2),
    ('Animalgenus_other', 'Animalaceae', 'unresolved', None),
    ('Unknown_species', 'Unknownaceae', 'unresolved', None),
])
def test_reference_names_use_species_genus_family_priority(reference_taxonomy, species, family, method, taxid):
    tax, _ = reference_taxonomy
    assignment = tax.resolve_reference(species, family)
    assert (assignment['method'], assignment['taxid']) == (method, taxid)
    assigned = assignment['ranks']
    if method in {'family', 'unresolved'}:
        assert assigned[qc.RANKS.index('genus')] is None
    if method == 'unresolved':
        assert all(value is None for value in assigned)


@pytest.mark.parametrize('species,family,method,taxid,assigned_rank,candidates', [
    ('Ambiguous_species', 'Otheraceae', 'ambiguous_species', 4, 'genus', (8, 9)),
    ('Crossgenus_species', 'Unknownaceae', 'ambiguous_species', 2, 'family', (8, 12)),
    ('Crossfamily_species', 'Family', 'ambiguous_species', 7, 'order', (8, 16)),
    ('Sharedgenus_unlisted', 'Otheraceae', 'ambiguous_genus', 2, 'family', (4, 10)),
    ('Unknown_species', 'Sharedaceae', 'ambiguous_family', 7, 'order', (2, 3)),
])
def test_ambiguous_reference_names_stop_at_the_common_ancestor(reference_taxonomy, species, family,
                                                             method, taxid, assigned_rank, candidates):
    tax, _ = reference_taxonomy
    assignment = tax.resolve_reference(species, family)
    assert (assignment['method'], assignment['taxid'], assignment['assigned_rank']) == (method, taxid, assigned_rank)
    assert assignment['candidates'] == candidates
    if assigned_rank in {'family', 'order'}:
        assert assignment['ranks'][qc.RANKS.index('genus')] is None
    if assigned_rank == 'order':
        assert assignment['ranks'][qc.RANKS.index('family')] is None


def test_above_family_reference_assignments_can_supply_order_votes(tmp_path, reference_taxonomy, monkeypatch):
    _, taxonomy = reference_taxonomy
    path = tmp_path / 'locus.fna'
    path.write_text('>1 Species:Crossfamily_species Repository:INSDC Sequence_ID:ERR2\n' + 'A' * 200 + '\n'
                    '>1 Species:Outside_species Repository:INSDC Sequence_ID:ERR3\n' + 'C' * 200 + '\n')
    tree = tmp_path / 'kew.nwk'
    tree.write_text('(Order_Family_Crossfamily_species_ERR2,Outsideorder_Outsidefamily_Outside_species_ERR3);')
    output = tmp_path / 'assignments.json'
    reference.prepare_reference_taxonomy({'1': path}, taxonomy, tree, output)
    assignments = qc.json.loads(output.read_text())
    rows = list(reference.reference_rows(path, '1', assignments))
    assert len(rows) == 2
    assert rows[0][3][qc.RANKS.index('family')] is None
    assert rows[0][3][qc.RANKS.index('order')] == 7

    @contextmanager
    def search(*args):
        refs = [(species, repository, accession, ranks, reference.accessions(accession), sequence)
                for species, repository, accession, ranks, sequence in rows]
        hits = tmp_path / 'hits.tsv'
        hits.write_text('0\t0\t400\t1\t200\t1\t200\t200M\n0\t1\t300\t1\t200\t1\t200\t200M\n')
        yield refs, hits

    monkeypatch.setattr(qc, 'search_locus', search)
    sample = dict(run='ERR1', taxid='8', source_runs={'ERR1'}, exclude_accessions=set())
    evidence = SimpleNamespace(rows=[])
    evidence.writerows = evidence.rows.extend
    [summary] = qc.score_batch([sample], [{'genus': 4, 'family': 2, 'order': 7}], {'1': {0: 'A' * 200}},
                               {'1': path}, assignments, tmp_path, tmp_path, 1, 2, False, 1, Decimal('.10'), evidence)
    assert (summary['rank'], summary['status'], summary['registered']) == ('order', 'no_discordance', 7)


@pytest.mark.parametrize('lineage', [{'genus': 4, 'family': 2, 'order': 7}, {}])
@pytest.mark.parametrize('reference_rank', [None, 'class'])
def test_locus_without_eligible_references_is_unassessed(tmp_path, monkeypatch, lineage, reference_rank):
    path = tmp_path / 'locus.fna'
    path.write_text('>1 Species:Unknown_species Repository:INSDC Sequence_ID:ERR2\n' + 'A' * 200 + '\n')
    assignments = {'Unknown_species|INSDC|ERR2': dict(ranks=[99 if rank == reference_rank else None
                                                          for rank in qc.RANKS])}

    def search(*args, **kwargs):
        pytest.fail('MMseqs2 must not run without eligible reference sequences')

    monkeypatch.setattr(qc.subprocess, 'run', search)
    sample = dict(run='ERR1', taxid='8', source_runs={'ERR1'}, exclude_accessions=set())
    evidence = SimpleNamespace(rows=[])
    evidence.writerows = evidence.rows.extend
    [summary] = qc.score_batch([sample], [lineage], {'1': {0: 'A' * 200}}, {'1': path},
                               assignments, tmp_path, tmp_path, 1, 2, False, 50, Decimal('.10'), evidence)
    assert (summary['rank'], summary['status'], summary['comparable_loci']) == (
        'order' if lineage else None, 'no_reference', 0)
    assert summary['registered_support'] is None
    assert len(evidence.rows) == 1
    assert not list(tmp_path.glob('rank-hits-*'))


def test_common_identity_breaks_mmseqs_ties_and_splits_equal_alternatives():
    refs = [('One', 'INSDC', 'ERR1', (1, 10)), ('Two', 'INSDC', 'ERR2', (2, 20)),
            ('Three', 'INSDC', 'ERR3', (2, 30))]
    query = 'A' * 200
    original = qc.Hit(0, 390, 1, 200, query, 'CC' + query[2:])
    alternative = qc.Hit(1, 400, 1, 200, query, query)
    lower_identity = qc.Hit(2, 400, 1, 200, query, 'C' + query[1:])
    equal_identity = qc.Hit(2, 400, 200, 1, query, query)

    family = qc.vote('A', 'family', '1', 200, 1, {1: original, 2: alternative}, refs)
    genus = qc.vote('A', 'genus', '1', 200, 10, {10: original, 20: lower_identity, 30: alternative}, refs)
    split = qc.vote('A', 'genus', '1', 200, 10, {10: original, 20: alternative, 30: equal_identity}, refs)
    tie = qc.vote('A', 'genus', '1', 200, 10, {10: alternative, 20: equal_identity}, refs)
    assert (family['vote'], family['registered_matches'], family['alternative_matches']) == ('alternative', 198, 200)
    assert genus['winner'] == 30 and genus['alternative_winners'] == [30]
    assert split['winner'] is None and split['alternative_winners'] == [20, 30]
    assert tie['vote'] == 'tie' and tie['alternative_winners'] == [20]
    assert qc.vote('A', 'family', '1', 200, 9, {2: alternative}, refs)['vote'] == 'no_registered_hit'

    # Both alternatives individually overlap 170 bases, but share only 140
    # with each other and the registered hit.
    left = qc.Hit(1, 400, 1, 170, query[:170], query[:170])
    right = qc.Hit(2, 400, 31, 200, query[:170], query[:170])
    assert qc.vote('A', 'genus', '1', 200, 10, {10: original, 20: left, 30: right}, refs)['vote'] == 'insufficient_overlap'


@pytest.mark.parametrize('rank', ['genus', 'tribe', 'family', 'order'])
def test_same_strict_registered_threshold_at_all_ranks(rank):
    sample = dict(run='A', taxid='10')
    split = dict(vote='alternative', alternative_winners=[20, 30])
    single = dict(vote='alternative', alternative_winners=[20])
    registered = dict(vote='registered')
    tie = dict(vote='tie', alternative_winners=[20, 30])
    cutoff = qc.registered_threshold(50)
    assert cutoff == Decimal('.10')
    assert qc.registered_threshold(50, support='.75') == Decimal('.25')

    rows = [split] * 31 + [single] * 9 + [tie] * 9 + [registered]
    result = qc.summarize(sample, rank, 10, rows, 50, 50, cutoff)
    assert result['status'] == 'discordant' and result['tied_loci'] == 9
    assert result['comparable_loci'] == 50 and result['voted_loci'] == 50
    assert result['alternative'] == 20 and result['alternative_votes'] == 27.5
    assert result['registered_votes'] == 4 and result['alternative_votes_total'] == 46
    assert Decimal(result['registered_support']) == Decimal('.08')
    assert Decimal(result['discordance_support']) == Decimal('.92')
    boundary = qc.summarize(sample, rank, 10, [split] * 45 + [registered] * 5 + [dict(vote='no_registered_hit')],
                            51, 50, cutoff)
    assert boundary['status'] == 'no_discordance'
    assert boundary['comparable_loci'] == 50
    assert Decimal(boundary['discordance_support']) == Decimal('.90')
    assert qc.summarize(sample, rank, 10, [tie] * 49, 49, 50,
                        cutoff)['status'] == 'insufficient_comparison'


def test_closest_reference_respects_explicit_exclusion_and_can_reach_order():
    def ref(source, **lineage):
        return ('Species_x', 'INSDC', source, tuple(lineage.get(r) for r in qc.RANKS), {source}, 'A')

    sample = dict(run='ERR1', taxid='10', source_runs={'ERR1'}, exclude_accessions={'ERR1'})
    lineage = {'genus': 10, 'tribe': 20, 'family': 30, 'order': 40}
    masked = ref('ERR1', genus=10, tribe=20, family=30, order=40)
    order = ref('ERR2', genus=11, tribe=21, family=31, order=40)
    tribe = ref('ERR3', genus=12, tribe=20, family=30, order=40)
    assert qc.closest_reference_rank(lineage, [masked, order], sample, False) == 'order'
    assert qc.closest_reference_rank(lineage, [masked, order, tribe], sample, False) == 'tribe'
    assert qc.closest_reference_rank(lineage, [masked], sample, False) is None
    sample['exclude_accessions'].clear()
    assert qc.closest_reference_rank(lineage, [masked, order], sample, False) == 'genus'


@pytest.mark.parametrize('genus_locus', ['1', '50'])
def test_sparse_genus_reference_falls_back_to_family(tmp_path, monkeypatch, genus_locus):
    sample = dict(run='ERR1', taxid='10', source_runs=set(), exclude_accessions=set())
    lineage = {'genus': 10, 'family': 20}
    marker_path = tmp_path / 'markers.fna'
    marker_path.write_text(''.join(f'>sample__{locus}\n' + 'A' * 200 + '\n' for locus in range(1, 51)))
    @contextmanager
    def search(locus, *args):
        genus = 10 if locus == genus_locus else 11
        ranks = tuple({'family': 20, 'genus': genus}.get(r) for r in qc.RANKS)
        yield [('Species_x', 'INSDC', 'ERR2', ranks, set(), 'A')], marker_path

    def hits(*args, **kwargs):
        return {0: {'family': {20: qc.Hit(0, 400, 1, 200, 'A' * 200, 'A' * 200),
                               21: qc.Hit(0, 300, 1, 200, 'A' * 200, 'C' * 200)}}}

    monkeypatch.setattr(qc, 'search_locus', search)
    monkeypatch.setattr(qc, 'locus_references', lambda *a, **k: [('Species_x', 'INSDC', 'ERR2')])
    monkeypatch.setattr(qc, 'read_hits', hits)
    evidence = SimpleNamespace(rows=[])
    evidence.writerows = evidence.rows.extend
    markers = qc.markers(marker_path)
    summaries = qc.score_batch([sample], [lineage], {locus: {0: sequence} for locus, sequence in markers.items()},
                               dict.fromkeys(markers, marker_path), None, tmp_path, tmp_path,
                               1, 2, False, 50, Decimal('.20'), evidence)
    assert len(summaries) == 1
    assert summaries[0]['rank'] == 'family'
    assert summaries[0]['status'] == 'no_discordance'
    assert summaries[0]['comparable_loci'] == 50
    assert len(evidence.rows) == 50
    assert {r['rank'] for r in evidence.rows} == {'family'}


@pytest.mark.parametrize('genus_loci,tribe_loci,family_loci,genus_vote,expected_rank,expected_status', [
    (49, 49, 50, 'registered', 'family', 'no_discordance'),
    (49, 50, 50, 'registered', 'tribe', 'no_discordance'),
    (50, 50, 50, 'registered', 'genus', 'no_discordance'),
    (49, 49, 49, 'registered', 'family', 'insufficient_comparison'),
    (50, 50, 50, 'alternative', 'genus', 'discordant'),
    (50, 50, 50, 'tie', 'genus', 'no_discordance'),
])
def test_rank_fallback_requires_enough_comparable_loci(tmp_path, monkeypatch, genus_loci, tribe_loci,
                                                     family_loci, genus_vote, expected_rank, expected_status):
    sample = dict(run='ERR1', taxid='10', source_runs=set(), exclude_accessions=set())
    lineage = {'genus': 10, 'tribe': 15, 'family': 20}
    query = 'A' * 200
    refs = [('Registered_species', 'INSDC', 'ERR2',
             tuple(lineage.get(rank) for rank in qc.RANKS), set(), query),
            ('Alternative_species', 'INSDC', 'ERR3',
             tuple(lineage.get(rank, 0) + 1 if rank in lineage else None for rank in qc.RANKS), set(), query)]

    @contextmanager
    def search(locus, *args):
        hit_path = tmp_path / locus
        hit_path.touch()
        yield refs, hit_path

    def hits(path, *args, **kwargs):
        groups = {}
        for rank, count in [('genus', genus_loci), ('tribe', tribe_loci), ('family', family_loci)]:
            if int(path.name.split('.')[0]) <= count:
                choice = genus_vote if rank == 'genus' else 'registered'
                original = qc.Hit(0, 400, 1, 200, query, 'C' + query[1:] if choice == 'alternative' else query)
                alternative = qc.Hit(1, 400, 1, 200, query, 'C' + query[1:] if choice == 'registered' else query)
                groups[rank] = {lineage[rank]: original, lineage[rank] + 1: alternative}
        return {0: groups}

    monkeypatch.setattr(qc, 'search_locus', search)
    monkeypatch.setattr(qc, 'locus_references', lambda *a, **k: refs)
    monkeypatch.setattr(qc, 'read_hits', hits)
    evidence = SimpleNamespace(rows=[])
    evidence.writerows = evidence.rows.extend
    paths = {str(locus): tmp_path / str(locus) for locus in range(1, 51)}
    votes = []
    original_vote = qc.vote
    def vote(*args, **kwargs):
        votes.append(args[1])
        return original_vote(*args, **kwargs)
    monkeypatch.setattr(qc, 'vote', vote)
    [summary] = qc.score_batch([sample], [lineage], {locus: {0: query} for locus in paths}, paths, None,
                               tmp_path, tmp_path, 1, 2, False, 50, Decimal('.10'), evidence)
    assert (summary['rank'], summary['status']) == (expected_rank, expected_status)
    assert summary['comparable_loci'] == (49 if expected_status == 'insufficient_comparison' else 50)
    assert {row['rank'] for row in evidence.rows} == {expected_rank}
    assert set(votes) == set(list(lineage)[:list(lineage).index(expected_rank) + 1])


def test_cigar_reconstructs_gaps_and_reverse_strands():
    assert qc.alignment_from_cigar('AACCG','AACGG',1,5,1,5,'2M1I1M1D1M') == ('AACC-G','AA-CGG')
    assert qc.alignment_from_cigar('AACG','AACG',4,1,4,1,'0M4M') == ('CGTT','CGTT')
    with pytest.raises(ValueError, match='disagrees'):
        qc.alignment_from_cigar('AACG','AACG',1,4,1,4,'3M')


def test_rank_assessment_stops_per_sample_and_counts_all_loci(tmp_path, monkeypatch):
    lineage = {'genus': 10, 'family': 20, 'order': 30, 'class': 40}
    refs = [('Registered', 'INSDC', 'ERR9', tuple(lineage.get(r) for r in qc.RANKS), set(), 'A')]
    searched, voted = [], []

    @contextmanager
    def search(locus, *args):
        searched.append(locus)
        path = tmp_path / locus
        path.touch()
        yield refs, path

    def vote(run, rank, locus, *args, **kwargs):
        voted.append((run, rank, locus))
        choice = 'registered'
        if run == 'ERR1' and int(locus) <= 50:
            choice = 'alternative'
        if run == 'ERR2' and rank == 'genus' and int(locus) > 49:
            choice = 'no_registered_hit'
        return dict(run=run, rank=rank, locus=locus, vote=choice, alternative_winners=[11])

    monkeypatch.setattr(qc, 'search_locus', search)
    monkeypatch.setattr(qc, 'locus_references', lambda *a, **k: refs)
    monkeypatch.setattr(qc, 'read_hits', lambda *a, **k: {})
    monkeypatch.setattr(qc, 'vote', vote)
    samples = [dict(run=f'ERR{i}', taxid='10', exclude_accessions=set()) for i in (1, 2)]
    paths = {str(i): tmp_path / str(i) for i in range(1, 101)}
    evidence = SimpleNamespace(writerows=lambda rows: None)
    first, second = qc.score_batch(samples, [lineage] * 2, {locus: {0: 'A', 1: 'A'} for locus in paths},
                                    paths, None, tmp_path, tmp_path, 1, 2, False, 50, Decimal('.1'), evidence)
    assert first['rank'] == 'genus' and first['comparable_loci'] == 100
    assert first['status'] == 'no_discordance' and first['registered_support'] == '0.5'
    assert second['rank'] == 'family' and second['comparable_loci'] == 100
    assert {rank for run, rank, _ in voted if run == 'ERR1'} == {'genus'}
    assert {rank for run, rank, _ in voted if run == 'ERR2'} == {'genus', 'family'}
    assert len(searched) == len(set(searched)) == 100
    assert not list(tmp_path.glob('rank-hits-*'))


@pytest.mark.parametrize('count', [0, 49, 50])
def test_order_is_terminal_even_when_class_would_have_enough_votes(tmp_path, monkeypatch, count):
    lineage = {'genus': 10, 'family': 20, 'order': 30, 'class': 40}
    refs = [('Registered', 'INSDC', 'ERR9', tuple(lineage.get(r) for r in qc.RANKS), set(), 'A')]

    @contextmanager
    def search(locus, *args):
        path = tmp_path / locus
        path.touch()
        yield refs, path

    def vote(run, rank, locus, *args):
        assert rank != 'class'
        choice = 'registered' if rank == 'order' and int(locus) <= count else 'no_alternative_hit'
        return dict(run=run, rank=rank, locus=locus, vote=choice)

    monkeypatch.setattr(qc, 'search_locus', search)
    monkeypatch.setattr(qc, 'locus_references', lambda *a, **k: refs)
    monkeypatch.setattr(qc, 'read_hits', lambda *a, **k: {})
    monkeypatch.setattr(qc, 'vote', vote)
    paths = {str(i): tmp_path / str(i) for i in range(1, 61)}
    evidence = SimpleNamespace(rows=[])
    evidence.writerows = evidence.rows.extend
    [summary] = qc.score_batch([dict(run='ERR1', taxid='10', exclude_accessions=set())], [lineage],
                               {locus: {0: 'A'} for locus in paths}, paths, None, tmp_path, tmp_path,
                               1, 2, False, 50, Decimal('.1'), evidence)
    assert summary['rank'] == 'order' and summary['comparable_loci'] == count
    assert summary['status'] == ('no_discordance' if count == 50 else 'insufficient_comparison')
    assert summary['registered_support'] == ('1' if count else None)
    assert {row['rank'] for row in evidence.rows} == {'order'}


def test_empty_recovery_still_records_terminal_rank(tmp_path):
    [summary] = qc.score_batch([dict(run='ERR1', taxid='10')], [{'genus': 10, 'order': 20}], {}, {}, {},
                               tmp_path, tmp_path, 1, 2, False, 50, Decimal('.1'),
                               SimpleNamespace(writerows=lambda rows: None))
    assert (summary['rank'], summary['status'], summary['comparable_loci']) == ('order', 'insufficient_comparison', 0)
    assert summary['registered_support'] is None


@pytest.mark.parametrize('accession,source_runs', [('ERR2', {'ERR2'}), ('ERR1_ERR2', {'ERR1', 'ERR2'})])
def test_same_run_reference_can_be_best_hit(tmp_path, accession, source_runs):
    seq = 'A' * 160
    refs = [('One_species', 'INSDC', accession, tuple({'family': 1, 'genus': 10}.get(r) for r in qc.RANKS), source_runs, seq),
            ('One_other', 'INSDC', 'ERR3', tuple({'family': 1, 'genus': 10}.get(r) for r in qc.RANKS), {'ERR3'}, seq)]
    hits = tmp_path / 'hits.tsv'
    hits.write_text('0\t0\t320\t1\t160\t1\t160\t160M\n0\t1\t315\t1\t160\t1\t160\t160M\n')
    sample = dict(source_runs={'ERR2'}, exclude_accessions=set(), species_name='one species')

    def best_target(omit_same_species=False):
        return [hit.target for hit in qc.read_hits(hits, {0: seq}, refs, [sample],
                                                 omit_same_species=omit_same_species)[0]['family'].values()]

    assert best_target() == [0]
    assert best_target(omit_same_species=True) == [1]
    sample['exclude_accessions'].add(accession)
    assert best_target() == [1]


def test_screen_config_skips_work_and_replots_exact_cutoff(sample_project):
    root, cfg, _ = sample_project
    assert cfg['taxonomy_screen'] == {'enabled': True, 'on_build': False, 'method': 'angiosperms353',
                                      'max_registered_support': 0.1, 'batch_size': 24, 'busco_lineage': None}
    src = root / 'source_screen'
    src.mkdir()
    args = SimpleNamespace(command='report-taxonomy', screen=str(src / 'screen.json'),
                           output=str(root / 'report'))
    disabled = dict(cfg, taxonomy_screen=dict(cfg['taxonomy_screen'], enabled=False))
    assert catalog.taxonomy_screen_command(root, disabled, args) == {'status': 'disabled'}
    assert not (root / 'report').exists()

    build_path = cfg['_path']
    definition = yaml.safe_load(build_path.read_text())
    definition['taxonomy_screen'] = {'enabled': True, 'method': 'angiosperms353', 'max_registered_support': 0.2}
    build_path.write_text(yaml.safe_dump(definition))
    cfg = catalog.configuration(root, build_path)
    assert cfg['previous_metadata'] == definition['metadata']
    assert cfg['excluded_accessions'] == definition['excluded_accessions']
    summaries = []
    evidence = []
    for run, rank, registered_loci in [('A1', 'genus', 2), ('B1', 'family', 1), ('C1', 'family', 0)]:
        rows = [dict(run=run, rank=rank, locus=locus, vote='registered') if locus < registered_loci else
                dict(run=run, rank=rank, locus=locus, vote='alternative', alternative_winners=[20])
                for locus in range(10 if run != 'C1' else 1)]
        evidence.extend(rows)
        summaries.append(qc.summarize(dict(run=run, taxid='10'), rank, 10, rows, len(rows), 10, Decimal('.3')))
    write_tsv(src / 'summary.tsv', qc.SUMMARY_FIELDS, summaries)
    write_tsv(src / 'loci.tsv', qc.LOCUS_FIELDS, evidence)
    write_json(src / 'screen.json', dict(kind='angiosperms353_qc', schema_version=3,
               settings=dict(min_loci=10, max_registered_support='0.30'),
               summary=record(src / 'summary.tsv'), loci=record(src / 'loci.tsv')))
    result = catalog.taxonomy_screen_command(root, cfg, args)
    assert result['statuses'] == {'no_discordance': 1, 'discordant': 1, 'insufficient_comparison': 1}
    assert [row['accession'] for row in read_tsv(root / 'report/exclusion_candidates.tsv')] == ['B1']
    receipt = qc.json.loads((root / 'report/screen.json').read_text())
    assert receipt['settings']['max_registered_support'] == '0.2'
    assert receipt['source_screen']['path'] == str(src / 'screen.json')
    name = 'registered_support_by_rank.svg'
    pdf = 'registered_support_by_rank.pdf'
    assert set(receipt['plots']) == {name, pdf}
    assert sorted(path.name for path in (root / 'report').glob('*.svg')) == [name]
    assert qc.verify(receipt['plots'][pdf]).read_bytes().startswith(b'%PDF-')
    plot = ET.parse(qc.verify(receipt['plots'][name]))
    ns = {'svg': 'http://www.w3.org/2000/svg'}
    labels = [element.text for element in plot.findall('.//svg:text', ns)]
    assert labels.index('Genus') < labels.index('Family')
    assert labels.count('20% threshold') == 1
    assert labels.count('Votes supporting the reported taxon (%)') == 1
    assert 'No. of runs' in labels
    assert '1 assessed, 1 discordant, 1 unassessed' in labels
    styles = [path.get('style', '') for path in plot.findall('.//svg:path', ns)]
    assert any('fill: #596d80' in style for style in styles)
    thresholds = [style for style in styles if 'stroke: #ac421c' in style]
    assert len(thresholds) == 3 and all('stroke-dasharray' in style for style in thresholds)
    assert read_tsv(src / 'summary.tsv')[0]['status'] == 'discordant'
    assert (root / 'report/taxonomy_summary.tsv').is_file()
    assert not (root / 'report/taxonomy_by_rank.tsv').exists()


def test_taxonomy_table_reports_votes_and_preserves_missing_values():
    sample = dict(run='ERR1', taxid='8')
    tied = dict(vote='tie', alternative_winners=[10, 11])
    summary = qc.summarize(sample, 'genus', 4, [tied] * 30, 30, 50, Decimal('.10'))
    summary.update(resolved_taxid=8, resolved_species_name='Genus species', registered_name='Genus',
                   alternative_name='Othergenus')
    missing = qc.summarize(dict(run='ERR2', taxid='9'), None, None, [], 0, 50, Decimal('.10'))
    [shown, unassessed] = list(qc.taxonomy_table_rows([summary, missing]))
    assert list(shown) == qc.TAXONOMY_TABLE_FIELDS
    assert shown['NCBI species name'] == 'Genus species'
    assert shown['Comparable loci'] == shown['Tied loci'] == 30
    assert shown['Reported taxon vote share (%)'] == '33.33'
    assert shown['Leading alternative vote share (%)'] == '33.33'
    assert shown['Assessment'] == 'Insufficient comparable loci'
    assert unassessed['Recovered loci'] == unassessed['Comparable loci'] == 0
    assert unassessed['Reported taxon vote share (%)'] == 'NA'
    assert unassessed['Leading alternative vote share (%)'] == 'NA'
    assert unassessed['Assessment'] == 'No eligible reference'


def test_rank_replot_uses_exact_fractional_votes(tmp_path):
    source = tmp_path / 'source'
    source.mkdir()
    tied = dict(run='ERR1', rank='genus', locus='1', vote='tie', alternative_winners=[20, 30])
    detail = qc.summarize(dict(run='ERR1', taxid='8'), 'genus', 4, [tied], 1, 1, Decimal('.10'), exact_votes=True)
    detail['selected'] = True
    write_tsv(source / 'rank_summary.tsv', qc.RANK_SUMMARY_FIELDS, [detail])
    write_tsv(source / 'summary.tsv', qc.SUMMARY_FIELDS,
              [{key: value for key, value in detail.items() if key in qc.SUMMARY_FIELDS}])
    write_tsv(source / 'loci.tsv', qc.LOCUS_FIELDS, [tied])
    write_json(source / 'screen.json', dict(kind='angiosperms353_qc', schema_version=3,
               settings=dict(min_loci=1, max_registered_support='.10'),
               summary=record(source / 'summary.tsv'), rank_summary=record(source / 'rank_summary.tsv'),
               loci=record(source / 'loci.tsv')))
    for index, (cutoff, expected) in enumerate([
            ('.3333333333333333333333333333', 'no_discordance'),
            ('.3333333333333333333333333334', 'discordant')]):
        output = tmp_path / f'report{index}'
        qc.report(source / 'screen.json', output, registered_support=cutoff)
        assert not (output / 'rank_summary.tsv').exists()
        assert not (output / 'taxonomy_by_rank.tsv').exists()
        [selected] = read_tsv(output / 'summary.tsv')
        assert selected['status'] == expected
        receipt = qc.json.loads((output / 'screen.json').read_text())
        assert 'rank_summary' not in receipt and 'taxonomy_by_rank' not in receipt


def test_replot_preserves_terminal_no_reference_and_zero_comparison(tmp_path):
    source = tmp_path / 'source'
    source.mkdir()
    summaries = [qc.summarize(dict(run=run, taxid='8'), 'order', 7, [], 0, 50, Decimal('.10'))
                 for run in ('ERR1', 'ERR2')]
    summaries[0]['status'] = 'no_reference'
    write_tsv(source / 'summary.tsv', qc.SUMMARY_FIELDS, summaries)
    write_tsv(source / 'loci.tsv', qc.LOCUS_FIELDS, [])
    write_json(source / 'screen.json', dict(kind='angiosperms353_qc', schema_version=3,
               settings=dict(min_loci=50, max_registered_support='.10'),
               summary=record(source / 'summary.tsv'), loci=record(source / 'loci.tsv')))
    output = tmp_path / 'report'
    result = qc.report(source / 'screen.json', output, registered_support='.2')
    assert result['statuses'] == {'no_reference': 1, 'insufficient_comparison': 1}
    rows = read_tsv(output / 'taxonomy_summary.tsv')
    assert len(rows) == 2
    assert all(row['Assessment rank'] == 'order' and row['Reported taxon vote share (%)'] == 'NA'
               and row['Comparable loci'] == '0' for row in rows)
    plot = (output / 'registered_support_by_rank.svg').read_text()
    assert '0 assessed, 0 discordant, 2 unassessed' in plot


def test_thirty_recovered_loci_are_searched_and_exported(tmp_path, reference_taxonomy, monkeypatch):
    _, taxonomy = reference_taxonomy
    query = 'A' * 200
    cds = tmp_path / 'markers.fna'
    cds.write_text(''.join(f'>sample__{locus}\n{query}\n' for locus in range(1, 31)))
    tree = tmp_path / 'kew.nwk'
    tree.write_text('(Order_Family_Genus_species_ERR2,Outsideorder_Outsidefamily_Outside_species_ERR3);')
    paths = {}
    for locus in map(str, range(1, 31)):
        path = paths[locus] = tmp_path / f'{locus}.fna'
        path.write_text(f'>{locus} Species:Genus_species Repository:INSDC Sequence_ID:ERR2\n{query}\n'
                        f'>{locus} Species:Outside_species Repository:INSDC Sequence_ID:ERR3\nC{query[1:]}\n')
    monkeypatch.setattr(jobs, 'tool_versions', lambda: {'captus': 'test', 'mmseqs': 'test'})
    monkeypatch.setattr(jobs.KewReference, 'manifests', lambda self: [tree])
    monkeypatch.setattr(jobs.KewReference, 'loci', lambda self, selected: paths)
    monkeypatch.setattr(qc, 'extract', lambda *args, **kwargs: [cds])
    searches = []

    def search(argv, **kwargs):
        assert argv[:2] == ['mmseqs', 'easy-search']
        searches.append(argv[2])
        [(query_id, sequence)] = list(reference.fasta(argv[2]))
        with open(argv[4], 'w') as handle:
            for target, bases in reference.fasta(argv[3]):
                score = 2 * sum(a == b for a, b in zip(sequence, bases, strict=True))
                handle.write(f'{query_id}\t{target}\t{score}\t1\t200\t1\t200\t200M\n')

    monkeypatch.setattr(qc.subprocess, 'run', search)
    output = tmp_path / 'screen'
    result = qc.screen([dict(run='ERR1', taxid='8', cds=record(cds))], cache=tmp_path / 'cache',
                       taxonomy=taxonomy, output=output, blat=sys.executable,
                       config={'storage': {'temporary_directory': 'workspace'}})
    assert len(searches) == 30
    assert result['statuses'] == {'insufficient_comparison': 1}
    [summary] = read_tsv(output / 'summary.tsv')
    assert summary['extracted_loci'] == summary['comparable_loci'] == '30'
    assert summary['registered_support'] == '1'
    [shown] = read_tsv(output / 'taxonomy_summary.tsv')
    assert shown['Assessment rank'] == 'order'
    assert shown['Run accession'] == 'ERR1'
    assert shown['NCBI species name'] == 'Genus species'
    assert shown['Recovered loci'] == shown['Comparable loci'] == '30'
    assert shown['Reported taxon vote share (%)'] == '100.00'
    assert shown['Assessment'] == 'Insufficient comparable loci'
    assert not (output / 'rank_summary.tsv').exists()
    assert not (output / 'taxonomy_by_rank.tsv').exists()
    assert read_tsv(output / 'exclusion_candidates.tsv') == []
    assert 'at least 50 comparable loci' in (output / 'taxonomy_table_notes.txt').read_text()
    receipt = qc.json.loads((output / 'screen.json').read_text())
    assert qc.verify(receipt['taxonomy_summary']).name == 'taxonomy_summary.tsv'
    assert qc.verify(receipt['table_notes']).name == 'taxonomy_table_notes.txt'
    assert 'rank_summary' not in receipt and 'taxonomy_by_rank' not in receipt
    assert not (output / 'supplementary_table.tsv').exists()
    replot = tmp_path / 'replot'
    qc.report(output / 'screen.json', replot, registered_support='.20')
    assert len(searches) == 30
    assert read_tsv(replot / 'taxonomy_summary.tsv') == [shown]


def test_screen_portable_database_and_reuse_retained_products(sample_project, monkeypatch):
    import dataset
    from database_fixtures import database_from_stages

    root, _, build = sample_project
    for index in range(1, 4):
        finish(build, index)
    prepared = dataset.load(build)
    source = database_from_stages(root, prepared['config']['store'], prepared['items'])
    rows, manifest = qc.database_panel(source, ['B1'])
    assert [row['run'] for row in rows] == ['B1']
    assert qc.verify(rows[0]['cds']).is_relative_to(source)
    before = record(manifest['path'])
    config = root / 'config/build.yaml'
    selection = yaml.safe_load(config.read_text())
    selection['taxonomy_screen'] = {'enabled': True, 'method': 'angiosperms353', 'max_registered_support': 0.15}
    config.write_text(yaml.safe_dump(selection))
    taxonomy = root / 'taxonomy.sqlite'
    taxonomy.touch()
    monkeypatch.setattr(qc, 'screen', lambda samples, **kwargs: dict(samples=samples, **kwargs))
    args = SimpleNamespace(command='screen-taxonomy', database=str(source), runs=['B1'], taxonomy=str(taxonomy),
                           output='screen', cache='cache', loci=None, omit_same_species=False,
                           threads=1, ram=4, min_loci=50, blat=None)
    call = catalog.taxonomy_screen_command(root, catalog.configuration(root, config, require_selection=False), args)
    assert call['samples'] == rows and call['database'] == manifest and call['build'] is None
    assert call['registered_support'] == 0.15

    exclusions = root / 'reviewed_exclusions.tsv'
    write_tsv(exclusions, ['accession', 'reason'], [dict(accession='A1', reason='reviewed taxonomy')])
    settings = yaml.safe_load(config.read_text())
    settings.update(metadata=str(source / 'metadata.tsv'), metadata_provenance=None,
                    reuse_from=str(source), excluded_accessions=str(exclusions))
    config.write_text(yaml.safe_dump(settings))
    report = dataset.plan(root, config)[-1]
    retained = [row for row in report if row['assembly'] != 'excluded']
    assert len(retained) == 2
    assert all(row['mapping'] == 'reuse' for row in retained)
    filtered = dataset.prepare(root, 'filtered', config)
    assert dataset.submit(filtered, until='quant', dry_run=True) == []
    assert {row['run'] for row in read_tsv(dataset.materialize(filtered) / 'metadata.tsv')} == {'B1', 'G1'}
    assert record(manifest['path']) == before

    from build_products import load_complete
    from mapping_tables import load_tables
    from taxonomy_screen_filter import filter_database
    rows, manifest = qc.database_panel(source)
    evidence = root / 'evidence'
    summaries = [dict(run=row['run'], status='discordant' if row['run'] == 'A1' else 'no_discordance')
                 for row in rows]
    write_tsv(evidence / 'summary.tsv', ['run', 'status'], summaries)
    write_tsv(evidence / 'exclusion_candidates.tsv', ['accession', 'reason'],
              [dict(accession='A1', reason='taxonomy evidence')])
    screen = evidence / 'screen.json'
    data = dict(kind='angiosperms353_qc', schema_version=3, database_manifest=manifest,
                settings=dict(restricted_loci=False, omit_same_species=False, min_loci=50,
                              max_registered_support='0.1'),
                summary=record(evidence / 'summary.tsv'), exclusion_candidates=record(evidence / 'exclusion_candidates.tsv'),
                samples={row['run']: dict(taxid=str(row['taxid']), cds=row['cds']) for row in rows})
    write_json(screen, data)
    output = root / 'filtered_database'
    result = filter_database(source, screen, output)
    assert (result['retained'], result['excluded']) == (2, 1)
    derived = load_complete(output)
    assert {p['row']['run'] for p in derived['products'].values()} == {'B1', 'G1'}
    assert set(load_tables(derived['mapping']['path'])['tables']) == set(derived['products'])
    assert read_tsv(output / 'excluded_accessions.tsv') == [dict(accession='A1', reason='taxonomy evidence')]
    assert filter_database(source, screen, output) == result
    assert record(manifest['path']) == before
    data['samples'].pop('A1')
    write_json(screen, data)
    with pytest.raises(ValueError, match='every sample'):
        filter_database(source, screen, root / 'incomplete_filter')


@pytest.mark.parametrize('version,excluded_rank', [(1, 'family'), (2, 'genus'), (3, 'auto')])
def test_record_uses_bound_screen_and_only_excludes_on_review_apply(sample_project, version, excluded_rank):
    root, cfg, build = sample_project
    finish(build, 1)
    rows, build_record = qc.build_panel(build, ['A1'])
    row = rows[0]
    summary = root / 'summary.tsv'
    ranks = {1: qc.LEGACY_RANKS, 2: qc.INTERMEDIATE_RANKS, 3: ('order',)}[version]
    write_tsv(summary, qc.SUMMARY_FIELDS,
              [dict(run='A1', taxid=row['taxid'], rank=rank, status='discordant', registered='10', alternative='20',
                    alternative_loci=40 if version >= 2 else '', voted_loci=50 if version == 3 else '')
               for rank in ranks])
    screen = root / 'screen.json'
    write_json(screen, dict(schema_version=version, kind='angiosperms353_qc', build_manifest=build_record,
                            settings=dict(restricted_loci=False, omit_same_species=False),
                            samples={'A1': {'taxid': row['taxid'], 'cds': row['cds']}}, summary=record(summary)))
    plan = root / 'review.tsv'
    observed = catalog.record_successes(root, cfg, build, ['A1'], dry_run=True, taxonomy_screen=screen)
    assert observed['recorded_runs'] == ['A1'] and observed['excluded_runs'] == []
    with pytest.raises(ValueError, match='require --taxonomy-screen and --plan or --dry-run'):
        catalog.record_successes(root, cfg, build, ['A1'], taxonomy_screen=screen, exclude_taxonomy=excluded_rank)
    proposed = catalog.record_successes(root, cfg, build, ['A1'], plan=plan,
                                        taxonomy_screen=screen, exclude_taxonomy=excluded_rank)
    assert proposed['excluded_runs'] == ['A1']
    assert read_tsv(root / cfg['excluded_accessions']) == []
    from sample_review import apply_plan
    assert apply_plan(root, cfg, plan)['excluded_runs'] == ['A1']
    reason = {1: 'angiosperms353_family_discordant_10_to_20',
              2: 'angiosperms353_genus_discordant_10_outside_registered_genus',
              3: 'angiosperms353_order_discordant_10_outside_registered_order'}[version]
    assert read_tsv(root / cfg['excluded_accessions'])[0]['reason'] == reason


def test_screen_batches_of_50_reuse_markers_after_failed_search(tmp_path, monkeypatch):
    cds = tmp_path / 'cds.fna'
    cds.write_text('>sample__1\n' + 'A' * 200 + '\n')
    tree = tmp_path / 'kew.nwk'
    tree.write_text('(Order_Family_Genus_species_ERR999);')
    reference_fasta = tmp_path / 'kew.fna'
    reference_fasta.write_text('>1 Species:Genus_species Repository:INSDC Sequence_ID:ERR999\nAAAA\n')
    taxonomy = tmp_path / 'taxonomy.sqlite'
    with sqlite3.connect(taxonomy) as connection:
        connection.executescript("""
            CREATE TABLE species(taxid INT, spname TEXT, rank TEXT, track TEXT);
            CREATE TABLE merged(taxid_old INT, taxid_new INT);
            CREATE TABLE synonym(taxid INT, spname TEXT COLLATE NOCASE);
            INSERT INTO species VALUES (10,'Genus','genus','10');
        """)
    monkeypatch.setattr(jobs, 'tool_versions', lambda: {'captus': 'test', 'mmseqs': 'test'})
    monkeypatch.setattr(jobs.KewReference, 'manifests', lambda self: [tree])
    monkeypatch.setattr(jobs.KewReference, 'loci', lambda self, selected: {'1': reference_fasta})
    extractions, scores = [], []

    def extract(samples, *_args, **_kwargs):
        extractions.append(len(samples))
        return [cds] * len(samples)

    def score(batch, ancestry, queries, paths, assignments, scratch, work, threads, ram, omit, minimum, cutoff,
              evidence):
        scores.append(len(batch))
        assert len(queries['1']) == len(batch)
        if len(scores) == 1:
            raise ValueError('simulated search failure')
        evidence.writerows(dict(run=row['run'], locus='1') for row in batch)
        result = [qc.summarize(row, None, None, [], 1, minimum, cutoff) for row in batch]
        return result

    monkeypatch.setattr(qc, 'extract', extract)
    monkeypatch.setattr(qc, 'score_batch', score)
    samples = [dict(run=f'ERR{n}', taxid='10', cds=record(cds)) for n in range(101)]
    output = tmp_path / 'screen'
    kwargs = dict(cache=tmp_path, taxonomy=taxonomy, output=output, batch_size=50, blat=sys.executable,
                  config={'storage': {'temporary_directory': 'workspace'}})
    with pytest.raises(ValueError, match='simulated search failure'):
        qc.screen(samples, **kwargs)
    assert (output / 'batches/0001/markers.json.gz').is_file()
    assert not (output / 'screen.json').exists()
    with pytest.raises(ValueError, match='incomplete taxonomy screen batches'):
        jobs.finalize(output, qc.json.loads((output / 'plan.json').read_text()))
    result = qc.screen(samples, **kwargs)
    assert result['batches'] == 3
    settings = qc.json.loads((output / 'screen.json').read_text())['settings']
    assert settings['rank_selection'] == 'first_comparable_rank_then_stop'
    assert settings['max_rank'] == 'order'
    assert settings['inconclusive_rank'] == 'highest_available'
    assert settings['reference_taxonomy'] == 'ncbi_species_genus_family_lca'
    assert settings['reference_scope_taxid'] == 3193
    assert settings['exclude_same_run'] is False
    assert extractions == [50, 50, 1]
    assert scores == [50, 50, 50, 1]
    receipt = qc.json.loads((output / 'batches/0001/completed.json').read_text())
    assert receipt['reused_markers']
    assert receipt['recovery_seconds'] >= 0 and receipt['search_and_vote_seconds'] >= 0
    assert [r['run'] for r in read_tsv(output / 'loci.tsv')] == [r['run'] for r in samples]
    assert qc.screen(samples, **kwargs) == result
    assert extractions == [50, 50, 1]
    with pytest.raises(ValueError, match='different inputs'):
        qc.screen(samples, **dict(kwargs, batch_size=24))


@pytest.mark.parametrize('backend', ['slurm', 'age'])
def test_screen_scheduler_serializes_array_chunks_with_global_limits(tmp_path, monkeypatch, backend):
    monkeypatch.delenv('PHENORADAR_SCHEDULER', raising=False)
    execution = {'scheduler': backend, 'total_limits': {'cpus': 9, 'mem_gb': 40}, 'concurrency': 3}
    if backend == 'age':
        execution['age'] = {'parallel_environment': 'smp', 'memory_resource': 's_vmem'}
    monkeypatch.setattr(jobs.scheduler, 'array_size', lambda _: 2)
    monkeypatch.setattr(jobs.scheduler, 'active_ids', lambda _: set())
    commands = []

    def enqueue(command, **_kwargs):
        commands.append(command)
        return str(100 + len(commands))

    monkeypatch.setattr(jobs.subprocess, 'check_output', enqueue)
    result = jobs.submit(tmp_path, {'root': str(tmp_path)}, [2, 4, 7], execution,
                         {'cpus': 4, 'mem_gb': 16, 'time': '08:00:00'}, 8, {})
    assert result['arrays'] == ['101', '102']
    assert result['finalize_job'] == '103'
    assert result['concurrency'] == 2
    first, second, finalize = commands
    if backend == 'slurm':
        assert '--array=1-2%2' in first
        assert '--dependency=afterany:101' in second
        assert '--dependency=afterany:102' in finalize
    else:
        assert first[first.index('-t') + 1] == '1-2'
        assert first[first.index('-tc') + 1] == '2'
        assert second[second.index('-hold_jid') + 1] == '101'
        assert finalize[finalize.index('-hold_jid') + 1] == '102'
    mapping = qc.json.loads((tmp_path / 'jobs/0001_batch_001.json').read_text())
    assert mapping['indices'] == [2, 4]
    assert mapping['threads'] == 4
