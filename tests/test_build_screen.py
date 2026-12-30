"""Database screening, incremental searches and downstream selection."""
import csv
import gzip
import json
import os
from pathlib import Path
import sqlite3

import pytest
import yaml

import analysis
import build_screen
from build_products import complete, load_complete
from common import read_tsv
import dataset
from test_datasets import dataset_project
from test_portable_build import completed_project, execute


def install_panel(root, env):
    """Two genera and 50 matching loci. Every query is closer to Alpha."""
    with sqlite3.connect(root / 'resources/taxonomy/taxa.sqlite') as db:
        db.executescript("""
            CREATE TABLE synonym(taxid INT, spname TEXT);
            INSERT INTO species VALUES (3193,2,'Land plants','','clade','3193,2,1'),
               (10,3193,'Alpha','','genus','10,3193,2,1'),(11,3193,'Beta','','genus','11,3193,2,1');
            UPDATE species SET parent=10,track='42,10,3193,2,1' WHERE taxid=42;
            UPDATE species SET parent=11,track='43,11,3193,2,1' WHERE taxid=43;
        """)
    cache = root / 'resources/angiosperms353/kew-4.0'
    cache.mkdir(parents=True)
    (cache / 'treeoflife.4.0.tree').write_text('(O_F_Alpha_plant_ERR1,O_F_Beta_sp-X_ERR2);')
    (cache / 'gene_manifest.txt').write_text('Gene_ID\n' + ''.join(f'{i}\n' for i in range(353)))
    for i in range(353):
        with gzip.open(cache / f'{i}.dna.fasta.gz', 'wt') as out:
            for name, accession, base in [('Alpha_plant', 'ERR1', 'A'), ('Beta_sp-X', 'ERR2', 'C')]:
                out.write(f'>{i} Species:{name} Repository:INSDC Sequence_ID:{accession}\n{base * 200}\n')
    bindir = Path(env['PATH'].split(os.pathsep)[0])

    def tool(name, code):
        executable = bindir / name
        executable.write_text('#!/usr/bin/env python\n' + code)
        executable.chmod(0o755)

    tool('blat', 'print("test")')
    tool('captus', """
from pathlib import Path
import sys
if sys.argv[1] == '--version':
    print('test')
    sys.exit()
source = Path(sys.argv[sys.argv.index('-f') + 1])
target = Path(sys.argv[sys.argv.index('-o') + 1])
for sample in source.iterdir():
    parent = target / (sample.name.split('.')[0] + '__captus-ext/01_coding_NUC')
    parent.mkdir(parents=True)
    (parent / 'NUC_coding_NT.fna').write_text(''.join('>s__%d\\n%s\\n' % (i, 'A'*200) for i in range(50)))
""")
    tool('mmseqs', """
import sys
if sys.argv[1] == 'version':
    print('test')
    sys.exit()
with open(sys.argv[4], 'w') as out:
    for line in open(sys.argv[2]):
        if line.startswith('>'):
            for t in range(2):
                print(line[1:].strip(), t, 200, 1, 200, 1, 200, '200M', sep='\\t', file=out)
""")


def test_incremental_screen_and_analysis(completed_project):
    root, base, env, _ = completed_project
    install_panel(root, env)
    config = root / 'config/build.yaml'
    cfg = yaml.safe_load(config.read_text())
    cfg['taxonomy_screen']['on_build'] = True

    def build(name, reuse, cutoff):
        cfg['reuse_from'] = str(reuse)
        cfg['mintx']['completeness_threshold'] = cutoff
        config.write_text(yaml.safe_dump(cfg))
        path = dataset.prepare(root, name, config)
        dataset.materialize(path)
        execute(root, path, 'database', env, mapping=True)
        complete(path)
        return path

    first = build('screened', base, 0.5)
    directory = first / 'database/qc/taxonomy'
    votes = read_tsv(directory / 'summary.tsv')
    assert [(r['run'], r['status']) for r in votes] == [('A1', 'no_discordance'), ('B1', 'discordant')]
    with gzip.open(directory / 'loci.tsv.gz', 'rt') as stream:
        assert len(list(csv.DictReader(stream, delimiter='\t'))) == 100
    assert len(load_complete(first)['products']) == 2
    analysis_config = root / 'screen.yaml'
    analysis_config.write_text('inputs:\n  species_trait: null\n')
    run = analysis.prepare(root, 'before_tree', analysis_config, first)
    assert (run / 'input/species_list.txt').read_text().splitlines() == ['Alpha_plant_A1']
    history = {r['run']: r for r in read_tsv(run / 'input/qc_history.tsv')}
    assert history['B1']['reason'] == 'sequence_screen'
    assert history['G1']['reason'] == 'below_completeness_threshold'
    analysis_config.write_text('inputs:\n  species_trait: null\ntaxonomy_screen:\n  max_registered_support: 0\n')
    assert len(analysis.settings(root, analysis_config, first)[-2]) == 2

    cfg['taxonomy_screen'].update(batch_size=1, max_registered_support=0)
    second = build('expanded', first, 0)
    directory = second / 'database/qc/taxonomy'
    votes = read_tsv(directory / 'summary.tsv')
    assert [(r['run'], bool(r['reused_from'])) for r in votes] == [('A1', True), ('B1', True), ('G1', False)]
    assert [r['status'] for r in votes] == ['no_discordance', 'no_discordance', 'no_reference']
    with gzip.open(directory / 'loci.tsv.gz', 'rt') as stream:
        assert len(list(csv.DictReader(stream, delimiter='\t'))) == 150
    cfg['storage']['keep_intermediates'] = True
    third = build('subset', second, 0.7)
    provenance = json.loads((third / 'database/qc/taxonomy/provenance.json').read_text())
    assert (provenance['searched_runs'], provenance['reused_runs']) == (0, 1)
    assert not (second / 'work/mapping/taxonomy_screen').exists()
    assert not (second / 'work/cache/taxonomy').exists()
    assert not list((third / 'work/mapping/taxonomy_screen/done').glob('*.json'))
    assert (third / 'work/mapping/taxonomy_screen/plan.json').exists()
    (third / 'database/qc/taxonomy/summary.tsv').write_text('damaged')
    with pytest.raises(ValueError, match='changed'):
        load_complete(third)


def test_decisions_are_optional_and_use_exact_votes():
    row = dict(status='discordant', registered_vote_fraction='1/3', rank='genus', comparable_loci=50)
    assert build_screen.rescore(row, '0.0066666666666666666666666666')['status'] == 'no_discordance'
    assert build_screen.rescore(row, '0.0066666666666666666666666667')['status'] == 'discordant'
    assert build_screen.rescore(dict(row, comparable_loci=49), 1)['status'] == 'insufficient_comparison'
    assert build_screen.decisions({}, {}) == {}
    assert build_screen.decisions({'taxonomy_screen': True}, {'enabled': False}) == {}
    with pytest.raises(ValueError, match='lacks taxonomy evidence'):
        build_screen.decisions({}, {'enabled': True})
