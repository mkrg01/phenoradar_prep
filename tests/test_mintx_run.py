"""Native evidence proves checkpoints; scheduler failures remain separate evidence."""
import fcntl
import gzip
import json
import os
import subprocess
from pathlib import Path

import pytest

from dataset import cleanup_mintx, load, status, submit, worker
from mintx_run import observation, scheduler_states
from storage_management import run_storage
from test_datasets import dataset_project, new_dataset, native_events


def test_busco_failure_restarts_busco_without_assembling_again(dataset_project, monkeypatch):
    build = new_dataset(dataset_project)
    submit(build, until='quant', dry_run=True)
    monkeypatch.setenv('FAKE_MINTX_FAIL_BUSCO', '1')
    with pytest.raises(subprocess.CalledProcessError): worker(build, 1)
    row = status(build)[0]
    assert [row[s] for s in ('assembly', 'busco', 'quant')] == ['reuse', 'pending', 'reuse']
    assert row['stopped_at'] == 'busco'
    monkeypatch.delenv('FAKE_MINTX_FAIL_BUSCO')
    worker(build, 1)
    assert len(native_events(build)) == 1
    assert status(build)[0]['stopped_at'] is None


def test_accounting_queries_exact_array_tasks_and_ignores_steps(monkeypatch):
    calls = []
    def accounting(command, **kwargs):
        calls.append(command)
        return subprocess.CompletedProcess(command, 0, '1001_2|OUT_OF_MEMORY|0:9\n1001_2.batch|FAILED|0:9\n1001_2||\n', '')
    monkeypatch.setattr(subprocess, 'run', accounting)
    states = scheduler_states([{'slurm_id': '1001_2', 'job_id': '9999'}, {'job_id': None}])
    assert states == {'1001_2': {'state': 'OUT_OF_MEMORY', 'exit_code': '0:9'}}
    assert calls[0][calls[0].index('--jobs') + 1] == '1001_2'


def test_status_uses_scheduler_evidence_after_wrapper_oom(dataset_project, monkeypatch):
    build = new_dataset(dataset_project)
    submit(build, until='quant', dry_run=True)
    monkeypatch.setenv('SLURM_JOB_ID', '1001')
    monkeypatch.setenv('SLURM_ARRAY_JOB_ID', '1000')
    monkeypatch.setenv('SLURM_ARRAY_TASK_ID', '2')
    monkeypatch.setenv('FAKE_MINTX_FAIL_BUSCO', '1')
    with pytest.raises(subprocess.CalledProcessError): worker(build, 1)
    receipt = build / 'jobs/status/New_plant_SRR1.sample.json'
    job = json.loads(receipt.read_text())
    job['state'] = 'running'  # SIGKILL prevented the final wrapper record.
    receipt.write_text(json.dumps(job))
    run = subprocess.run
    def accounting(command, **kwargs):
        if command[0] == 'sacct':
            return subprocess.CompletedProcess(command, 0, '1000_2|OUT_OF_MEMORY|0:9\n', '')
        return run(command, **kwargs)
    monkeypatch.setattr(subprocess, 'run', accounting)
    row = status(build)[0]
    assert row['jobs']['sample']['slurm_id'] == '1000_2'
    assert row['jobs']['sample']['state'] == 'failed'
    assert row['jobs']['sample']['scheduler']['state'] == 'OUT_OF_MEMORY'
    assert row['stopped_at'] == 'busco'


@pytest.mark.parametrize('status,ids,scores,valid', [
    ('F', 'g1;g2', '570.375;557.625', True),
    ('D', 'g1;g2', '570.375;557.625', True),
    ('S', 'g1', '570.375', True),
    ('S', 'g1;g2', '570.375;557.625', False),
    ('F', 'g1;g1', '570.375;557.625', False),
    ('F', 'g1;g2', '570.375', False),
    ('D', 'g1', '570.375', False),
])
def test_marker_hit_multiplicity(tmp_path, status, ids, scores, valid):
    from busco_phylogeny import busco_table
    from mintx_run import markers
    from dataset_assets import COUNTS
    cds, table, summary, output = (tmp_path / name for name in
                                    ('cds.fa', 'hits.tsv', 'summary.tsv', 'table.tsv.gz'))
    cds.write_text('>g1\nATGAAA\n>g2\nATGCCC\n')
    table.write_text('marker_id\tfull_status\tfull_hit_ids\tfull_score\n'
                     f'1284483at3193\t{status}\t{ids}\t{scores}\n')
    counts = [int(code == status) for code in 'SDFM'] + [1]
    summary.write_text('set\testimator\tsource_sha256\tlineage\ttranscripts\tS\tD\tF\tM\tn\n'
                       'full\tmintx-completeness-v4-estimate\tabc\tembryophyta_odb12\t2\t'
                       + '\t'.join(map(str, counts)) + '\n')
    ref = dict(sha256='abc', lineage='embryophyta_odb12', markers=1)
    if not valid:
        with pytest.raises(ValueError, match='ambiguous'):
            markers(summary, table, cds, output, ref)
        return
    assert markers(summary, table, cds, output, ref) == dict(zip(COUNTS, counts))
    single, all_markers = busco_table(output, ref['lineage'])
    assert all_markers == {'1284483at3193'}
    assert bool(single) == (status == 'S')
    with gzip.open(output, 'rt') as handle:
        assert [line.split('\t')[2] for line in handle if not line.startswith('#')] == ids.split(';')
