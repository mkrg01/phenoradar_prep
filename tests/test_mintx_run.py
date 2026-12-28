"""Native evidence proves checkpoints; scheduler failures remain separate evidence."""
import fcntl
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
