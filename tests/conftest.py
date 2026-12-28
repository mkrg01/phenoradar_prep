import gzip
import json
import os
import shutil
import sqlite3
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

from common import file_record, write_json, write_tsv
from snapshot_taxonomy import snapshot


@pytest.fixture(autouse=True)
def simulated_scheduler(monkeypatch):
    # Existing scheduler tests use Slurm protocol doubles. Detection tests clear this.
    monkeypatch.setenv('PHENORADAR_SCHEDULER', 'slurm')


@pytest.fixture
def workflow_project(tmp_path):
    """Run the real Snakefile with fixed storage paths in an isolated project."""
    (tmp_path / "config").mkdir()
    (tmp_path / "workflow").mkdir()
    config = yaml.safe_load((ROOT / "workflow/pipeline_defaults.yaml").read_text())
    # Keep tests independent of the user's active analysis selection.
    config["odb"]["version"] = "v12"  # Shared frozen_reference fixture.
    config["trait"] = "C4"
    config["phylogeny"]["trees"] = []
    for section in ["contrast_pairs", "dating", "taxonomy_check"]:
        config["phylogeny"][section]["enabled"] = False
    (tmp_path / "workflow/pipeline_defaults.yaml").write_text(yaml.safe_dump(config))
    return tmp_path


@pytest.fixture
def seed_taxonomy(workflow_project):
    """Preload a synthetic snapshot at the shared path for offline workflows."""
    def seed(source):
        destination = workflow_project / "resources/taxonomy/taxa.sqlite"
        snapshot(source, destination)
        return destination
    return seed


@pytest.fixture
def command_environment(tmp_path):
    """Expose real tools/test doubles under the workflow's fixed command names."""
    def build(commands):
        test_bin = tmp_path / "bin"
        test_bin.mkdir()
        for name, executable in commands.items():
            (test_bin / name).symlink_to(Path(executable).resolve())
        return {**os.environ, "PATH": str(test_bin) + os.pathsep + os.environ.get("PATH", ""),
                "XDG_CACHE_HOME": str(tmp_path / "cache")}
    return build


@pytest.fixture
def tiny_inputs(tmp_path):
    root = tmp_path / "input"
    root.mkdir()
    cds = root / "cds"
    cds.mkdir(parents=True)
    quant = root / "quant"
    names = [("Alpha plant", "Alpha_plant", 42, 8), ("Beta sp-X", "Beta_sp-X", 43, 6),
             ("Gamma plant", "Gamma_plant", 44, 4)]
    meta, bus = [], []
    for name, species, taxid, complete in names:
        with gzip.open(cds / f"{species}_longestCDS.fa.gz", "wt") as handle:
            for i in [1, 2, 3]:
                handle.write(f">{species}_g{i}\nATGAAATAA\n")
        runs = ["A1", "A2"] if taxid == 42 else ["B1"] if taxid == 43 else ["G1"]
        for run in runs:
            meta.append({"scientific_name": name, "run": run, "taxid": taxid})
            path = quant / species / run / f"{run}_abundance.tsv"
            tpm = [20, 30, 50] if run != "A2" else [80, 10, 10]
            write_tsv(path, ["target_id", "tpm"],
                      [{"target_id": f"{species}_g{i}", "tpm": value} for i, value in zip([1, 2, 3], tpm)])
        bus.append({"Species": name, "busco_cds_single": complete - 1, "busco_cds_duplicated": 1,
                    "busco_cds_fragmented": 0, "busco_cds_missing": 10 - complete, "busco_cds_total": 10})
    write_tsv(root / "metadata.tsv", list(meta[0]), meta)
    write_tsv(root / "busco/summary.tsv", list(bus[0]), bus)
    taxonomy = root / "taxa.sqlite"
    with sqlite3.connect(taxonomy) as db:
        db.executescript("""
            CREATE TABLE species (taxid INTEGER PRIMARY KEY, parent INTEGER, spname TEXT, common TEXT, rank TEXT, track TEXT);
            CREATE TABLE merged (taxid_old INTEGER, taxid_new INTEGER);
            CREATE TABLE stats (version INTEGER);
            INSERT INTO stats VALUES (2);
            INSERT INTO species VALUES (1, 1, 'root', '', 'no rank', '1');
            INSERT INTO species VALUES (2, 1, 'Plants', '', 'kingdom', '2,1');
        """)
        db.executemany("INSERT INTO species VALUES (?,2,?,'','species',?)",
                       [(tid, name, f"{tid},2,1") for name, _, tid, _ in names])
    return {"metadata": str(root / "metadata.tsv"), "busco": str(root / "busco/summary.tsv"),
            "cds_dir": str(cds), "quant_dir": str(quant), "taxonomy_db": str(taxonomy)}


@pytest.fixture
def fake_odb(tmp_path):
    """A protocol double, confined to tests; never used in production configs."""
    prefix = tmp_path / "odb-env"
    (prefix / "bin").mkdir(parents=True)
    helpers = prefix / "orthologer/bin"
    helpers.mkdir(parents=True)
    checker = helpers / "check_fasta.py"
    checker.write_text(f'#!{sys.executable}\nprint("PROT")\n')
    checker.chmod(0o755)
    orthologer = prefix / "bin/orthologer"
    orthologer.write_text(f'#!{sys.executable}\n' + '''import os, sys
from pathlib import Path
args = sys.argv
project = Path(args[args.index('-w') + 1])
if args[args.index('-c') + 1] == 'create':
    (project / 'Sequences').mkdir(parents=True)
else:
    label, source = Path(args[args.index('-d') + 1]).read_text().split()
    label = label.removeprefix('+')
    data = Path(source).read_text().replace('>query', '>' + label + ':000000')
    (project / 'Sequences' / (label + '.faa')).write_text(data)
''')
    orthologer.chmod(0o755)
    command = prefix / "bin/ODB-mapper"
    command.write_text('''#!/usr/bin/env python3
import json, os, sys, time
from pathlib import Path
version = os.environ.get('ODBAPI_URL_VERSION', 'v12')
root = Path(os.environ['ODBMAPPER_WORK']) / version
project = root / 'pipeline'
action = sys.argv[1]
if action == 'SETUP':
    for name in ['pipeline', 'etc', 'data/tarfiles']:
        (root / name).mkdir(parents=True, exist_ok=True)
    conf = project / 'orthologer_conf.sh'
    if not conf.exists():
        keys = ['SCHEDULER_LABEL','OP_NJOBMAX_BATCH','OP_NJOBMAX_LOCAL','OP_SAVE_JOBLOG','SKIP_REMAKE_CHECK','STEP_SLEEP','TMP_DIR_BASE']
        steps = ['PREPROC','MASKER','SELECT','STATS','FORMATDB','ALIGNMENT','MAKEBRH','MAKEINPAR','MAKEINPARSEL']
        conf.write_text(''.join(k + '=0\\n' for k in keys) + ''.join('OP_STEP_NPARALLEL[' + s + ']=1\\n' for s in steps))
elif action == 'DOWNLOAD':
    (root / 'data/tiny.db').write_bytes(b'x' * 1024**2)
elif action == 'CONFIG':
    print(str(project) if len(sys.argv) > 2 and sys.argv[2] == 'project' else os.environ.get('FAKE_ODB_API_VERSION', version))
elif action == 'MAP':
    label, manifest = sys.argv[2:4]
    if os.environ.get('FAKE_ODB_LOG'):
        with open(os.environ['FAKE_ODB_LOG'], 'a') as log:
            log.write(str(root) + '\\n')
    expected = int(os.environ.get('FAKE_ODB_BARRIER_COUNT', '0'))
    if expected:
        deadline = time.monotonic() + 30
        while len(Path(os.environ['FAKE_ODB_LOG']).read_text().splitlines()) < expected:
            if time.monotonic() >= deadline:
                raise SystemExit('mapping jobs did not overlap')
            time.sleep(0.05)
    flag = os.environ.get('FAKE_ODB_FAIL_ONCE')
    if flag and Path(flag).exists():
        Path(flag).unlink()
        sys.exit(23)
    result = project / 'Results'
    result.mkdir(exist_ok=True)
    lines = ['#query\\tODB_OG\\n']
    for name in Path(manifest).read_text().splitlines():
        for line in Path(name).read_text().splitlines():
            if line.startswith('>') and line.endswith(('_g1','_g2')):
                gene = line[1:].split()[0]
                lines.extend([gene + '\\tOG' + gene[-1] + '\\n'] * 2)
    (result / (label + '.og.annotations')).write_text(''.join(lines))
    (result / (label + '.og.hits')).write_text('#cluster_id\\tgene_id\\n')
    (result / (label + '.summary.txt')).write_text('fake ODB summary\\n')
elif action in ['REPORT', 'DBINFO']:
    print('fake ODB report')
else:
    raise SystemExit('unexpected fake ODB action: ' + action)
''')
    command.chmod(0o755)
    return command


@pytest.fixture
def frozen_reference(tmp_path):
    root = tmp_path / "reference"
    data = root / "odbmapper" / "v12" / "data"
    (data / "tarfiles").mkdir(parents=True)
    (data / "tiny.db").write_text("synthetic reference")
    inventory = [{"relative_path": "tiny.db", **file_record(data / "tiny.db")}]
    write_json(root / "files.json", inventory)
    write_json(root / "reference.json", {"version": "v12", "node": 3193, "data_dir": str(data),
                                         "inventory": file_record(root / "files.json")})
    for name in ["dbinfo.txt", "config.txt"]:
        (root / name).write_text("synthetic reference\n")
    return root
