"""Validate the shared launcher for direct execution and one Slurm allocation."""
import json
import os
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from phase_config import merge_slurm, write_profile

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def batch_workspace(tmp_path):
    checkout = tmp_path / "checkout with spaces"
    (checkout / "workflow").mkdir(parents=True)
    (checkout / "workflow/Snakefile").touch()
    shutil.copy2(ROOT / "run_pipeline.sh", checkout / "run_pipeline.sh")
    spool = tmp_path / "spool"
    spool.mkdir()
    script = spool / "slurm_script"
    shutil.copy2(ROOT / "run_pipeline.sh", script)
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("SLURM_", "SBATCH_", "SRUN_"))}
    env.update({"SLURM_JOB_ID": "123", "SLURM_CPUS_PER_TASK": "2",
                "SLURM_MEM_PER_NODE": "8192", "SLURM_NTASKS": "1",
                "XDG_CACHE_HOME": str(tmp_path / "inherited_cache")})
    return checkout, script, env


@pytest.mark.parametrize("mode,exit_code", [("batch_node", 0), ("batch_cpu", 7),
                                         ("batch_symlink", 0), ("direct", 0), ("direct", 7)])
def test_launcher_arguments_and_exit_status(batch_workspace, tmp_path, mode, exit_code):
    checkout, script, env = batch_workspace
    capture = tmp_path / "capture.json"
    fake = tmp_path / "fake snakemake"
    fake.write_text(
        f"#!{sys.executable}\n"
        "import json, os, sys\n"
        "from pathlib import Path\n"
        "Path(os.environ['PHENORADAR_TEST_CAPTURE']).write_text(json.dumps({\n"
        "    'argv': sys.argv[1:], 'cwd': os.getcwd(), 'cache': os.environ['XDG_CACHE_HOME'],\n"
        "    'job': os.environ.get('SLURM_JOB_ID')}))\n"
        f"sys.exit({exit_code})\n"
    )
    fake.chmod(0o755)
    env.update({"SNAKEMAKE_BIN": str(fake), "PHENORADAR_TEST_CAPTURE": str(capture)})
    if mode == "batch_cpu":
        del env["SLURM_MEM_PER_NODE"]
        env["SLURM_MEM_PER_CPU"] = "4096"
    arguments = ["--configfile", "config/data with spaces.yaml", "config/override.yaml",
                 "--config", "mem_gb=99",
                 "--set-threads", "odb_map=1", "--set-resources", "odb_map:mem_mb=3000",
                 "--", "references", "proteins"]
    cwd = checkout
    if mode == "batch_symlink":
        cwd = tmp_path / "logical checkout"
        cwd.symlink_to(checkout, target_is_directory=True)
        env["PWD"] = str(cwd)
    if mode == "direct":
        env = {k: v for k, v in env.items() if not k.startswith("SLURM_")}
        script = checkout / "run_pipeline.sh"
        # Ordinary execution must find the repository even from another directory.
        cwd = tmp_path
        arguments = ["--cores", "3", "--resources", "mem_gb=7", "disk_mb=12000",
                     *arguments]
    result = subprocess.run([str(script), *arguments], cwd=cwd,
                            env=env, capture_output=True, text=True)
    assert result.returncode == exit_code, result.stderr
    observed = json.loads(capture.read_text())
    argv = observed["argv"]
    assert argv[argv.index("--configfile") + 1:argv.index("--configfile") + 3] == [
        "config/data with spaces.yaml", "config/override.yaml"]
    assert argv[-3:] == ["--", "references", "proteins"]
    assert argv[argv.index("--executor") + 1] == "local"
    deployment_index = argv.index("--software-deployment-method")
    assert argv[deployment_index + 1:deployment_index + 3] == ["conda", "apptainer"]
    assert shlex.split(argv[argv.index("--apptainer-args") + 1]) == [
        "--cleanenv", "--bind", str(checkout), "--pwd", str(checkout)]
    assert argv[argv.index("--config") + 1] == "mem_gb=99"
    assert argv[argv.index("--set-threads") + 1] == "odb_map=1"
    assert argv[argv.index("--set-resources") + 1] == "odb_map:mem_mb=3000"
    assert argv[argv.index("--cores") + 1] == ("3" if mode == "direct" else "2")
    assert ("mem_mb=7000" if mode == "direct" else "mem_mb=4589") in argv
    if mode == "direct":
        assert "disk_mb=12000" in argv
        assert "mem_gb=7" not in argv
    else:
        assert "4.589 GB (4 GB reserved for overhead)" in result.stdout
    assert not any(arg.startswith("odb_slots=") for arg in argv)
    assert "--printshellcmds" in argv
    assert "--rerun-incomplete" in argv
    assert observed["cwd"] == str(checkout)
    assert observed["cache"] == str(checkout / ".cache")
    assert observed["job"] == (None if mode == "direct" else "123")


@pytest.mark.parametrize("changes,message", [
    ({"SLURM_JOB_NUM_NODES": "2"}, "Use one node and one task"),
    ({"SLURM_MEM_PER_NODE": "0"}, "--mem=0 is not supported"),
    ({"SLURM_MEM_PER_NODE": "2048"}, "Allocate more than 4 GB"),
])
def test_invalid_allocations_fail_before_work(batch_workspace, changes, message):
    checkout, script, env = batch_workspace
    env.update(changes)
    env["SNAKEMAKE_BIN"] = sys.executable
    result = subprocess.run(["bash", str(script)], cwd=checkout, env=env,
                            capture_output=True, text=True)
    assert result.returncode == 2
    assert message in result.stderr


@pytest.mark.parametrize("memory", ["0", "-1", "3.5", "128GB"])
def test_invalid_direct_memory_fails_before_work(batch_workspace, memory):
    checkout, _, env = batch_workspace
    env = {k: v for k, v in env.items() if not k.startswith("SLURM_")}
    env["SNAKEMAKE_BIN"] = sys.executable
    result = subprocess.run([str(checkout / "run_pipeline.sh"), "--resources", f"mem_gb={memory}"],
                            cwd=checkout, env=env, capture_output=True, text=True)
    assert result.returncode == 2
    assert "mem_gb must be a positive integer in GB" in result.stderr


@pytest.mark.parametrize("mode", ["batch", "direct"])
@pytest.mark.parametrize("explicit", [False, True])
def test_missing_snakemake_reports_installation_instructions(batch_workspace, tmp_path,
                                                           mode, explicit):
    checkout, script, env = batch_workspace
    host_bin = tmp_path / "host bin"
    host_bin.mkdir()
    for name in ("bash", "dirname"):
        (host_bin / name).symlink_to(shutil.which(name))
    env["PATH"] = str(host_bin)
    env.pop("SNAKEMAKE_BIN", None)
    if explicit:
        env["SNAKEMAKE_BIN"] = str(tmp_path / "missing snakemake")
    if mode == "direct":
        env = {key: value for key, value in env.items() if not key.startswith("SLURM_")}
        script = checkout / "run_pipeline.sh"
    result = subprocess.run([str(script)], cwd=checkout, env=env,
                            capture_output=True, text=True)
    assert result.returncode == 2
    assert "Install Snakemake and add it to PATH" in result.stderr
    assert "README.md requirements" in result.stderr
    assert not (checkout / ".cache").exists()


@pytest.mark.parametrize("mode", ["batch", "direct", "direct_equals",
                                 "batch_conda", "direct_conda", "batch_path", "direct_path"])
def test_launcher_runs_dag_locally_without_submitting_jobs(batch_workspace, tmp_path, mode):
    checkout, script, env = batch_workspace
    snakemake = os.environ.get("SNAKEMAKE_BIN") or shutil.which("snakemake")
    if not snakemake:
        pytest.skip("Snakemake is not available")
    env["SNAKEMAKE_BIN"] = str(Path(snakemake).resolve())
    fake_bin = tmp_path / "bin"
    fake_bin.mkdir()
    marker = tmp_path / "unexpected-host-command"
    forbidden_commands = ("sbatch", "srun", "conda") if mode.endswith("_path") else ("sbatch", "srun")
    for command in forbidden_commands:
        executable = fake_bin / command
        executable.write_text(f"#!{sys.executable}\nfrom pathlib import Path\n"
                              f"Path({str(marker)!r}).touch()\nraise SystemExit(99)\n")
        executable.chmod(0o755)
    env["PATH"] = str(fake_bin) + os.pathsep + env.get("PATH", "")
    if mode.endswith("_path"):
        # A PATH-based install must work without activation or host Conda calls.
        (fake_bin / "snakemake").symlink_to(Path(snakemake).resolve())
        (fake_bin / "bash").symlink_to(shutil.which('bash'))
        env = {key: value for key, value in env.items()
               if not key.startswith(("CONDA_", "_CONDA_", "_CE_", "BASH_FUNC_"))
               and key not in ("SNAKEMAKE_BIN", "BASH_ENV")}
        env["PATH"] = str(fake_bin) + os.pathsep + os.defpath
    if mode.endswith("_path"):
        # Load the real container configuration, then run small host-side probe
        # jobs to exercise the local executor without downloading an image.
        shutil.copytree(ROOT / "workflow", checkout / "workflow", dirs_exist_ok=True,
                        ignore=shutil.ignore_patterns("__pycache__"))
        shutil.copytree(ROOT / "config", checkout / "config")
        (checkout / "VERSION").write_text("0.7.3\n")
    else:
        (checkout / "workflow/Snakefile").write_text('CONTAINER_IMAGE = None\n\nrule all:\n    input: "a.txt", "b.txt"\n')
    with (checkout / "workflow/Snakefile").open("a") as handle:
        handle.write('''

rule task:
    output: "{sample}.txt"
    container: None
    threads: 2
    resources: mem_mb=3000
    params:
        methods=",".join(sorted(method.name for method in workflow.deployment_settings.deployment_method)),
        container_args=workflow.deployment_settings.apptainer_args,
        image=str(CONTAINER_IMAGE)
    shell: "printf '%s\\n' {threads} {params.methods:q} {params.container_args:q} {params.image:q} > {output:q}"
''')
    if mode.startswith("batch"):
        # Allocation settings must win over accidentally supplied larger budgets.
        arguments = ["--cores", "999", "--resources", "mem_gb=999"]
        cwd = checkout
        expected_cores, expected_memory = "2", "4589"
    else:
        env = {k: v for k, v in env.items() if not k.startswith("SLURM_")}
        script = checkout / "run_pipeline.sh"
        arguments = ["--cores", "1"]
        arguments += (["--resources=mem_gb=3"] if mode == "direct_equals"
                      else ["--resources", "mem_gb=3"])
        cwd = tmp_path
        expected_cores, expected_memory = "1", "3000"
    if mode.endswith("_conda"):
        arguments = ["--sdm", "conda", *arguments]
        expected_methods = "CONDA"
    else:
        expected_methods = "APPTAINER,CONDA"
    custom_container_args = "--cleanenv --bind /external/data"
    if mode.endswith("_equals"):
        arguments = [f"--singularity-args={custom_container_args}", *arguments]
    if mode.endswith("_path"):
        arguments += ["--", "a.txt", "b.txt"]
    result = subprocess.run([str(script), *arguments], cwd=cwd, env=env,
                            capture_output=True, text=True, timeout=90)
    assert result.returncode == 0, result.stdout + result.stderr
    assert not marker.exists()
    for name in ("a.txt", "b.txt"):
        cores, methods, container_args, image = (checkout / name).read_text().splitlines()
        assert cores == expected_cores
        assert methods == expected_methods
        if mode.endswith("_path"):
            assert image == "docker://ghcr.io/mkrg01/phenoradar_prep:v0.7.3"
        if mode.endswith("_equals"):
            assert container_args == custom_container_args
        else:
            assert shlex.split(container_args) == ["--cleanenv", "--bind", str(checkout), "--pwd", str(checkout)]
    assert f"Provided cores: {expected_cores}" in result.stdout + result.stderr
    assert f"mem_mb={expected_memory}" in result.stdout + result.stderr
    assert "odb_slots" not in result.stdout + result.stderr


@pytest.mark.parametrize("mode", ["batch", "direct"])
@pytest.mark.parametrize("deployment", ["version", "missing_version", "invalid_version", "native",
                                       "configfile_override", "cli_override"])
def test_real_workflow_container_setup(batch_workspace, mode, deployment):
    checkout, script, env = batch_workspace
    snakemake = os.environ.get("SNAKEMAKE_BIN") or shutil.which("snakemake")
    if not snakemake:
        pytest.skip("Snakemake is not available")
    env["SNAKEMAKE_BIN"] = str(Path(snakemake).resolve())
    shutil.copytree(ROOT / "workflow", checkout / "workflow", dirs_exist_ok=True,
                    ignore=shutil.ignore_patterns("__pycache__"))
    shutil.copytree(ROOT / "config", checkout / "config")
    shutil.copyfile(ROOT / "VERSION", checkout / "VERSION")
    if mode == "direct":
        env = {key: value for key, value in env.items() if not key.startswith("SLURM_")}
        script = checkout / "run_pipeline.sh"
    arguments = ["--cores", "2", "--list-rules"]
    expected_error = None
    if deployment == "missing_version":
        (checkout / "VERSION").unlink()
        expected_error = "complete workflow checkout or release archive"
    elif deployment == "invalid_version":
        (checkout / "VERSION").write_text("not-a-version\n")
        expected_error = "VERSION must contain"
    elif deployment == "configfile_override":
        (checkout / "config/image.yaml").write_text('container_image: "0.1.0"\n')
        arguments += ["--configfile", "config/image.yaml"]
        expected_error = "unknown configuration settings: container_image"
    elif deployment == "cli_override":
        arguments += ["--config", "container_image=0.1.0"]
        expected_error = "unknown configuration settings: container_image"
    elif deployment == "native":
        arguments += ["--software-deployment-method=conda"]
        (checkout / "VERSION").unlink()
    result = subprocess.run([str(script), *arguments], cwd=checkout, env=env,
                            capture_output=True, text=True, timeout=90)
    output = result.stdout + result.stderr
    if expected_error:
        assert result.returncode != 0
        assert expected_error in output
    else:
        assert result.returncode == 0, output
        rules = set(result.stdout.splitlines())
        assert {"all", "references", "proteins"} <= rules
        assert not {"prepare", "phenoradar_metadata"} & rules
    for directory in ("results", "resources", "work"):
        assert not (checkout / directory).exists()


@pytest.mark.parametrize("mode", ["batch", "direct"])
@pytest.mark.parametrize('custom_prefix', [False, True])
def test_container_bootstrap_pulls_before_conda_probe_and_reuses_cache(batch_workspace, tmp_path, mode,
                                                                    custom_prefix):
    checkout, script, env = batch_workspace
    snakemake = os.environ.get("SNAKEMAKE_BIN") or shutil.which("snakemake")
    if not snakemake:
        pytest.skip("Snakemake is not available")
    # Snakemake's own Singularity command builder requires a whitespace-free image path.
    renamed = tmp_path / "bootstrap"
    checkout.rename(renamed)
    checkout = renamed
    shutil.copyfile(ROOT / "workflow/container.smk", checkout / "workflow/container.smk")
    shutil.copytree(ROOT / 'workflow/scripts', checkout / 'workflow/scripts',
                    ignore=shutil.ignore_patterns('__pycache__'))
    shutil.copyfile(ROOT / "VERSION", checkout / "VERSION")
    fake_bin = tmp_path / "bootstrap_bin"
    fake_bin.mkdir()
    events = tmp_path / "container_events.jsonl"
    command = fake_bin / "singularity"
    command.write_text(
        f"#!{sys.executable}\n" + r'''import json, os, sys
from pathlib import Path
args = sys.argv[1:]
if args == ["--version"]:
    print("apptainer version 1.4.2")
    raise SystemExit(0)
if args == ['buildcfg']:
    print(f'APPTAINER_CONF_FILE={Path(__file__).with_name("runtime.conf")}\nAPPTAINER_SUID_INSTALL=0')
    raise SystemExit(0)
if args == ['build', '--help']:
    print('--mksquashfs-args string')
    raise SystemExit(0)
if args[0] == 'inspect':
    assert Path(args[-1]).is_file()
    print('{"data":{"attributes":{}}}')
    raise SystemExit(0)
if args[0] == "build":
    image = Path(args[-2])
    assert args[1] == '--mksquashfs-args'
    assert args[2].startswith('-processors 1 -mem ')
    image.write_text("synthetic image")
    event = {"action": "pull", "image": str(image.resolve()), "url": args[-1]}
else:
    assert "exec" in args, args
    image = next(Path(arg) for arg in args if arg.endswith(".simg"))
    assert image.is_file(), "container was probed before it was pulled"
    assert args[-3:] == ['conda', 'info', '--json'], args
    event = {"action": "probe", "image": str(image.resolve())}
with Path(os.environ["PHENORADAR_TEST_EVENTS"]).open("a") as handle:
    handle.write(json.dumps(event) + "\n")
''')
    command.chmod(0o755)
    (fake_bin / 'apptainer').symlink_to(command)
    (fake_bin / 'runtime.conf').write_text('mksquashfs procs = 0\n')
    forbidden = fake_bin / "conda"
    forbidden.write_text(f"#!{sys.executable}\nraise SystemExit('host Conda must not run')\n")
    forbidden.chmod(0o755)
    env.update({"SNAKEMAKE_BIN": str(Path(snakemake).resolve()),
                "PATH": str(fake_bin) + os.pathsep + env.get("PATH", ""),
                "PHENORADAR_TEST_EVENTS": str(events)})
    if mode == "direct":
        # The configured absolute path works even without a runtime on PATH.
        env['PHENORADAR_CONTAINER_RUNTIME'] = str(fake_bin / 'apptainer')
        env['PATH'] = env['PATH'].removeprefix(str(fake_bin) + os.pathsep)
        env = {k: v for k, v in env.items() if not k.startswith("SLURM_")}
        script = checkout / "run_pipeline.sh"
    args = [str(script), "--prepare-container", "--cores", "1", "--resources", "mem_gb=16"]
    expected_cache = tmp_path / 'custom-images' if custom_prefix else checkout / '.snakemake/singularity'
    if custom_prefix:
        args += ['--apptainer-prefix', str(expected_cache)]
    for _ in range(2):
        result = subprocess.run(args, cwd=checkout, env=env, text=True, capture_output=True, timeout=60)
        assert result.returncode == 0, result.stdout + result.stderr
    records = [json.loads(line) for line in events.read_text().splitlines()]
    assert [r["action"] for r in records] == ["pull", "probe", "probe"]
    assert len({r['image'] for r in records if r['action'] == 'probe'}) == 1
    assert not Path(records[0]['image']).exists()  # Only the complete image was published.
    assert all(Path(r['image']).parent == expected_cache for r in records if r['action'] == 'probe')
    assert records[0]["url"].endswith(":v" + (ROOT / "VERSION").read_text().strip())
    assert not (checkout / "input").exists()
    assert not (checkout / "results").exists()


def test_container_bootstrap_rejects_analysis_targets(batch_workspace):
    checkout, script, env = batch_workspace
    env["SNAKEMAKE_BIN"] = sys.executable
    result = subprocess.run([str(script), "--prepare-container", "--", "all"],
                            cwd=checkout, env=env, text=True, capture_output=True)
    assert result.returncode == 2
    assert "does not accept analysis targets" in result.stderr


@pytest.mark.parametrize('backend', ['slurm', 'age'])
@pytest.mark.parametrize('local_args,expected', [([], '2'), (['--local-cores', '999'], '2'),
                                              (['--local-cores=1'], '1')])
def test_distributed_launcher_limits_only_local_rules(batch_workspace, tmp_path, backend, local_args, expected):
    checkout, script, env = batch_workspace
    capture = tmp_path / "slurm_args.json"
    fake = tmp_path / "snakemake"
    fake.write_text(f"#!{sys.executable}\nimport json,sys\nfrom pathlib import Path\n"
                    f"Path({str(capture)!r}).write_text(json.dumps(sys.argv[1:]))\n")
    fake.chmod(0o755)
    env["SNAKEMAKE_BIN"] = str(fake)
    env["SLURM_MEM_PER_NODE"] = "2048"  # The controller does not allocate worker memory.
    if backend == 'age':
        env = {key: value for key, value in env.items() if not key.startswith('SLURM_')}
        env.update(JOB_ID='123', NSLOTS='2')
    result = subprocess.run([str(script), '--' + backend, "--profile", "jobs/test/profile", "--jobs", "7",
                             *local_args, "--", "mapping"],
                            cwd=checkout, env=env, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    args = json.loads(capture.read_text())
    assert args[args.index("--executor") + 1] == ('slurm' if backend == 'slurm' else 'cluster-generic')
    assert args[-4:-2] == ['--local-cores', expected]
    assert args[args.index("--profile") + 1] == "jobs/test/profile"
    assert "--cores" not in args
    assert not any(a.startswith("mem_mb=") for a in args)
    assert args[args.index("--jobs") + 1] == "7"
    assert args[-2:] == ["--", "mapping"]


@pytest.mark.parametrize('threads,peak', [(1, 2), (2, 1)])
def test_cluster_local_rules_respect_actual_cpu_allocation(batch_workspace, tmp_path, threads, peak):
    checkout, script, env = batch_workspace
    snakemake = os.environ.get('SNAKEMAKE_BIN') or shutil.which('snakemake')
    if not snakemake:
        pytest.skip('Snakemake required')
    pytest.importorskip('snakemake_executor_plugin_cluster_generic')
    env = {key: value for key, value in env.items() if not key.startswith('SLURM_')}
    env.update(JOB_ID='123', NSLOTS='2', SNAKEMAKE_BIN=snakemake)
    profile = checkout / 'profile'
    profile.mkdir()
    (profile / 'config.yaml').write_text(yaml.safe_dump({
        'executor': 'cluster-generic', 'jobs': 7, 'local-cores': 8,
        'cluster-generic-submit-cmd': 'false',
    }))
    (checkout / 'probe.py').write_text('''
import fcntl, json, time
from pathlib import Path

def update(delta):
    with open('concurrency.json', 'a+') as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        handle.seek(0)
        state = json.loads(handle.read() or '{"active": 0, "peak": 0}')
        state['active'] += delta
        state['peak'] = max(state['peak'], state['active'])
        handle.seek(0)
        handle.truncate()
        json.dump(state, handle)

update(1)
try:
    time.sleep(0.5)
finally:
    update(-1)
''')
    (checkout / 'workflow/Snakefile').write_text(f'''
localrules: all, publish
rule all:
    input: expand("{{sample}}.txt", sample=range(6))
rule publish:
    output: "{{sample}}.txt"
    threads: {threads}
    shell: "{sys.executable} probe.py && touch {{output}}"

import sys
sys.path.insert(0, {str(ROOT / 'workflow/scripts')!r})
from resource_limits import apply_workflow_limits
apply_workflow_limits(workflow)
''')
    result = subprocess.run([str(script), '--age', '--profile', str(profile)], cwd=checkout,
                            env=env, capture_output=True, text=True, timeout=90)
    assert result.returncode == 0, result.stdout + result.stderr
    assert json.loads((checkout / 'concurrency.json').read_text()) == {'active': 0, 'peak': peak}


def test_slurm_profile_parses_without_submitting_jobs(batch_workspace, tmp_path):
    checkout, script, env = batch_workspace
    snakemake = os.environ.get("SNAKEMAKE_BIN") or shutil.which("snakemake")
    if not snakemake: pytest.skip("Snakemake required")
    pytest.importorskip("snakemake_executor_plugin_slurm")
    slurm = merge_slurm(yaml.safe_load((ROOT / "config/build.yaml").read_text())["execution"], {})
    profile = write_profile(checkout / "jobs/test/profile", slurm)
    (checkout / "workflow/Snakefile").write_text('''
rule all:
    input: "a.txt", "b.txt"
rule task:
    output: "{sample}.txt"
    threads: 4
    resources: mem_mb=32000
    shell: "touch {output}"
''')
    env["SNAKEMAKE_BIN"] = snakemake
    result = subprocess.run([str(script), "--slurm", "--profile", str(profile), "--dry-run"],
                            cwd=checkout, env=env, capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stdout + result.stderr
    output = result.stdout + result.stderr
    assert "mem_mb=32000" in output
    assert not (checkout / "a.txt").exists()
    assert not (checkout / "b.txt").exists()
