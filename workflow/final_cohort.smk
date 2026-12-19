"""Recompute cohort-dependent alignments and annotations from completed inputs."""
import json
import sys
from pathlib import Path
from snakemake_interface_executor_plugins.settings import DeploymentMethod

configfile: "workflow/pipeline_defaults.yaml"

ROOT = str(Path(workflow.basedir).parent)
SCRIPTS = str(Path(workflow.basedir) / "scripts")
sys.path.insert(0, SCRIPTS)
from configuration import validate_keys
from layout import ORTHOGROUP_ALIGNMENTS, ORTHOGROUP_EXPRESSION, ORTHOGROUP_MAPPING
from sample_table import sample_table
from final_cohort import cohort_paths
from versioning import resolve_container_image
from analysis_runtime import install_progress
install_progress(workflow)

onstart:
    from slurm_submit import configure_scheduler
    configure_scheduler(workflow)

# A completed cohort is an input snapshot. Neither mapping nor tree-inference
# producers are included in this workflow.
options = {key: config.pop(key, None) for key in ("cohort", "source_analysis")}
MAPMAN_ENABLED = config.pop("mapman_enabled", False)
if isinstance(MAPMAN_ENABLED, str) and MAPMAN_ENABLED.lower() in {"true", "false"}:
    MAPMAN_ENABLED = MAPMAN_ENABLED.lower() == "true"
if type(MAPMAN_ENABLED) is not bool:
    raise WorkflowError("mapman_enabled must be true or false")
validate_keys(config)
OUT, SOURCE = cohort_paths(**options)
WORK = str((Path(config["work_root"]) / "final_cohort" if config.get("work_root")
            else Path(OUT) / ".final_cohort_work").resolve())
LOG = str((Path(config["log_root"]) / "final_cohort" if config.get("log_root")
           else Path(OUT) / "logs/final_cohort").resolve())
PYTHON = "python"
META = f"{OUT}/metadata"
MAPPING = f"{OUT}/{ORTHOGROUP_MAPPING}"
PROTEINS = f"{OUT}/proteins"
TPM = f"{SOURCE}/{ORTHOGROUP_EXPRESSION}"
ALIGNMENTS = f"{OUT}/{ORTHOGROUP_ALIGNMENTS}"
ALIGNMENT_INPUTS = f"{WORK}/{ORTHOGROUP_ALIGNMENTS}/inputs"
ALIGNMENT_FINAL = [f"{ALIGNMENTS}/provenance.json"]
KEGG = f"{OUT}/kegg"
KEGG_REPRESENTATIVES = f"{KEGG}/representatives"
KEGG_ANNOTATIONS = f"{KEGG}/annotation"
KEGG_REFERENCE = "resources/kegg/snapshot_v1"
MAPMAN = f"{OUT}/annotations/mapman/mercator_v9"
KEGG_FINAL = [f"{KEGG}/{name}" for name in [
    "og_kos.tsv", "orthogroups.tsv", "annotation_provenance.json", "provenance.json",
    "ko_tpm_sum.tsv.gz", "ko_tpm_sum_wide.tsv.gz", "ko_support.tsv.gz", "mapping_qc.tsv",
    "ko_modules.tsv", "ko_pathways.tsv", "reference_qc.json",
]]
USE_CONTAINER = DeploymentMethod.APPTAINER in workflow.deployment_settings.deployment_method
if USE_CONTAINER and workflow.deployment_settings.conda_base_path is None:
    workflow.deployment_settings.conda_base_path = Path("/opt/conda")
containerized: resolve_container_image(ROOT) if USE_CONTAINER else None


def sample_rows(wc):
    return sample_table(f"{META}/samples.tsv")[0]


def run_outputs(wc, suffix):
    suffix = "tsv.gz" if suffix == "tsv" else suffix
    return [f'{TPM}/runs/{r["run"]}.{suffix}' for r in sample_rows(wc)]


def kegg_batch_outputs(wc, name):
    root = Path(checkpoints.select_kegg_representatives.get().output.root)
    plan = json.loads((root / "provenance.json").read_text())
    return [f'{KEGG_ANNOTATIONS}/{batch["batch"]}/{name}' for batch in plan["batches"]]


def kegg_batch_input(wc):
    root = Path(checkpoints.select_kegg_representatives.get().output.root)
    plan = json.loads((root / "provenance.json").read_text())
    if wc.batch not in {batch["batch"] for batch in plan["batches"]}:
        raise WorkflowError("unknown KEGG representative batch")
    return str(root / "batches" / f"{wc.batch}.faa")


PRODUCTS = [name for name, enabled in (("alignments", config["alignment"]["enabled"]),
                                     ("kegg", config["kegg"]["enabled"]),
                                     ("mapman", MAPMAN_ENABLED)) if enabled]


rule all:
    input: f"{OUT}/final_cohort.json"


rule record_final_cohort:
    input:
        code=f"{SCRIPTS}/final_cohort.py",
        alignments=lambda wc: alignment_targets(wc) if config["alignment"]["enabled"] else [],
        kegg=KEGG_FINAL if config["kegg"]["enabled"] else [],
        mapman=MAPMAN if MAPMAN_ENABLED else []
    output: f"{OUT}/final_cohort.json"
    params: cohort=OUT, source=SOURCE, products=PRODUCTS
    resources: mem_mb=2000
    conda: "envs/analysis.yaml"
    shell:
        "{PYTHON:q} {input.code:q} --cohort {params.cohort:q} --source-analysis {params.source:q} "
        "--products {params.products:q} --output {output:q}"


rule alignments:
    input: lambda wc: alignment_targets(wc)


rule kegg:
    input: KEGG_FINAL


rule representatives:
    input: lambda wc: checkpoints.select_kegg_representatives.get().output.root


rule mapman:
    input: MAPMAN


rule annotate_mapman:
    input:
        representatives=lambda wc: checkpoints.select_kegg_representatives.get().output.root,
        code=f"{SCRIPTS}/annotate_mapman.py",
        common=f"{SCRIPTS}/common.py"
    output: directory(MAPMAN)
    threads: 1
    resources: mem_mb=4000
    conda: "envs/analysis.yaml"
    log: f"{LOG}/mapman/mercator.log"
    shell:
        "{PYTHON:q} {input.code:q} annotate --representatives {input.representatives:q} "
        "--output {output:q} > {log:q} 2>&1"


include: "rules/alignments.smk"
include: "rules/kegg.smk"

from resource_limits import apply_workflow_limits
apply_workflow_limits(workflow)
