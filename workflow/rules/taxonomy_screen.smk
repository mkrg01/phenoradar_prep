# Plan once per build so the scheduler sees only batches that need a search.
SCREEN_WORK = f"{WORK}/taxonomy_screen"
SCREEN_RESULTS = f"{OUT}/qc/taxonomy"
SCREEN_OUTPUTS = [f"{SCREEN_RESULTS}/{name}" for name in ("summary.tsv", "loci.tsv.gz", "provenance.json")]
SCREEN_SCRIPT = f"{SCRIPTS}/build_screen.py"
SCREEN_METHOD = json.loads(SCREEN_SPEC.read_text())["screen"]["method"]
SCREEN_ENV = "../envs/orthodb.yaml" if SCREEN_METHOD == "orthodb" else "../envs/angiosperms353.yaml"


checkpoint plan_taxonomy_screen:
    input:
        script_path=SCREEN_SCRIPT,
        spec=str(SCREEN_SPEC),
        taxonomy=TAXONOMY_DB
    output: f"{SCREEN_WORK}/plan.json"
    conda: SCREEN_ENV
    threads: 4
    resources: mem_mb=16000, runtime=480
    log: f"{LOG}/taxonomy_screen/plan.log"
    shell:
        "{PYTHON:q} {input.script_path:q} plan {input.spec:q} {input.taxonomy:q} {output:q} > {log:q} 2>&1"


rule taxonomy_screen_batch:
    input:
        script_path=SCREEN_SCRIPT,
        plan=f"{SCREEN_WORK}/plan.json"
    output: f"{SCREEN_WORK}/done/{{batch}}.json"
    wildcard_constraints: batch="[0-9]+"
    conda: SCREEN_ENV
    threads: 4
    resources: mem_mb=16000, runtime=480
    log: f"{LOG}/taxonomy_screen/{{batch}}.log"
    shell:
        "{PYTHON:q} {input.script_path:q} batch {input.plan:q} {wildcards.batch} {threads} "
        "{resources.mem_mb} {output:q} > {log:q} 2>&1"


def screen_batches(wildcards):
    plan = checkpoints.plan_taxonomy_screen.get().output[0]
    with plan.open() as handle:
        count = json.load(handle)["batch_count"]
    return [f"{SCREEN_WORK}/done/{index}.json" for index in range(1, count + 1)]


rule combine_taxonomy_screen:
    input:
        script_path=SCREEN_SCRIPT,
        plan=f"{SCREEN_WORK}/plan.json",
        batches=screen_batches
    output: SCREEN_OUTPUTS
    params: destination=SCREEN_RESULTS
    conda: SCREEN_ENV
    threads: 1
    resources: mem_mb=4000, runtime=120
    log: f"{LOG}/taxonomy_screen/combine.log"
    shell:
        "{PYTHON:q} {input.script_path:q} combine {input.plan:q} {params.destination:q} > {log:q} 2>&1"
