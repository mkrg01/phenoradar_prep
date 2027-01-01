def taxonomy_options(wc):
    settings = dict(TAXONOMY_CHECK)
    if wc.phylo_branch != PHYLO_BRANCHES["all"]:
        settings["exclude_ranks"] = []
    return json.dumps(settings, sort_keys=True)


rule check_taxonomy:
    wildcard_constraints: phylo_branch=TAXONOMY_BRANCH_PATTERN
    input:
        tree=f"{ROOTED_RUN}/species_tree.nwk",
        tree_qc=f"{ROOTED_RUN}/species_tree.json",
        samples=lambda wc: f"{PHENOTYPED}/selection/samples.tsv" if wc.phylo_branch == PHYLO_BRANCHES["phenotyped"] else f"{INFERENCE_META}/samples.tsv",
        taxonomy=TAXONOMY_DB,
        code=f"{SCRIPTS}/taxonomy_check.py",
        helpers=[f"{SCRIPTS}/{name}.py" for name in ("common", "taxonomy_splits", "sample_identity", "phylogeny_outgroup",
                                                    "figure_colors")]
    output: report=directory(f"{PHYLO_RUN}/taxonomy_check")
    params: settings=taxonomy_options
    conda: "../envs/analysis.yaml"
    resources: mem_mb=8000
    log: f"{LOG}/{{phylo_branch}}/taxonomy_check.log"
    shell:
        "{PYTHON:q} {input.code:q} --tree {input.tree:q} --tree-qc {input.tree_qc:q} "
        "--samples {input.samples:q} --taxonomy {input.taxonomy:q} "
        "--outdir {output.report:q} --settings {params.settings:q} > {log:q} 2>&1"


if ALL_TREE_QC:
    QC_HISTORY = Path(config.get("input_root", "input")) / "qc_history.tsv"

    checkpoint select_qc_metadata:
        input:
            report=f"{OUT}/{PHYLO_BRANCHES['all']}/taxonomy_check",
            metadata=[f"{INFERENCE_META}/{name}" for name in ["samples.tsv", "metadata_all.tsv", "selection.json"]],
            history=[str(QC_HISTORY)] if QC_HISTORY.is_file() else [],
            code=f"{SCRIPTS}/taxonomy_cohort.py",
            helpers=[f"{SCRIPTS}/{name}.py" for name in ("common", "sample_identity", "filter_species_phylogeny", "phylogeny_outgroup", "plot_run_retention", "figure_colors")]
        output:
            samples=f"{META}/samples.tsv",
            all_metadata=f"{META}/metadata_all.tsv",
            selected=f"{META}/metadata_high_busco.tsv",
            species=f"{META}/species_high_busco.txt",
            qc=f"{META}/selection.json",
            audit=f"{META}/sample_qc.tsv",
            summary=f"{META}/qc_summary.tsv",
            retention=f"{META}/run_retention.svg"
        params:
            source=INFERENCE_META, destination=META, history_flag="--history" if QC_HISTORY.is_file() else ""
        log: f"{LOG}/select_qc_metadata.log"
        conda: "../envs/analysis.yaml"
        resources: mem_mb=2000
        shell:
            "{PYTHON:q} {input.code:q} select --source {params.source:q} --report {input.report:q} "
            "--destination {params.destination:q} {params.history_flag} {input.history:q} > {log:q} 2>&1"


    rule publish_qc_tree:
        wildcard_constraints: phylo_branch=TAXONOMY_BRANCH_PATTERN
        input:
            report=f"{PHYLO_RUN}/taxonomy_check",
            source=[f"{ROOTED_RUN}/{name}" for name in ("species_tree.nwk", "species_tree.json", "rooting/outgroup.json")],
            code=f"{SCRIPTS}/taxonomy_cohort.py",
            helpers=[f"{SCRIPTS}/{name}.py" for name in ("common", "sample_identity", "filter_species_phylogeny", "phylogeny_outgroup", "taxonomy_check", "taxonomy_splits")]
        output:
            tree=f"{PHYLO_RUN}/species_tree.nwk",
            qc=f"{PHYLO_RUN}/species_tree.json",
            outgroup=f"{PHYLO_RUN}/rooting/outgroup.txt",
            rooting_qc=f"{PHYLO_RUN}/rooting/outgroup.json"
        params:
            source=lambda wc: ROOTED_RUN.format(phylo_branch=wc.phylo_branch),
            destination=lambda wc: PHYLO_RUN.format(phylo_branch=wc.phylo_branch)
        conda: "../envs/analysis.yaml"
        resources: mem_mb=2000
        log: f"{LOG}/{{phylo_branch}}/publish_qc_tree.log"
        shell:
            "{PYTHON:q} {input.code:q} tree --source {params.source:q} --report {input.report:q} "
            "--destination {params.destination:q} > {log:q} 2>&1"
