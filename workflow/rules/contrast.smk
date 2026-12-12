rule prepare_ncbi_guide:
    wildcard_constraints: guide_branch=GUIDE_BRANCH_PATTERN
    input:
        samples=lambda wc: (checkpoints.select_phenotyped_species.get().output.samples
                            if wc.guide_branch == f"{PHYLO_BRANCHES['phenotyped']}/rooting"
                            else checkpoints.select_metadata.get().output.samples),
        taxonomy=TAXONOMY_DB,
        code=f"{SCRIPTS}/phylogeny_root.py",
        helpers=[f"{SCRIPTS}/common.py", f"{SCRIPTS}/phylogeny_outgroup.py", f"{SCRIPTS}/sample_identity.py", f"{SCRIPTS}/nwkit_runtime.py"]
    output:
        tree=f"{OUT}/{{guide_branch}}/ncbi_tree.nwk",
        taxids=f"{OUT}/{{guide_branch}}/taxids.tsv"
    conda: "../envs/dating.yaml"
    resources: mem_mb=4000
    log: f"{LOG}/{{guide_branch}}/ncbi.log"
    shell:
        "{PYTHON:q} {input.code:q} ncbi_tree --samples {input.samples:q} --taxonomy-db {input.taxonomy:q} "
        "--output {output.tree:q} --taxids {output.taxids:q} > {log:q} 2>&1"


rule prepare_phylogeny_anchor:
    input:
        samples=phylogeny_samples,
        metadata=f"{META}/metadata_high_busco.tsv",
        tree=phylogeny_root_guide,
        code=f"{SCRIPTS}/phylogeny_root.py",
        helpers=[f"{SCRIPTS}/common.py", f"{SCRIPTS}/phylogeny_outgroup.py", f"{SCRIPTS}/sample_identity.py", f"{SCRIPTS}/nwkit_runtime.py"]
    output:
        anchor=f"{PHYLO_RUN}/rooting/anchor.txt",
        qc=f"{PHYLO_RUN}/rooting/anchor.json"
    params:
        outgroup=json.dumps(PHY["outgroup"]),
        tree_flag="--tree" if PHY["outgroup"] == "auto" else ""
    conda: "../envs/dating.yaml"
    resources: mem_mb=4000
    log: f"{LOG}/{{phylo_branch}}/rooting/anchor.log"
    shell:
        "{PYTHON:q} {input.code:q} prepare_root --samples {input.samples:q} --metadata {input.metadata:q} "
        "--output {output.anchor:q} --qc {output.qc:q} --outgroup-json {params.outgroup:q} "
        "--for-anchor "
        "{params.tree_flag} {input.tree:q} > {log:q} 2>&1"


if "representatives" in PHY["trees"]:
    checkpoint select_contrast_representatives:
        input:
            samples=f"{META}/samples.tsv",
            metadata=f"{META}/metadata_high_busco.tsv",
            traits=rules.normalize_traits.output.traits,
            tree=f"{ROOTING}/ncbi_tree.nwk",
            code=f"{SCRIPTS}/contrast_pairs.py",
            helpers=[f"{SCRIPTS}/{name}.py" for name in ["common", "species_traits", "phylogeny_root", "phylogeny_outgroup", "nwkit_runtime", "sample_identity", "expanded_pair_clades", "contrast_metadata"]]
        output:
            samples=f"{REPRESENTATIVES}/selection/samples.tsv",
            traits=f"{REPRESENTATIVES}/selection/traits.tsv",
            tree=f"{REPRESENTATIVES}/selection/ncbi_skim.nwk",
            all=f"{REPRESENTATIVES}/selection/ncbi_skim.all.tsv",
            sampled=f"{REPRESENTATIVES}/selection/ncbi_skim.sampled.tsv",
            qc=f"{REPRESENTATIVES}/selection/selection.json"
        params:
            outdir=f"{REPRESENTATIVES}/selection", trait=config["trait"], seed=RANDOM_SEED
        conda: "../envs/dating.yaml"
        resources: mem_mb=4000
        log: f"{LOG}/{REPRESENTATIVES_REL}/selection.log"
        shell:
            "{PYTHON:q} {input.code:q} prepare --samples {input.samples:q} --metadata {input.metadata:q} "
            "--traits {input.traits:q} --tree {input.tree:q} "
            "--trait {params.trait:q} --seed {params.seed} "
            "--outdir {params.outdir:q} > {log:q} 2>&1"


    if PHY["contrast_pairs"]["enabled"]:
        rule identify_contrast_pairs:
            input:
                tree=f"{REPRESENTATIVES}/species_tree.nwk",
                outgroup=f"{REPRESENTATIVES}/rooting/outgroup.txt",
                selection=rules.select_contrast_representatives.output,
                code=f"{SCRIPTS}/contrast_pairs.py",
                helpers=[f"{SCRIPTS}/{name}.py" for name in ["common", "species_traits", "phylogeny_root", "phylogeny_outgroup", "nwkit_runtime", "sample_identity", "expanded_pair_clades", "contrast_metadata"]]
            output:
                tree=f"{CONTRAST}/{TRAIT_CLADE_TREE}.nwk",
                all=f"{CONTRAST}/{TRAIT_CLADE_TREE}.all.tsv",
                sampled=f"{CONTRAST}/{TRAIT_CLADE_TREE}.sampled.tsv",
                contrastive=f"{CONTRAST}/contrastive.nwk",
                contrast_all=f"{CONTRAST}/contrastive.all.tsv",
                contrast_sampled=f"{CONTRAST}/contrastive.sampled.tsv",
                pairs=f"{CONTRAST}/contrast_pairs.tsv",
                expanded=f"{CONTRAST}/phylogenetic_blocks.tsv",
                metadata=f"{CONTRAST}/species_metadata.tsv",
                qc=f"{CONTRAST}/summary.json"
            params:
                selection=f"{REPRESENTATIVES}/selection", outdir=CONTRAST, seed=RANDOM_SEED
            conda: "../envs/dating.yaml"
            resources: mem_mb=4000
            log: f"{LOG}/{REPRESENTATIVES_REL}/contrast/pairs.log"
            shell:
                "{PYTHON:q} {input.code:q} summarize --tree {input.tree:q} --selection-dir {params.selection:q} "
                "--outgroup-file {input.outgroup:q} --outdir {params.outdir:q} --seed {params.seed} > {log:q} 2>&1"


def contrast_plot_dated_tree(wc):
    branch = wc.contrast_branch.removesuffix("/contrast")
    dated = f"{OUT}/{branch}/dating/species_tree.dated.nwk"
    return [dated] if Path(dated).is_file() or re.fullmatch(DATING_BRANCH_PATTERN, branch) else []


def contrast_plot_taxonomy(wc):
    branch = wc.contrast_branch.removesuffix("/contrast")
    tips = f"{OUT}/{branch}/dating/species_tree.dated.tips.tsv"
    return [tips] if Path(tips).is_file() or re.fullmatch(DATING_BRANCH_PATTERN, branch) else []


def contrast_plot_dating_flag(wc, input):
    return "--dated-tree" if input.dated else ""


rule plot_contrast_tree:
    wildcard_constraints: contrast_branch=CONTRAST_BRANCH_PATTERN
    input:
        tree=f"{OUT}/{{contrast_branch}}/{TRAIT_CLADE_TREE}.nwk",
        dated=contrast_plot_dated_tree,
        metadata=f"{OUT}/{{contrast_branch}}/species_metadata.tsv",
        summary=f"{OUT}/{{contrast_branch}}/summary.json",
        samples=f"{META}/samples.tsv",
        code=f"{SCRIPTS}/plot_contrast_tree.py",
        helpers=[f"{SCRIPTS}/{name}.py" for name in ["common", "phylogeny_outgroup", "sample_identity",
                                                   "expanded_pair_clades", "contrast_metadata", "figure_colors",
                                                   "plot_circular_contrast_tree", "plot_phylogenetic_block_summary"]]
    output:
        pdf=f"{OUT}/{{contrast_branch}}/{CONTRAST_PAIR_TREE}.pdf",
        svg=f"{OUT}/{{contrast_branch}}/{CONTRAST_PAIR_TREE}.svg",
        circular_pdf=f"{OUT}/{{contrast_branch}}/{CONTRAST_PAIR_TREE}{CIRCULAR_SUFFIX}.pdf",
        circular_svg=f"{OUT}/{{contrast_branch}}/{CONTRAST_PAIR_TREE}{CIRCULAR_SUFFIX}.svg"
    params: outdir=f"{OUT}/{{contrast_branch}}", dating_flag=contrast_plot_dating_flag
    conda: "../envs/dating.yaml"
    resources: mem_mb=4000
    log: f"{LOG}/{{contrast_branch}}/plot.log"
    shell:
        "{PYTHON:q} {input.code:q} --tree {input.tree:q} --metadata {input.metadata:q} "
        "--summary {input.summary:q} --samples {input.samples:q} {params.dating_flag} {input.dated:q} "
        "--outdir {params.outdir:q} > {log:q} 2>&1"


rule plot_expanded_pair_tree:
    wildcard_constraints: contrast_branch=CONTRAST_BRANCH_PATTERN
    input:
        tree=f"{OUT}/{{contrast_branch}}/{TRAIT_CLADE_TREE}.nwk",
        dated=contrast_plot_dated_tree,
        taxonomy=contrast_plot_taxonomy,
        metadata=f"{OUT}/{{contrast_branch}}/species_metadata.tsv",
        summary=f"{OUT}/{{contrast_branch}}/summary.json",
        samples=f"{META}/samples.tsv",
        code=f"{SCRIPTS}/plot_contrast_tree.py",
        helpers=[f"{SCRIPTS}/{name}.py" for name in ["common", "sample_identity", "expanded_pair_clades",
                                                   "contrast_metadata", "figure_colors", "plot_circular_contrast_tree",
                                                   "plot_phylogenetic_block_summary"]]
    output:
        pdf=f"{OUT}/{{contrast_branch}}/{PHYLOGENETIC_BLOCK_TREE}.pdf",
        svg=f"{OUT}/{{contrast_branch}}/{PHYLOGENETIC_BLOCK_TREE}.svg",
        circular_pdf=f"{OUT}/{{contrast_branch}}/{PHYLOGENETIC_BLOCK_TREE}{CIRCULAR_SUFFIX}.pdf",
        circular_svg=f"{OUT}/{{contrast_branch}}/{PHYLOGENETIC_BLOCK_TREE}{CIRCULAR_SUFFIX}.svg",
        summary_pdf=f"{OUT}/{{contrast_branch}}/{BLOCK_SUMMARY_TREE}.pdf",
        summary_svg=f"{OUT}/{{contrast_branch}}/{BLOCK_SUMMARY_TREE}.svg"
    params:
        outdir=f"{OUT}/{{contrast_branch}}", dating_flag=contrast_plot_dating_flag,
        taxonomy_flag=lambda wc, input: "--taxonomy-tips" if input.taxonomy else ""
    conda: "../envs/dating.yaml"
    resources: mem_mb=4000
    log: f"{LOG}/{{contrast_branch}}/expanded_plot.log"
    shell:
        "{PYTHON:q} {input.code:q} --tree {input.tree:q} --metadata {input.metadata:q} "
        "--summary {input.summary:q} --samples {input.samples:q} {params.dating_flag} {input.dated:q} "
        "{params.taxonomy_flag} {input.taxonomy:q} --expanded --outdir {params.outdir:q} > {log:q} 2>&1"


rule identify_phylogeny_contrast_pairs:
    wildcard_constraints: phylo_branch=PAIR_BRANCH_PATTERN
    input:
        tree=f"{PHYLO_RUN}/species_tree.nwk",
        tree_qc=f"{PHYLO_RUN}/species_tree.json",
        samples=lambda wc: f"{PHENOTYPED}/selection/samples.tsv" if wc.phylo_branch == PHYLO_BRANCHES["phenotyped"] else f"{META}/samples.tsv",
        metadata=f"{META}/metadata_high_busco.tsv",
        traits=rules.normalize_traits.output.traits,
        code=f"{SCRIPTS}/contrast_pairs.py",
        helpers=[f"{SCRIPTS}/{name}.py" for name in ["common", "species_traits", "phylogeny_root", "phylogeny_outgroup", "nwkit_runtime", "sample_identity", "expanded_pair_clades", "contrast_metadata"]]
    output:
        observed=f"{PHYLO_RUN}/contrast/observed_tree.nwk",
        tree=f"{PHYLO_RUN}/contrast/{TRAIT_CLADE_TREE}.nwk",
        all=f"{PHYLO_RUN}/contrast/{TRAIT_CLADE_TREE}.all.tsv",
        sampled=f"{PHYLO_RUN}/contrast/{TRAIT_CLADE_TREE}.sampled.tsv",
        contrastive=f"{PHYLO_RUN}/contrast/contrastive.nwk",
        contrast_all=f"{PHYLO_RUN}/contrast/contrastive.all.tsv",
        contrast_sampled=f"{PHYLO_RUN}/contrast/contrastive.sampled.tsv",
        pairs=f"{PHYLO_RUN}/contrast/contrast_pairs.tsv",
        expanded=f"{PHYLO_RUN}/contrast/phylogenetic_blocks.tsv",
        metadata=f"{PHYLO_RUN}/contrast/species_metadata.tsv",
        qc=f"{PHYLO_RUN}/contrast/summary.json"
    params: outdir=f"{PHYLO_RUN}/contrast", trait=config["trait"], seed=RANDOM_SEED
    conda: "../envs/dating.yaml"
    resources: mem_mb=4000
    log: f"{LOG}/{{phylo_branch}}/contrast/pairs.log"
    shell:
        "{PYTHON:q} {input.code:q} from_tree --tree {input.tree:q} --tree-qc {input.tree_qc:q} "
        "--samples {input.samples:q} --metadata {input.metadata:q} --traits {input.traits:q} "
        "--trait {params.trait:q} --seed {params.seed} "
        "--outdir {params.outdir:q} > {log:q} 2>&1"
