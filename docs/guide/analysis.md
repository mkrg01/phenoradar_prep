# Analyze a cohort

[Documentation](../index.md) · [Settings](../reference/configuration.md) · [Results](../reference/outputs.md)

Use one database for multiple analyses. Each analysis inherits its marker lineage,
genetic code and OrthoDB release. An analysis YAML file overrides selected
settings in [config/analysis.yaml](../../config/analysis.yaml).

If the database includes [sequence taxonomy votes](taxonomy_qc.md), analysis
excludes discordant runs before tree inference. Check `reports/analysis/plan/plan.tsv`
or set `taxonomy_screen.enabled: false` to ignore the votes.

## Build six plant samples

After [installation](../running.md), preview [six public runs](../../examples/phylogeny/metadata.tsv).
This example uses a fixed sample table. The [quick start](../quickstart.md)
shows how to select runs with AMALGKIT and prepare traits after QC.

```bash
./run_build.sh plan --metadata examples/phylogeny/metadata.tsv
./run_build.sh submit --metadata examples/phylogeny/metadata.tsv --name plants
./run_build.sh status --build results/plants
```

Wait for the database to finish. Check `database/qc/completeness.tsv` under
`results/plants`. The example assumes the outgroup *Poa supina* passes QC.

## Check the tree without traits

[These settings](../../examples/phylogeny/analysis.yaml) infer one tree with a
specified outgroup. They report taxonomy conflicts and retain every flagged
tip. In the supplied full config family-level candidates are pruned.

```bash
./run_analysis.sh plan --build results/plants --config examples/phylogeny/analysis.yaml
./run_analysis.sh submit --build results/plants --config examples/phylogeny/analysis.yaml --name tree
./run_analysis.sh status --analysis results/plants/downstream/tree
```

Review [tree outputs](../phylogeny.md#outputs) including `phylogeny/all/species_tree.nwk` and `metadata/sample_qc.tsv` under
`results/plants/downstream/tree/`. Choose a supported [outgroup](../methods/phylogeny.md#rooting)
for your own dataset. See [taxonomy QC](taxonomy_qc.md) before excluding samples.

## Add a trait

The [example labels](../../examples/trait_analysis/traits.tsv) are **fictional**.
They illustrate binary states and one unknown value. Start a separate analysis
with the [trait settings](../../examples/trait_analysis/analysis.yaml).

```bash
./run_analysis.sh plan --build results/plants --config examples/trait_analysis/analysis.yaml
./run_analysis.sh submit --build results/plants --config examples/trait_analysis/analysis.yaml --name contrasts
./run_analysis.sh status --analysis results/plants/downstream/contrasts --verify
```

In `results/plants/downstream/contrasts/`, inspect `metadata/species_metadata.tsv`
and `phylogeny/all/contrast/`. [Pair and block assignments](../methods/contrast_pairs.md)
depend on tree topology and observed states. Small datasets can yield few or
no pairs. For research, supply your own [trait table](../reference/inputs.md#traits).

## Targets

`submit` saves settings on first use. Use a new name to change them.
`plan` reports initial selection in `reports/analysis/plan/` before tree-specific
filters. To inspect one branch of a saved analysis, run

```bash
./run_analysis.sh submit --analysis results/plants/downstream/tree --target phylogeny --dry-run
```

| Target | Products |
| --- | --- |
| `all` (default) | OG expression, enabled branches, PhenoRadar metadata and validated `completed.json` |
| `review` | Expression, proteins, mappings and configured trees, dating and tree QC before functional analysis |
| `alignments` | [All-copy OG alignments](../methods/expression.md#protein-alignments) with TPM in FASTA headers |
| `kegg` | [KO assignments and expression](annotation.md) |
| `phylogeny_prepare` | Marker audit, outgroup and marker plan |
| `phylogeny` | Selected species trees |
| `phylogeny_calibrations`, `timetree` | [Calibration tables or dated trees](../methods/dating.md) |
| `taxonomy_check` | Tree QC |
| `contrast_pairs` | Trait contrasts |

Omit `--dry-run` to submit. Explicit alignment and KEGG targets work independently
of their inclusion in `all`. Enable dating, taxonomy checks or contrasts before
requesting those targets. See [PhenoRadar inputs](phenoradar.md) for completed runs.
