# Development and tests

[Documentation](docs/index.md) · [Publish a release](#publish-a-release)

[workflow/Snakefile](workflow/Snakefile) is the entry point. Rules, processing
code, and environments live in `workflow/rules/`, `workflow/scripts/`, and
`workflow/envs/`. [layout.py](workflow/scripts/layout.py) defines shared paths.

## Running tests

Run the suite from the repository root.

```bash
conda env create -n phenoradar-workflow -f tests/environment.yaml
conda activate phenoradar-workflow
python -m pytest -q -ra tests
```

For an existing environment, use
`conda env update -n phenoradar-workflow -f tests/environment.yaml`.
The test environment includes dependencies absent from the minimal host environment.
Tool-dependent tests skip when executables are unavailable. `-ra` lists the reasons.

| Tests | Additional tools or overrides |
| --- | --- |
| Core and KEGG | Snakemake, seqkit (`SNAKEMAKE_BIN`, `SEQKIT_BIN`). ODB/KofamScan use test substitutes |
| Alignments, phylogeny, dating | `FAMSA_BIN`, `TRIMAL_BIN`, `VERYFASTTREE_BIN`, `ASTRAL_BIN` |
| Taxonomy check | Python and ETE from `workflow/envs/analysis.yaml` |
| Fossil placement | Pinned NWKIT and AngioCal from `workflow/envs/dating.yaml` |

Rooting, representative/pair selection, fossil placement, and TimeTree calibration
share the pinned NWKIT 0.46.11 installation in `workflow/envs/dating.yaml`.

`PHYLOGENY_CONDA_PREFIX` enables tests with actual stage environments. Scheduler
tests simulate Slurm/AGE services. AGE tests also run a real Snakemake DAG through
the shared launcher. Use a dataset pilot to assess biological outputs and resources.
For group/container changes, run `tests/slurm_busco_smoke.py` from an allocated
host environment with a cached SIF, marker FASTA and species manifest (see `--help`).
It checks identical alignments/column maps, tree inputs/tools/arguments, and completed-stage reuse.
Tree byte equality is reported separately. `--require-identical-trees` makes it mandatory.

## Container checks

[CI](.github/workflows/container.yml) runs the Python suite and generates a
Dockerfile on branch pushes and pull requests. Manual runs and releases also
build the image and run [real-tool smoke checks](tests/container_smoke.py).
Docker smoke checks use the caller's UID/GID and a writable temporary home.
Orthologer rejects root execution.

## Local image

For an unpublished checkout, use Linux x86-64 with Docker and Apptainer.

```bash
python workflow/scripts/generate_container.py
docker build -t phenoradar-prep:dev .
apptainer build phenoradar-dev.sif docker-daemon://phenoradar-prep:dev
export PHENORADAR_DEV_SIF="$PWD/phenoradar-dev.sif"
```

Export the same path in each session. Rebuild the image after environment
changes. Unset `PHENORADAR_DEV_SIF` when returning to a published release.

## Publish a release

1. Set [VERSION](VERSION) to an unused, higher `major.minor.patch` value without
   a leading `v`.
2. Commit and push or merge into `main`.
3. Wait for **Actions → Release** to finish before using the image or starting
   another release.

The [release workflow](.github/workflows/release.yml) runs tests and container
smoke checks, then publishes the image, Git tag, and GitHub Release. CI generates
the Dockerfile from the environment definitions. No manual regeneration is needed.

Tags use `v<VERSION>` and images use `ghcr.io/mkrg01/phenoradar_prep:v<VERSION>`.
The release's `image.json` records the exact image digest and source commit.
`VERSION` is the only version number to edit.

Ordinary pushes run the test workflow. A push to `main` starts a release only
when `VERSION` changes. A manual **Release** dispatch can also publish an unused
version. Documentation-only updates can keep `VERSION` unchanged and do not
publish a new container.

## Repository setup

Allow `GITHUB_TOKEN` to create tags/releases (`contents: write`) and publish
packages (`packages: write`). The GHCR package must be public. If the first run
fails that check, change the package visibility to public and rerun it.

For a fork, update `IMAGE_REPOSITORY` in
[versioning.py](workflow/scripts/versioning.py).

## Failure recovery

Use **Re-run failed jobs** on the original run to retry the same commit.
Matching images and tags are reused. Completed releases are skipped.

If source changes are needed after an image or tag was published, choose a new
version. If nothing was published, fix the source and use **Actions → Release →
Run workflow** on `main` to retry the unused version.
