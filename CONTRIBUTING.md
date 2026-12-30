# Contributing

Run commands from the repository root.

## Run tests

```bash
conda env create -n phenoradar-workflow -f tests/environment.yaml
conda activate phenoradar-workflow
python -m pytest -q -ra tests
```

For an existing environment, replace `conda env create` with `conda env update`.
Check the pytest summary for skipped tests and missing tools. To specify
executables, set `SNAKEMAKE_BIN`, `SEQKIT_BIN`, `FAMSA_BIN`, `TRIMAL_BIN`,
`VERYFASTTREE_BIN` or `ASTRAL_BIN`.

[CI](.github/workflows/container.yml) runs the suite on pushes and pull requests.
To build the image and run [container smoke tests](tests/container_smoke.py)
without publishing, use **Actions → Tests → Run workflow**.
For Slurm checks, see `python tests/slurm_busco_smoke.py --help`.

## Build a local container

Use Docker and Apptainer on Linux x86-64.

```bash
python workflow/scripts/generate_container.py
docker build -t phenoradar-prep:dev .
apptainer build phenoradar-dev.sif docker-daemon://phenoradar-prep:dev
export PHENORADAR_DEV_SIF="$PWD/phenoradar-dev.sif"
```

Rebuild after changing [workflow environments](workflow/envs/).
Run `unset PHENORADAR_DEV_SIF` to use the published image again.

## Publish a release

1. Increase [VERSION](VERSION) to an unused `major.minor.patch` without a leading `v`.
   Leave it unchanged for documentation updates.
2. Push or merge the version change into `main`.
3. Wait for [Release](.github/workflows/release.yml) to finish. It tests the
   image, publishes it to GHCR and creates the Git tag and GitHub Release.

To retry the same commit, use **Re-run failed jobs**. If the visibility
check fails, make the GHCR package public first.

For a code fix after publishing an image or tag, choose a new version.
If neither was published, push the fix to `main` and use
**Actions → Release → Run workflow** to retry the unused version.
