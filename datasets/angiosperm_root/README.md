# Angiosperm root

Select one representative root Illumina RNA-seq run per submitted NCBI TaxID.
The AMALGKIT `plantae` [rules](select_rules.tsv) restrict curation to `root`.
Exclusions, overrides, and QC records are specific to this dataset.
See the [shared selection policy](../README.md#selection-policy).

## Updating metadata

Activate the [metadata environment](../environment.yaml) with AMALGKIT installed.

Submit from the repository root. AMALGKIT reads the full SRA table back into
memory when validating the written file.

```bash
qsub -cwd -V -S /bin/bash -N angiosperm_root_metadata \
  -pe def_slot 4 -l s_vmem=64000M,h_rt=86400 <<'JOB'
set -eo pipefail
source /etc/profile.d/modules.sh
module use /usr/local/package/modulefiles/
module load apptainer
./run_metadata.sh update --config datasets/angiosperm_root/build.yaml
JOB
```

The job [prepares taxonomy](../README.md#taxonomy-before-sra-retrieval),
fetches SRA metadata, curates it with AMALGKIT, and
writes `datasets/angiosperm_root/metadata.tsv`. Add `--dry-run` to review the
candidate under `work/datasets/angiosperm_root/` before publishing it with the
printed `accept` command.

To reselect after editing exclusions or overrides, pass `--metadata` with the
previous update's `curate/metadata/metadata.tsv`. To apply changed rules to
saved raw metadata, see the [restart options](../README.md#choosing-where-to-restart).

## Database builds and QC

Pass `--config datasets/angiosperm_root/build.yaml` to the
[build commands](../../docs/guide/building.md#build-a-reusable-database) and to
[`run_metadata.sh record`](../README.md#recording-results). Builds use
`results/angiosperm_root_<UTC timestamp>/` and reuse compatible products.
