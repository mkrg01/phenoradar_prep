# Reuse a database

[Documentation](../index.md) · [Build guide](building.md)

Start from reads when switching to MinTx (schema 6). To add samples or change
settings later, update the metadata and create a new build. Omitted samples
stay in the earlier build. A new run accession creates a new sample.

## Reusing completed databases

Set `reuse_from` in [config/build.yaml](../../config/build.yaml).

| Value | Reusable results |
| --- | --- |
| `results/previous_build/database` | Sample processing, translated proteins, mapping, and OG expression |
| `results/previous_build/build.json` | Registered sample processing checkpoints |
| `auto` | Compatible databases and checkpoints under `results/` |
| `null` | Process all samples from scratch |

A list of paths is also accepted. Reuse requires matching sample identities and
scientific settings. Assembly, marker assessment and quantification form one unit.

| Sample state | Behavior in a new build |
| --- | --- |
| Complete | Reuse matching MinTx products and keep the original version |
| Incomplete, same software | Resume verified checkpoints |
| Incomplete, updated software | Restart from assembly |

Reuse matches run accession, scientific name, TaxID and sample IDs.
A [change in identity](../../datasets/README.md#selection-policy) can require
a new assembly.

Keep sources available until preparation finishes importing products. The new
build then uses its own cache. Complete products can be reused without FASTQs.
**Do not edit products in place** because builds may share hard links.

### Reprocess selected samples

List exact sample IDs or run accessions in the new build config.

```yaml
reuse_from: results/previous_build/database
rebuild_samples: [SRR123456, Species_name_SRR789012]
```

Submit a new build. Selected samples restart from assembly. Other compatible
samples are reused. Unknown IDs are rejected. Remove any explicit metadata
`reference_id` for a sample being rebuilt.

For subsequent builds, clear `rebuild_samples` and point `reuse_from` to the fixed
database. `auto` stops on conflicting products from different builds.

### Update OrthoDB for all samples

Set `odb.version` and `odb.ncbi_tax_id` in the [build config](../../config/build.yaml).
Check [mapper support](../reference/databases.md#orthodb-reference) first.

```bash
./run_build.sh plan
./run_build.sh submit --name orthodb_refresh
```

A changed release or clade triggers remapping and OG expression aggregation.
Compatible sample products and translations remain reusable. The BUSCO
lineage is independent. Use the new database for downstream analyses.

## Reuse sequence screening

With `taxonomy_screen.on_build: true`, compatible runs reuse their votes
across cohorts and batch sizes. A changed sequence, TaxID, marker panel,
taxonomy snapshot or screening software triggers a new search for affected
runs. Changing the support cutoff only recalculates decisions.

## Change the completeness threshold

Lower `mintx.completeness_threshold` in a new build to map previously screened
samples. Reuse their CDS, group TPM and marker calls. Changing only the
analysis cutoff cannot recover missing mappings.

## Copying a completed build to another project

Copy the entire **`database/` directory** into the destination project, for example
`results/baseline/database/`, then submit an analysis.

```bash
./run_analysis.sh submit --build results/baseline --config examples/minimal/analysis.yaml --name expression
```

Both the build directory and its `database/` path are accepted. Original reads
and working caches are unnecessary. The destination supplies analysis settings,
traits, software, and reference resources.
