# Reference data

[Documentation](index.md)

Required taxonomy, OrthoDB, and KEGG references are prepared automatically under
`resources/`. Completed snapshots are reused without automatic updates; keep
their provenance with results. MinTx uses a [separate lineage index](configuration.md#shared-marker-references). The dating environment contains the [AngioCal fossil workbook](dating.md).

## Taxonomy reference

Builds use `taxonomy.database` when supplied. Otherwise the default shared
database is `resources/taxonomy/ete/dataset/taxa.sqlite`. The
selected database is linked as `<build>/taxonomy.sqlite` and recorded in
`taxonomy_selection.json`.

For a snapshot outside the checkout, make the link target visible at the same
absolute path inside the container. For example, before submitting jobs with
Apptainer, bind the snapshot directory read-only:

```bash
ref=/archive/taxonomy/2026-11-20
export APPTAINER_BINDPATH="${APPTAINER_BINDPATH:+$APPTAINER_BINDPATH,}$ref:$ref:ro"
```

The default analysis database is `resources/taxonomy/taxa.sqlite`, prepared from
NCBI taxonomy when absent. Check each run's provenance for its actual snapshot.
Existing databases are reused without automatic updates.

To refresh metadata selection and a new build together, prepare a snapshot at a
new path and set both `metadata_selection.taxonomy_database` and
`taxonomy.database` to it; see the [selection policy](../datasets/README.md#selection-policy).
Keep reference snapshots at their recorded paths for builds and analyses.

## OrthoDB reference

### Choosing an OrthoDB mapping clade

Set `odb.ncbi_tax_id` to a mapping level containing all build species in the
selected release. Narrower clades define finer OGs. BUSCO lineage is independent.

| NCBI Taxonomy ID | Clade |
| --- | --- |
| `33090` | Viridiplantae |
| `3193` (default) | Embryophyta |
| `4447` | Liliopsida |
| `38820` | Poales |
| `71240` | Eudicots |

Check the [OrthoDB v12.2 tree](https://data.orthodb.org/v12-2/tree), or the tree for
your selected release. A clade change requires a new build and new mappings.

### Preparing and verifying the reference

Builds prepare references under `resources/orthodb/{version}_{ncbi_tax_id}/`.
An existing reference is kept unchanged and reused for that release and clade.

For advance setup and checksum verification, use a saved build's config and
its reference path:

```bash
sbatch --cpus-per-task=1 --mem=40G run_pipeline.sh --configfile results/leaf/pipeline.yaml -- references
python workflow/scripts/verify_odb_reference.py \
  --reference resources/orthodb/v12.2_3193/reference.json
```

A new reference requires access to the OrthoDB download server. For v12.2,
[Orthologer](https://orthologer.ezlab.org/) uses database ID odb12v2 and API
version v12-2. With a complete local snapshot this avoids a lookup of the
current release. Keep snapshots from other releases in their own directories.

For an offline build, start with a trusted, unpacked mapper directory named
`odb12v2`, including `eukaryota` and `og_descriptions_tsv`. Run the following
once in the workflow's Orthologer environment. This creates a private copy,
checks its contents against the source, and records a frozen snapshot.
Confirm the release separately before import. A directory name alone cannot
establish which release the files came from.

```bash
python workflow/scripts/prepare_odb_reference.py \
  --reference-dir resources/orthodb/v12.2_3193 --version v12.2 --node 3193 \
  --local-data /archive/odb12v2
```

Mapping jobs and retries share a pinned reference checksum recorded in provenance.
Preparation validates an existing snapshot before pinning it, and writes only
a per-run `reference-ready.json` receipt under the mapping work directory.
Code updates and forced preparation leave the shared reference files unchanged.
Mapping jobs copy `.todo` lists into their own workspace because Orthologer sorts
these lists in place; large database files remain linked to the shared snapshot.
Builds that reuse every mapping do not need reference preparation. If a pinned
snapshot is missing or changed, restore the original snapshot before retrying;
do not replace the pin with a checksum from a new download.

To change releases, edit `odb.version` and
[create a new build](datasets.md#update-orthodb-for-all-samples). Matching results
are reused; other samples are remapped automatically.

### Mapping a reference proteome

For data such as an annotated expression atlas, supply the matching reference
protein FASTA (plain or gzip) with one sequence per gene. Each FASTA header's
first token must match the gene identifier used in the expression data. To join
with an existing analysis, use its OrthoDB release and mapping clade.

Run from the repository with ODB-mapper available on `PATH` or supply its
environment with `--prefix`:

```bash
python workflow/scripts/map_reference_proteins.py \
  --proteins reference_proteins.fa.gz \
  --reference resources/orthodb/v12.2_3193/reference.json \
  --output-dir results/reference_mapping --jobs 8
```

`gene_to_orthogroup.tsv.gz` contains `gene_id` and `orthogroup`, with one row per
distinct assignment and an empty `orthogroup` for each unmapped gene.
`mapping_provenance.json` records checksums, the reference and mapping counts.
Use a dedicated output directory for each FASTA and reference combination.

## KOfam and KEGG reference

The KEGG branch downloads KOfam profiles, `ko_list`, and KO-to-MODULE/PATHWAY maps
into `resources/kegg/snapshot_v1/`. Searches use the snapshot's `eukaryote.hal`.
Completed snapshots work offline; download retries reuse `resources/kegg/downloads/`.
The separate setup target is `kegg_references`.

To prepare a new snapshot from local files, include profiles, `ko_list`, and the
original `eukaryote.hal` from the same KOfam release:

```bash
python workflow/scripts/prepare_kegg_reference.py \
  --profiles-dir /path/to/kofam/profiles --ko-list /path/to/kofam/ko_list \
  --reference-dir resources/kegg/snapshot_v1 --release YOUR_RELEASE_OR_DATE
python workflow/scripts/verify_kegg_reference.py \
  --reference resources/kegg/snapshot_v1/reference.json
```

For offline setup, also supply `--module-links` and `--pathway-links` as headerless
two-column responses from KEGG's `/link/module/ko` and `/link/pathway/ko` endpoints.
Otherwise those maps are downloaded.

Snapshots lacking `eukaryote.hal` must be rebuilt from matching inputs. Do not
add a list from a different release to an existing snapshot. To refresh all KEGG
data, archive **all of `resources/kegg/`, including downloads**, and prepare a
new analysis; keeping the download cache reuses old data.
