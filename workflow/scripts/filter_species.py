#!/usr/bin/env python3
"""Export a manually selected species subset from completed results only."""
import argparse
from collections import Counter
import csv
from functools import lru_cache
import json
from pathlib import Path
import re
import shutil
import sqlite3
import tempfile

from common import (atomic_writer, existing_product, RANDOM_SEED, file_record, now,
                    species_from_gene_id, text_open, write_json, write_tsv)
from contrast_metadata import TRAIT_CLADE_TREE
from mapping_tables import load_tables, read_species, relative_file, subset
from sample_identity import expression_run, sample_run_map
from layout import (ORTHOGROUP_MAPPING, ORTHOGROUP_EXPRESSION, ORTHOGROUP_ALIGNMENTS,
                    PHYLOGENY_BRANCHES, REPRESENTATIVES, SEQUENCE_EXPRESSION,
                    BASE_METADATA, CONSUMER_METADATA)

# Share workflow dependencies and the completed export's code provenance.
EXPORT_CODE = (
    "filter_species.py", "filter_species_phylogeny.py", "contrast_pairs.py", "expanded_pair_clades.py",
    "plot_contrast_tree.py", "plot_circular_block_tree.py", "plot_phylogenetic_block_summary.py",
    "figure_colors.py", "contrast_metadata.py", "plot_gene_counts.py", "plot_membership.py",
    "species_traits.py", "sample_identity.py",
    "phylogeny_root.py", "nwkit_runtime.py", "phylogeny_outgroup.py", "phenoradar_metadata.py",
    "consumer_metadata.py", "analysis_validation.py",
    "alignment_selection.py", "mapping_tables.py", "og_kegg.py",
    "select_kegg_representatives.py", "aggregate_ko_tpm.py", "layout.py", "common.py",
)

ALL_PHYLOGENY = PHYLOGENY_BRANCHES["all"]
PHENOTYPED_PHYLOGENY = PHYLOGENY_BRANCHES["phenotyped"]


SAFE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*\Z")
BUNDLES = {
    "odb": [f"{ORTHOGROUP_MAPPING}/snapshot.json"],
    "tpm": [f"{ORTHOGROUP_EXPRESSION}/{n}.tsv" for n in ["tpm", "mapping_qc"]],
    "alignments": [f"{ORTHOGROUP_ALIGNMENTS}/provenance.json"],
    "sequence_expression": [SEQUENCE_EXPRESSION],
    "kegg": [f"kegg/{n}.tsv" for n in ["genes", "gene_kos", "ko_tpm_sum", "ko_tpm_sum_wide", "ko_support", "mapping_qc"]],
    "phylogeny": [f"{ALL_PHYLOGENY}/species_tree.nwk", f"{ALL_PHYLOGENY}/species_tree.json", f"{ALL_PHYLOGENY}/gene_trees.nwk",
                  f"{ALL_PHYLOGENY}/gene_trees.json", f"{ALL_PHYLOGENY}/species_coverage.tsv"],
}

KEGG_OG_BUNDLE = [f"kegg/{name}" for name in [
    "orthogroups.tsv", "og_kos.tsv", "annotation_provenance.json",
    "ko_tpm_sum.tsv", "ko_tpm_sum_wide.tsv", "ko_support.tsv", "mapping_qc.tsv"]]

CONTRAST_BRANCHES = {ALL_PHYLOGENY: "metadata/samples.tsv",
                     PHENOTYPED_PHYLOGENY: f"{PHENOTYPED_PHYLOGENY}/selection/samples.tsv"}


def safe_name(value):
    if not isinstance(value, str) or not SAFE.fullmatch(value):
        raise ValueError(f"invalid identifier: {value!r}")
    return value


def validate_exclusions(values):
    if not isinstance(values, list):
        raise ValueError("exclude_species must be a YAML list of exact species IDs")
    for value in values:
        safe_name(value)
    if len(set(values)) != len(values):
        raise ValueError("exclude_species must not contain duplicate species IDs")
    return sorted(values)


def table(path, required=()):
    """Yield the header followed by validated rows, without loading large tables."""
    with text_open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames
        if not fields or len(fields) != len(set(fields)) or not set(required) <= set(fields):
            raise ValueError(f"missing/duplicate columns: {path}; required {required}")
        yield fields
        for row in reader:
            if None in row or any(v is None for v in row.values()):
                raise ValueError(f"malformed TSV row: {path}:{reader.line_num}")
            yield row


def manifest(path):
    reader = table(path, ["species", "scientific_name", "run", "odb_species", "taxid"])
    fields = next(reader)
    rows, runs, species, filenames = [], {}, {}, {}
    for row in reader:
        for key in ["species", "run", "odb_species"]:
            safe_name(row[key])
        if row["run"] in runs:
            raise ValueError("duplicate run in sample manifest: " + row["run"])
        if row["species"] in species and any(row[k] != species[row["species"]][k]
                                              for k in ["scientific_name", "taxid", "odb_species"]):
            raise ValueError("conflicting metadata for species: " + row["species"])
        if row["odb_species"] in filenames and filenames[row["odb_species"]] != row["species"]:
            raise ValueError("colliding protein filenames")
        rows.append(row)
        runs[row["run"]] = row["species"]
        species[row["species"]] = row
        filenames[row["odb_species"]] = row["species"]
    if not rows:
        raise ValueError("empty source sample manifest")
    return fields, rows, species, runs


def legacy_trait_encoding(source):
    record = source / "metadata/trait_encoding.json"
    if record.is_file() and not (source / "metadata/species_trait.json").is_file():
        return record
    return None


def read_legacy_trait_labels(path, trait):
    report = json.loads(path.read_text())
    mapping = report.get("mapping")
    if (report.get("trait") != trait or not isinstance(mapping, dict) or len(mapping) != 2
            or any(label != label.strip() or label in {"", "NA", "NaN", "nan"} for label in mapping)
            or any(type(value) is not int for value in mapping.values())
            or set(mapping.values()) != {0, 1}):
        raise ValueError("invalid legacy trait encoding record for " + trait)
    return {str(value): label for label, value in mapping.items()}


def discover(source, traits=None, defer_derived=False):
    """List external snapshot inputs; never request missing inference jobs."""
    source = Path(source).resolve()
    normalized = source / "metadata/species_trait.tsv"
    report = source / "metadata/species_trait.json"
    encoding = legacy_trait_encoding(source)
    if normalized.is_file() and (report.is_file() or encoding):
        traits = normalized
    previous = source / "manifest.json"
    if previous.is_file() and json.loads(previous.read_text()).get("report_type") == "species_filter":
        raise ValueError("use the original analysis as source, not a previous filtered export")
    fields, rows, species, runs = manifest(source / "metadata/samples.tsv")
    files = {source / "metadata/samples.tsv"}
    if report.is_file():
        files.add(report)
    if encoding:
        files.add(encoding)
    sections = {}
    for name, names in BUNDLES.items():
        if defer_derived and name in {"alignments", "kegg"}:
            sections[name] = {"status": "deferred", "missing": []}
            continue
        if name == "kegg" and any((source / p).exists() for p in KEGG_OG_BUNDLE[:3]):
            names = KEGG_OG_BUNDLE
        missing = [n for n in names if not existing_product(source / n).is_file()]
        sections[name] = {"status": "ready" if not missing else "absent" if len(missing) == len(names) else "incomplete",
                          "missing": missing}
        files.update(existing_product(source / n) for n in names if existing_product(source / n).is_file())
    if sections['odb']['status'] == 'ready':
        snapshot = source / ORTHOGROUP_MAPPING / 'snapshot.json'
        data = load_tables(snapshot, verify_files=False)
        for entry in data['tables'].values():
            path = Path(relative_file(snapshot.parent, entry['table'])['path'])
            if not path.is_file():
                sections['odb']['status'] = 'incomplete'
                sections['odb']['missing'].append(str(path))
            else: files.add(path)
    if sections["alignments"]["status"] == "absent":
        unfinished = [p for p in (source / ORTHOGROUP_ALIGNMENTS).glob('*.faa*')
                      if p.name.endswith(('.faa', '.faa.gz', '.faa.zst'))]
        if unfinished:
            sections["alignments"]["status"] = "incomplete"
            files.update(unfinished)
    for relative in ["run.json", "metadata/metadata_all.tsv", "metadata/metadata_high_busco.tsv", "metadata/selection.json",
                     "kegg/ko_modules.tsv", "kegg/ko_pathways.tsv", "kegg/reference_qc.json",
                     "kegg/provenance.json", "kegg/representatives/representatives.tsv",
                     "kegg/representatives/provenance.json"]:
        if (source / relative).is_file() and not (defer_derived and relative.startswith("kegg/")):
            files.add(source / relative)
    proteins = [existing_product(source / "proteins" / f"{r['odb_species']}_protein.fa") for r in species.values()]
    existing_proteins = [p for p in proteins if p.is_file()]
    sections["proteins"] = {"status": "ready" if len(existing_proteins) == len(proteins) else "incomplete" if existing_proteins else "absent",
                            "files_present": len(existing_proteins), "files_expected": len(proteins)}
    files.update(existing_proteins)
    if sections["alignments"]["status"] == "ready":
        report = json.loads((source / f"{ORTHOGROUP_ALIGNMENTS}/provenance.json").read_text())
        for record in report["alignments"]:
            files.add(existing_product(source / ORTHOGROUP_ALIGNMENTS / f"{safe_name(record['orthogroup'])}.faa"))
    if sections["phylogeny"]["status"] == "ready":
        report = json.loads((source / f"{ALL_PHYLOGENY}/gene_trees.json").read_text())
        for record in report["retained"]:
            marker = safe_name(record["marker"])
            for folder in ["alignments", "alignments/raw"]:
                for suffix in [".faa", ".columns.tsv"]:
                    path = source / ALL_PHYLOGENY / folder / (marker + suffix)
                    if path.is_file():
                        files.add(path)
        path = source / f"{ALL_PHYLOGENY}/dating/species_tree.dated.nwk"
        if path.is_file():
            files.add(path)
    if traits and Path(traits).is_file():
        files.add(Path(traits).resolve())
        sections["traits"] = {"status": "ready", "path": str(Path(traits).resolve())}
    else:
        sections["traits"] = {"status": "absent"}
    # Pair postprocessing needs only a completed rooted species tree, not gene
    # trees, prior pairs, or the inference programs. Discover both saved runs.
    metadata = source / "metadata/metadata_high_busco.tsv"
    score_columns = set(next(table(metadata))) if metadata.is_file() else set()
    for branch, samples in CONTRAST_BRANCHES.items():
        required = [f"{branch}/species_tree.nwk", f"{branch}/species_tree.json", samples,
                    "metadata/metadata_high_busco.tsv"]
        missing = [p for p in required if not (source / p).is_file()]
        if sections["traits"]["status"] != "ready":
            missing.append("species trait table")
        if not {"species", "busco_percent"} <= score_columns:
            missing.append("metadata columns species/busco_percent")
        present = any((source / p).is_file() for p in required[:2])
        sections[f"{branch}_contrast"] = {"status": "ready" if not missing else "incomplete" if present else "absent",
                                           "missing": missing}
        files.update(source / p for p in required if (source / p).is_file())
        for name in ("species_tree.dated.nwk", "species_tree.dated.tips.tsv"):
            path = source / branch / "dating" / name
            if path.is_file():
                files.add(path)
    return {"sections": sections, "files": sorted(str(p.resolve()) for p in files)}


def fasta_records(path):
    """Preserve full headers and residue case; wrap differences are cosmetic."""
    with text_open(path) as handle:
        header, parts = None, []
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    if not parts:
                        raise ValueError(f"empty sequence: {path}")
                    yield header, "".join(parts)
                header, parts = line[1:], []
                if not header.split():
                    raise ValueError(f"empty FASTA identifier: {path}")
            elif header is None:
                raise ValueError(f"sequence before header: {path}")
            else:
                parts.append(line)
        if header is not None:
            if not parts:
                raise ValueError(f"empty sequence: {path}")
            yield header, "".join(parts)


class Export:
    def __init__(self, source, stage, exclusions, inventory):
        self.source, self.stage = source, stage
        self.fields, self.rows, by_species, self.runs = manifest(source / "metadata/samples.tsv")
        self.by_species, self.species = by_species, set(by_species)
        self.excluded = set(exclusions)
        if self.excluded - self.species:
            raise ValueError("exclude_species absent from selected source species: " + ", ".join(sorted(self.excluded - self.species)))
        self.keep = self.species - self.excluded
        if not self.keep:
            raise ValueError("exclude_species would remove every selected species")
        self.keep_runs = {r for r, s in self.runs.items() if s in self.keep}
        self.expression_runs = None
        self.inventory, self.records, self.stats, self.counts = inventory, {}, {}, {}
        self.allowed_inputs = set(inventory["files"])
        self.ignored = [f"{PHENOTYPED_PHYLOGENY} inference outputs (contrast pairs are recomputed)",
                        REPRESENTATIVES, "taxonomy_check", f"{ALL_PHYLOGENY}/taxonomy_check",
                        "raw logs, chunk results, and per-run computation caches"]

    def input(self, path, expected_hash=None):
        path = existing_product(path).resolve()
        key = str(path)
        if key not in self.allowed_inputs:
            raise ValueError(f"input not in frozen export inventory: {path}")
        if key not in self.records:
            stat = path.stat()
            self.stats[key] = (stat.st_size, stat.st_mtime_ns)
            self.records[key] = file_record(path)
        if expected_hash and self.records[key]["sha256"] != expected_hash:
            raise ValueError(f"source differs from its recorded checksum: {path}")
        return path

    def copy(self, source, destination):
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(self.input(source), destination)

    def row_run(self, row):
        if "run" in row:
            if row["run"] not in self.runs or self.runs[row["run"]] != row["species"]:
                raise ValueError("table run/species differs from sample manifest: " + row["run"])
            return row["run"]
        if self.expression_runs is None:
            self.expression_runs = sample_run_map(self.rows)
        return expression_run(row, self.expression_runs)

    def run_row(self, row):
        return self.row_run(row) in self.keep_runs

    def subset_table(self, relative, required, predicate, unique_runs=False, complete_runs=False):
        path = self.input(self.source / relative)
        reader = table(path, required)
        fields = next(reader)
        before = after = 0
        seen = set()
        dest = self.stage / path.relative_to(self.source)
        dest.parent.mkdir(parents=True, exist_ok=True)
        with atomic_writer(dest) as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for row in reader:
                before += 1
                if "run" in row or unique_runs or complete_runs:
                    run = row["run"] if "run" in row else self.row_run(row)
                    if unique_runs and run in seen:
                        raise ValueError(f"duplicate run in {relative}")
                    seen.add(run)
                if predicate(row):
                    writer.writerow(row)
                    after += 1
        if complete_runs and seen != set(self.runs):
            raise ValueError(f"missing/extra runs in {relative}")
        self.counts[relative] = dict(before=before, after=after)

    def metadata(self, trait="C4"):
        from sample_identity import species_id
        self.input(self.source / "metadata/samples.tsv")
        retained = [r for r in self.rows if r["species"] in self.keep]
        retained_taxa = {species_id(r) for r in retained}
        write_tsv(self.stage / "metadata/samples.tsv", self.fields, retained)
        encoding = legacy_trait_encoding(self.source)
        if encoding:
            self.copy(encoding, self.stage / "metadata" / encoding.name)
        write_tsv(self.stage / "excluded_samples.tsv", ["species", "run", "scientific_name", "taxid"],
                  [{k: r[k] for k in ["species", "run", "scientific_name", "taxid"]}
                   for r in self.rows if r["species"] in self.excluded])
        (self.stage / "metadata/species.txt").write_text("\n".join(sorted(self.keep)) + "\n")
        for filename in ["metadata_all.tsv", "metadata_high_busco.tsv"]:
            if (self.source / "metadata" / filename).is_file():
                # metadata_all also contains species removed by the original BUSCO
                # selection. The curated export contains only active sample rows.
                self.subset_table("metadata/" + filename, ["species", "run"],
                                  lambda row: row["run"] in self.keep_runs and self.run_row(row))
        if self.inventory["sections"]["traits"]["status"] == "ready":
            reader = table(self.input(self.inventory["sections"]["traits"]["path"]), ["species"])
            fields = next(reader)
            seen, rows = set(), []
            for row in reader:
                name = safe_name(row["species"].strip().replace(" ", "_"))
                if name in seen:
                    raise ValueError("duplicate normalized species in phenotype table: " + name)
                seen.add(name)
                if name in retained_taxa:
                    rows.append({**row, "species": name})
            write_tsv(self.stage / "metadata/species_trait.tsv", fields, rows)
        selected = self.stage / "metadata/metadata_high_busco.tsv"
        if selected.is_file() and "family" in next(table(selected)):
            from phenoradar_metadata import prepare
            traits = self.inventory["sections"]["traits"]
            prepare(self.stage / "metadata/samples.tsv", selected,
                    self.input(traits["path"]) if traits["status"] == "ready" else None,
                    self.stage / BASE_METADATA, trait=trait)
        self.counts["species"] = dict(before=len(self.species), after=len(self.keep))
        self.counts["runs"] = dict(before=len(self.rows), after=len(retained))

    def proteins(self):
        destination = self.stage / "proteins"
        destination.mkdir()
        for name in sorted(self.keep):
            path = existing_product(self.source / "proteins" / f"{self.by_species[name]['odb_species']}_protein.fa")
            (destination / path.name).symlink_to(self.input(path))
        self.counts["protein_files"] = dict(before=len(self.species), after=len(self.keep))

    def odb(self):
        path = self.input(self.source / ORTHOGROUP_MAPPING / 'snapshot.json')
        data = load_tables(path, verify_files=False)
        if set(data['tables']) != self.species:
            raise ValueError('ODB mapping species differ from the source manifest')
        for entry in data['tables'].values():
            self.input(relative_file(path.parent, entry['table'])['path'], entry['table']['sha256'])
        subset(path, self.keep, self.stage / ORTHOGROUP_MAPPING)
        for label, key in [('odb_gene_og_pairs','unique_gene_og_pairs'), ('odb_genes','protein_genes')]:
            self.counts[label] = {'before':sum(e['qc'][key] for e in data['tables'].values()),
                                  'after':sum(data['tables'][s]['qc'][key] for s in self.keep)}

    def tpm(self):
        from plot_gene_counts import FIELDS, plot_gene_counts
        for relative in BUNDLES["tpm"]:
            unique = relative.endswith("_wide.tsv") or relative.endswith("mapping_qc.tsv")
            required = ["species", "run"] if relative.endswith("mapping_qc.tsv") else ["species"]
            self.subset_table(relative, required, self.run_row, unique_runs=unique, complete_runs=True)
        qc = self.stage / ORTHOGROUP_EXPRESSION / "mapping_qc.tsv"
        rows = table(qc)
        if set(FIELDS).issubset(next(rows)):  # Older exports can lack the per-run gene counts.
            plot_gene_counts(rows, qc.with_name("gene_counts.svg"), reference=self.source / qc.relative_to(self.stage))

    def sequence_expression(self):
        from analysis_validation import validate_expression
        # Check all source rows, including excluded samples, before publishing.
        validate_expression(self.input(self.source / SEQUENCE_EXPRESSION), self.runs,
                            "sequence_id", "tpm", collect_features=False)
        self.subset_table(SEQUENCE_EXPRESSION, ["species", "sequence_id", "tpm"],
                          self.run_row, complete_runs=True)

    def verify_gene_owners(self, db, table_name, gene_column, orthogroups=None):
        if self.inventory['sections']['odb']['status'] != 'ready': return
        snapshot = self.input(self.source / ORTHOGROUP_MAPPING / 'snapshot.json')
        db.execute(f'CREATE INDEX owners_species ON {table_name}(species)')
        if {r[0] for r in db.execute(f'SELECT DISTINCT species FROM {table_name}')} - self.species:
            raise ValueError('gene/species ownership differs from ODB')
        for species in self.species:
            genes, _ = read_species(snapshot, species)
            if table_name == 'members':
                actual = set(db.execute('SELECT gene,og FROM members WHERE species=?', (species,)))
                expected = {(gene,og) for gene,ogs in genes.items() for og in ogs
                            if orthogroups is None or og in orthogroups}
                if actual != expected:
                    raise ValueError('alignment gene/OG membership differs from completed ODB mappings')
            else:
                for (gene,) in db.execute(f'SELECT {gene_column} FROM {table_name} WHERE species=?', (species,)):
                    if gene not in genes: raise ValueError('gene/species ownership differs from ODB: ' + gene)

    def alignments(self):
        destination = self.stage / ORTHOGROUP_ALIGNMENTS
        destination.mkdir(parents=True)
        report = json.loads(self.input(self.source / f"{ORTHOGROUP_ALIGNMENTS}/provenance.json").read_text())
        declared = [safe_name(r["orthogroup"]) for r in report["alignments"]]
        if len(set(declared)) != len(declared):
            raise ValueError("duplicate OG in completed alignment inventory")
        records, empty = [], []
        with sqlite3.connect(self.stage / ".alignment_members.sqlite", uri=True) as db:
            db.execute("CREATE TABLE members(og TEXT, gene TEXT, species TEXT, PRIMARY KEY(og,gene)) WITHOUT ROWID")
            for record in report["alignments"]:
                og = record["orthogroup"]
                path = self.input(self.source / ORTHOGROUP_ALIGNMENTS / f"{og}.faa", record["alignment"]["sha256"])
                seen, width, after, batch = set(), None, 0, []
                output = destination / path.name
                with atomic_writer(output) as fasta:
                    for header, sequence in fasta_records(path):
                        gene = header.split()[0]
                        species = species_from_gene_id(gene)
                        if species not in self.species:
                            raise ValueError(f"unknown species in alignment gene ID: {gene}: {species}")
                        if gene in seen:
                            raise ValueError(f"duplicate alignment gene: {og}: {gene}")
                        seen.add(gene)
                        if width is None:
                            width = len(sequence)
                        if len(sequence) != width:
                            raise ValueError(f"unequal alignment lengths: {og}")
                        batch.append((og, gene, species))
                        if len(batch) == 10000:
                            db.executemany("INSERT INTO members VALUES (?,?,?)", batch)
                            batch.clear()
                        if species in self.keep:
                            fasta.write(f">{header}\n{sequence}\n")
                            after += 1
                if not seen:
                    raise ValueError(f"empty source alignment: {og}")
                db.executemany("INSERT INTO members VALUES (?,?,?)", batch)
                if not after:
                    output.unlink()
                    empty.append(og)
                records.append(dict(orthogroup=og, before=len(seen), after=after, columns=width))
            selection = report.get('selection')
            if selection is not None:
                if selection['selected_orthogroups'] != len(declared):
                    raise ValueError('alignment selection differs from the completed inventory')
                from alignment_selection import minimum_samples
                if (selection['total_samples'] != len(self.species) or
                        selection['minimum_samples'] != minimum_samples(
                            selection['min_sample_fraction'], len(self.species))):
                    raise ValueError('alignment selection differs from the source samples')
                if any(count < selection['minimum_samples'] for _, count in db.execute(
                        'SELECT og,COUNT(DISTINCT species) FROM members GROUP BY og')):
                    raise ValueError('completed OG alignment is below the occupancy threshold')
            self.verify_gene_owners(db, "members", "gene", set(declared) if selection is not None else None)
            write_json(destination / "filter_qc.json", {"realigned": False, "columns_changed": False,
                       "source_selection": selection, "empty_orthogroups": empty, "alignments": records})
            self.counts["alignment_sequences"] = dict(before=sum(r["before"] for r in records), after=sum(r["after"] for r in records))
        (self.stage / ".alignment_members.sqlite").unlink()

    def kegg(self):
        destination = self.stage / "kegg"
        destination.mkdir()
        if (self.source / "kegg/orthogroups.tsv").is_file():
            # OG labels are shared annotation evidence. A donor may belong to a
            # removed sample; filtering expression does not reselect donors.
            from og_kegg import load_og_annotations
            load_og_annotations(self.source / "kegg")
            for relative in KEGG_OG_BUNDLE[:3]:
                self.copy(self.source / relative, self.stage / relative)
            for relative in KEGG_OG_BUNDLE[3:]:
                unique = relative.endswith("_wide.tsv") or relative.endswith("mapping_qc.tsv")
                required = ["species", "run"] if relative.endswith(("mapping_qc.tsv", "ko_support.tsv")) else ["species"]
                self.subset_table(relative, required, self.run_row,
                                  unique_runs=unique, complete_runs=unique)
            for relative in ["ko_modules.tsv", "ko_pathways.tsv", "reference_qc.json",
                             "representatives/representatives.tsv", "representatives/provenance.json"]:
                path = self.source / "kegg" / relative
                if path.is_file():
                    self.copy(path, destination / relative)
            source_completion = self.source / "kegg/provenance.json"
            if source_completion.is_file():
                self.copy(source_completion, destination / "source_provenance.json")
            write_json(destination / "filter_qc.json", {
                "annotation_scope": "orthogroup", "representatives_reselected": False,
                "annotation_source": str(self.source / "kegg"),
                "retained_species": sorted(self.keep),
            })
            return
        with sqlite3.connect(self.stage / ".ko_genes.sqlite", uri=True) as db:
            db.execute("CREATE TABLE genes(gene TEXT PRIMARY KEY,species TEXT)")
            def gene_row(row):
                if row["species"] not in self.species:
                    raise ValueError("unknown species in KO genes")
                db.execute("INSERT INTO genes VALUES (?,?)", (row["gene_id"], row["species"]))
                return row["species"] in self.keep
            self.subset_table("kegg/genes.tsv", ["species", "gene_id"], gene_row)
            self.verify_gene_owners(db, "genes", "gene")
            @lru_cache(maxsize=10000)
            def owner(gene):
                value = db.execute("SELECT species FROM genes WHERE gene=?", (gene,)).fetchone()
                return value[0] if value else None
            def hit_row(row):
                if owner(row["gene_id"]) != row["species"]:
                    raise ValueError("KO gene/species differs from its membership table")
                return row["species"] in self.keep
            self.subset_table("kegg/gene_kos.tsv", ["species", "gene_id", "ko"], hit_row)
            for relative in BUNDLES["kegg"][2:]:
                unique = relative.endswith("_wide.tsv") or relative.endswith("mapping_qc.tsv")
                required = ["species", "run"] if relative.endswith(("mapping_qc.tsv", "ko_support.tsv")) else ["species"]
                self.subset_table(relative, required, self.run_row, unique_runs=unique, complete_runs=unique)
            # These maps describe KO features, not species. Preserve source feature
            # axes, including zeros and missing values, across the table subset.
            for name in ["ko_modules.tsv", "ko_pathways.tsv", "reference_qc.json"]:
                path = self.source / "kegg" / name
                if path.is_file():
                    self.copy(path, destination / name)
        (self.stage / ".ko_genes.sqlite").unlink()


def export_contrast(job, branch, trait, seed, trait_state_labels=None):
    from contrast_pairs import from_tree
    from plot_contrast_tree import plot
    samples = job.input(job.source / CONTRAST_BRANCHES[branch])
    if {r["species"] for r in list(table(samples))[1:]} - job.species:
        raise ValueError("contrast species manifest contains species outside the source dataset")
    out = job.stage / branch / "contrast"
    encoding = legacy_trait_encoding(job.source)
    labels = read_legacy_trait_labels(job.input(encoding), trait) if encoding else None
    report = from_tree(job.input(job.source / branch / "species_tree.nwk"),
                       job.input(job.source / branch / "species_tree.json"), samples,
                       job.input(job.source / "metadata/metadata_high_busco.tsv"),
                       job.input(job.inventory["sections"]["traits"]["path"]),
                       out, trait=trait, seed=seed, exclude_species=sorted(job.excluded),
                       trait_labels=labels)
    clade_tree = out / f"{TRAIT_CLADE_TREE}.nwk"
    dated = job.source / branch / "dating/species_tree.dated.nwk"
    dated_tree = job.input(dated) if dated.is_file() else None
    tips = dated.with_suffix(".tips.tsv")
    plot(clade_tree, out / "species_metadata.tsv", out / "summary.json", out, samples=samples,
         trait_state_labels=trait_state_labels,
         dated_tree=dated_tree, taxonomy_tips=job.input(tips) if tips.is_file() else None)
    job.counts[f"{branch}_contrast"] = {k: report[k] for k in
                                       ["source_species", "retained_species", "observed_species", "contrast_pairs"]}


def export(source, exclusions, outdir=None, traits=None, contrast_trait="C4", seed=RANDOM_SEED,
           defer_derived=False, trait_state_labels=None):
    exclusions = validate_exclusions(exclusions)
    source = Path(source).resolve()
    requested_out = Path(outdir) if outdir else source / "filtered"
    if requested_out.is_symlink():
        raise ValueError("filtered output directory must not be a symlink")
    out = requested_out.resolve()
    inventory = discover(source, traits, defer_derived=defer_derived)
    if out == source or any(out == Path(p) or out in Path(p).parents for p in inventory["files"]):
        raise ValueError("filtered output directory overlaps original inputs")
    if out.exists() and any(out.iterdir()):
        marker = out / "manifest.json"
        if not marker.is_file() or json.loads(marker.read_text()).get("report_type") != "species_filter":
            raise ValueError("refusing to replace a directory not owned by species_filter")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".species-filter-", dir=out.parent) as tmp:
        stage = Path(tmp) / "export"
        stage.mkdir()
        job = Export(source, stage, exclusions, inventory)
        print(f"Species filter: {len(job.species)} -> {len(job.keep)} species", flush=True)
        job.metadata(contrast_trait)
        for name, section in inventory["sections"].items():
            if name == "traits":
                continue
            print(f"{name}: {section['status']}", flush=True)
            if section["status"] == "ready":
                if name.endswith("_contrast"):
                    export_contrast(job, name.removesuffix("_contrast"), contrast_trait, seed, trait_state_labels)
                elif name == "phylogeny":
                    from filter_species_phylogeny import export_phylogeny
                    export_phylogeny(job)
                else:
                    getattr(job, name)()
        # Assemble after pairs are recomputed, never inherit original pair IDs.
        base = stage / BASE_METADATA
        if base.is_file():
            from consumer_metadata import create
            pairs = {branch: stage / folder / "contrast/species_metadata.tsv"
                     for branch, folder in PHYLOGENY_BRANCHES.items()
                     if (stage / folder / "contrast/species_metadata.tsv").is_file()}
            create(base, stage / "metadata/metadata_high_busco.tsv",
                   stage / CONSUMER_METADATA, pairs, contrast_trait)
        # Record all known snapshot metadata, including the sources used to
        # decide that an optional branch is incomplete. Never edit those files.
        for path in inventory["files"]:
            job.input(path)
        for path, expected in job.stats.items():
            stat = Path(path).stat()
            if (stat.st_size, stat.st_mtime_ns) != expected:
                raise ValueError("source changed during export: " + path)
        outputs = []
        for path in sorted(stage.rglob("*")):
            if path.is_file():
                if path.is_symlink():
                    record = dict(job.records[str(path.resolve())], storage="symlink", target=str(path.resolve()))
                else:
                    record = dict(file_record(path), storage="file")
                outputs.append({**record, "path": str(path.relative_to(stage))})
        summary = {"report_type": "species_filter", "schema_version": 2, "created_at": now(),
                   "source": str(source), "exclude_species": exclusions, "retained_species": sorted(job.keep),
                   "retained_runs": sorted(job.keep_runs), "counts": job.counts, "sections": inventory["sections"],
                   "inputs": list(job.records.values()), "outputs": outputs, "not_exported": job.ignored,
                   "contrast": {"trait": contrast_trait, "seed": seed},
                   "code": [file_record(Path(__file__).with_name(name)) for name in EXPORT_CODE],
                   "policies": {"sequence_inference_recomputed": False,
                                "contrast_pairs": "recomputed from completed molecular trees after exclusions; NCBI representative analysis untouched",
                                "expression_values": "original strings preserved",
                                "feature_columns": "source OG/KO axes retained, including all-zero and unavailable columns",
                                "alignment_columns": "unchanged, including columns left all-gap",
                                "protein_files": "symlinks to retained species files; keep original results available",
                                "phylogenies": "pruned derivatives only; no inference/support/calibration refitting"}}
        if trait_state_labels is not None:
            summary["contrast"]["trait_state_labels"] = trait_state_labels
        write_json(stage / "manifest.json", summary)
        # Restore the previous complete export if publication itself fails.
        backup = Path(tmp) / "previous"
        if out.exists():
            out.rename(backup)
        try:
            stage.rename(out)
        except BaseException:
            if backup.exists():
                backup.rename(out)
            raise
    print(json.dumps({"output": str(out), "species": len(job.keep), "runs": len(job.keep_runs)}), flush=True)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True)
    parser.add_argument("--outdir")
    parser.add_argument("--traits")
    parser.add_argument("--contrast-trait", default="C4")
    parser.add_argument("--trait-state-labels", type=json.loads, help="JSON mapping from 0 and 1 to figure labels")
    parser.add_argument("--seed", type=int, default=RANDOM_SEED)
    parser.add_argument("--defer-derived", action="store_true", help="Recompute OG alignments and functional annotations on the final cohort")
    parser.add_argument("--exclude-species", default="[]", help="JSON list of exact species IDs")
    args = vars(parser.parse_args())
    args["exclusions"] = json.loads(args.pop("exclude_species"))
    export(**args)


if __name__ == "__main__":
    main()
