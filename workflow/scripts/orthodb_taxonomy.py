"""Select a species panel from full OrthoDB groups for a BUSCO marker catalogue."""
from collections import Counter, defaultdict
from contextlib import closing
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from angiosperms353_reference import RANKS, fasta
from busco_phylogeny import COORDINATES, busco_table
from common import write_json, write_tsv
from dataset_assets import SAFE, digest, locked, record, verify
from orthodb_markers import MARKER, api_url, marker_files
from taxonomy_check import Taxonomy

PROTEIN_ALPHABET = 'ACDEFGHIKLMNPQRSTVWY'
MIN_RESIDUES = 50


def lineage_directory(cache, lineage, supplied=None, *, offline=False):
    if not isinstance(lineage, str) or not SAFE.fullmatch(lineage):
        raise ValueError('the OrthoDB screen requires a BUSCO lineage dataset name')
    if supplied is not None:
        return Path(supplied).resolve()
    cache = Path(cache).resolve() / 'busco'
    target = cache / 'lineages' / lineage
    with locked(cache / (lineage + '.lock')):
        if not target.is_dir():
            if offline:
                raise ValueError(f'offline screen requires a cached BUSCO catalogue or --busco-dataset for {lineage}')
            with tempfile.TemporaryDirectory(prefix='.busco-', dir=cache) as temporary:
                subprocess.run(['busco', '--download_path', temporary, '--download', lineage],
                               cwd=temporary, check=True)
                downloaded = Path(temporary) / 'lineages' / lineage
                if not (downloaded / 'dataset.cfg').is_file():
                    raise ValueError(f'BUSCO did not download the requested dataset: {lineage}')
                target.parent.mkdir(parents=True, exist_ok=True)
                downloaded.rename(target)
    return target


def dataset_metadata(directory, lineage):
    metadata = dict(line.split('=', 1) for line in (directory / 'dataset.cfg').read_text().splitlines() if '=' in line)
    if metadata.get('name') != lineage or metadata.get('domain') != 'eukaryota':
        raise ValueError(f'expected a eukaryotic BUSCO dataset named {lineage}: {directory}')
    release = metadata.get('OrthoDB_version')
    if not release or not re.fullmatch(r'[0-9]+\.[0-9]+', release):
        raise ValueError(f'BUSCO dataset must identify the exact OrthoDB release (major.minor): {directory}')
    markers = sorted(line.split()[0] for line in (directory / 'scores_cutoff').read_text().splitlines() if line.strip())
    if (not markers or len(set(markers)) != len(markers) or any(not MARKER.fullmatch(marker) for marker in markers)
            or str(len(markers)) != metadata.get('number_of_BUSCOs')):
        raise ValueError(f'invalid BUSCO marker catalogue: {directory}')
    levels = {MARKER.fullmatch(marker)[1] for marker in markers}
    if len(levels) != 1:
        raise ValueError(f'expected one OrthoDB level in {directory}')
    clade = metadata.get('ncbi_taxid') or levels.pop()
    if not re.fullmatch('[1-9][0-9]*', clade):
        raise ValueError(f'invalid BUSCO clade taxid: {clade}')
    return release, int(clade), markers


def build_panel(files, stats, clade, taxonomy_path, output):
    # A cached group contains at most one protein per assembly. Select a single
    # assembly per species across the whole panel, retaining identical homologs.
    organisms = {}
    counts = Counter()
    for marker, entry in files.items():
        members = [header.split(':')[0] for header, _ in fasta(verify(entry))]
        organisms[marker] = members
        counts.update(members)
    taxonomy = Taxonomy(taxonomy_path)
    candidates = defaultdict(list)
    assignments = {}
    with closing(taxonomy.db):
        scope = str(taxonomy.canonical(clade))
        for organism, count in counts.items():
            taxid = int(organism.split('_')[0])
            node = taxonomy.node(taxid)
            if not node or scope not in node[3].split(','):
                continue
            lineage = taxonomy.lineage(taxid)
            if 'species' not in lineage:
                continue
            species, name = lineage['species']
            candidates[species].append((-count, taxid != species, organism))
            assignments[organism] = dict(species=species, name=name,
                                          ranks=[lineage.get(rank, (None,))[0] for rank in RANKS])
    selected = sorted(min(options)[2] for options in candidates.values())
    if not selected:
        raise ValueError(f'no OrthoDB single-copy proteins resolved in clade {clade} in the taxonomy snapshot')
    chosen = {name: assignments[name] for name in selected}
    write_json(output / 'taxonomy.json', chosen, compact=True)
    write_tsv(output / 'reference_species.tsv', ['organism', 'species_taxid', 'name', 'markers'],
              [dict(organism=org, species_taxid=row['species'], name=row['name'], markers=counts[org])
               for org, row in chosen.items()])
    rows = [dict(info, selected_species=sum(org in chosen for org in organisms[marker]))
            for marker, info in stats.items()]
    write_tsv(output / 'reference_markers.tsv',
              ['marker', 'members', 'single_copy', 'selected_species', 'source', 'sha256'], rows)
    return dict(loci=[r['marker'] for r in rows if r['selected_species']], species=len(selected))


def prepare(cache, lineage, taxonomy_path, supplied=None, *, flat_dir=None, offline=False, only_loci=None):
    directory = lineage_directory(cache, lineage, supplied, offline=offline)
    release, clade, markers = dataset_metadata(directory, lineage)
    if only_loci is not None and (not only_loci or set(only_loci) - set(markers)):
        raise ValueError('validation loci must be a nonempty subset of the OrthoDB marker catalogue')
    wanted = markers if only_loci is None else sorted(only_loci)
    sources = [record(directory / name) for name in ('dataset.cfg', 'scores_cutoff')]
    files, stats = marker_files(cache, release, clade, wanted, flat_dir=flat_dir, offline=offline)
    key = digest([2, record(taxonomy_path)['sha256'], [entry['sha256'] for entry in sources], stats])
    root = Path(cache).resolve() / 'orthodb' / 'panels' / lineage
    output = root / key
    with locked(root / (key + '.lock')):
        if not output.exists():
            with tempfile.TemporaryDirectory(prefix='.reference-', dir=root) as temp:
                staging = Path(temp) / 'reference'
                staging.mkdir()
                panel = build_panel(files, stats, clade, taxonomy_path, staging)
                write_json(staging / 'panel.json', panel)
                staging.rename(output)
    panel = json.loads((output / 'panel.json').read_text())
    manifests = [record(output / name) for name in ('panel.json', 'reference_species.tsv', 'reference_markers.tsv')]
    return dict(release=release, clade=clade, url=api_url(release), busco_dataset=str(directory), markers=markers,
                species=panel['species'], manifests=[*sources, *manifests],
                taxonomy_assignments=record(output / 'taxonomy.json'),
                loci={locus: files[locus] for locus in panel['loci']})


def reference_rows(path, locus, assignments):
    for header, sequence in fasta(path):
        organism = header.split(':', 1)[0]
        if organism not in assignments:
            continue
        entry = assignments[organism]
        yield entry['name'], 'OrthoDB', header, entry['ranks'], sequence, entry['species'], organism


def protein(sequence, table):
    from Bio.Seq import Seq

    sequence = re.sub(r'[^ACGTURYSWKMBDHVN]', 'N', sequence[:len(sequence) // 3 * 3])
    return str(Seq(sequence).translate(table=table)).rstrip('*').replace('*', 'X')


def recover(sample, reference, lineage, table, work, log_dir, threads, only_loci):
    cds = verify(sample['cds'])
    markers = set(reference['markers'])
    complete = None
    if sample.get('busco') and sample.get('busco_lineage') == lineage:
        hits, observed = busco_table(verify(sample['busco']), lineage)
        if markers == observed:
            complete = hits
    if complete is None:
        if not shutil.which('busco'):
            raise ValueError(f"{sample['run']}: install BUSCO or supply matching MinTx markers for {lineage}")
        proteins = work / f"{sample['run']}.faa"
        with proteins.open('w') as handle:
            for header, sequence in fasta(cds):
                translated = protein(sequence, table)
                if translated:
                    handle.write(f'>{header.split()[0]}\n{translated}\n')
        if not proteins.stat().st_size:
            return {}
        dataset = Path(reference['busco_dataset'])
        with (log_dir / 'busco.log').open('ab') as log:
            subprocess.run(['busco', '--offline', '--opt-out-run-stats', '-m', 'proteins',
                            '-l', str(dataset), '-i', str(proteins),
                            '-o', sample['run'], '--out_path', str(work), '-c', str(threads)],
                           check=True, cwd=work, stdout=log, stderr=subprocess.STDOUT)
        full = work / sample['run'] / f'run_{lineage}' / 'full_table.tsv'
        complete, observed = busco_table(full, lineage)
        if observed != markers:
            raise ValueError(f'{sample["run"]}: BUSCO results differ from the reference marker catalogue')
    wanted = reference['loci'].keys() if only_loci is None else only_loci
    targets = {COORDINATES.sub('', hit[1]): locus for locus, hit in complete.items() if locus in wanted}
    recovered, seen = {}, set()
    for header, sequence in fasta(cds):
        gene = header.split()[0]
        if gene in targets:
            if gene in seen:
                raise ValueError(f'{sample["run"]}: duplicate CDS identifier {gene}')
            seen.add(gene)
            translated = protein(sequence, table)
            if len(translated) >= MIN_RESIDUES:
                recovered[targets[gene]] = translated
    if targets.keys() - seen:
        raise ValueError(f'{sample["run"]}: BUSCO table refers to CDS identifiers absent from the assembly')
    return recovered
