"""Compare sample taxonomy using single-locus sequence alignments."""
from collections import Counter, defaultdict
from contextlib import contextmanager
import csv
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from fractions import Fraction
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from angiosperms353_reference import (ASSESSMENT_RANKS, INTERMEDIATE_RANKS, LEGACY_RANKS, LOCUS, RANKS,
                                     accessions, fasta, reference_rows)
from common import atomic_writer, now, numerical_environment, read_tsv, text_open, write_json, write_tsv
from dataset_assets import record, verify
from phase_config import DEFAULT_REGISTERED_SUPPORT

MIN_BASES = 150
COVERAGE = '0.70'
EVALUE = '1e-10'
CIGAR = re.compile(r'([0-9]+)([MID=X])')
COMPLEMENT = str.maketrans('ACGT', 'TGCA')
SUMMARY_FIELDS = ['run', 'taxid', 'resolved_taxid', 'resolved_species_taxid', 'resolved_species_name',
                  'rank', 'registered', 'status', 'extracted_loci',
                  'comparable_loci', 'registered_votes', 'tied_loci', 'registered_name', 'alternative', 'alternative_name',
                  'alternative_votes', 'support', 'alternative_counts', 'alternative_loci',
                  'voted_loci', 'alternative_votes_total', 'registered_support', 'discordance_support']
LOCUS_FIELDS = ['run', 'rank', 'locus', 'vote', 'winner', 'registered_reference',
                'alternative_reference', 'shared_bases', 'registered_matches', 'alternative_matches',
                'alternative_winners', 'alternative_candidates']
SCREEN_KINDS = {'angiosperms353_qc', 'orthodb_qc'}
RANK_SUMMARY_FIELDS = [*SUMMARY_FIELDS, 'selected', 'registered_vote_fraction']
TAXONOMY_TABLE_FIELDS = ['Run accession', 'NCBI species name', 'NCBI TaxID', 'Assessment rank',
                         'Reported taxon', 'Recovered loci', 'Comparable loci', 'Tied loci',
                         'Reported taxon vote share (%)', 'Leading alternative taxon',
                         'Leading alternative vote share (%)', 'Assessment']
ASSESSMENT_LABELS = {'no_discordance': 'No discordance detected', 'discordant': 'Discordant',
                     'insufficient_comparison': 'Insufficient comparable loci',
                     'no_reference': 'No eligible reference'}


def locus_fields(protein):
    return ['shared_residues' if protein and name == 'shared_bases' else name for name in LOCUS_FIELDS]


def registered_threshold(min_loci, registered_support=None, support=None):
    if type(min_loci) is not int or min_loci < 1:
        raise ValueError('minimum loci must be positive')
    if registered_support is not None and support is not None:
        raise ValueError('specify either registered support or alternative support')
    try:
        if support is not None:
            alternative = Decimal(str(support))
            cutoff = Decimal(1) - alternative if alternative.is_finite() else alternative
        else:
            cutoff = Decimal(str(DEFAULT_REGISTERED_SUPPORT if registered_support is None else registered_support))
    except InvalidOperation as error:
        raise ValueError('support must be numeric') from error
    if not cutoff.is_finite() or not 0 <= cutoff <= 1:
        raise ValueError('registered support must be between zero and one')
    return cutoff


def load_panel(path):
    path = Path(path).resolve()
    rows = read_tsv(path)
    if (not rows or not {'run', 'taxid', 'cds'} <= rows[0].keys()
            or any(None in row or any(value is None for value in row.values()) or not row['cds'] for row in rows)):
        raise ValueError('sample TSV requires run, taxid and cds columns')
    return [dict(row, cds=record(path.parent / row['cds'])) for row in rows]


def build_panel(path, runs=None, *, include_busco=False):
    from dataset import item_products, load
    from sample_review import sample_guard

    path = Path(path).resolve()
    if path.name == 'build.json':
        path = path.parent
    build = load(path)
    items = {item['row']['run']: item for item in build['items']}
    requested = set(items if runs is None else runs)
    if not requested or requested - items.keys():
        raise ValueError(f'no samples selected or runs absent from build: {sorted(requested - items.keys())}')
    samples = []
    for run in sorted(requested):
        item = items[run]
        with sample_guard(path, build, item):
            products = item_products(build, item)
        reference = products.get('reference')
        if reference is None:
            raise ValueError(f'{run}: no completed CDS assembly; select runs with --runs')
        row = dict(item['row'], cds=reference['cds'])
        if include_busco:
            row.update(busco=(products.get('busco') or {}).get('full'),
                       busco_lineage=build['config']['busco']['lineage'])
        samples.append(row)
    return samples, record(path / 'build.json')


def database_panel(path, runs=None, *, include_busco=False):
    from build_products import load_complete
    from portable_build import completion_path

    manifest = record(completion_path(path))
    database = load_complete(manifest['path'], verify_files=False)
    products = {product['row']['run']: product for product in database['products'].values()}
    if len(products) != len(database['products']):
        raise ValueError('database contains duplicate run accessions')
    requested = set(products if runs is None else runs)
    if not requested or requested - products.keys():
        raise ValueError(f'no samples selected or runs absent from database: {sorted(requested - products.keys())}')
    verify(manifest)
    rows = []
    for run in sorted(requested):
        product = products[run]
        row = dict(product['row'], cds=product['cds'])
        if include_busco:
            row.update(busco=product.get('busco'), busco_lineage=database['lineage'])
        rows.append(row)
    return rows, manifest


def extract(samples, work, *, threads, ram, blat, log_dir):
    if '__' in str(work.resolve()):
        raise ValueError("Captus rejects '__' in assembly paths, including parent directories; "
                         "choose storage.temporary_directory without '__'")
    inputs = work / 'cds'
    inputs.mkdir()
    by_source, names = {}, []
    for row in samples:
        source = verify(row['cds'])
        if source not in by_source:
            name = by_source[source] = f'sample{len(by_source)}'
            suffix = '.fna.gz' if source.suffix == '.gz' else '.fna'
            (inputs / f'{name}{suffix}').symlink_to(source)
        names.append(by_source[source])
    output = work / 'captus'
    command = ['captus', 'extract', '-f', str(inputs), '-a', str(work / 'assemblies'),
               '-o', str(output), '-n', 'Angiosperms353', '--disable_stitching', '--ignore_depth',
               '--max_paralogs', '-1', '--max_loci_scipio_x2', '0', '--threads', str(threads), '--ram', str(ram), '--show_less']
    command.extend(['--blat_path', blat])
    with (log_dir / 'captus.log').open('wb') as log:
        try:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True,
                           env=numerical_environment(TMPDIR=str(work)))
        except subprocess.CalledProcessError as error:
            raise ValueError(f'Captus failed (exit {error.returncode}); see {log.name}') from error
    paths = [output / f'{name}__captus-ext/01_coding_NUC/NUC_coding_NT.fna' for name in names]
    # Captus 1.5.1 can exit zero after a failed BLAT/Scipio subprocess.
    for path in output.glob('*__captus-ext/01_coding_NUC/**/*.log'):
        check_extraction_log(path)
    missing = [path for path in set(paths) if not path.parent.is_dir()]
    if missing:
        raise ValueError(f'Captus did not process {len(missing)} assemblies; inspect {log_dir / "captus.log"}')
    return paths


def check_extraction_log(path):
    with path.open(errors='replace') as handle:
        for line in handle:
            if re.search(r'assertion failed|segmentation fault|dyld\[|cannot execute|can.t locate .*\.pm|out of memory|killed by signal', line, re.I):
                raise ValueError(f'Captus dependency failed in {path}: {line.strip()}')


def markers(path):
    if not path.is_file():
        return {}
    candidates = defaultdict(set)
    for header, sequence in fasta(path):
        parts = header.split()[0].split('__')
        if len(parts) not in {2, 3} or not LOCUS.fullmatch(parts[1]):
            raise ValueError(f'unexpected Captus locus header: {header}')
        candidates[parts[1]].add(sequence)
    return {locus: sequence for locus, copies in candidates.items() if len(copies) == 1
            for sequence in copies if len(sequence) >= MIN_BASES}


@dataclass(frozen=True)
class Hit:
    target: int
    score: int
    start: int
    end: int
    query: str
    reference: str

    def bases(self, alphabet='ACGT'):
        position = self.start - 1
        step = 1 if self.start <= self.end else -1
        bases = {}
        for query, reference in zip(self.query, self.reference, strict=True):
            if query != '-':
                if query in alphabet and reference in alphabet:
                    bases[position] = query == reference
                position += step
        if position != self.end - 1 + step:
            raise ValueError('MMseqs2 query alignment disagrees with query coordinates')
        return bases


def source_label(ref):
    return f'{ref[0]}|{ref[1]}|{ref[2]}'


def vote(run, rank, locus, length, registered, hits, refs, *, protein=False):
    original = hits.get(registered)
    row = dict(run=run, rank=rank, locus=locus, vote='no_registered_hit')
    if original is None:
        return row
    row['registered_reference'] = source_label(refs[original.target])
    other_hits = [(group, hit) for group, hit in hits.items() if group != registered]
    if not other_hits:
        return dict(row, vote='no_alternative_hit')
    best_score = max(hit.score for _, hit in other_hits)
    alternatives = [(group, hit) for group, hit in other_hits if hit.score == best_score]
    alternatives.sort()
    if protein:
        from orthodb_taxonomy import MIN_RESIDUES, PROTEIN_ALPHABET
        alphabet, minimum = PROTEIN_ALPHABET, MIN_RESIDUES
    else:
        alphabet, minimum = 'ACGT', MIN_BASES
    original_bases = original.bases(alphabet)
    alternative_bases = {group: hit.bases(alphabet) for group, hit in alternatives}
    shared = set(original_bases)
    for bases in alternative_bases.values():
        shared.intersection_update(bases)
    if len(shared) < max(minimum, (7 * length + 9) // 10):
        return dict(row, vote='insufficient_overlap')

    old = sum(original_bases[i] for i in shared)
    candidates = {group: dict(reference=source_label(refs[hit.target]),
                              matches=sum(alternative_bases[group][i] for i in shared))
                  for group, hit in alternatives}
    new = max(candidate['matches'] for candidate in candidates.values())
    best = [group for group, candidate in candidates.items() if candidate['matches'] == new]
    row.update(alternative_reference=candidates[best[0]]['reference'],
               registered_matches=old, alternative_matches=new,
               alternative_candidates=json.dumps(candidates, sort_keys=True))
    row['shared_residues' if protein else 'shared_bases'] = len(shared)
    if old > new:
        return dict(row, vote='registered', winner=registered)
    if protein and (old == new or len(best) > 1):
        return dict(row, vote='uninformative_tie', alternative_winners=best)
    if old < new:
        return dict(row, vote='alternative', winner=best[0] if len(best) == 1 else None,
                    alternative_winners=best)
    return dict(row, vote='tie', alternative_winners=best)


@contextmanager
def search_locus(locus, queries, reference_path, assignments, work, threads, ram, log_dir, *, protein=False):
    """Search the complete same-locus database without a fixed top-k cap."""
    with tempfile.TemporaryDirectory(prefix=f'{locus}-', dir=work) as temp:
        path = Path(temp)
        refs = locus_references(reference_path, locus, assignments, protein=protein)
        extension = 'faa' if protein else 'fna'
        query_path, target_path = (path / f'query.{extension}', path / f'target.{extension}')
        hits_path = path / 'hits.tsv'
        with target_path.open('w') as handle:
            for index, ref in enumerate(refs):
                handle.write(f'>{index}\n{ref[5]}\n')
        if not refs:
            hits_path.touch()
            yield refs, hits_path
            return
        with query_path.open('w') as handle:
            for i, sequence in queries.items():
                handle.write(f'>{i}\n{sequence}\n')
        with (log_dir / 'mmseqs.log').open('ab') as log:
            method = 'OrthoDB' if protein else 'Angiosperms353'
            log.write(f'\n{method} locus {locus}: {len(queries)} queries, {len(refs)} references\n'.encode())
            log.flush()
            search = ['--search-type', '1'] if protein else ['--search-type', '3', '-k', '10', '--strand', '2']
            subprocess.run(['mmseqs', 'easy-search', str(query_path), str(target_path),
                            str(hits_path), str(path / 'tmp'), *search, '--max-seqs', str(len(refs)),
                            '--format-output', 'query,target,raw,qstart,qend,tstart,tend,cigar',
                            '-e', EVALUE, '-c', COVERAGE, '--cov-mode', '2', '--threads', str(threads),
                            '--shuffle', '0', '--split-memory-limit', f'{ram}G', '-v', '2'],
                           stdout=log, stderr=subprocess.STDOUT, check=True, env=dict(os.environ, TMPDIR=str(path)))
        yield refs, hits_path


def locus_references(path, locus, assignments, *, protein=False):
    source = reference_rows
    if protein:
        from orthodb_taxonomy import reference_rows as source
    return [(species, repository, accession, ranks, accessions(accession), sequence, *taxids)
            for species, repository, accession, ranks, sequence, *taxids in source(path, locus, assignments)
            if any(ranks[RANKS.index(rank)] is not None for rank in ASSESSMENT_RANKS)]


def alignment_from_cigar(query, target, qstart, qend, tstart, tend, cigar, *, protein=False):
    """Decode the traceback against the original FASTA records."""
    qstep = 1 if qstart <= qend else -1
    tstep = 1 if tstart <= tend else -1
    if protein and (qstep < 0 or tstep < 0):
        raise ValueError('MMseqs2 protein alignment has reversed coordinates')
    query = query[min(qstart, qend) - 1:max(qstart, qend)]
    target = target[min(tstart, tend) - 1:max(tstart, tend)]
    if qstep < 0:
        query = query.translate(COMPLEMENT)[::-1]
    if tstep < 0:
        target = target.translate(COMPLEMENT)[::-1]
    operations = CIGAR.findall(cigar)
    if not operations or ''.join(count + op for count, op in operations) != cigar:
        raise ValueError(f'invalid MMseqs2 CIGAR: {cigar!r}')
    qpos = tpos = 0
    qaln, taln = [], []
    for count, op in operations:
        size = int(count)
        if op == 'D':
            qaln.append('-' * size)
        else:
            qaln.append(query[qpos:qpos + size])
            qpos += size
        if op == 'I':
            taln.append('-' * size)
        else:
            taln.append(target[tpos:tpos + size])
            tpos += size
    if (qpos != abs(qend - qstart) + 1 or tpos != abs(tend - tstart) + 1
            or qpos != len(query) or tpos != len(target)):
        raise ValueError('MMseqs2 CIGAR disagrees with alignment coordinates')
    return ''.join(qaln), ''.join(taln)


def reference_allowed(sample, reference, omit_same_species):
    species, _, accession, _, _source_runs, _, *taxids = reference
    if taxids:
        same_species = sample.get('species_taxid') == taxids[0]
        if taxids[1].upper() in sample['exclude_accessions']:
            return False
    else:
        same_species = species.replace('_', ' ').casefold() == sample.get('species_name')
    return not (accession.upper() in sample['exclude_accessions']
                or (omit_same_species and same_species))


def closest_reference_rank(lineage, refs, sample, omit_same_species):
    """Find the nearest named ancestor with an unmasked reference sequence."""
    wanted = set(lineage.values())
    if not wanted:
        return None
    closest = next(iter(lineage.values()))
    present = set()
    for reference in refs:
        if reference_allowed(sample, reference, omit_same_species):
            present.update(wanted.intersection(reference[3]))
            if closest in present:
                return next(iter(lineage))
    return next((rank for rank, taxid in lineage.items() if taxid in present), None)


def read_hits(path, queries, refs, samples, *, omit_same_species, ranks_by_query=None, protein=False):
    # Keep only the best alignment per taxon for each query. This bounds memory
    # independently of the number of specimens in well-sampled taxa.
    kept = defaultdict(lambda: {rank: {} for rank in RANKS})
    with text_open(path) as handle:
        for line in handle:
            if not line.strip():
                continue
            q, t, score, start, end, tstart, tend, cigar = line.rstrip('\r\n').split('\t')
            index, target_id = int(q), int(t)
            ref = refs[target_id]
            if index not in queries:
                raise ValueError(f'unexpected MMseqs2 query index: {index}')
            considered = RANKS if ranks_by_query is None else ranks_by_query[index]
            if not considered:
                continue
            if not reference_allowed(samples[index], ref, omit_same_species):
                continue
            score, start, end = int(score), int(start), int(end)
            hit = None
            for rank in considered:
                group = ref[3][RANKS.index(rank)]
                if group is None:
                    continue
                groups = kept[index][rank]
                previous = groups.get(group)
                if previous is None or (score, -target_id) > (previous.score, -previous.target):
                    if hit is None:
                        qaln, taln = alignment_from_cigar(queries[index], ref[5], start, end,
                                                           int(tstart), int(tend), cigar, protein=protein)
                        hit = Hit(target_id, score, start, end, qaln, taln)
                    groups[group] = hit
    return kept


def summarize(sample, rank, registered, rows, extracted, min_loci, support, *, exact_votes=False):
    alternatives = Counter()
    registered_votes = Fraction(0)
    alternative_loci = ties = voted = 0
    for row in rows:
        if row['vote'] == 'registered':
            registered_votes += 1
            voted += 1
        elif row['vote'] == 'uninformative_tie':
            ties += 1
        elif row['vote'] in {'alternative', 'tie'}:
            winners = row['alternative_winners']
            registered_tied = row['vote'] == 'tie'
            share = Fraction(1, len(winners) + registered_tied)
            for winner in winners:
                alternatives[winner] += share
            if registered_tied:
                registered_votes += share
                ties += 1
            alternative_loci += 1
            voted += 1
    best, votes = min(alternatives.items(), key=lambda item: (-item[1], item[0]), default=(None, Fraction(0)))
    status = decision_status(rank, registered_votes, voted, min_loci, support)
    # Decide using exact fractions before formatting report values.
    def number(weight):
        return int(weight) if weight.denominator == 1 else float(weight)

    alternative_votes_total = voted - registered_votes
    registered_support = Decimal(registered_votes.numerator) / registered_votes.denominator / voted if voted else None
    result = dict(run=sample['run'], taxid=sample['taxid'], rank=rank, registered=registered,
                status=status, extracted_loci=extracted, comparable_loci=voted,
                registered_votes=number(registered_votes), tied_loci=ties,
                alternative=best, alternative_votes=number(votes),
                support=str(Decimal(votes.numerator) / votes.denominator / voted) if voted else None,
                alternative_counts=json.dumps({group: number(weight) for group, weight in alternatives.items()},
                                              sort_keys=True),
                alternative_loci=alternative_loci, voted_loci=voted,
                alternative_votes_total=number(alternative_votes_total),
                registered_support=str(registered_support) if voted else None,
                discordance_support=str(1 - registered_support) if voted else None)
    if exact_votes:
        result['registered_vote_fraction'] = str(registered_votes)
    return result


def decision_status(rank, registered_votes, voted, min_loci, cutoff):
    if not rank:
        return 'no_reference'
    if voted < min_loci:
        return 'insufficient_comparison'
    if registered_votes < voted * Fraction(cutoff):
        return 'discordant'
    return 'no_discordance'


def exclusion_reason(row, method=None):
    rank = row['rank']
    method = method or row.get('method', 'angiosperms353')
    return f"{method}_{rank}_discordant_{row['registered']}_outside_registered_{rank}"


def plot_support(output, summaries, cutoff):
    from figure_colors import HISTOGRAM_BAR_COLOR, HISTOGRAM_THRESHOLD_COLOR
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator, StrMethodFormatter

    by_rank = defaultdict(list)
    for row in summaries:
        by_rank[row['rank'] or 'Unassigned'].append(row)
    rank_order = {rank: index for index, rank in enumerate(
        (*reversed(INTERMEDIATE_RANKS), *RANKS[len(INTERMEDIATE_RANKS):]))}
    ordered = sorted(by_rank.items(), key=lambda item: (rank_order.get(item[0], len(rank_order)), item[0]))
    columns = min(2, len(ordered))
    panel_rows = (len(ordered) + columns - 1) // columns
    percent = cutoff * 100
    threshold_style = dict(color=HISTOGRAM_THRESHOLD_COLOR, dashes=(2.4, 1.8), linewidth=0.75)
    style = {
        'svg.fonttype': 'none',
        'pdf.fonttype': 42,
        'font.family': 'sans-serif',
        'font.sans-serif': ['Nimbus Sans', 'Helvetica', 'Arial', 'Liberation Sans', 'DejaVu Sans'],
        'font.size': 8,
        'text.color': 'black',
        'axes.linewidth': 0.55,
        'axes.spines.top': False,
        'axes.spines.right': False,
        'axes.grid': False,
    }
    svg = output / 'registered_support_by_rank.svg'
    pdf = svg.with_suffix('.pdf')
    with plt.rc_context(style):
        fig, axes = plt.subplots(panel_rows, columns, figsize=(90 * columns / 25.4, 40 * panel_rows / 25.4),
                                 sharex=True, layout='constrained', squeeze=False)
        for ax in axes.flat[len(ordered):]:
            fig.delaxes(ax)
        for index, (rank, rows) in enumerate(ordered):
            ax = axes.flat[index]
            assessed = [row for row in rows if row['status'] in {'no_discordance', 'discordant'}]
            discordant = sum(row['status'] == 'discordant' for row in assessed)
            unassessed = len(rows) - len(assessed)
            caption = f'{len(assessed):,} assessed, {discordant:,} discordant'
            if unassessed:
                caption += f', {unassessed:,} unassessed'
            ax.hist([float(row['registered_support']) * 100 for row in assessed],
                    bins=range(0, 101, 5), color=HISTOGRAM_BAR_COLOR, rwidth=0.94)
            ax.axvline(float(percent), **threshold_style)
            ax.set(xlim=(0, 100), xticks=range(0, 101, 20))
            ax.set_title(rank.capitalize(), loc='left', fontsize=9, fontweight='bold', pad=15)
            ax.annotate(caption, (0, 1), xycoords='axes fraction', xytext=(0, 3.5),
                        textcoords='offset points', va='bottom', fontsize=8)
            ax.yaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
            ax.yaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
            ax.tick_params(length=2.5, width=0.55, labelsize=8, labelbottom=index >= len(ordered) - columns)
        fig.supxlabel('Votes supporting the reported taxon (%)', fontsize=9)
        fig.supylabel('No. of runs', fontsize=9)
        guide = Line2D([], [], label=f'{percent.normalize():f}% threshold', **threshold_style)
        fig.legend(handles=[guide], loc='outside upper right', frameon=False)
        try:
            with atomic_writer(svg, 'wb') as handle:
                fig.savefig(handle, format='svg')
            # Use TrueType fonts for PDF embedding because Nimbus Sans can be OpenType CFF.
            with plt.rc_context({'font.sans-serif': ['Liberation Sans', 'DejaVu Sans']}):
                with atomic_writer(pdf, 'wb') as handle:
                    fig.savefig(handle, format='pdf')
        finally:
            plt.close(fig)
    return svg, pdf


def taxonomy_table_rows(summaries):
    def available(value):
        return 'NA' if value is None or value == '' else value

    def percentage(value):
        return 'NA' if value is None or value == '' else f'{Decimal(str(value)) * 100:.2f}'

    def taxon(row, field):
        return row.get(field + '_name') or (f'TaxID {row[field]}' if row.get(field) else 'NA')

    for row in summaries:
        yield {'Run accession': row['run'],
               'NCBI species name': available(row.get('resolved_species_name')),
               'NCBI TaxID': available(row.get('resolved_taxid') or row.get('taxid')),
               'Assessment rank': available(row.get('rank')),
               'Reported taxon': taxon(row, 'registered'),
               'Recovered loci': available(row.get('extracted_loci')),
               'Comparable loci': available(row.get('comparable_loci')),
               'Tied loci': available(row.get('tied_loci')),
               'Reported taxon vote share (%)': percentage(row.get('registered_support')),
               'Leading alternative taxon': taxon(row, 'alternative'),
               'Leading alternative vote share (%)': percentage(row.get('support') if row.get('alternative') else None),
               'Assessment': ASSESSMENT_LABELS.get(row['status'], row['status'])}


def write_taxonomy_table_notes(path, cutoff, min_loci, method):
    ties = ('Tied loci split one vote equally among the highest-identity taxa and count as comparable loci.'
            if method == 'angiosperms353' else
            'Tied loci cast no vote and do not count as comparable loci.')
    with atomic_writer(path) as handle:
        handle.write(
            'Taxonomic consistency screening: table definitions\n\n'
            'One row per screened run at its assessment rank, including inconclusive and unassessed results.\n'
            'NCBI species name and NCBI TaxID use the taxonomy database used for screening.\n'
            'New screens evaluate ranks from genus through order and stop at the first rank with enough comparable loci; '
            'the protein method considers genus, family, and order.\n'
            'Inconclusive new screens report the last available rank within that range, usually order. '
            'Reports of older screens preserve their original assessment rank.\n'
            'Reported taxon is the sample\'s NCBI taxon at the row\'s rank.\n'
            'Recovered loci are those retained after marker recovery and sequence filtering.\n'
            'Comparable loci are those contributing votes at the row\'s rank.\n'
            'Tied loci counts loci tied for highest identity involving the reported taxon; '
            'the protein method also counts unresolved ties between alternative taxa.\n'
            f'{ties}\n'
            'Vote shares are percentages of votes across comparable loci, not sequence identity or posterior probabilities.\n'
            'The leading alternative is the alternative taxon with the largest vote share at the row\'s rank.\n'
            'Its share is not the combined share of all alternative taxa.\n'
            f'A classification requires at least {min_loci} comparable loci. '
            f'Discordance requires a reported-taxon vote share strictly below {Decimal(str(cutoff)) * 100:g}%.\n'
            'Runs with insufficient comparable loci retain their observed vote shares, '
            'but are not classified as discordant or free of detected discordance.\n'
            'No discordance detected refers only to the row\'s rank and does not establish species identity.\n'
            'Discordant identifies an exclusion candidate only at the selected rank; it is not an applied exclusion.\n'
            'No eligible reference means no eligible registered-taxon reference was found at any examined rank.\n'
            'Zero comparable loci may also reflect the absence of alternative-taxon references; '
            'this is insufficient comparison, not evidence for the reported taxon.\n'
            'NA means unavailable or not applicable; zero is retained for measured zero values.\n'
            'Percentages are rounded to two decimal places; decisions use unrounded values.\n')


def write_report(output, summaries, cutoff, method='angiosperms353', *, min_loci=50):
    plots = plot_support(output, summaries, cutoff)
    write_tsv(output / 'summary.tsv', SUMMARY_FIELDS, summaries)
    table_name = 'taxonomy_summary'
    write_tsv(output / f'{table_name}.tsv', TAXONOMY_TABLE_FIELDS, taxonomy_table_rows(summaries))
    write_taxonomy_table_notes(output / 'taxonomy_table_notes.txt', cutoff, min_loci, method)
    tables = {table_name: record(output / f'{table_name}.tsv'),
              'table_notes': record(output / 'taxonomy_table_notes.txt')}
    write_tsv(output / 'exclusion_candidates.tsv', ['accession', 'taxid', 'reason'],
              [dict(accession=row['run'], taxid=row['taxid'], reason=exclusion_reason(row, method))
               for row in summaries if row['status'] == 'discordant'])
    return dict(summary=record(output / 'summary.tsv'), **tables,
                plots={plot.name: record(plot) for plot in plots},
                exclusion_candidates=record(output / 'exclusion_candidates.tsv'))


def report(screen_path, output, *, registered_support, selection_config=None):
    """Reapply a threshold to frozen votes without running sequence searches."""
    source = record(screen_path)
    data = json.loads(verify(source).read_text())
    if data.get('kind') not in SCREEN_KINDS or data.get('schema_version') != 3:
        raise ValueError('replotting requires a version 3 taxonomy screen')
    min_loci = data['settings']['min_loci']
    cutoff = registered_threshold(min_loci, registered_support)
    summaries = read_tsv(verify(data['summary']))
    if not summaries:
        raise ValueError('taxonomy screen contains no sample summaries')
    votes = Counter()
    with verify(data['loci']).open() as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            if row['vote'] == 'registered':
                votes[row['run']] += 1
            elif row['vote'] == 'tie':
                votes[row['run']] += Fraction(1, 1 + len(json.loads(row['alternative_winners'])))
    for row in summaries:
        if row['status'] != 'no_reference':
            row['status'] = decision_status(row['rank'], votes[row['run']], int(row['comparable_loci']), min_loci, cutoff)
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    files = write_report(output, summaries, cutoff, data['kind'].removesuffix('_qc'), min_loci=min_loci)
    verify(source)
    if selection_config:
        verify(selection_config)
    previous = {key: value for key, value in data.items()
                if key not in {'supplementary_table', 'supplementary_notes', 'rank_summary', 'taxonomy_by_rank'}}
    updated = dict(previous, **files, created_at=now(), source_screen=source, selection_config=selection_config,
                   settings=dict(data['settings'], max_registered_support=str(cutoff)))
    write_json(output / 'screen.json', updated)
    return dict(output=str(output), samples=len(summaries), statuses=dict(Counter(row['status'] for row in summaries)))


def score_batch(batch, ancestry, by_locus, paths, assignments, work, log_dir, threads, ram,
                omit_same_species, min_loci, support, evidence, *, protein=False, exact_votes=False):
    """Search each locus once, then assess one rank at a time through order.

    Only unresolved samples advance. Compressed search hits live in task scratch
    until rank assessment finishes; reference sequences are read one locus at a
    time, so retaining hits does not retain all locus databases in memory.
    """
    ancestry = [{rank: taxid for rank, taxid in lineage.items() if rank in ASSESSMENT_RANKS}
                for lineage in ancestry]
    ranks = [tuple(lineage) or (None,) for lineage in ancestry]
    extracted = Counter(index for queries in by_locus.values() for index in queries)
    has_reference = set()
    active = set(range(len(batch)))
    summaries = {}
    options = {'protein': True} if protein else {}
    with tempfile.TemporaryDirectory(prefix='rank-hits-', dir=work) as directory:
        cached = {locus: Path(directory) / f'{locus}.tsv.gz' for locus in paths}
        for step in range(max(map(len, ranks), default=0)):
            rows = defaultdict(list)
            for locus, path in paths.items():
                queries = by_locus[locus]
                pending = active.intersection(queries)
                if not pending:
                    continue
                current = {index: (ranks[index][step],) if index in pending and ranks[index][step] else ()
                           for index in queries}
                if step == 0:
                    with search_locus(locus, queries, path, assignments, work, threads, ram,
                                      log_dir, **options) as (refs, hits_path):
                        for index in pending - has_reference:
                            if closest_reference_rank(ancestry[index], refs, batch[index], omit_same_species):
                                has_reference.add(index)
                        hits = read_hits(hits_path, queries, refs, batch, omit_same_species=omit_same_species,
                                         ranks_by_query=current, **options)
                        if any(len(ranks[index]) > 1 for index in pending):
                            with text_open(hits_path) as source, atomic_writer(cached[locus]) as destination:
                                shutil.copyfileobj(source, destination)
                else:
                    refs = locus_references(path, locus, assignments, **options)
                    hits = read_hits(cached[locus], queries, refs, batch, omit_same_species=omit_same_species,
                                     ranks_by_query=current, **options)
                for index in sorted(pending):
                    rank = ranks[index][step]
                    rows[index].append(vote(batch[index]['run'], rank, locus, len(queries[index]),
                                            ancestry[index].get(rank), hits.get(index, {}).get(rank, {}),
                                            refs, **options))
            for index in sorted(active):
                rank = ranks[index][step]
                summary = summarize(batch[index], rank, ancestry[index].get(rank), rows[index],
                                    extracted[index], min_loci, support, exact_votes=exact_votes)
                if summary['comparable_loci'] >= min_loci or step == len(ranks[index]) - 1:
                    if not rank or (extracted[index] and index not in has_reference):
                        summary['status'] = 'no_reference'
                    evidence.writerows(rows[index])
                    summaries[index] = summary
            active.difference_update(summaries)
            if not active:
                break
    return [summaries[index] for index in range(len(batch))]


def screen(samples, **kwargs):
    from taxonomy_screen_jobs import screen as run_screen
    return run_screen(samples, **kwargs)


def load_screen(path, build_path):
    path = Path(path).resolve()
    data = json.loads(path.read_text())
    version = data.get('schema_version')
    if (data.get('kind') not in SCREEN_KINDS or version not in (1, 2, 3) or not data.get('build_manifest')
            or (data['kind'] == 'orthodb_qc' and version != 3)):
        raise ValueError('review requires a completed taxonomy screen of a frozen build')
    if Path(verify(data['build_manifest'])).resolve() != (Path(build_path) / 'build.json').resolve():
        raise ValueError('taxonomy screen belongs to a different build')
    if data['settings']['restricted_loci'] or data['settings']['omit_same_species']:
        raise ValueError('validation-only taxonomy screens cannot be used for sample review')
    expected_ranks = {1: set(LEGACY_RANKS), 2: set(INTERMEDIATE_RANKS), 3: {'', *RANKS}}[version]
    summaries = defaultdict(dict)
    for row in read_tsv(verify(data['summary'])):
        if row['rank'] not in expected_ranks or row['rank'] in summaries[row['run']]:
            raise ValueError('duplicate or invalid rank in taxonomy screen')
        if data['kind'] == 'orthodb_qc':
            row['method'] = 'orthodb'
        summaries[row['run']][row['rank']] = row
    if set(summaries) != set(data['samples']) or any(
            (len(ranks) != 1 if version == 3 else set(ranks) != expected_ranks) for ranks in summaries.values()):
        raise ValueError('incomplete taxonomy screen summary')
    return record(path), data['samples'], summaries
