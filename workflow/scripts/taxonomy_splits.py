"""Match NCBI groups to unrooted edge splits, independently for each rank."""
from collections import defaultdict

MIN_MATCH = 3


def indices(bits):
    while bits:
        bit = bits & -bits
        yield bit.bit_length() - 1
        bits ^= bit


def edge_sides(tree, bits):
    """Project onto annotated tips. Deduplicate coincident edges and root halves."""
    full = sum(bits.values())
    below, sides = {}, set()
    for node in tree.traverse("postorder"):
        m = bits.get(node.name, 0) if node.is_leaf else sum(below.pop(c) for c in node.children)
        below[node] = m
        if m and m != full:
            sides.update((m, full ^ m))
    return sides


def nearest(target, sides):
    """Return the distance and all tied optima, including pendant edges."""
    if target in sides:
        return 0, [target]
    best, optima = None, []
    for side in sides:
        d = (target ^ side).bit_count()
        if best is None or d < best:
            best, optima = d, [side]
        elif d == best:
            optima.append(side)
    return best, optima


def assess(tree, rank, labels, species_ids):
    """labels maps annotated tips to (taxid, name). Distances count tips.
    Replicates cannot satisfy a distinct-species minimum on their own.
    """
    names = sorted(labels)
    bits = {name: 1 << i for i, name in enumerate(names)}
    by_taxon, by_species = defaultdict(int), defaultdict(int)
    for name, bit in bits.items():
        by_taxon[labels[name]] |= bit
        by_species[species_ids[name]] |= bit
    repeats = [v for v in by_species.values() if v.bit_count() > 1]

    def n_species(m):
        return m.bit_count() - sum((v & m).bit_count() - 1 for v in repeats if v & m)

    def members(m):
        return [names[i] for i in indices(m)]

    sides = edge_sides(tree, bits)
    groups, conflicts, reports = [], [], []
    # Descending size gives maximal pure sides, local to the registered
    # taxon. A pure side may be a subset of a non-monophyletic taxon.
    pure = {}
    covered = 0
    if len(by_taxon) > 1:
        for side in sorted(sides, key=int.bit_count, reverse=True):
            if side.bit_count() < 2 or side & covered:
                continue
            first = (side & -side).bit_length() - 1
            if side & ~by_taxon[labels[names[first]]] or n_species(side) < 2:
                continue
            covered |= side
            for i in indices(side):
                pure[i] = side
    protected = defaultdict(set)
    for (taxid, label), target in sorted(by_taxon.items()):
        base = dict(rank=rank, focal_taxid=taxid, focal_taxon=label)
        count = n_species(target)
        if len(by_taxon) == 1:
            reports.append(dict(**base, tips=len(names), species_count=count, status="no_comparison"))
            continue
        distance, optimal = nearest(target, sides)
        matches = [s & target for s in optimal]
        low = min(map(n_species, matches))
        shared = target ^ optimal[0]
        for side in optimal[1:]:
            shared &= target ^ side
        min_tips = min(map(int.bit_count, matches))
        status = ("insufficient_species" if low < MIN_MATCH else "exact" if not distance
                  else "ambiguous" if not shared else "discordant")
        eligible = shared if low >= MIN_MATCH else 0
        reports.append(dict(**base, tips=target.bit_count(), species_count=count, status=status,
                            distance=distance, tied_splits=len(optimal), min_matching_species=low,
                            min_matching_tips=min_tips, min_jaccard=min_tips / (min_tips + distance),
                            common_mismatches=shared.bit_count(), protected=(eligible & covered).bit_count(),
                            candidates=(eligible & ~covered).bit_count()))
        for i in indices(eligible):
            name = names[i]
            if i in pure:
                protected[pure[i]].add((name, taxid))
            else:
                conflicts.append(dict(**base, species=name, registered_taxid=labels[name][0],
                                      registered_taxon=labels[name][1],
                                      role="outlier" if bits[name] & target else "intruder",
                                      distance=distance, min_matching_species=low, tied_splits=len(optimal)))
    for side, events in sorted(protected.items()):
        group = members(side)
        taxid, label = labels[group[0]]
        groups.append(dict(rank=rank, registered_taxid=taxid, registered_taxon=label,
                           species_count=n_species(side), members=";".join(group),
                           protected_tips=";".join(sorted({name for name, _ in events})),
                           focal_taxids=";".join(map(str, sorted({tid for _, tid in events})))))
    return reports, conflicts, groups
