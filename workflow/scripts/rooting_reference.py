"""Match rooted guides to selected species and project their splits onto ASTRAL."""
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path

from common import now, write_json
from nwkit_runtime import nwkit_backend
from sample_identity import species_id


def species_queries(rows):
    """One scientific name per species, with all of its selected sample IDs."""
    samples, owners, taxids = defaultdict(set), defaultdict(set), defaultdict(set)
    for name, row in rows.items():
        species = species_id(row)
        query = (row.get("scientific_name") or species).replace("_", " ")
        samples[species].add(name)
        owners[query].add(species)
        taxids[species].add(str(row["taxid"]))
    queries = {}
    for query, taxa in sorted(owners.items()):
        if len(taxa) == 1:
            taxon, = taxa
            if len(taxids[taxon]) == 1:
                queries[query] = (taxon, next(iter(taxids[taxon])))
    return queries, samples


def ott_mapping(results, queries):
    """Match by returned query name, never by response order or accepted name."""
    candidates = defaultdict(list)
    for result in results:
        name = result["name"]
        if name not in queries:
            continue
        for match in result["matches"]:
            taxon = match["taxon"]
            if (not match.get("is_approximate_match") and not taxon.get("is_suppressed_from_synth")
                    and not taxon.get("is_suppressed") and taxon.get("ott_id")):
                candidates[name].append(taxon)
    unique = {k: v[0] for k, v in candidates.items() if len(v) == 1}
    counts = Counter(t["ott_id"] for t in unique.values())
    mapping = {}
    for query, hit in unique.items():
        species, taxid = queries[query]
        ids = {s[5:] for s in hit.get("tax_sources", []) if s.startswith("ncbi:")}
        if counts[hit["ott_id"]] == 1 and (not ids or ids == {taxid}):
            mapping[f"ott{int(hit['ott_id'])}"] = species
    return mapping


def reference_split(newick, labels, samples, source):
    """Intersect each original root side separately. Pruning first can move the root."""
    from ete4 import Tree
    from ete4.parser.newick import NewickError

    # ETE otherwise treats non-Newick text (e.g. an HTTP error page) as a filename.
    if not isinstance(newick, str) or not newick.strip().startswith("(") or not newick.strip().endswith(";"):
        raise ValueError(f"invalid {source} Newick")
    try:
        tree = Tree(newick.strip(), parser=1)
    except NewickError as exc:
        raise ValueError(f"invalid {source} Newick") from exc
    while len(tree.children) == 1:
        tree = tree.children[0]
    if len(tree.children) != 2:
        raise ValueError(f"{source} has no binary root")
    counts = Counter(tree.leaf_names())
    if source == "guide" and any(n > 1 for n in counts.values()):
        raise ValueError("duplicate labels in rooting guide")
    sides = [{labels[k] for k in child.leaf_names() if k in labels and counts[k] == 1}
             for child in tree.children]
    if not all(sides) or sides[0] & sides[1]:
        raise ValueError(f"{source} root needs distinct matched species on both sides")
    matched = sides[0] | sides[1]
    if len(matched) < 3:
        raise ValueError(f"{source} needs at least three matched species")
    smaller = min(sides, key=lambda side: (len(side), sorted(side)))
    return dict(source=source, matched_species=len(matched), reference_sha256=sha256(newick.encode()).hexdigest(),
                matched=sorted(n for s in matched for n in samples[s]),
                outgroup=sorted(n for s in smaller for n in samples[s]))


def local_reference(path, rows):
    _, samples = species_queries(rows)
    labels = {s: s for s in samples}
    for species, names in samples.items():
        for key in names:
            if key in labels and labels[key] != species:
                raise ValueError(f"ambiguous sample/species ID in guide: {key}")
            labels[key] = species
    return reference_split(Path(path).read_text(), labels, samples, "guide")


def fetch_reference(source, queries, samples):
    from nwkit.root import _bounded_response_text, _new_taxonomy_http_session
    from requests import RequestException

    def post(url, **kwargs):
        response = session.post(url, timeout=60, stream=True, **kwargs)
        text = _bounded_response_text(response, source)
        if response.status_code != 200:
            raise ValueError(f"{source} HTTP {response.status_code}")
        return text

    with _new_taxonomy_http_session() as session:
        try:
            if source == "opentree":
                api = "https://api.opentreeoflife.org/v3/"
                tnrs = json.loads(post(api + "tnrs/match_names",
                                       json={"names": list(queries), "do_approximate_matching": False}))
                labels = ott_mapping(tnrs["results"], queries)
                if len(labels) < 3:
                    raise ValueError("too few unambiguous OTT IDs")
                ids = sorted(int(k[3:]) for k in labels)
                tree = json.loads(post(api + "tree_of_life/induced_subtree",
                                       json={"ott_ids": ids, "label_format": "id"}))
                split = reference_split(tree["newick"], labels, samples, source)
                split["taxonomy"] = tnrs.get("taxonomy", {}).get("source")
                return split
            post("https://timetree.org/ajax/prune/load_names/",
                 files={"file": ("species.txt", "\n".join(queries) + "\n")})
            newick = post("https://timetree.org/ajax/newick/prunetree/download",
                          data={"export": "newick", "rank": ""})
            labels = {q.replace(" ", "_"): species for q, (species, _) in queries.items()}
            return reference_split(newick, labels, samples, source)
        except (RequestException, KeyError, TypeError, AttributeError) as exc:
            raise ValueError(f"{source} request or response failed: {exc}") from exc


def external_references(rows, directory):
    """Cache successful splits for this selection only. Retry failed services on rerun."""
    version = nwkit_backend().__version__
    queries, samples = species_queries(rows)
    if len(queries) < 3:
        raise ValueError("Fewer than three unambiguous names. Specify phylogeny.outgroup explicitly.")
    key = json.dumps([version, queries, {s: sorted(v) for s, v in samples.items()}], sort_keys=True)
    digest = sha256(key.encode()).hexdigest()
    references, errors = [], {}
    for source in ("opentree", "timetree"):
        cache = Path(directory) / f"{source}.split.json"
        if cache.is_file():
            saved = json.loads(cache.read_text())
            if saved.get("query_sha256") == digest and saved.get("source") == source:
                references.append(saved)
                continue
        try:
            split = fetch_reference(source, queries, samples)
        except ValueError as exc:
            errors[source] = str(exc)
            continue
        split.update(query_sha256=digest, retrieved_at=now())
        write_json(cache, split)
        references.append(split)
    if not references:
        raise ValueError("Automatic rooting failed. Specify phylogeny.outgroup explicitly. "
                         + " | ".join(f"{s}: {e}" for s, e in errors.items()))
    if len(references) == 2:
        a, b = references
        common = set(a["matched"]) & set(b["matched"])
        left, right = (common.intersection(r["outgroup"]) for r in references)
        if left != right and left != common - right:
            raise ValueError("OpenTree and TimeTree roots conflict. Specify phylogeny.outgroup explicitly.")
    return references, errors


def project_references(tree, rows, references):
    """Require each usable guide to identify the same unique unrooted edge."""
    nwkit_backend()
    from nwkit.root import _resolve_full_outgroup_set_from_resolved_split

    first = None
    for ref in references:
        try:
            side = _resolve_full_outgroup_set_from_resolved_split(
                tree=tree.copy(), resolved_outgroup_set=ref["outgroup"],
                resolved_leaf_set=ref["matched"], source_name=ref["source"])
        except ValueError as exc:
            raise ValueError(f"{ref['source']}: {exc} Specify phylogeny.outgroup explicitly.") from exc
        if first is None:
            first = side
        elif side != first and side != rows.keys() - first:
            raise ValueError("Conflicting reference roots. Specify phylogeny.outgroup explicitly.")
    if not first or first == rows.keys():
        raise ValueError("No root split. Specify phylogeny.outgroup explicitly.")
    if {species_id(rows[n]) for n in first} & {species_id(rows[n]) for n in rows.keys() - first}:
        raise ValueError("The inferred split separates samples of one species. Specify phylogeny.outgroup explicitly.")
    return sorted(first)
