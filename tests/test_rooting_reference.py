"""Partial references must identify a single edge without losing samples."""
import json

import pytest

from rooting_reference import (external_references, local_reference, ott_mapping, project_references,
                               reference_split, species_queries)

pytest.importorskip("nwkit")
from ete4 import Tree


def specimens():
    return {n: dict(species=n, species_id=n[0], taxid=str(ord(n[0])))
            for n in ("A1", "A2", "B", "C", "D", "E")}


def test_ott_identity_checks():
    queries = {s: (s, str(ord(s))) for s in "ABCDEFG"}

    def result(name, ott, ncbi, approximate=False):
        return dict(name=name, matches=[dict(is_approximate_match=approximate,
                    taxon=dict(name="accepted name", ott_id=ott, tax_sources=[f"ncbi:{ncbi}"]))])

    rows = [result("B", 1, 66), result("A", 2, 65), result("C", 3, 67), result("D", 3, 67),
            result("E", 5, 69, True), result("F", 6, 99), result("G", 7, 71), result("G", 8, 71)]
    assert ott_mapping(rows, queries) == {"ott1": "B", "ott2": "A"}


def test_unmatched_tips_and_repeated_species(tmp_path):
    rows = specimens()
    path = tmp_path / "guide.nwk"
    path.write_text("(A1,(B,(C,D)));")
    ref = local_reference(path, rows)
    assert ref["outgroup"] == ["A1", "A2"]
    assert ref["matched_species"] == 4
    # E can be assigned to the ingroup in the first tree, but may lie on
    # either side of the reference root in the second.
    tree = Tree("((A1,A2),(B,((D,E),C)));")
    assert project_references(tree, rows, [ref]) == ["A1", "A2"]
    assert sorted(tree.leaf_names()) == sorted(rows)
    for invalid in ("((A1,A2),(E,(B,(D,C))));", "((A1,B),(A2,(D,(C,E))));"):
        with pytest.raises(ValueError, match="Specify phylogeny.outgroup"):
            project_references(Tree(invalid), rows, [ref])
    for invalid in ("(Unknown,(B,(C,D)));", "(A,B,(C,D));", "(A1,(A2,(B,C)));", "(B,(B,(C,D)));",
                    "", "Invalid response", "(A,(B,C));(A,(B,C));"):
        path.write_text(invalid)
        with pytest.raises(ValueError):
            local_reference(path, rows)


def test_original_root_preserved_when_timetree_returns_subspecies():
    _, groups = species_queries(specimens())
    labels = {s: s for s in groups}
    ref = reference_split("(B,((C,C_subsp_x),(D,(A,A))));", labels, groups, "timetree")
    assert ref["matched"] == ["B", "C", "D"]
    with pytest.raises(ValueError, match="both sides"):
        reference_split("(A_subsp_x,(B,(C,D)));", labels, groups, "timetree")


def test_service_agreement_cache_and_conflict(tmp_path, monkeypatch):
    rows = specimens()
    calls = []

    def fetch(source, queries, samples):
        calls.append(source)
        nwk = "(A,(B,(C,(D,E))));" if source == "opentree" else "(A,(B,(C,D)));"
        return reference_split(nwk, {s: s for s in samples}, samples, source)

    monkeypatch.setattr("rooting_reference.fetch_reference", fetch)
    refs, errors = external_references(rows, tmp_path)
    assert not errors and len(refs) == 2
    assert external_references(rows, tmp_path) == (refs, {})
    assert calls == ["opentree", "timetree"]
    tree = Tree("((A1,A2),(B,((D,E),C)));")
    # Opposite orientations of the same edge are compatible.
    reverse = dict(refs[1], outgroup=["B", "C", "D"])
    assert project_references(tree, rows, [refs[0], reverse]) == ["A1", "A2"]
    with pytest.raises(ValueError, match="Conflicting"):
        project_references(tree, rows, [refs[0], dict(refs[1], outgroup=["B"])])

    def conflict(source, queries, samples):
        result = fetch(source, queries, samples)
        if source == "timetree":
            result["outgroup"] = ["B"]
        return result

    monkeypatch.setattr("rooting_reference.fetch_reference", conflict)
    rows["B"]["taxid"] = "999"
    with pytest.raises(ValueError, match="roots conflict"):
        external_references(rows, tmp_path)
    assert len(calls) == 4


def test_remote_protocol(tmp_path, monkeypatch):
    from requests import Response
    calls = []

    def post(self, url, **kwargs):
        calls.append(url)
        if "match_names" in url:
            assert kwargs["json"]["do_approximate_matching"] is False
            assert kwargs["json"]["names"] == list("ABCDE")
            body = json.dumps(dict(results=[dict(name=s, matches=[dict(taxon=dict(
                ott_id=ord(s), tax_sources=[f"ncbi:{ord(s)}"]))]) for s in "DCBA"]))
        elif "induced_subtree" in url:
            assert kwargs["json"] == dict(ott_ids=[65, 66, 67, 68], label_format="id")
            body = json.dumps(dict(newick="(ott65,(ott66,(ott67,ott68)));"))
        elif "load_names" in url:
            assert kwargs["files"]["file"][1] == "A\nB\nC\nD\nE\n"
            body = "ok"
        else:
            assert "prunetree" in url
            body = "(A,(B,(C,(D,E_subsp_x))));"
        response = Response()
        response.status_code = 200
        response._content, response._content_consumed = body.encode(), True
        return response

    monkeypatch.setattr("requests.Session.post", post)
    refs, errors = external_references(specimens(), tmp_path)
    assert not errors and len(calls) == 4
    assert [r["matched_species"] for r in refs] == [4, 4]
    assert [r["outgroup"] for r in refs] == [["A1", "A2"], ["A1", "A2"]]
