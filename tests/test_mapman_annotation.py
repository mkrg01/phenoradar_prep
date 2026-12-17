"""Protect PLAZA gene joins and conservative MapMan annotation transfer."""
import gzip
import hashlib
import json
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from annotate_mapman import _agreement, annotate, prepare_reference
from common import read_tsv, write_tsv


def test_mapman_consensus():
    assert _agreement([{"3.1", "4.2"}, {"3.1"}]) == ("3.1", "assigned")
    assert _agreement([{"3.1.1"}, {"3.1.2"}]) == ("3.1", "ancestor")
    assert _agreement([{"3.1"}, {"4.2"}]) == ("", "ambiguous")
    assert _agreement([]) == ("", "no_reference_bin")


def test_annotate_saved_representatives(tmp_path):
    plaza = tmp_path / "plaza"
    plaza.mkdir()
    with gzip.open(plaza / "mapman.zma.csv.gz", "wt") as handle:
        handle.write(
            "# PLAZA instance : monocots_05\n#id\tspecies\tgene_id\tmapman\tdesc\n"
            "1\tzma\tg1\t3.1.1\tmetabolism.process.enzyme A\n"
            "2\tzma\tg2\t3.1.2\tmetabolism.process.enzyme B\n"
            "3\tzma\tg3\t35.1\tnot assigned.annotated\n"
        )
    with gzip.open(plaza / "proteome.selected_transcript.zma.fasta.gz", "wt") as handle:
        handle.write(">t1 | g1\nMAAAAA*\n>t2 | g2\nMCCCCC\n>t3 | g3\nMDDDDD\n")
    exe = tmp_path / "diamond"
    exe.write_text(
        "#!" + sys.executable + "\n"
        "import pathlib,sys\n"
        "args=sys.argv[1:]\n"
        "def opt(name): return pathlib.Path(args[args.index(name)+1])\n"
        "if args[0]=='version': print('diamond version TEST')\n"
        "elif args[0]=='makedb':\n"
        "    assert '>zma:t3\\nMDDDDD' in opt('--in').read_text()\n"
        "    opt('--db').with_suffix('.dmnd').write_text('test db')\n"
        "else:\n"
        "    assert opt('--query').read_text() == '>og1\\nMAAAAA\\n>og2\\nMCCCCC\\n'\n"
        "    opt('--out').write_text('og1\\tzma:t1\\t100\\t1e-15\\t99\\t96\\n'"
        "+'og1\\tzma:t2\\t97\\t1e-14\\t98\\t95\\n'+'og2\\tzma:t3\\t101\\t1e-17\\t99\\t99\\n')\n"
    )
    exe.chmod(0o755)
    reference = tmp_path / "reference"
    prepare_reference(plaza, ["monocots_05:zma"], reference, str(exe))
    assert next(row["name"] for row in read_tsv(reference / "bins.tsv") if row["bin_id"] == "3.1") == "process"
    assert {row["reference_id"] for row in read_tsv(reference / "reference_bins.tsv")} == {"zma:t1", "zma:t2"}

    reps = tmp_path / "representatives"
    (reps / "batches").mkdir(parents=True)
    (reps / "batches/batch_00000.faa").write_text(">og1\nMAAAAA\n>og2\nMCCCCC\n")
    (reps / "provenance.json").write_text(json.dumps({"odb_version": "v12.2"}))
    write_tsv(
        reps / "representatives.tsv", ["orthogroup", "selection_status", "batch", "sequence_sha256"],
        [
            {
                "orthogroup": og, "selection_status": "selected", "batch": "batch_00000",
                "sequence_sha256": hashlib.sha256(seq.encode()).hexdigest(),
            }
            for og, seq in [("og1", "MAAAAA"), ("og2", "MCCCCC")]
        ] + [{"orthogroup": "og3", "selection_status": "no_valid_representative"}],
    )
    out = tmp_path / "output"
    annotate(reps, reference, out, diamond=str(exe))
    rows = read_tsv(out / "og_mapman.tsv")
    assert [(r["bin_id"], r["assignment_status"]) for r in rows] == [
        ("3.1", "ancestor"), ("", "no_reference_bin"), ("", "no_representative"),
    ]
    assert json.loads((out / "provenance.json").read_text())["orthodb_release"] == "v12.2"
    with pytest.raises(FileExistsError, match="already exists"):
        annotate(reps, reference, out, diamond=str(exe))
