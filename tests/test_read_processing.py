"""Resolve read paths from the compute node without requiring the NIG mount."""
import pytest

import mintx_reads as reads

ROW = {"run": "DRR016127", "experiment": "DRX014496"}


def test_dra_by_experiment_then_remote(tmp_path, monkeypatch):
    config = {"reads": "auto", "sra_roots": [tmp_path]}
    archive = tmp_path / "sra/ByExp/sra/DRX/DRX014/DRX014496/DRR016127/DRR016127.sra"
    archive.parent.mkdir(parents=True)
    archive.write_bytes(b"test")
    monkeypatch.setattr(reads, "experiment_for", lambda run: pytest.fail("unexpected network"))
    assert reads.resolve_reads(ROW, config, tmp_path) == (["-i", str(archive)], "local_sra")
    config["reads"] = "local"
    with pytest.raises(ValueError, match="no local"):
        reads.resolve_reads({"run": ROW["run"]}, config, tmp_path)
    config["reads"] = "auto"
    monkeypatch.setattr(reads, "experiment_for", lambda run: ROW["experiment"])
    assert reads.resolve_reads({"run": ROW["run"]}, config, tmp_path)[1] == "local_sra"
    archive.unlink()
    assert reads.resolve_reads(ROW, config, tmp_path)[1] == "public_auto"


@pytest.mark.parametrize("mode,provider", [("auto","auto"), ("remote","auto"), ("ddbj","ddbj"),
                                           ("ena","ena"), ("sra","sra")])
def test_portable_public_inputs(tmp_path, mode, provider):
    args, method = reads.resolve_reads(ROW, {"reads": mode, "sra_roots": []}, tmp_path)
    assert args[:4] == ["-i", ROW["run"], "--read-source", provider]
    assert method == "public_" + provider


def test_private_files_are_never_downloaded(tmp_path):
    path = tmp_path / "run.sra"
    path.write_bytes(b"local")
    row = dict(ROW, private_file="yes", lib_layout="paired", read1_path=str(path))
    assert reads.resolve_reads(row, {}, tmp_path)[0] == ["-i", str(path)]
    row.update(read1_path=str(tmp_path / "r1.fastq"))
    with pytest.raises(ValueError):
        reads.resolve_reads(row, {}, tmp_path)


@pytest.mark.parametrize("run", ["../run", "SRR", "DRR123/4", "--exec"])
def test_only_public_accessions(run, tmp_path):
    with pytest.raises(ValueError):
        reads.resolve_reads({"run": run}, {"reads": "auto"}, tmp_path)

def test_private_paired_sra_is_one_file():
    row = dict(lib_layout="paired", read1_path="/reads/one.sra")
    assert reads.private_keys(row) == ["read1_path"]
    with pytest.raises(ValueError, match="only"):
        reads.private_keys(dict(row, read2_path="r2.fastq"))


@pytest.mark.parametrize("value", ["", " tpm=nan", " tpm=-1", " tpm=1 tpm=2"])
def test_bad_header_weight(tmp_path, value):
    from common import atomic_writer
    from analysis_validation import validate_alignment
    path = tmp_path / "OG.faa.zst"
    with atomic_writer(path) as out:
        print(">Plant_one_SRR1_g42" + value + "\nAV-", file=out)
    with pytest.raises(ValueError, match="TPM"):
        validate_alignment(path, {"Plant_one_SRR1"})
