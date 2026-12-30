"""Verify public input selection, provenance and failure boundaries."""
import hashlib
import json
import subprocess

import pytest

import mintx_reads as reads
from read_acquisition import assemble_reads, download_receipt
from read_processing import check_read_inputs, input_summary

RUN = "SRR2047087"
ROW = {"run": RUN, "experiment": "SRX1053399"}


def run(tmp_path, mode, assemble, roots=None):
    cfg = {"reads": mode, "sra_roots": roots if roots is not None else [tmp_path]}
    selection = reads.resolve_reads(ROW, cfg, tmp_path)
    return assemble_reads(ROW, cfg, tmp_path, selection, assemble)[1]


def fail(inputs, message=None, code=1):
    raise subprocess.CalledProcessError(code, inputs, stderr=message or f"no available public read source for {RUN}")


def download(tmp_path, lite=False):
    directory = tmp_path / "reads" / RUN
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / (RUN + (".sralite" if lite else ".sra"))
    path.write_bytes(b"synthetic")
    (directory / (path.name + ".verified")).write_text(f"9 {hashlib.md5(path.read_bytes()).hexdigest()}\n")


@pytest.mark.parametrize("suffix", [".sralite", ".lite.sra"])
def test_full_before_lite_across_roots_and_remote(tmp_path, suffix):
    lite = tmp_path / (RUN + suffix)
    lite.write_bytes(b"lite")
    other = tmp_path / "second"
    other.mkdir()
    full = other / (RUN + ".sra")
    full.write_bytes(b"full")
    assert run(tmp_path, "auto", lambda a: None, [tmp_path, other])["format"] == "SRA_Full"
    def remote(args):
        assert args[1] == RUN and "--sra-lite" not in args
        download(tmp_path)
    record = run(tmp_path, "auto", remote)
    assert record["source"] == "NCBI" and record["format"] == "SRA_Full"
    assert record["fallback_reason"] == "none"
    for mode, reason in (("auto", "no_full_source"), ("local", "no_local_full")):
        def execute(args):
            if args[1] != str(lite):
                assert mode == "auto" and "--sra-lite" not in args
                fail(args)
        record = run(tmp_path, mode, execute)
        assert record == dict(source="local", format="SRA_Lite", method="local_sra_lite",
                              fallback_reason=reason, checksums=["sha256:" + hashlib.sha256(b"lite").hexdigest()])


@pytest.mark.parametrize("physical", ["QUALITY", "ORIGINAL_QUALITY", "RD_FILTER"])
def test_dra_mirror_mixed_formats_under_plain_sra(tmp_path, monkeypatch, physical):
    path = tmp_path / "sralite/ByExp/litesra/SRX/SRX105/SRX1053399" / RUN / (RUN + ".sra")
    path.parent.mkdir(parents=True)
    path.write_bytes(b"archive")
    def listing(command, **options):
        assert command == ["kar", "-t", str(path)]
        return subprocess.CompletedProcess(command, 0, stdout=f"tbl/SEQUENCE/col/READ\ntbl/SEQUENCE/col/{physical}\n")
    monkeypatch.setattr(subprocess, "run", listing)
    result = run(tmp_path, "local", lambda args: None)
    assert result["format"] == ("SRA_Lite" if physical == "RD_FILTER" else "SRA_Full")
    if physical == "RD_FILTER":
        assert reads.resolve_reads(ROW, {"reads": "auto", "sra_roots": [tmp_path]}, tmp_path)[1] == "public_auto"


@pytest.mark.parametrize("mode", ["auto", "remote", "sra"])
def test_lite_only_after_remote_exhaustion(tmp_path, mode):
    if mode != "auto":
        (tmp_path / (RUN + ".sralite")).write_bytes(b"ignore local")
    attempts = []
    def execute(args):
        attempts.append(args)
        if len(attempts) == 1:
            fail(args, f"could not obtain {RUN} in cache\nCaused by:\n  SRA download failed\n  remote transfer failed")
        assert args[:5] == ["-i", RUN, "--read-source", "sra", "--sra-lite"]
        download(tmp_path, lite=True)
    record = run(tmp_path, mode, execute)
    assert len(attempts) == 2
    assert record["source"] == "NCBI" and record["format"] == "SRA_Lite"
    assert record["fallback_reason"] == "full_download_failed"


@pytest.mark.parametrize("mode,message,code", [
    ("auto", "assembly failed", 1), ("remote", f"could not obtain {RUN} in cache: disk full", 1),
    ("sra", f"no public full-quality SRA archive for {RUN}", -9),
    ("ena", None, 1), ("ddbj", None, 1)])
def test_no_unrelated_or_pinned_retry(tmp_path, mode, message, code):
    attempts = []
    def execute(args):
        attempts.append(args)
        fail(args, message, code)
    with pytest.raises(subprocess.CalledProcessError):
        run(tmp_path, mode, execute)
    assert len(attempts) == 1


def test_remote_lite_attempt_is_terminal(tmp_path):
    attempts = []
    def execute(args):
        attempts.append(args)
        fail(args, f"no public full-quality SRA archive for {RUN}")
    with pytest.raises(subprocess.CalledProcessError):
        run(tmp_path, "sra", execute)
    assert len(attempts) == 2


@pytest.mark.parametrize("source", ["ENA", "DDBJ"])
def test_auto_records_only_winning_fastq_source_in_mate_order(tmp_path, source):
    cache = tmp_path / "reads"
    folder = cache / source.lower() / RUN
    folder.mkdir(parents=True)
    (cache / RUN).mkdir()
    (cache / RUN / "incomplete.part").write_bytes(b"unfinished")
    ena = source == "ENA"
    files = [RUN + f"_{i}.fastq." + ("gz" if ena else "bz2") for i in (1, 2)]
    hashes = ["a" * (32 if ena else 64), "b" * (32 if ena else 64)]
    for name in files:
        (folder / name).write_bytes(b"test")
    if ena:
        marker = [dict(run_accession=RUN, fastq_ftp=";".join(reversed(files)),
                       fastq_bytes="4;4", fastq_md5=";".join(reversed(hashes)))]
        (folder / "filereport.json").write_text(json.dumps(marker))
    else:
        (folder / "fastq.verified.json").write_text(json.dumps(list(zip(files, (4, 4), hashes))))
    result = run(tmp_path, "remote", lambda args: None)
    assert result["source"] == source and result["format"] == "FASTQ"
    assert result["checksums"] == [("md5:" if ena else "sha256:") + h for h in hashes]
    assert result["method"] == "public_" + source.lower()
    (folder / files[0]).write_bytes(b"")
    with pytest.raises(ValueError, match="invalid verified"):
        download_receipt(cache, RUN)


def test_never_infer_success_from_partial_files_or_old_method(tmp_path):
    with pytest.raises(ValueError, match="one verified"):
        download_receipt(tmp_path, RUN)
    old = {"read_processing": {"assembly": {"method": "public_auto", "records": 123}}}
    summary = input_summary(old)
    assert summary["read_format"] == summary["read_source"] == "unknown"
    assert summary["input_records"] == 123
    download(tmp_path)
    download(tmp_path, lite=True)
    with pytest.raises(ValueError, match="one verified"):
        download_receipt(tmp_path / "reads", RUN)


def test_retries_cannot_mix_full_and_lite():
    def record(fmt):
        return {"read_processing": {"assembly": {"format": fmt}}}
    with pytest.raises(ValueError, match="different read format"):
        check_read_inputs(record("SRA_Full"), record("SRA_Lite"))


def test_provider_warning_before_an_assembly_error_cannot_trigger_lite(tmp_path):
    from collections import deque
    from mintx_run import quant_diagnostics
    tail = deque(maxlen=24)
    quant_diagnostics([f"mintx: {RUN} SRA unavailable: no public full-quality SRA archive for {RUN}\n",
                       "Error: assembly failed\n"], errors=tail)
    assert list(tail) == ["Error: assembly failed\n"]
    with pytest.raises(subprocess.CalledProcessError):
        run(tmp_path, "auto", lambda args: fail(args, "".join(tail)))


def test_private_lite_is_explicit_and_paths_stay_private(tmp_path):
    path = tmp_path / "specimen.lite.sra"
    path.write_bytes(b"private")
    row = dict(ROW, private_file="yes", read1_path=str(path), lib_layout="paired")
    selection = reads.resolve_reads(row, {}, tmp_path)
    _, receipt = assemble_reads(row, {}, tmp_path, selection, lambda args: None)
    assert receipt == dict(source="private", format="SRA_Lite", method="local_file", fallback_reason="none")


def test_public_auto_rejects_an_unrequested_lite_receipt(tmp_path):
    with pytest.raises(ValueError, match="requested source"):
        run(tmp_path, "auto", lambda args: download(tmp_path, lite=True))


def test_skip_ambiguous_mirror_without_kar(tmp_path, monkeypatch):
    folder = tmp_path / "sralite/ByExp/litesra/SRX/SRX105/SRX1053399" / RUN
    folder.mkdir(parents=True)
    (folder / (RUN + ".sra")).write_bytes(b"unknown archive")
    def missing(*args, **kwargs):
        raise FileNotFoundError("kar")
    monkeypatch.setattr(subprocess, "run", missing)
    assert run(tmp_path, "auto", lambda args: download(tmp_path))["source"] == "NCBI"
    with pytest.raises(ValueError, match="kar"):
        run(tmp_path, "local", lambda args: None)
