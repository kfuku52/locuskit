import gzip
import hashlib
import json
import os
from pathlib import Path

import pytest
from documentation import ANNOTATION_TUTORIAL, example_arguments, generate_annotation_inputs
from test_run import compare_args, compare_inputs
from test_selfscan import alignment

from kffractbias.cli import main
from kffractbias.jcvi import _aligner_version, _run_checked, run_pairwise_synteny, run_self_synteny


@pytest.fixture(autouse=True)
def no_external_tools(monkeypatch):
    monkeypatch.setattr("kffractbias.jcvi.preflight_tools", lambda _aligner, **kwargs: None)


def write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


@pytest.mark.parametrize(
    ("aligner", "tool", "flag", "output", "status", "expected"),
    [
        ("last", "lastal", "--version", b"  lastal 123\nmore\n", 0, "lastal 123"),
        ("blast", "blastn", "-version", b"blastn 2.\xff\nmore\n", 0, "blastn 2.\ufffd"),
        ("last", "lastal", "--version", b" \n", 0, None),
        ("blast", "blastn", "-version", b"failed\xff", 1, None),
    ],
)
def test_aligner_version(tmp_path, monkeypatch, aligner, tool, flag, output, status, expected):
    stub = write(
        tmp_path / tool,
        "#!/usr/bin/env python3\nimport sys\n"
        f"assert sys.argv[1:] == [{flag!r}]\n"
        f"sys.stderr.buffer.write({output!r})\n"
        f"sys.exit({status})\n",
    )
    stub.chmod(0o755)
    monkeypatch.setenv("PATH", str(tmp_path), prepend=os.pathsep)
    assert _aligner_version(aligner) == expected


def test_run_pairwise_synteny_rejects_overlapping_ids_before_external_command(
    tmp_path, monkeypatch
):
    target_cds = write(tmp_path / "target.fa", ">shared\nATG\n")
    target_gff = write(tmp_path / "target.gff", "chr1\ttest\tmRNA\t1\t3\t.\t+\t.\tID=shared\n")
    query_cds = write(tmp_path / "query.fa", ">shared\nATG\n")
    query_gff = write(tmp_path / "query.gff", "chrA\ttest\tmRNA\t1\t3\t.\t+\t.\tID=shared\n")

    def unexpected_run(*_args, **_kwargs):
        raise AssertionError("external command must not run")

    monkeypatch.setattr("kffractbias.jcvi._run_checked", unexpected_run)
    with pytest.raises(ValueError, match="must be disjoint"):
        run_pairwise_synteny(
            target_cds=target_cds,
            target_gff=target_gff,
            query_cds=query_cds,
            query_gff=query_gff,
            work_dir=tmp_path / "work",
            quota="1:1",
            cpus=1,
            cscore=0.7,
            aligner="last",
        )


def test_gzip_compare_keeps_jcvi_files_plain(tmp_path, monkeypatch):
    def align(command, *, cwd, description):
        assert "--gzip" not in command
        assert (cwd / "target.bed").read_text() == "chr1\t0\t3\tt1\t0\t+\n"
        assert (cwd / "query.cds").read_text() == ">q1\nATG\n"
        write(cwd / "target.query.lifted.1x1.anchors", "t1\tq1\t10\n")

    monkeypatch.setattr("kffractbias.jcvi._run_checked", align)
    out = tmp_path / "out"
    assert main([*compare_args(compare_inputs(tmp_path), out), "--gzip"]) == 0
    assert gzip.decompress((out / "demo.genes.tsv.gz").read_bytes()).endswith(b"\t1\tq1\n")
    assert gzip.decompress((out / "demo.windows.tsv.gz").read_bytes()).count(b"\n") == 1
    assert not list((out / "demo.synteny").glob("*.gz"))


def test_gzip_selfcompare_audits_and_published_hashes(tmp_path, monkeypatch):
    pytest.importorskip("jcvi")
    generate_annotation_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)
    pairs = [(f"query1_{i}", f"query2_{i}") for i in range(1, 9)]

    def run(command, *, cwd, description):
        if command[3] == "align":
            assert "--gzip" not in command
            hits = alignment(cwd / "self.self.last.P98L0.inverse", pairs)
            alignment(cwd / (hits.name + ".filtered"), pairs)
        else:
            _run_checked(command, cwd=cwd, description=description)

    monkeypatch.setattr("kffractbias.jcvi._run_checked", run)
    assert main([*example_arguments(ANNOTATION_TUTORIAL, "selfcompare"), "--gzip"]) == 0
    summary = json.loads((tmp_path / "annotation-results/self.summary.json").read_text())
    assert summary["counts"]["synteny_pair_count"] == 8
    assert Path(summary["outputs"]["genes"]).name == "self.genes.tsv.gz"
    evidence = summary["metadata"]["synteny_generation"]["prequota_evidence"]
    audit = json.loads(Path(evidence["outputs"]["summary"]).read_text())
    for key, count in [("blocks", 1), ("depth", 16)]:
        path = Path(evidence["outputs"][key])
        assert path.name == audit["outputs"][key] == f"self.self.raw.{key}.tsv.gz"
        data = path.read_bytes()
        assert gzip.decompress(data).count(b"\n") == count + 1
        digest = hashlib.sha256(data).hexdigest()
        assert evidence["output_sha256"][key] == audit["output_sha256"][key] == digest
    assert Path(evidence["outputs"]["lifted_anchors"]).read_text().startswith("###\n")


def test_run_self_synteny_uses_native_self_mode_and_symmetric_quota(tmp_path, monkeypatch):
    cds = write(tmp_path / "genome.cds.fa", ">g1\nATG\n>g2\nATG\n")
    gff = write(
        tmp_path / "genome.gff3",
        "##gff-version 3\nchr1\ttest\tmRNA\t1\t3\t.\t+\t.\tID=g1\n"
        "chr2\ttest\tmRNA\t1\t3\t.\t+\t.\tID=g2\n",
    )
    commands = []

    def fake_run(command, *, cwd, description):
        commands.append(tuple(command))
        cwd = Path(cwd)
        if command[3] == "align":
            write(cwd / "self.self.last.P98L0.inverse.filtered", "g1\tg2\t95\n")
        else:
            write(cwd / "self.self.lifted.2x2.anchors", "###\ng1\tg2\t10\n")
            for filename in (
                "self.self.anchors",
                "self.self.lifted.anchors",
                "self.self.raw.blocks.tsv",
                "self.self.raw.depth.tsv",
                "self.self.raw.summary.json",
            ):
                write(cwd / filename, "prequota evidence\n")

    monkeypatch.setattr("kffractbias.jcvi._run_checked", fake_run)
    result = run_self_synteny(
        cds=cds,
        gff=gff,
        work_dir=tmp_path / "work",
        depth=2,
        cpus=3,
        cscore=0.8,
        aligner="last",
        intrachromosomal_diagonal_bound=7,
    )
    assert commands[0][3] == "align"
    assert "--self-hit-percent=98.0" in commands[0]
    assert "--cpus=3" in commands[0]
    assert "kffractbias.selfscan" in commands[1]
    assert "--depth=2" in commands[1]
    assert "--diagonal-bound=7" in commands[1]
    assert result.anchors_path.name == "self.self.lifted.2x2.anchors"
    assert result.intrachromosomal_diagonal_bound == 7
    assert result.screening == "quota"
    assert result.prequota_outputs["blocks"].name == "self.self.raw.blocks.tsv"


def test_run_unquota_self_has_no_depth_or_solver_constraint(tmp_path, monkeypatch):
    cds = write(tmp_path / "genome.fa", ">g1\nATG\n>g2\nATG\n")
    gff = write(
        tmp_path / "genome.gff3",
        "chr1\ttest\tmRNA\t1\t3\t.\t+\t.\tID=g1\nchr2\ttest\tmRNA\t1\t3\t.\t+\t.\tID=g2\n",
    )
    commands = []

    def fake_run(command, *, cwd, description):
        commands.append(command)
        if command[3] == "align":
            write(cwd / "self.self.last.P98L0.inverse.filtered", "g1\tg2\t95\n")
        else:
            for filename in (
                "self.self.anchors",
                "self.self.lifted.anchors",
                "self.self.raw.blocks.tsv",
                "self.self.raw.depth.tsv",
                "self.self.raw.summary.json",
            ):
                write(cwd / filename, "prequota evidence\n")

    monkeypatch.setattr("kffractbias.jcvi._run_checked", fake_run)
    result = run_self_synteny(
        cds=cds,
        gff=gff,
        work_dir=tmp_path / "work",
        depth=None,
        screening="none",
        cpus=1,
        cscore=0.7,
        aligner="last",
    )
    assert result.depth is None
    assert result.quota == "none"
    assert result.screening == "none"
    assert result.anchors_path.name == "self.self.lifted.anchors"
    assert "--screening=none" in commands[1]
    assert not any(argument.startswith("--depth") for argument in commands[1])
