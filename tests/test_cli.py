import gzip
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
from documentation import MINIMAL_TUTORIAL, ROOT, cli_commands, example_arguments

from kffractbias.cli import build_parser, main
from kffractbias.comparison import comparison_report
from locuskit.cli import main as locuskit_main


def test_cli_startup_avoids_analysis_and_search(tmp_path):
    # The test process already imported comparison and its source metadata.
    manifest = tmp_path / "manifest.tsv"
    manifest.touch()
    script = """
import sys

def check_spawn(event, args):
    if event == "subprocess.Popen":
        raise AssertionError(args[1])

sys.addaudithook(check_spawn)
from locuskit import cli as locuskit
from kffractbias import cli as fractbias

locuskit.parser().parse_args(["validate", "--in_file", "context.tsv"])
fractbias.build_parser().parse_args(["report", "--manifest", sys.argv[1], "--output-dir", "."])
for entry, args in [
    (locuskit.main, ["--help"]),
    (locuskit.main, ["--version"]),
    (locuskit.main, ["neighbors", "--help"]),
    (locuskit.main, ["fractbias", "compare", "--help"]),
    (fractbias.main, ["--help"]),
    (fractbias.main, ["--version"]),
]:
    try:
        entry(args)
    except SystemExit as exc:
        assert exc.code == 0
    else:
        raise AssertionError(args)
assert fractbias.main(["version"]) == 0
assert locuskit.main(["fractbias", "formats"]) == 0

unexpected = {
    "kffractbias.analysis", "kffractbias.provenance", "kffractbias.jcvi",
    "kffractbias.comparison", "locuskit.neighbors", "locuskit.hits",
} & sys.modules.keys()
assert not unexpected, unexpected
"""
    subprocess.run([sys.executable, "-c", script, manifest], check=True, stdout=subprocess.DEVNULL)


def test_compare_rejects_invalid_quota_during_parsing(capsys):
    with pytest.raises(SystemExit) as caught:
        build_parser().parse_args(["compare", "--quota", "0:1"])
    assert caught.value.code == 2
    assert "invalid validate_quota value" in capsys.readouterr().err


@pytest.mark.parametrize(("entry", "prefix"), [(main, []), (locuskit_main, ["fractbias"])])
def test_report_help(entry, prefix, capsys):
    with pytest.raises(SystemExit) as exit_info:
        entry([*prefix, "report", "--help"])
    assert exit_info.value.code == 0
    output = capsys.readouterr()
    assert not output.err
    help_text = " ".join(output.out.split())
    assert "Masked reports require a mapping_file" in help_text
    assert "genes with a detected copy (syntenic)" in help_text
    assert "0 < f <= 1, default 1.0" in help_text
    assert "only callable genes" in help_text
    assert "native query sequences if no mapping" in help_text
    assert ".report_windows.tsv" in help_text
    assert ".profiles_all.pdf" in help_text


def write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


@pytest.mark.parametrize("encoding", ["ascii", "utf-8"])
def test_calculate_displays_result_paths(tmp_path, encoding):
    output = tmp_path.resolve() / "結果 甲"
    args = example_arguments(MINIMAL_TUTORIAL, "calculate")
    args[args.index("--output-dir") + 1] = str(output)
    run = subprocess.run(
        [sys.executable, "-m", "kffractbias", *args],
        cwd=ROOT,
        env={**os.environ, "PYTHONIOENCODING": encoding},
        capture_output=True,
    )
    assert run.returncode == 0, run.stderr
    assert run.stdout == (
        f"genes\t{output}/minimal.genes.tsv\n"
        f"windows\t{output}/minimal.windows.tsv\n"
        f"summary\t{output}/minimal.summary.json\n"
    ).encode(encoding, "backslashreplace")
    summary = json.loads((output / "minimal.summary.json").read_text(encoding="utf-8"))
    for key in ("genes", "windows"):
        path = output / f"minimal.{key}.tsv"
        assert summary["outputs"][key] == str(path)
        assert summary["output_sha256"][key] == hashlib.sha256(path.read_bytes()).hexdigest()


def test_gzip_calculate_matches_plain_bytes_across_both_commands(tmp_path, capsys):
    args = example_arguments(MINIMAL_TUTORIAL, "calculate")
    args[args.index("--output-dir") + 1] = str(tmp_path)
    assert main(args) == 0
    capsys.readouterr()
    plain = json.loads((tmp_path / "minimal.summary.json").read_text())
    (example,) = (
        cmd.argv
        for cmd in cli_commands(ROOT / "README.md", "locuskit")
        if cmd.argv[:2] == ("fractbias", "calculate")
    )
    work = tmp_path / "example"
    documented = [arg.replace("$work", str(work)) for arg in example]
    args[args.index("--prefix") + 1] = "compat"
    hashes = []
    for entry, command, directory, prefix in [
        (main, [*args, "--gzip"], tmp_path, "compat"),
        (locuskit_main, documented, work, "minimal"),
    ]:
        assert entry(command) == 0
        stdout = capsys.readouterr().out
        summary = json.loads((directory / f"{prefix}.summary.json").read_text())
        assert summary["counts"] == plain["counts"]
        for key in ("genes", "windows"):
            path = directory.resolve() / f"{prefix}.{key}.tsv.gz"
            assert not path.with_suffix("").exists()
            assert f"{key}\t{path}\n" in stdout
            assert summary["outputs"][key] == str(path)
            data = path.read_bytes()
            assert gzip.decompress(data) == Path(plain["outputs"][key]).read_bytes()
            assert summary["output_sha256"][key] == hashlib.sha256(data).hexdigest()
            assert data[4:8] == bytes(4)  # No creation time in the gzip header.
        hashes.append(summary["output_sha256"])
    assert hashes[0] == hashes[1]


def test_calculate_reuses_self_anchors_without_alignment(tmp_path, capsys):
    bed = write(tmp_path / "self.bed", "chr1\t0\t3\tg1\nchr2\t0\t3\tg2\n")
    anchors = write(tmp_path / "self.anchors", "g1\tg2\t10\ng2\tg1\t10\n")
    output = tmp_path / "out"
    assert (
        main(
            [
                "calculate",
                "--self",
                "--target-bed",
                str(bed),
                "--query-bed",
                str(bed),
                "--synteny",
                str(anchors),
                "--output-dir",
                str(output),
                "--window-size",
                "1",
                "--no-plot",
                "--max-output-rows",
                "8",
            ]
        )
        == 0
    )
    summary = json.loads((output / "kffractbias.summary.json").read_text())
    assert summary["analysis_mode"] == "self_synteny_retention"
    assert summary["counts"]["synteny_pair_count"] == 1
    assert summary["counts"]["directed_synteny_pair_count"] == 2
    assert "not an outgroup-based" in summary["metadata"]["interpretation"]
    stderr = capsys.readouterr().err
    assert "4 gene rows, 4 window rows" in stderr
    assert "completed in" in stderr
    assert "including commit and cleanup" in stderr


def test_calculate_sequence_selectors_and_failed_rerun(tmp_path, capsys):
    target = write(tmp_path / "target.bed", "chr1\t0\t3\tt1\n")
    query = write(tmp_path / "query.bed", "q2\t0\t3\ta\nq3\t0\t3\tb\nq10\t0\t3\tc\nq11\t0\t3\td\n")
    anchors = write(tmp_path / "pairs", "t1\ta\nt1\tb\n")
    output = tmp_path / "out"
    args = [
        "calculate",
        "--target-bed",
        str(target),
        "--query-bed",
        str(query),
        "--synteny",
        str(anchors),
        "--output-dir",
        str(output),
        "--no-plot",
        "--exclude-seqid-regex",
        "q3",
    ]
    selectors = ["--query-seqids", " , ", "--query-seqids", " q10, q3, ", "--query-seqids", "q2"]
    assert main(args + selectors) == 0
    summary = json.loads((output / "kffractbias.summary.json").read_text())
    assert summary["parameters"]["query_seqids"] == ["q2", "q10"]
    previous = {p: p.read_bytes() for p in output.glob("kffractbias.*")}
    assert main(args + ["--query-seqids", "", "--query-seqids", " , "]) == 2
    assert "Empty query sequence selection" in capsys.readouterr().err
    assert {p: p.read_bytes() for p in previous} == previous


def test_formats_cli(capsys):
    assert main(["formats"]) == 0
    output = capsys.readouterr().out
    assert "jcvi" in output
    assert "synmap" in output


def test_truncated_gzip_reports_input_error(tmp_path, capsys):
    bed = tmp_path / "self.bed.gz"
    bed.write_bytes(gzip.compress(b"chr1\t0\t3\tg1\n")[:-4])
    anchors = write(tmp_path / "pairs", "g1\tg2\n")
    assert (
        main(
            [
                "calculate",
                "--self",
                "--target-bed",
                str(bed),
                "--query-bed",
                str(bed),
                "--synteny",
                str(anchors),
                "--no-plot",
                "--output-dir",
                str(tmp_path),
            ]
        )
        == 2
    )
    error = capsys.readouterr().err
    assert "kffractbias: error:" in error
    assert str(bed.resolve()) in error and "gzip" in error
    assert "Compressed file ended" in error
    assert not (tmp_path / "kffractbias.summary.json").exists()


def test_corrupt_anchor_stream_preserves_results_and_allows_rerun(tmp_path, capsys):
    target = write(tmp_path / "target.bed", "chr1\t0\t3\tt1\n")
    query = write(tmp_path / "query.bed", "chrA\t0\t3\tq1\n")
    anchors = write(tmp_path / "pairs", "t1\tq1\n")
    output = tmp_path / "out"
    args = [
        "calculate",
        "--target-bed",
        str(target),
        "--query-bed",
        str(query),
        "--output-dir",
        str(output),
        "--no-plot",
        "--window-size",
        "1",
        "--synteny",
    ]
    assert main([*args, str(anchors)]) == 0
    previous = {p: p.read_bytes() for p in output.glob("kffractbias.*")}
    assert len(previous) == 3
    capsys.readouterr()

    compressed = tmp_path / "pairs.gz"
    valid = gzip.compress(anchors.read_bytes())
    # The first member passes auto-detection. The next has a reserved DEFLATE block type.
    compressed.write_bytes(valid + valid[:10] + b"\x07" + bytes(8))
    for entry, prefix in [(main, []), (locuskit_main, ["fractbias"])]:
        assert entry([*prefix, *args, str(compressed)]) == 2
        captured = capsys.readouterr()
        assert not captured.out
        assert "kffractbias: error:" in captured.err and "gzip" in captured.err
        assert str(compressed.resolve()) in captured.err
        assert "Traceback" not in captured.err and ".staging-" not in captured.err
        assert not list(output.glob(".kffractbias.staging-*"))
        assert {p: p.read_bytes() for p in previous} == previous

    compressed.write_bytes(valid)
    assert locuskit_main(["fractbias", *args, str(compressed)]) == 0
    for path, data in previous.items():
        if path.suffix == ".tsv":
            assert path.read_bytes() == data


@pytest.mark.parametrize("compressed", [False, True])
def test_validate_identifies_invalid_utf8_in_annotation(tmp_path, capsys, compressed):
    cds = write(tmp_path / "genes.fa", ">t1\nATG\n")
    gff = tmp_path / ("genes.gff.gz" if compressed else "genes.gff")
    gff.write_bytes(gzip.compress(b"\xff") if compressed else b"\xff")
    args = [
        "fractbias",
        "validate",
        "--target-cds",
        str(cds),
        "--target-gff",
        str(gff),
        "--query-cds",
        str(cds),
        "--query-gff",
        str(gff),
    ]
    assert locuskit_main(args) == 2
    error = capsys.readouterr().err
    assert "kffractbias: error:" in error and "UTF-8" in error
    assert str(gff) in error and "invalid start byte" in error


@pytest.mark.parametrize("option", ["--manifest", "--output-dir"])
def test_unresolvable_home_is_an_argument_error(capsys, monkeypatch, option):
    def fail_expansion(path):
        raise RuntimeError("Could not determine home directory.")

    monkeypatch.setattr(Path, "expanduser", fail_expansion)
    value = "~unknown/files"
    with pytest.raises(SystemExit) as caught:
        main(["report", option, value])
    assert caught.value.code == 2
    error = capsys.readouterr().err
    assert f"argument {option}" in error and value in error
    assert "Could not determine home directory" in error


def test_input_path_must_resolve_through_existing_directories(tmp_path, capsys):
    manifest = write(tmp_path / "manifest.tsv", "invalid\n")
    missing = tmp_path / "missing" / ".." / manifest.name
    with pytest.raises(SystemExit) as caught:
        locuskit_main(
            ["fractbias", "report", "--manifest", str(missing), "--output-dir", str(tmp_path)]
        )
    assert caught.value.code == 2
    assert f"argument --manifest: file not found: {missing}" in capsys.readouterr().err


@pytest.mark.parametrize("kind", ["directory", "loop"])
def test_invalid_input_path_reports_the_option_and_cause(tmp_path, capsys, kind):
    path = tmp_path / "manifest"
    if kind == "directory":
        path.mkdir()
        reason = "not a regular file"
    else:
        path.symlink_to(path.name)
        reason = "cannot access"
    with pytest.raises(SystemExit) as caught:
        main(["report", "--manifest", str(path), "--output-dir", str(tmp_path)])
    assert caught.value.code == 2
    error = capsys.readouterr().err
    assert "argument --manifest" in error and reason in error and str(path) in error


@pytest.mark.parametrize(
    ("contents", "cause"), [(b"\xff", UnicodeDecodeError), (b"{", json.JSONDecodeError)]
)
def test_report_identifies_unreadable_plot_config(tmp_path, capsys, contents, cause):
    manifest = write(
        tmp_path / "report.tsv",
        "analysis_id\tspecies\texpected_copies\ttarget_bed\tquery_bed\tsynteny_file\n"
        "a\tA\t1\tt.bed\tq.bed\tpairs\n",
    )
    config = tmp_path / "style.json"
    config.write_bytes(contents)
    with pytest.raises(ValueError) as caught:
        comparison_report(manifest, tmp_path, plot_config_file=config)
    assert isinstance(caught.value.__cause__, cause)
    assert str(config) in str(caught.value)

    args = ["report", "--manifest", str(manifest), "--output-dir", str(tmp_path)]
    assert main([*args, "--plot-config", str(config)]) == 2
    error = capsys.readouterr().err
    assert f"kffractbias: error: {caught.value.__cause__}" in error
    assert f"(check --plot-config {config.resolve()} for valid UTF-8 JSON)" in error


@pytest.mark.parametrize(
    "failure",
    [
        UnicodeDecodeError("utf-8", b"\xff", 0, 1, "invalid start byte"),
        json.JSONDecodeError("Unexpected value", "?", 0),
    ],
)
def test_report_does_not_blame_plot_config_for_other_errors(tmp_path, capsys, monkeypatch, failure):
    def fail_manifest(path):
        raise failure

    monkeypatch.setattr("kffractbias.comparison.read_manifest", fail_manifest)
    manifest = write(tmp_path / "report.tsv", "")
    config = write(tmp_path / "style.json", "{}")
    args = ["fractbias", "report", "--manifest", str(manifest), "--output-dir", str(tmp_path)]
    assert locuskit_main([*args, "--plot-config", str(config)]) == 2
    assert capsys.readouterr().err.strip() == f"kffractbias: error: {failure}"


@pytest.mark.parametrize(
    ("option", "value"),
    (
        ("--window-size", "0"),
        ("--step-size", "-1"),
        ("--max-output-rows", "0"),
        ("--exclude-seqid-regex", "["),
    ),
)
def test_calculate_rejects_invalid_analysis_options_during_parsing(option, value):
    parser = build_parser()
    with pytest.raises(SystemExit) as caught:
        parser.parse_args(
            [
                "calculate",
                "--synteny",
                __file__,
                "--target-bed",
                __file__,
                "--query-bed",
                __file__,
                option,
                value,
            ]
        )
    assert caught.value.code == 2
