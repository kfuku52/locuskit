"""Input diagnostics and output safety for the neighborhood and interchange commands."""

import csv
import gzip
import os
import zlib
from pathlib import Path
from threading import Event
from unittest.mock import Mock

import pytest

from locuskit import neighbors
from locuskit.cli import main
from locuskit.context import CIRCULAR_COLUMNS, COLUMNS, ContextRow, read_context, write_context
from locuskit.loci import read_focals
from locuskit.proteins import _copy_proteins
from locuskit.tables import open_table, open_text, write_table

LEGACY = (
    "node_name\tspecies\tdirection\toffset\tneighbor_gene\tgroup_id\tgroup_size\n"
    "a\tA\tdownstream\t1\tb\tgrp\t1\n"
)
LATE_INVALID_UTF8 = b"\n" * 16384 + b"\xff"


def _batch(directory: Path, outputs: list[str], genes: str = "abc") -> list[str]:
    loci = directory / "loci.tsv"
    loci.write_text(
        "species_id\tassembly_id\tgene_id\tseqid\tstart\tend\tstrand\n"
        "A\tx\ta\tchr\t1\t2\t+\nA\tx\tb\tchr\t3\t4\t+\n"
    )
    manifest = directory / "jobs.tsv"
    rows = ["focal_tsv\tout_file\n"]
    for gene, output in zip(genes, outputs, strict=True):
        (directory / f"{gene}.tsv").write_text(f"gene\tspecies\n{gene}\tA\n")
        rows.append(f"{gene}.tsv\t{output}\n")
    manifest.write_text("".join(rows))
    return ["neighbors-batch", "--manifest_tsv", str(manifest), "--loci_tsv", str(loci)]


@pytest.mark.parametrize(
    ("filename", "bad_row", "line", "reason"),
    [
        ("b.tsv", "x\tbad species", 4, "species must be a nonempty identifier"),
        ("loci.tsv", "A\tx\tc\tchr\t0\t9\t+", 5, "start must be at least 1"),
        ("hits.tsv", "x\ty\t-1", 3, "hit evalue must be a finite nonnegative E-value"),
    ],
)
def test_batch_reports_physical_input_line(tmp_path, capsys, filename, bad_row, line, reason):
    args = _batch(tmp_path, ["one.tsv", "two.tsv", "three.tsv"])
    hits = tmp_path / "hits.tsv"
    hits.write_text("a\tb\t0\n")
    source = tmp_path / filename
    source.write_text(f"{source.read_text()}\n{bad_row}\n", newline="\r\n")

    assert main([*args, "--hits_tsv", str(hits)]) == 2
    assert capsys.readouterr().err.startswith(f"locuskit: {source}:{line}: {reason}")
    assert not (tmp_path / "one.tsv").exists()


@pytest.mark.parametrize(
    ("option", "filename", "data", "reason"),
    [
        ("--groups_tsv", "groups.tsv.gz", b"plain text", "invalid gzip"),
        (
            "--groups_tsv",
            "groups.tsv",
            b"species_id\tgene_id\tgroup_id\nA\ta\tx\n" + LATE_INVALID_UTF8,
            "invalid UTF-8",
        ),
        ("--hits_tsv", "hits.tsv.gz", gzip.compress(b"a\tb\t0\n")[:-1], "truncated gzip"),
        ("--hits_tsv", "hits.tsv", b"a\tb\t0\n" + LATE_INVALID_UTF8, "invalid UTF-8"),
    ],
    ids=["groups-gzip", "groups-utf8", "hits-truncated", "hits-utf8"],
)
def test_batch_reports_damaged_input(tmp_path, capsys, option, filename, data, reason):
    args = _batch(tmp_path, ["one.tsv", "two.tsv"], genes="ab")
    source = tmp_path / filename
    source.write_bytes(data)
    first = tmp_path / "one.tsv"
    first.write_bytes(b"prior")

    assert main([*args, option, str(source)]) == 2
    assert capsys.readouterr().err.startswith(f"locuskit: {source}: {reason}")
    assert first.read_bytes() == b"prior"
    assert not (tmp_path / "two.tsv").exists()


def test_table_row_error_precedes_truncated_gzip_trailer(tmp_path):
    path = tmp_path / "focals.tsv.gz"
    path.write_bytes(gzip.compress(b"gene\tspecies\na\tA\n\nbad\n")[:-1])
    with open_table(path, ("gene", "species")) as (_, rows):
        assert next(rows) == {"gene": "a", "species": "A"}
        with pytest.raises(ValueError, match="expected 2 columns") as error:
            next(rows)
        assert str(error.value).startswith(f"{path}:4:")


def test_oversized_focal_field_keeps_csv_error(tmp_path):
    path = tmp_path / "focals.tsv"
    path.write_text("gene\tspecies\n\n" + "g" * (csv.field_size_limit() + 1) + "\tA\n")
    with pytest.raises(csv.Error, match="field larger") as error:
        read_focals(path)
    assert str(error.value).startswith(f"{path}:3: ")


@pytest.mark.parametrize(
    "filename, error", [("focals.tsv", ValueError), ("focals.tsv.gz", EOFError)]
)
def test_open_table_leaves_consumer_errors_unchanged(tmp_path, filename, error):
    path = tmp_path / filename
    data = b"gene\tspecies\na\tA\n"
    path.write_bytes(gzip.compress(data) if path.suffix == ".gz" else data)
    with pytest.raises(error, match="^consumer error$"):
        with open_table(path, ("gene", "species")) as (_, rows):
            next(rows)
            raise error("consumer error")


@pytest.mark.parametrize(
    ("field", "value", "reason"),
    [
        ("schema_version", "1", "unsupported context schema version"),
        ("focal_id", "bad id", "focal_id must be a nonempty identifier"),
        ("window", "two", "window must be an integer"),
        ("evalue_cutoff", "nan", "evalue_cutoff must be a finite nonnegative E-value"),
        ("circular_length", "0", "circular_length must be at least 1"),
    ],
)
def test_context_parse_error_after_blank_line(tmp_path, field, value, reason):
    path = tmp_path / "context.tsv.gz"
    row = {
        "schema_version": "2",
        "record_type": "focal",
        "species_id": "A",
        "status": "locus_missing",
    }
    with gzip.open(path, "wt", newline="") as stream:
        writer = csv.DictWriter(stream, CIRCULAR_COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerow(dict(row, focal_id="a"))
        stream.write("\r\n")
        writer.writerow({**row, "focal_id": "b", field: value})
    with pytest.raises(ValueError) as error:
        read_context(path)
    assert str(error.value).startswith(f"{path}:4: {reason}")


@pytest.mark.parametrize("extended", [False, True])
def test_conflicting_missing_statuses_preserve_export(tmp_path, capsys, extended):
    path = tmp_path / ("v2.tsv.gz" if extended else "v1.tsv")
    columns = CIRCULAR_COLUMNS if extended else COLUMNS
    output = tmp_path / "legacy.tsv"
    output.write_bytes(b"previous export")
    absent = ContextRow("focal", "gene_a", "alpha", window=1, status="annotation_missing")
    missing = ContextRow("focal", "gene_b", "alpha", window=1, status="locus_missing")
    for rows in ([absent, missing], [missing, absent]):
        write_table(path, columns, [r.cells(extended) for r in rows], [])
        for command in (["validate"], ["export-legacy", "--out_file", str(output)]):
            assert main([*command, "--in_file", str(path)]) == 2
            assert capsys.readouterr().err == (
                f"locuskit: {path}: Species 'alpha' cannot have both annotation_missing "
                "(focal 'gene_a') and locus_missing (focal 'gene_b')\n"
            )
        assert output.read_bytes() == b"previous export"


@pytest.mark.parametrize(
    "second",
    [
        "new/../c.tsv",  # A different job's input.
        "new/../loci.tsv",
        "new/../first.tsv",
        "new/../hardlink",
        "new/../symlink",
        "new/../other.tsv",  # 'new' itself is the last output.
        "symlink/child.tsv",
    ],
)
def test_batch_rejects_conflicts_before_replacing_any_table(tmp_path, second, capsys):
    last = "new" if second == "new/../other.tsv" else "third.tsv"
    args = _batch(tmp_path, ["first.tsv", second, last])
    first = tmp_path / "first.tsv"
    first.write_bytes(b"prior result")
    (tmp_path / "hardlink").hardlink_to(first)
    (tmp_path / "symlink").symlink_to("absent")
    before = {p: p.read_bytes() for p in tmp_path.iterdir() if p.is_file()}

    assert main([*args, "--jobs", "2"]) == 2
    assert capsys.readouterr().err.startswith("locuskit:")
    assert set(tmp_path.iterdir()) == {*before, tmp_path / "symlink"}
    assert (tmp_path / "symlink").readlink() == Path("absent")
    assert first.samefile(tmp_path / "hardlink")
    assert {p: p.read_bytes() for p in before} == before


def test_batch_replaces_distinct_outputs_through_directory_aliases(tmp_path):
    directory = tmp_path / "actual/sub"
    directory.mkdir(parents=True)
    (tmp_path / "link").symlink_to(directory)
    outputs = ["new/../first.tsv", "link/../nested/b.tsv.gz", "new/sub/c.tsv"]
    args = _batch(tmp_path, outputs)
    first = tmp_path / "first.tsv"
    first.write_bytes(b"prior result")
    assert main([*args, "--jobs", "2"]) == 0
    expected = [first, tmp_path / "actual/nested/b.tsv.gz", tmp_path / "new/sub/c.tsv"]
    for name, dest, gene in zip(outputs, expected, "abc", strict=True):
        assert (tmp_path / name).samefile(dest)
        assert read_context(dest)[0].focal_id == gene


def test_loci_protects_indirect_gff_through_missing_directory(tmp_path, capsys):
    source = tmp_path / "genes.gff"
    original = b"chr\t.\tgene\t1\t2\t.\t+\t.\tID=a\n"
    source.write_bytes(original)
    manifest = tmp_path / "genomes.tsv"
    manifest.write_text("species_id\tassembly_id\tgff\nA\tx\tgenes.gff\n")
    alias = tmp_path / "GENES.GFF"
    if not alias.exists():
        alias.hardlink_to(source)
    output = tmp_path / "missing" / ".." / alias.name
    assert main(["loci", "--manifest_tsv", str(manifest), "--out_file", str(output)]) == 2
    assert "input" in capsys.readouterr().err
    assert source.read_bytes() == original
    assert alias.samefile(source)
    assert not (tmp_path / "missing").exists()


@pytest.mark.parametrize("kind", ["fifo", "symlink"])
def test_import_never_replaces_special_destination(tmp_path, kind, capsys):
    legacy = tmp_path / "legacy.tsv"
    legacy.write_text(LEGACY)
    dest = tmp_path / "dest"
    if kind == "fifo":
        os.mkfifo(dest)
    else:
        dest.symlink_to("absent")
    output = tmp_path / "missing/../dest"
    assert main(["import-legacy", "--in_file", str(legacy), "--out_file", str(output)]) == 2
    assert capsys.readouterr().err.startswith("locuskit:")
    assert dest.is_fifo() if kind == "fifo" else dest.readlink() == Path("absent")
    assert legacy.read_text() == LEGACY
    assert not (tmp_path / "missing").exists()


def test_interchange_stages_in_actual_parent_and_replaces_gzip(tmp_path):
    legacy = tmp_path / "legacy.tsv"
    legacy.write_text(LEGACY)
    directory = tmp_path / "actual/sub"
    directory.mkdir(parents=True)
    (tmp_path / "link").symlink_to(directory)
    output = tmp_path / "link/../sub/context.tsv.gz"
    dest = directory / output.name
    dest.write_bytes(b"old context")
    assert main(["import-legacy", "--in_file", str(legacy), "--out_file", str(output)]) == 0
    assert [row.focal_id for row in read_context(dest)] == ["a", "a"]
    # A valid basename shouldn't need space for a temporary prefix and suffix.
    projected = tmp_path / ("x" * 240 + ".tsv.gz")
    projected.write_bytes(b"old export")
    assert main(["export-legacy", "--in_file", str(output), "--out_file", str(projected)]) == 0
    assert gzip.decompress(projected.read_bytes()).decode() == LEGACY
    assert list(directory.iterdir()) == [dest]
    assert legacy.read_text() == LEGACY


@pytest.mark.parametrize(
    ("data", "reason", "error"),
    [
        # Valid gzip header followed by a DEFLATE block with reserved type 3.
        (gzip.compress(b"")[:10] + b"\x07" + bytes(8), "invalid gzip", zlib.error),
        (gzip.compress(b">other\nXX\n")[:-1], "truncated gzip", EOFError),
        (gzip.compress(b">other\nXX\n" + LATE_INVALID_UTF8), "invalid UTF-8", UnicodeDecodeError),
    ],
    ids=["deflate", "truncated", "utf8"],
)
def test_damaged_later_protein_input_preserves_output(tmp_path, capsys, data, reason, error):
    aliases = tmp_path / "aliases.tsv"
    aliases.write_text("protein_id\tgene_id\npep\ta\n")
    first = tmp_path / "first.faa"
    first.write_text(">pep\nMA\n")
    damaged = tmp_path / "bad.faa.gz"
    damaged.write_bytes(data)
    with open_text(damaged) as stream, pytest.raises(error) as cause:
        stream.readlines()
    output = tmp_path / "out.faa.gz"
    output.write_bytes(gzip.compress(b">old\nMK\n"))
    before = {p: p.read_bytes() for p in tmp_path.iterdir()}
    args = [
        "map-proteins",
        "--protein_fasta",
        str(first),
        "--protein_fasta",
        str(damaged),
        "--aliases_tsv",
        str(aliases),
        "--out_file",
        str(output),
    ]
    assert main(args) == 2
    message = capsys.readouterr().err
    assert message.startswith(f"locuskit: {damaged}: {reason}")
    assert str(cause.value) in message
    assert {p: p.read_bytes() for p in tmp_path.iterdir()} == before


def test_protein_write_error_is_not_an_input_error(tmp_path):
    source = tmp_path / "proteins.faa.gz"
    source.write_bytes(gzip.compress(b" >pep \r\n \t\r\n XX \r\n"))
    output = Mock()
    error = zlib.error("write failed")
    output.write.side_effect = [None, error]
    with pytest.raises(zlib.error) as caught:
        _copy_proteins(source, output, {"pep"}, set())
    assert caught.value is error
    output.write.assert_called_with("XX\n")


@pytest.mark.parametrize("fail_second", [False, True])
def test_batch_refills_after_each_ordered_write(tmp_path, monkeypatch, capsys, fail_second):
    outputs = [tmp_path / name for name in ("one.tsv", "two.tsv", "three.tsv.gz", "four.tsv")]
    args = _batch(tmp_path, [p.name for p in outputs], genes="abcd")
    assert main(args) == 0
    expected = [p.read_bytes() for p in outputs]
    for output in outputs:
        output.write_bytes(b"prior")

    third_done = Event()
    submitted = []
    written = []
    compute = neighbors._family_context

    class CheckedPool(neighbors.ThreadPoolExecutor):
        def submit(self, fn, focals):
            assert len(submitted) - len(written) < 2
            submitted.append(next(iter(focals)))
            future = super().submit(fn, focals)
            if "c" in focals:
                future.add_done_callback(lambda _: third_done.set())
            return future

    def hold_second(focals, **kwargs):
        if "b" in focals:
            assert third_done.wait(timeout=10), "third job blocked behind the second"
            if fail_second:
                raise ValueError("second family failed")
        return compute(focals, **kwargs)

    def record_write(path, rows, inputs):
        write_context(path, rows, inputs)
        written.append(path)

    monkeypatch.setattr(neighbors, "ThreadPoolExecutor", CheckedPool)
    monkeypatch.setattr(neighbors, "_family_context", hold_second)
    monkeypatch.setattr(neighbors, "write_context", record_write)
    assert main([*args, "--jobs", "2"]) == (2 if fail_second else 0)
    if fail_second:
        assert "second family failed" in capsys.readouterr().err
        expected[1:] = [b"prior"] * 3
    assert submitted == list("abc" if fail_second else "abcd")
    assert written == (outputs[:1] if fail_second else outputs)
    assert [p.read_bytes() for p in outputs] == expected


@pytest.mark.parametrize("jobs", [1, 2])
def test_batch_replace_failure_preserves_failed_and_later_tables(
    tmp_path, monkeypatch, capsys, jobs
):
    outputs = [tmp_path / f"{i}.tsv" for i in range(3)]
    args = _batch(tmp_path, [p.name for p in outputs])
    for output in outputs:
        output.write_bytes(b"prior")
    before = set(tmp_path.iterdir())
    replace = os.replace

    def fail_second(source, target):
        if Path(target).samefile(outputs[1]):
            raise OSError("replace failed")
        replace(source, target)

    monkeypatch.setattr(os, "replace", fail_second)
    assert main([*args, "--jobs", str(jobs)]) == 2
    assert "replace failed" in capsys.readouterr().err
    assert [r.focal_id for r in read_context(outputs[0])] == ["a", "a"]
    assert [p.read_bytes() for p in outputs[1:]] == [b"prior", b"prior"]
    assert set(tmp_path.iterdir()) == before


def test_input_link_appearing_during_write_is_preserved(tmp_path):
    source = tmp_path / "source"
    source.write_bytes(b"original")
    output = tmp_path / "out"

    def rows():
        yield ("a",)
        output.hardlink_to(source)

    with pytest.raises(ValueError):
        write_table(output, ("id",), rows(), [source])
    assert output.samefile(source)
    assert source.read_bytes() == b"original"
    assert set(tmp_path.iterdir()) == {source, output}
