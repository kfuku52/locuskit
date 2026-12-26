"""Named output safety for the neighborhood and interchange commands."""

import gzip
import os
from pathlib import Path

import pytest

from locuskit.cli import main
from locuskit.context import read_context
from locuskit.tables import write_table

LEGACY = (
    "node_name\tspecies\tdirection\toffset\tneighbor_gene\tgroup_id\tgroup_size\n"
    "a\tA\tdownstream\t1\tb\tgrp\t1\n"
)


def _batch(directory: Path, outputs: list[str]) -> list[str]:
    loci = directory / "loci.tsv"
    loci.write_text(
        "species_id\tassembly_id\tgene_id\tseqid\tstart\tend\tstrand\n"
        "A\tx\ta\tchr\t1\t2\t+\nA\tx\tb\tchr\t3\t4\t+\n"
    )
    manifest = directory / "jobs.tsv"
    rows = ["focal_tsv\tout_file\n"]
    for gene, output in zip("abc", outputs, strict=True):
        (directory / f"{gene}.tsv").write_text(f"gene\tspecies\n{gene}\tA\n")
        rows.append(f"{gene}.tsv\t{output}\n")
    manifest.write_text("".join(rows))
    return ["neighbors-batch", "--manifest_tsv", str(manifest), "--loci_tsv", str(loci)]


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


def test_invalid_deflate_in_later_protein_input_preserves_output(tmp_path, capsys):
    aliases = tmp_path / "aliases.tsv"
    aliases.write_text("protein_id\tgene_id\npep\ta\n")
    first = tmp_path / "first.faa"
    first.write_text(">pep\nMA\n")
    damaged = tmp_path / "bad.faa.gz"
    # Valid gzip header followed by a DEFLATE block with reserved type 3.
    damaged.write_bytes(gzip.compress(b"")[:10] + b"\x07" + bytes(8))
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
    assert capsys.readouterr().err.startswith("locuskit:")
    assert {p: p.read_bytes() for p in tmp_path.iterdir()} == before


def test_batch_replace_failure_preserves_failed_and_later_tables(tmp_path, monkeypatch, capsys):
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
    assert main(args) == 2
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
