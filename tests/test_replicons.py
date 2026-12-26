import gzip

import pytest

from locuskit.cli import main
from locuskit.context import read_context, validate_context
from locuskit.loci import LOCUS_COLUMNS, REPLICON_COLUMNS, Locus, read_loci
from locuskit.neighbors import extract
from locuskit.replicons import locus_span


def test_header_determines_version_even_without_a_circular_locus(tmp_path, capsys):
    from locuskit.context import CIRCULAR_COLUMNS, ContextRow
    from locuskit.tables import write_table

    path = tmp_path / "context.tsv"
    missing = ContextRow("focal", "x", "s", window=1, status="annotation_missing")
    for rows in ([], [missing.cells(extended=True)]):
        write_table(path, CIRCULAR_COLUMNS, rows, [])
        assert main(["validate", "--in_file", str(path)]) == 0
        assert "context v2" in capsys.readouterr().out
    write_table(path, (*LOCUS_COLUMNS, "topology"), [], [])
    with pytest.raises(ValueError, match="incomplete replicon columns") as error:
        read_loci(path)
    assert str(error.value).startswith(f"{path}:1: ")


@pytest.mark.parametrize(
    ("metadata", "reason"),
    [
        ("unknown\t10\t3-4", "invalid replicon columns"),
        ("linear\t0\t3-4", "length must be at least 1"),
        ("linear\t10\t3", "invalid locus intervals"),
        ("linear\t10\tx-4", "start must be an integer"),
        ("linear\t10\t4-3", "Interval 4-3 outside replicon"),
        ("linear\t10\t3-11", "interval outside replicon"),
        ("linear\t10\t3-5", "inconsistent locus span"),
        ("linear\t11\t3-4", "inconsistent replicon metadata"),
    ],
)
def test_extended_locus_reports_offending_line(tmp_path, metadata, reason):
    path = tmp_path / "loci.tsv.gz"
    header = "\t".join(LOCUS_COLUMNS + REPLICON_COLUMNS)
    with gzip.open(path, "wt", newline="\r\n") as stream:
        stream.write(f"{header}\nA\tx\ta\tc\t1\t2\t+\tlinear\t10\t1-2\n\n")
        stream.write(f"A\tx\tb\tc\t3\t4\t+\t{metadata}\n")
    with pytest.raises(ValueError) as error:
        read_loci(path)
    assert str(error.value).startswith(f"{path}:4: {reason}")


def test_physical_copies_wrap_and_validate(tmp_path):
    gff = tmp_path / "a.gff"
    gff.write_text(
        "".join(
            f"c\t.\tgene\t{a}\t{b}\t.\t{s}\t.\tID={g}\n"
            for g, a, b, s in [
                ("rpl2a", 90, 103, "+"),
                ("trnH", 4, 7, "-"),
                ("psbA", 20, 30, "+"),
                ("rpl2b", 43, 55, "-"),
            ]
        )
    )
    (tmp_path / "manifest").write_text("species_id\tassembly_id\tgff\ns\ta\ta.gff\n")
    rep = tmp_path / "rep"
    rep.write_text("species_id\tassembly_id\tseqid\tlength\ttopology\ns\ta\tc\t100\tcircular\n")
    locus = tmp_path / "locus"
    args = [
        "loci",
        "--manifest_tsv",
        str(tmp_path / "manifest"),
        "--replicons_tsv",
        str(rep),
        "--out_file",
        str(locus),
    ]
    assert main(args) == 0
    assert "90-100,1-3" in locus.read_text()
    (tmp_path / "focal").write_text("gene\tspecies\ntrnH\ts\n")
    ctx = tmp_path / "ctx"
    assert (
        main(
            [
                "neighbors",
                "--focal_tsv",
                str(tmp_path / "focal"),
                "--loci_tsv",
                str(locus),
                "--out_file",
                str(ctx),
                "--window",
                "10",
            ]
        )
        == 0
    )
    rows = read_context(ctx)
    assert [(r.offset, r.neighbor_id) for r in rows[1:]] == [
        (-1, "psbA"),
        (1, "rpl2a"),
        (2, "rpl2b"),
    ]
    assert (rows[0].observed_upstream, rows[0].observed_downstream) == (1, 2)
    assert all(r.circular_length == 100 for r in rows)
    before = locus.read_bytes()
    rep.write_text(rep.read_text().replace("circular", "linear"))
    assert main(args) == 2 and locus.read_bytes() == before


@pytest.mark.parametrize("strand", ["+", "-"])
def test_circular_windows_check_wrap_and_downstream_tie(strand):
    loci = [Locus("s", "asm", gene, "ctg", i, i, strand, 100) for i, gene in enumerate("abcd", 1)]
    a, b, c, d = loci
    other = extract({"c": "s"}, loci, 1)
    full = extract({"a": "s"}, loci, 2)
    assert [r.neighbor_id for r in full if r.offset == 2] == ["c"]
    validate_context(full + other)

    # Crossing the origin from a must reach d before c.
    with pytest.raises(ValueError, match="a: offsets contradict"):
        validate_context(extract({"a": "s"}, [a, b, c], 1) + other)

    # A two-locus circle puts its only neighbor downstream. More known
    # loci contradict that coverage even when the downstream rank is right.
    downstream = b if strand == "+" else d
    pair = extract({"a": "s"}, [a, downstream], 1)
    validate_context(pair)
    with pytest.raises(ValueError, match="a: .*coverage"):
        validate_context(pair + other)


def test_span_parts_follow_strand_and_reject_extra_turn():
    assert locus_span({(90, 100), (1, 5), (9, 11)}, 100, "circular", "-") == (
        90,
        111,
        "9-11,1-5,90-100",
    )
    assert locus_span({(30, 35), (42, 45)}, 100, "linear", "+") == (30, 45, "30-35,42-45")
    with pytest.raises(ValueError):
        locus_span({(80, 180)}, 100, "circular", "+")


def test_multipart_cds_annotation_keeps_physical_segments(tmp_path):
    from kffractbias.io import annotation_locus_order

    gff = tmp_path / "split.gff"
    gff.write_text(
        "c\t.\tgene\t1\t100\t.\t+\t.\tID=A\n"
        "c\t.\tCDS\t1\t6\t.\t+\t0\tID=p;Parent=A\n"
        "c\t.\tCDS\t94\t100\t.\t+\t0\tID=p;Parent=A\n"
    )
    parts = {}
    genes = annotation_locus_order(gff, feature="CDS", attribute="ID", intervals_by_locus=parts)
    assert [g.gene_id for g in genes] == ["A"]
    assert parts == {"A": {(1, 6), (94, 100)}}
