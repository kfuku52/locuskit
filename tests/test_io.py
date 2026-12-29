import gzip
import hashlib
import zlib
from pathlib import Path
from urllib.parse import quote

import pytest

from kffractbias.io import (
    Gene,
    annotation_locus_order,
    annotation_to_genes,
    open_text,
    read_bed,
    read_fasta_ids,
    read_jcvi_pairs,
    read_synmap_pairs,
    sha256_file,
    write_bed,
)
from kffractbias.jcvi import prepare_genome


def write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


def test_write_bed_gzip_round_trip(tmp_path):
    genes = (Gene("chr1", 0, 3, "gα", "-"), Gene("chr2", 5, 10, "g2"))
    plain = tmp_path / "genes.bed"
    compressed = tmp_path / "genes.bed.gz"
    write_bed(genes, plain)
    write_bed(iter(genes), str(compressed))
    assert gzip.decompress(compressed.read_bytes()) == plain.read_bytes()
    assert read_bed(compressed) == genes


def test_sha256_file_hashes_exact_raw_bytes_through_symlink(tmp_path):
    raw = gzip.compress(bytes(range(256)) * 4096, compresslevel=0)
    source = tmp_path / "input.gz"
    source.write_bytes(raw)
    link = tmp_path / "link.gz"
    link.symlink_to(source)
    expected = hashlib.sha256(raw).hexdigest()
    assert sha256_file(source) == expected
    assert sha256_file(str(link)) == expected


@pytest.mark.parametrize(
    ("contents", "cause"),
    [
        (b"plain text", gzip.BadGzipFile),
        (gzip.compress(b"")[:10] + b"\x07" + bytes(8), zlib.error),
        (gzip.compress(b"chr1\t0\t3\tg1\n")[:-1], EOFError),
    ],
)
def test_gzip_read_error_includes_path_and_reason(tmp_path, contents, cause):
    path = tmp_path / "input.bed.gz"
    path.write_bytes(contents)
    with pytest.raises(ValueError, match="gzip") as caught:
        read_bed(path)
    assert str(path) in str(caught.value)
    assert isinstance(caught.value.__cause__, cause)
    assert str(caught.value.__cause__) in str(caught.value)


def test_open_text_leaves_consumer_errors_alone(tmp_path):
    path = write(tmp_path / "input.bed", "chr1\t0\t3\tg1\n")
    with pytest.raises(EOFError, match="consumer"):
        with open_text(path) as handle:
            assert handle.read() == path.read_text()
            raise EOFError("consumer")


def test_annotation_mapping_detects_feature_and_attribute(tmp_path):
    fasta = write(tmp_path / "genes.fa", ">tx1\nATG\n>tx2\nATG\n")
    gff = write(
        tmp_path / "genes.gff3",
        "##gff-version 3\n"
        "chr1\ttest\tgene\t1\t30\t.\t+\t.\tID=g1\n"
        "chr1\ttest\tmRNA\t1\t12\t.\t+\t.\tID=tx%31;Parent=g1\n"
        "chr1\ttest\tmRNA\t20\t30\t.\t-\t.\tID=tx2;Parent=g1\n"
        "##FASTA\n>chr1\nATG\n",
    )
    mapping = annotation_to_genes(gff, read_fasta_ids(fasta))
    assert mapping.feature == "mRNA"
    assert mapping.attribute == "ID"
    assert mapping.matched_gene_count == 2
    assert [(gene.gene_id, gene.start, gene.end) for gene in mapping.genes] == [
        ("tx1", 0, 12),
        ("tx2", 19, 30),
    ]


def test_gff3_terminal_apostrophe_keeps_gene_loci_distinct(tmp_path):
    fasta = write(tmp_path / "cds.fa", ">t1\nATG\n>t2\nATGATG\n>t3\nATG\n")
    gff = write(
        tmp_path / "genes.gff3",
        "##gff-version 3\n"
        "chr1\ttest\tgene\t1\t3\t.\t+\t.\tID=gene-TIL\n"
        "chr1\ttest\tmRNA\t1\t3\t.\t+\t.\tID=t1;Parent=gene-TIL\n"
        "chr2\ttest\tgene\t1\t6\t.\t-\t.\tID=gene-TIL'\n"
        "chr2\ttest\tmRNA\t1\t6\t.\t-\t.\tID=t2;Parent=gene-TIL'\n"
        "chr2\ttest\tmRNA\t1\t3\t.\t-\t.\tID=t3;Parent=gene-TIL%27\n",
    )
    prepared = prepare_genome("literal", fasta, gff, tmp_path, isoform_policy="longest")
    assert prepared.mapping.locus_by_id == {"t1": "gene-TIL", "t2": "gene-TIL'", "t3": "gene-TIL'"}
    assert read_fasta_ids(prepared.cds_path) == {"t1", "t2"}
    assert prepared.mapping.collapsed_isoform_count == 1


def test_gff3_only_exact_fasta_directive_ends_annotation(tmp_path):
    gff = write(
        tmp_path / "genes.gff3",
        "##gff-version 3\n"
        "##FASTA-example is a comment\n"
        "chr1\ttest\tgene\t1\t3\t.\t+\t.\tID=g1\n"
        "##FASTA\n>chr1\nATG\n",
    )
    expected = (Gene("chr1", 0, 3, "g1", "+"),)
    assert annotation_to_genes(gff, {"g1"}, feature="gene", attribute="ID").genes == expected
    assert annotation_locus_order(gff, feature="gene", attribute="ID") == expected


def test_explicit_mapping_resolves_parents_declared_after_cds(tmp_path):
    gff = write(
        tmp_path / "genes.gff3",
        "chr1\ttest\tCDS\t3\t8\t.\t+\t0\tID=c;Parent=t\n"
        "chr1\ttest\tCDS\t13\t18\t.\t+\t0\tID=c;Parent=t\n"
        "chr1\ttest\tmRNA\t2\t19\t.\t+\t.\tID=t;Parent=g\n"
        "chr1\ttest\tgene\t1\t20\t.\t+\t.\tID=g\n",
    )
    mapping = annotation_to_genes(gff, {"t"}, feature="CDS", attribute="Parent")
    assert mapping.genes == (Gene("chr1", 2, 18, "t", "+"),)
    assert mapping.locus_by_id == {"t": "g"}
    assert mapping.unresolved_locus_count == 0


def test_gff_parent_chain_beyond_default_recursion_limit(tmp_path):
    depth = 1_000
    links = "".join(
        f"chr1\tt\tregion\t1\t9\t.\t+\t.\tID=p{i};Parent=p{i + 1}\n" for i in range(depth)
    )
    gff = write(
        tmp_path / "deep.gff3",
        "chr1\tt\tCDS\t2\t7\t.\t+\t0\tID=c;Parent=p0\n"
        + links
        + f"chr1\tt\tgene\t1\t9\t.\t+\t.\tID=p{depth}\n",
    )
    mapping = annotation_to_genes(gff, {"c"}, feature="CDS", attribute="ID")
    assert mapping.genes == (Gene("chr1", 1, 7, "c", "+"),)
    assert mapping.locus_by_id == {"c": f"p{depth}"}
    assert mapping.unresolved_locus_count == 0


def test_gff_parent_cycle_only_fails_when_reachable(tmp_path):
    gff = write(
        tmp_path / "cycle.gff3",
        "chr1\tt\tCDS\t1\t3\t.\t+\t0\tID=ok;Parent=g\n"
        "chr1\tt\tCDS\t4\t6\t.\t+\t0\tID=bad;Parent=a\n"
        "chr1\tt\tregion\t1\t6\t.\t+\t.\tID=a;Parent=g,h,b\n"
        "chr1\tt\tregion\t1\t6\t.\t+\t.\tID=b;Parent=a\n",
    )
    assert annotation_to_genes(gff, {"ok"}).locus_by_id == {"ok": "g"}
    with pytest.raises(ValueError) as caught:
        annotation_to_genes(gff, {"bad"})
    assert str(caught.value) == f"Cyclic GFF parent relationship for 'a' in {gff}"


def test_gff_shared_parents_count_unresolved_per_identifier(tmp_path):
    gff = write(
        tmp_path / "shared.gff3",
        "chr1\tt\tCDS\t1\t3\t.\t+\t0\tID=c1;Parent=a,b\n"
        "chr1\tt\tCDS\t4\t6\t.\t+\t0\tID=c2;Parent=shared\n"
        "chr1\tt\tCDS\t7\t9\t.\t+\t0\tID=c3\n"
        "chr1\tt\tregion\t1\t3\t.\t+\t.\tID=a;Parent=shared\n"
        "chr1\tt\tregion\t1\t3\t.\t+\t.\tID=b;Parent=shared\n"
        "chr1\tt\tregion\t1\t6\t.\t+\t.\tID=shared;Parent=missing\n",
    )
    mapping = annotation_to_genes(gff, {"c1", "c2", "c3"})
    assert mapping.locus_by_id == {"c1": "missing", "c2": "missing", "c3": "c3"}
    assert mapping.unresolved_locus_count == 3


def test_gff_parent_ambiguity_lists_all_distinct_roots(tmp_path):
    gff = write(
        tmp_path / "ambiguous.gff3",
        "chr1\tt\tCDS\t1\t3\t.\t+\t0\tID=c;Parent=a,b\n"
        "chr1\tt\tregion\t1\t3\t.\t+\t.\tID=a;Parent=g2,g1\n"
        "chr1\tt\tregion\t1\t3\t.\t+\t.\tID=b;Parent=g10,g2\n",
    )
    with pytest.raises(ValueError) as caught:
        annotation_to_genes(gff, {"c"})
    assert str(caught.value) == "GFF identifier 'c' maps to multiple gene loci: g1, g10, g2"


def test_full_annotation_locus_order_includes_unsequenced_and_gene_only_loci(tmp_path):
    gff = write(
        tmp_path / "all.gff3",
        "chr10\tt\tmRNA\t1\t30\t.\t+\t.\tID=t3;Parent=g3\n"
        "chr2\tt\tmRNA\t1\t15\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr2\tt\tmRNA\t5\t20\t.\t+\t.\tID=t1b;Parent=g1\n"
        "chr2\tt\tgene\t25\t40\t.\t+\t.\tID=intervening\n"
        "chr2\tt\tmRNA\t50\t60\t.\t-\t.\tID=t2;Parent=g2\n",
    )
    loci = annotation_locus_order(gff, feature="mRNA", attribute="ID")
    assert [(gene.seqid, gene.gene_id, gene.start, gene.end) for gene in loci] == [
        ("chr2", "g1", 0, 20),
        ("chr2", "intervening", 24, 40),
        ("chr2", "g2", 49, 60),
        ("chr10", "g3", 0, 30),
    ]


@pytest.mark.parametrize("seqid,strand", [("chr2", "+"), ("chr1", "-")])
def test_full_locus_order_rejects_incompatible_isoform_intervals(tmp_path, seqid, strand):
    gff = write(
        tmp_path / "bad.gff3",
        "chr1\tt\tmRNA\t1\t10\t.\t+\t.\tID=t1;Parent=g1\n"
        f"{seqid}\tt\tmRNA\t20\t30\t.\t{strand}\t.\tID=t2;Parent=g1\n",
    )
    with pytest.raises(ValueError, match="incompatible annotation intervals"):
        annotation_locus_order(gff, feature="mRNA", attribute="ID")


def test_full_locus_order_resolves_gtf_transcripts(tmp_path):
    gtf = write(
        tmp_path / "all.gtf",
        'chr1\tt\ttranscript\t1\t10\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
        'chr1\tt\ttranscript\t21\t30\t.\t+\t.\tgene_id "g2"; transcript_id "t2";\n',
    )
    assert [
        gene.gene_id
        for gene in annotation_locus_order(gtf, feature="transcript", attribute="transcript_id")
    ] == ["g1", "g2"]


def test_duplicate_fasta_identifiers_are_rejected(tmp_path):
    fasta = write(tmp_path / "genes.fa", ">tx1\nATG\n>tx1 duplicate\nATG\n")
    with pytest.raises(ValueError, match="Duplicate FASTA identifier"):
        read_fasta_ids(fasta)


def test_synmap_parser_accepts_coge_numeric_identifiers(tmp_path):
    synmap = write(
        tmp_path / "synmap.txt",
        "a1_chr1\tchr1||1||2||left_name||1||CDS||101||1||99\t1\t2\t"
        "b2_chrA\tchrA||3||4||right_name||1||CDS||202||1||99\t3\t4\t1e-20\t10\n",
    )
    assert read_synmap_pairs(synmap, {"202"}, {"101"}) == (("202", "101"),)


@pytest.mark.parametrize(
    ("text", "message"),
    (
        ("only-one-column\n", "Expected at least 2 JCVI columns"),
        ("unknown\tq1\t10\n", "does not match one target and one query"),
    ),
)
def test_jcvi_parser_rejects_every_invalid_data_row(tmp_path, text, message):
    anchors = write(tmp_path / "pairs.anchors", f"t1\tq1\t10\n{text}")
    with pytest.raises(ValueError, match=message):
        read_jcvi_pairs(anchors, {"t1"}, {"q1"})


def test_jcvi_parser_rejects_ambiguous_orientation(tmp_path):
    anchors = write(tmp_path / "pairs.anchors", "g1\tg2\t10\n")
    with pytest.raises(ValueError, match="Ambiguous JCVI pair orientation"):
        read_jcvi_pairs(anchors, {"g1", "g2"}, {"g1", "g2"})


@pytest.mark.parametrize(
    "text,line,message",
    [
        (">\nATG\n", 1, "Empty FASTA identifier"),
        ("ATG\n>x\nATG\n", 1, "before first FASTA header"),
        (">x\n>y\nATG\n", 1, "Empty FASTA sequence"),
        (">x\n", 1, "Empty FASTA sequence"),
        (">x\nATX\n", 2, "Invalid nucleotide"),
    ],
)
def test_malformed_fasta_has_path_and_line(tmp_path, text, line, message):
    fasta = write(tmp_path / "invalid.fa", text)
    with pytest.raises(ValueError, match=message) as caught:
        read_fasta_ids(fasta)
    assert f"{fasta}:{line}" in str(caught.value)


def test_wrapped_compressed_iupac_fasta(tmp_path):
    fasta = tmp_path / "cds.fa.gz"
    with gzip.open(fasta, "wt") as handle:
        handle.write(">a description\nacgt\n nryswkmbdhvu\n\n>b\nATG\n")
    assert read_fasta_ids(fasta) == {"a", "b"}


@pytest.mark.parametrize("format", ["gff", "gtf", "cds"])
def test_isoform_policies_and_mapping_counts(tmp_path, format):
    fasta = write(tmp_path / "cds.fa", ">t1\nATG\n>t2\nATGATG\n>t3\nATGATG\n>t4\nATGATG\n")
    lines = []
    for i in range(1, 5):
        locus = "g1" if i <= 2 else "g2"
        if format == "gtf":
            lines.append(
                f'chr1\ttest\ttranscript\t{i * 10}\t{i * 10 + 5}\t.\t+\t.\tgene_id "{locus}"; transcript_id "t{i}";\n'
            )
        else:
            lines.append(
                f"chr1\ttest\tmRNA\t{i * 10}\t{i * 10 + 5}\t.\t+\t.\tID=t{i};Parent={locus}\n"
            )
            if format == "cds":
                lines.append(f"chr1\ttest\tCDS\t{i * 10}\t{i * 10 + 5}\t.\t+\t0\tParent=t{i}\n")
    gff = write(tmp_path / "genes.gff", "".join(lines))
    overrides = {"feature": "CDS", "attribute": "Parent"} if format == "cds" else {}
    with pytest.raises(ValueError, match="Multiple CDS isoforms"):
        prepare_genome("x", fasta, gff, tmp_path, **overrides)
    longest = prepare_genome("x", fasta, gff, tmp_path, isoform_policy="longest", **overrides)
    assert [g.gene_id for g in longest.mapping.genes] == ["t2", "t3"]
    assert read_fasta_ids(longest.cds_path) == {"t2", "t3"}
    assert longest.mapping.matched_gene_count == 4
    assert longest.mapping.collapsed_isoform_count == 2
    assert longest.mapping.metadata()["selected_gene_count"] == 2
    all_isoforms = prepare_genome("y", fasta, gff, tmp_path, isoform_policy="all", **overrides)
    assert len(all_isoforms.mapping.genes) == 4
    assert all_isoforms.mapping.metadata()["counting_unit"] == "mapped_identifier"
    # A representative-only FASTA remains accepted without changing its IDs.
    fasta.write_text(">t2\nATGATG\n>t3\nATGATG\n")
    representatives = prepare_genome("z", fasta, gff, tmp_path, **overrides)
    assert [g.gene_id for g in representatives.mapping.genes] == ["t2", "t3"]


def test_ambiguous_locus_is_rejected(tmp_path):
    fasta = write(tmp_path / "cds.fa", ">t1\nATG\n")
    gff = write(tmp_path / "genes.gff", "chr1\tt\tmRNA\t1\t3\t.\t+\t.\tID=t1;Parent=g1,g2\n")
    with pytest.raises(ValueError, match="multiple gene loci"):
        prepare_genome("x", fasta, gff, tmp_path)


@pytest.mark.parametrize(
    "seqid,strand,message",
    [
        ("", "+", "Empty GFF sequence identifier"),
        ("chr 1", "+", "Invalid GFF sequence identifier"),
        ("chr\x00", "+", "Invalid GFF sequence identifier"),
        ("chr1", "INVALID", "Invalid GFF strand"),
    ],
)
def test_invalid_gff_fields_report_the_source_line(tmp_path, seqid, strand, message):
    gff = write(
        tmp_path / "invalid.gff",
        f"##gff-version 3\n\n{seqid}\ttest\tmRNA\t1\t3\t.\t{strand}\t.\tID=t1\n",
    )
    with pytest.raises(ValueError, match=message) as caught:
        annotation_to_genes(gff, {"t1"})
    assert f"{gff}:3" in str(caught.value)


@pytest.mark.parametrize("strands", [("+", "-"), ("+", ".", "-")])
def test_conflicting_gff_segments_are_not_silently_merged(tmp_path, strands):
    gff = write(
        tmp_path / "conflict.gff",
        "".join(
            f"chr1\ttest\tCDS\t{i * 10 + 1}\t{i * 10 + 3}\t.\t{strand}\t0\tParent=t1\n"
            for i, strand in enumerate(strands)
        ),
    )
    with pytest.raises(ValueError, match="conflicting strands") as caught:
        annotation_to_genes(gff, {"t1"})
    assert f"{gff}:{len(strands)}" in str(caught.value)


def test_gff_segments_merge_each_parent_and_preserve_gene_order(tmp_path):
    gff = write(
        tmp_path / "segments.gff",
        "chr10\ttest\tCDS\t21\t30\t.\t?\t0\tParent=t2,t1\n"
        "chr2\ttest\tCDS\t5\t9\t.\t-\t0\tParent=t3\n"
        "chr10\ttest\tCDS\t1\t10\t.\t+\t0\tParent=t1,t2\n",
    )
    mapping = annotation_to_genes(gff, {"t1", "t2", "t3"})
    assert mapping.genes == (
        Gene("chr2", 4, 9, "t3", "-"),
        Gene("chr10", 0, 30, "t1", "+"),
        Gene("chr10", 0, 30, "t2", "+"),
    )


def test_gff_segments_on_multiple_sequences_are_rejected(tmp_path):
    gff = write(
        tmp_path / "conflict.gff",
        "chr1\ttest\tCDS\t1\t3\t.\t+\t0\tParent=t1\nchr2\ttest\tCDS\t11\t13\t.\t+\t0\tParent=t1\n",
    )
    with pytest.raises(ValueError, match="occurs on multiple sequences") as caught:
        annotation_to_genes(gff, {"t1"})
    assert f"{gff}:2" in str(caught.value)


@pytest.mark.parametrize(
    "strands,expected",
    [
        (("?", "."), "."),
        (("+", "?", "."), "+"),
        (("?", "-"), "-"),
    ],
)
def test_valid_gff_segments_produce_readable_bed(tmp_path, strands, expected):
    fasta = write(tmp_path / "cds.fa", ">t1\nATGATG\n")
    gff = write(
        tmp_path / "genes.gff",
        "".join(
            f"chr1\ttest\tCDS\t{i * 10 + 1}\t{i * 10 + 3}\t.\t{strand}\t0\tParent=t1\n"
            for i, strand in enumerate(strands)
        ),
    )
    prepared = prepare_genome("valid", fasta, gff, tmp_path)
    assert prepared.mapping.feature == "CDS"
    assert prepared.mapping.attribute == "Parent"
    assert prepared.mapping.unresolved_locus_count == 1
    assert read_bed(prepared.bed_path) == prepared.mapping.genes
    (gene,) = prepared.mapping.genes
    assert (gene.start, gene.end, gene.strand) == (0, (len(strands) - 1) * 10 + 3, expected)


@pytest.mark.parametrize(
    "record,message",
    [
        ("chr1\t-1\t5\tt1\n", "Invalid BED interval"),
        ("chr1\t5\t5\tt1\n", "Invalid BED interval"),
        ("\t0\t5\tt1\n", "Empty BED sequence identifier"),
        ("chr1\t0\t5\t\n", "Empty BED gene identifier"),
        ("chr 1\t0\t3\tt1\n", "Invalid BED sequence identifier"),
        ("chr1\t0\t3\tt1\t0\tINVALID\n", "Invalid BED strand"),
    ],
)
def test_invalid_bed_fields_report_the_source_line(tmp_path, record, message):
    bed = write(tmp_path / "invalid.bed", record)
    with pytest.raises(ValueError, match=message) as caught:
        read_bed(bed)
    assert f"{bed}:1" in str(caught.value)


@pytest.mark.parametrize("identifier", ["#gene", "q1;q2", "q||x", "g\x00"])
@pytest.mark.parametrize("format", ["FASTA", "BED", "GFF"])
def test_ambiguous_identifiers_are_rejected_at_every_input(tmp_path, identifier, format):
    path = tmp_path / "input"
    if format == "FASTA":
        path.write_text(f">{identifier}\nATG\n")
    elif format == "BED":
        path.write_text(f"chr1\t0\t3\t{identifier}\n")
    else:
        path.write_text(f"chr1\ttest\tmRNA\t1\t3\t.\t+\t.\tID={quote(identifier)}\n")
    with pytest.raises(ValueError, match=f"Invalid {format} gene identifier") as caught:
        if format == "FASTA":
            read_fasta_ids(path)
        elif format == "BED":
            read_bed(path)
        else:
            annotation_to_genes(path, {identifier})
    assert f"{path}:1" in str(caught.value)


def test_safe_identifiers_preserve_duplicate_anchor_counting(tmp_path):
    bed = write(tmp_path / "query.bed", "Q\t0\t3\tq.1|a\nQ\t10\t13\tq:2\n")
    anchors = write(tmp_path / "pairs.anchors", "###\nt1\tq.1|a\t10\nq:2\tt1\t10\nt1\tq.1|a\t10\n")
    assert read_jcvi_pairs(anchors, {"t1"}, {g.gene_id for g in read_bed(bed)}) == (
        ("t1", "q.1|a"),
        ("t1", "q:2"),
    )


@pytest.mark.parametrize("identifier", ["tx,1", "tx=1", "tx%31"])
def test_gtf_identifiers_remain_literal_in_prepared_inputs(tmp_path, identifier):
    fasta = write(tmp_path / "cds.fa", f">{identifier}\nATG\n")
    gtf = write(
        tmp_path / "genes.gtf",
        f'chr1\ttest\ttranscript\t1\t3\t.\t+\t.\tgene_id "g1"; transcript_id "{identifier}";\n',
    )
    prepared = prepare_genome("literal", fasta, gtf, tmp_path)
    assert read_fasta_ids(prepared.cds_path) == {identifier}
    assert read_bed(prepared.bed_path) == (Gene("chr1", 0, 3, identifier, "+"),)
    assert prepared.mapping.locus_by_id == {identifier: "g1"}


def test_quoted_gtf_note_cannot_introduce_a_gene_relationship(tmp_path):
    gtf = write(
        tmp_path / "genes.gtf",
        'chr1\ttest\ttranscript\t1\t3\t.\t+\t.\tgene_id "g1"; '
        'transcript_id "t1"; note "a; gene_id fake;";\n',
    )
    mapping = annotation_to_genes(gtf, {"t1"})
    assert mapping.locus_by_id == {"t1": "g1"}


def test_gtf_gene_and_transcript_namespaces_do_not_merge_loci(tmp_path):
    fasta = write(tmp_path / "cds.fa", ">t1\nATG\n>g1\nATGATG\n")
    gtf = write(
        tmp_path / "genes.gtf",
        'chr1\ttest\ttranscript\t1\t3\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
        'chr1\ttest\ttranscript\t11\t16\t.\t+\t.\tgene_id "g2"; transcript_id "g1";\n',
    )
    for policy in ("error", "longest", "all"):
        prepared = prepare_genome(policy, fasta, gtf, tmp_path, isoform_policy=policy)
        assert prepared.mapping.locus_by_id == {"t1": "g1", "g1": "g2"}
        assert [gene.gene_id for gene in prepared.mapping.genes] == ["t1", "g1"]
        assert prepared.mapping.collapsed_isoform_count == 0


@pytest.mark.parametrize(
    "attributes", ['gene_id "g1"; transcript_id "t1', 'gene_id "g1"; transcript_id']
)
def test_malformed_gtf_attributes_report_source_line(tmp_path, attributes):
    gtf = write(
        tmp_path / "invalid.gtf",
        f"chr1\ttest\ttranscript\t1\t3\t.\t+\t.\t{attributes}\n",
    )
    with pytest.raises(ValueError, match="Invalid annotation attributes") as caught:
        annotation_to_genes(gtf, {"t1"})
    assert f"{gtf}:1" in str(caught.value)
