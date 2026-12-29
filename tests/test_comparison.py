import csv
import gzip
import hashlib
import json
import os
import sys
from dataclasses import replace
from pathlib import Path

import pytest

from kffractbias.cli import main
from kffractbias.comparison import (
    ComparisonInput,
    aligned_windows,
    build_loci,
    comparison_report,
    read_manifest,
    table,
)
from locuskit.cli import main as locuskit_main


def fixture(tmp_path: Path, name="first", missing=False):
    target = tmp_path / "reference.bed"
    target.write_text(
        "".join(f"chr{c}\t{i * 100}\t{i * 100 + 90}\tt{c}_{i}\n" for c in [1, 2] for i in range(6))
    )
    query = tmp_path / (name + ".bed")
    mapping = tmp_path / (name + ".mapping.tsv")
    anchors = tmp_path / (name + ".anchors")
    beds, maps, blocks = [], [], []
    for c in [1, 2]:
        for copy, indices in [("A", range(6)), ("B", [0, 1, 3, 5])]:
            fragment = f"{name}_{c}_{copy}"
            pairs = []
            for i in indices:
                if missing and c == 2 and copy == "B":
                    continue
                gene = f"{name}{c}{copy}{i}"
                beds.append(f"{fragment}\t{i * 100}\t{i * 100 + 90}\t{gene}\n")
                maps.append(f"{gene}\tG{c}\t{copy}\t{fragment}\n")
                pairs.append(f"t{c}_{i}\t{gene}\t100\n")
            blocks.append("###\n" + "".join(pairs))
    query.write_text("".join(beds))
    mapping.write_text("gene_id\tgroup_id\tcopy\tsegment_id\n" + "".join(maps))
    anchors.write_text("".join(blocks))
    return ComparisonInput(name, name, 2, target, query, anchors, mapping)


def manifest(tmp_path, items):
    path = tmp_path / "manifest.tsv"
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "analysis_id",
                "species",
                "expected_copies",
                "target_bed",
                "query_bed",
                "synteny_file",
                "mapping_file",
            ],
            delimiter="\t",
        )
        w.writeheader()
        for item in items:
            w.writerow(vars(item))
    return path


def test_quoted_report_tables_preserve_names_fields_and_blank_lines(tmp_path):
    item = fixture(tmp_path)
    mapping = tmp_path / "copies.tsv.gz"
    segment = 'part\t"one"\n\ncontinued'
    header = ["segment_id", "copy", "gene_id", "group_id", "extra field"]
    rows = [[segment, "A", "first1A0", "G", ""], ["two", "B", "first1B0", "G", " x "]]
    with gzip.open(mapping, "wt", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", quoting=csv.QUOTE_ALL)
        writer.writerows([header, [], rows[0], [], rows[1]])
    assert table(mapping, {"gene_id"}) == [dict(zip(header, row, strict=True)) for row in rows]

    item = replace(item, analysis_id="test 1", species=' A\t"B"\nC ', mapping_file=mapping)
    path = tmp_path / "manifest.tsv.gz"
    with gzip.open(path, "wt", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", quoting=csv.QUOTE_ALL)
        writer.writerow(vars(item))
        writer.writerow(v.name if isinstance(v, Path) else v for v in vars(item).values())
    assert read_manifest(path) == [item]
    _, loci, audit = build_loci(item, raw=True)
    assert audit["mapped_query_genes"] == 2
    assert loci[0]["segments"] == {"G:A": ["first_1_A:" + segment], "G:B": ["first_1_B:two"]}


@pytest.mark.parametrize(
    ("text", "line", "reason"),
    [
        ("", 1, "Missing table header"),
        ("a\t\nx\ty\n", 1, "Empty header"),
        ('a\t"a"\nx\ty\n', 1, "Duplicate header"),
        ("b\nx\n", 1, "Missing columns"),
        ('"a"x\tb\nx\ty\n', 1, "Invalid TSV header"),
        ("a\tb\n\n", 1, "no data rows"),
        ('a\tb\n"x\ny"\tz\n\nshort\n', 5, "expected 2 columns, got 1"),
        ('a\tb\n\n"x\ny"\tz\textra\n', 3, "expected 2 columns, got 3"),
        ('a\tb\n\n"x"oops\ty\n', 3, "Invalid TSV record"),
    ],
)
def test_table_errors_identify_record_start(tmp_path, text, line, reason):
    path = tmp_path / "table.tsv"
    path.write_text(text)
    with pytest.raises(ValueError) as exc:
        table(path, {"a"})
    assert f"{path}:{line}" in str(exc.value) and reason in str(exc.value)


def test_manifest_accepts_absent_or_empty_mapping_but_no_extra_columns(tmp_path):
    item = replace(fixture(tmp_path), mapping_file=None)
    path = manifest(tmp_path, [item])
    assert read_manifest(path) == [item]
    header, row = path.read_text().splitlines()
    path.write_text(header.replace("mapping_file", "other") + "\n" + row + "\n")
    with pytest.raises(ValueError) as exc:
        read_manifest(path)
    assert f"{path}:1" in str(exc.value) and "other" in str(exc.value)
    path.write_text(header.removesuffix("\tmapping_file") + "\n" + row.removesuffix("\t") + "\n")
    assert read_manifest(path) == [item]


@pytest.mark.parametrize("key", ["target_bed", "query_bed", "synteny_file", "mapping_file"])
@pytest.mark.parametrize("component", ["missing", "file"])
def test_manifest_rejects_invalid_traversal_at_record_start(tmp_path, key, component):
    item = fixture(tmp_path)
    if component == "file":
        (tmp_path / component).touch()
    invalid = Path(component) / ".." / getattr(item, key).name
    path = manifest(tmp_path, [replace(item, species="A\nB", **{key: invalid})])
    with pytest.raises(ValueError) as error:
        read_manifest(path)
    message = str(error.value)
    assert f"{path}:2" in message and key in message and str(invalid) in message


def test_manifest_can_describe_missing_files_but_cannot_skip_missing_directories(tmp_path):
    item = replace(fixture(tmp_path), query_bed=Path("../future/query.bed"))
    directory = tmp_path / "reports"
    directory.mkdir()
    path = manifest(directory, [item])
    assert read_manifest(path) == [replace(item, query_bed=tmp_path / "future/query.bed")]
    invalid = Path("missing/../query.bed")
    manifest(directory, [replace(item, query_bed=invalid)])
    with pytest.raises(ValueError) as error:
        read_manifest(path)
    assert f"query_bed at {path}:2" in str(error.value) and str(invalid) in str(error.value)


def test_report_checks_relative_paths_and_preserves_prior_results(tmp_path, capsys):
    data = tmp_path / "data"
    (data / "nested").mkdir(parents=True)
    (tmp_path / "link").symlink_to(data / "nested")
    item = fixture(data)
    path = manifest(tmp_path, [replace(item, mapping_file=Path("link/../first.mapping.tsv"))])
    assert read_manifest(path) == [item]
    out = tmp_path / "out"
    args = ["report", "--manifest", str(path), "--output-dir", str(out), "--no-plot"]
    args.extend(["--window-size", "3", "--minimum-anchors", "2", "--trim", "0"])
    assert main(args) == 0
    previous = {p: p.read_bytes() for p in out.glob("comparison.*")}
    assert len(previous) == 3
    capsys.readouterr()
    invalid = data / "missing/../first.mapping.tsv"
    manifest(tmp_path, [replace(item, mapping_file=invalid)])
    assert main(args) == 2
    error = capsys.readouterr().err
    assert f"{path}:2" in error and "mapping_file" in error and str(invalid) in error
    assert ".staging-" not in error and "Traceback" not in error
    assert {p: p.read_bytes() for p in out.glob("comparison.*")} == previous


@pytest.mark.parametrize("key", ["manifest", "plot_config_file"])
def test_report_checks_regular_file_before_hashing(tmp_path, monkeypatch, key):
    from kffractbias import comparison

    fifo = tmp_path / "pipe"
    os.mkfifo(fifo)
    digest = comparison.sha256_file

    def guarded_digest(path):
        if path == fifo:
            pytest.fail("attempted to hash a FIFO")
        return digest(path)

    monkeypatch.setattr(comparison, "sha256_file", guarded_digest)
    sources = {"manifest": manifest(tmp_path, [fixture(tmp_path)])}
    sources[key] = fifo
    with pytest.raises(ValueError, match="regular file") as error:
        comparison_report(**sources, output_dir=tmp_path / "out")
    assert str(fifo) in str(error.value)


@pytest.mark.parametrize(
    ("row", "reason"),
    [
        ("b\tB\ttwo\tt\tq\ts", "expected_copies"),
        ("b\tB\t02\tt\tq\ts", "expected_copies"),
        ("b\tB\t0\tt\tq\ts", "expected_copies"),
        ("a\tB\t2\tt\tq\ts", "Duplicate analysis_id"),
        ("bad/id\tB\t2\tt\tq\ts", "Invalid analysis_id"),
        ("b\t \t2\tt\tq\ts", "Empty species"),
        ("b\tB\t2\tt\t\ts", "Missing query_bed"),
    ],
)
def test_manifest_errors_after_multiline_species(tmp_path, row, reason):
    path = tmp_path / "manifest.tsv"
    path.write_text(
        "analysis_id\tspecies\texpected_copies\ttarget_bed\tquery_bed\tsynteny_file\n"
        'a\t"A\none"\t2\tt\tq\ts\n\n' + row + "\n"
    )
    with pytest.raises(ValueError) as exc:
        read_manifest(path)
    assert f"{path}:5" in str(exc.value) and reason in str(exc.value)


@pytest.mark.parametrize(
    ("row", "reason"),
    [
        ("other\tG\tA\ts", "Unknown mapping gene 'other'"),
        ("first1A0\tG\tA\ts", "Duplicate mapping gene 'first1A0'"),
        ("first1A1\tG\tA\t", "Empty segment_id"),
        ("first1A1\tbad group\tA\ts", "Invalid group_id"),
        ("first1A1\tG\tB:\ts", "Invalid copy"),
        ("first1A1\tG\tB\ts", "expected_copies"),
    ],
)
def test_mapping_errors_after_multiline_segment(tmp_path, row, reason):
    item = replace(fixture(tmp_path), expected_copies=1)
    # Validation should stop at the bad mapping before reading the ragged tail.
    item.mapping_file.write_text(
        'gene_id\tgroup_id\tcopy\tsegment_id\nfirst1A0\tG\tA\t"x\ny"\n\n' + row + "\nragged\n"
    )
    with pytest.raises(ValueError) as exc:
        build_loci(item)
    assert f"{item.mapping_file}:5" in str(exc.value) and reason in str(exc.value)


def test_missing_copy_identifies_first_record_of_incomplete_group(tmp_path):
    item = fixture(tmp_path)
    item.mapping_file.write_text(
        'gene_id\tgroup_id\tcopy\tsegment_id\nfirst1A0\tG1\tA\t"x\ny"\n\n'
        "first2A0\tG2\tA\ts\nfirst1B0\tG1\tB\ts\nfirst2A1\tG2\tA\ts\n"
    )
    with pytest.raises(ValueError, match="expected_copies is 2") as exc:
        build_loci(item)
    assert f"Group 'G2' at {item.mapping_file}:5" in str(exc.value)


def test_unclosed_mapping_quote_fails_rerun_with_original_path(tmp_path, capsys):
    item = fixture(tmp_path)
    path = manifest(tmp_path, [item])
    out = tmp_path / "output"
    args = ["report", "--manifest", str(path), "--output-dir", str(out), "--no-plot"]
    args.extend(["--window-size", "3", "--minimum-anchors", "2", "--trim", "0"])
    assert main(args) == 0
    previous = {p: p.read_bytes() for p in out.glob("comparison.*")}
    assert len(previous) == 3
    capsys.readouterr()
    # A permissive reader would swallow the last gene into the previous segment.
    item.mapping_file.write_text(
        "gene_id\tgroup_id\tcopy\tsegment_id\nfirst1A0\tG\tA\ts\n\n"
        'first1B0\tG\tB\t"open\nfirst1B1\tG\tB\ts\n'
    )
    assert main(args) == 2
    error = capsys.readouterr().err
    assert f"{item.mapping_file}:4" in error and "unclosed quoted field" in error
    assert ".staging-" not in error and "Traceback" not in error
    assert {p: p.read_bytes() for p in out.glob("comparison.*")} == previous
    assert not list(out.glob(".comparison.staging-*"))


def test_counts_zero_retention_inside_a_callable_interior(tmp_path):
    item = fixture(tmp_path)
    _, loci, audit = build_loci(item, minimum_anchors=2, trim=0)
    assert [r["retained_copies"] for r in loci[:6]] == [2, 2, 1, 2, 1, 2]
    assert all(r["callable"] for r in loci)
    assert audit["callable_interiors"] == 4
    windows, shared = aligned_windows(
        [loci], window_size=3, step_size=3, denominator="all", minimum_callable_fraction=1
    )
    assert len(windows[0]) == 4  # Never bridge reference chromosomes.
    assert windows[0][0]["total_percent"] == pytest.approx(500 / 3)
    assert windows[0][0]["normalised_percent"] == pytest.approx(250 / 3)
    assert windows[0][0]["copy_percent"] == {"G1:A": 100, "G1:B": pytest.approx(200 / 3)}
    assert all(shared)


@pytest.mark.parametrize("scope", ["shared", "pairwise"])
def test_masked_locus_zero_and_syntenic_denominator(tmp_path, scope):
    item = fixture(tmp_path)
    # chr1 still has A hits but no callable B interior. On chr2 both
    # interiors span t2_3, which has no remaining hits to either copy.
    lines = item.synteny_file.read_text().splitlines(keepends=True)
    item.synteny_file.write_text(
        "".join(line for line in lines if "\tfirst1B" not in line and not line.startswith("t2_3\t"))
    )
    output = tmp_path / "report"
    comparison_report(
        manifest(tmp_path, [item]),
        output,
        comparison_scope=scope,
        denominator="syntenic",
        window_size=1,
        minimum_anchors=2,
        trim=0,
    )
    with (output / "comparison.loci.tsv").open() as stream:
        loci = {row["target_gene"]: row for row in csv.DictReader(stream, delimiter="\t")}
    assert (loci["t1_0"]["callable"], loci["t1_0"]["retained_copies"]) == ("0", "0")
    assessed_zeros = {
        gene
        for gene, row in loci.items()
        if row["callable"] == "1" and row["retained_copies"] == "0"
    }
    assert assessed_zeros == {"t2_3"}
    with (output / "comparison.report_windows.tsv").open() as stream:
        assert [row["start_gene"] for row in csv.DictReader(stream, delimiter="\t")] == [
            "t2_0",
            "t2_1",
            "t2_2",
            "t2_4",
            "t2_5",
        ]


def test_inclusive_callable_fraction_boundary():
    profile = [
        {
            "target_seqid": "c",
            "target_gene": str(i),
            "target_rank": i + 1,
            "callable": i < 7,
            "retained_copies": 1,
            "expected_copies": 1,
            "group_id": "G",
            "copies": {},
            "segments": {},
        }
        for i in range(100)
    ]
    for fraction, expected in [(0.07, 100), (0.071, None)]:
        windows, _ = aligned_windows(
            [profile],
            window_size=100,
            step_size=1,
            denominator="all",
            minimum_callable_fraction=fraction,
        )
        assert windows[0][0]["common_callable_genes"] == 7
        assert windows[0][0]["total_percent"] == expected


@pytest.mark.parametrize("independent", [False, True])
def test_overlapping_windows_match_isolated_windows(independent):
    profile = []
    for i in range(36):
        group = "A" if i < 9 else "B"
        key = f"{group}:1"
        called = i not in {2, 25} and not 17 <= i < 24
        hit = int(called and i % 3 == 0)
        fragments = ["z", "a"] if i in {5, 6, 26} else ["z"]
        profile.append(
            {
                "target_seqid": "chr1",
                "target_gene": f"g{i}",
                "target_rank": 2 * i + 1,
                "group_id": group,
                "callable": int(called),
                "retained_copies": hit,
                "expected_copies": 2,
                "copies": {key: hit, f"{group}:2": 0} if called else {},
                "segments": {key: fragments, f"{group}:2": ["b"]} if called else {},
            }
        )

    options = {
        "window_size": 7,
        "denominator": "all",
        "minimum_callable_fraction": 5 / 7,
        "independent_copies": independent,
    }
    dense, mask = aligned_windows([profile], step_size=1, **options)
    assert len(dense[0]) == len(profile) - 6
    assert dense[0][17]["common_callable_genes"] == 0
    assert dense[0][-1]["copy_percent"] == {"B:1": 200 / 7, "B:2": 0.0}
    for start, row in enumerate(dense[0]):
        # Recompute in isolation across group changes, repeated fragments and a coverage gap.
        single, subset = aligned_windows([profile[start : start + 7]], step_size=7, **options)
        assert subset == mask[start : start + 7]
        assert row == single[0][0]


def test_report_cli_reference_selectors(tmp_path, capsys):
    path = manifest(tmp_path, [fixture(tmp_path)])
    out = tmp_path / "out"
    args = ["report", "--manifest", str(path), "--output-dir", str(out), "--no-plot"]
    assert main(args + ["--target-seqids", " chr2, chr1 ", "--target-seqids", " chr2 "]) == 0
    summary = json.loads((out / "comparison.report.json").read_text())
    assert summary["parameters"]["target_seqids"] == ["chr2", "chr1", "chr2"]
    previous = {p: p.read_bytes() for p in out.glob("comparison.*")}
    assert main(args + ["--target-seqids", " ,\t, "]) == 2
    assert "Empty reference sequence selection" in capsys.readouterr().err
    assert main(args + ["--target-seqids", " chr10, chr1, chr3, chr10 "]) == 2
    error = capsys.readouterr().err.rstrip()
    assert error.endswith("Unknown requested reference sequences: chr3, chr10")
    assert {p: p.read_bytes() for p in previous} == previous


def test_report_api_treats_each_reference_as_one_identifier(tmp_path):
    item = fixture(tmp_path)
    item.target_bed.write_text(item.target_bed.read_text().replace("chr1", "chr1,chr2"))
    path = manifest(tmp_path, [item])
    report = comparison_report(path, tmp_path / "out", target_seqids=("chr1,chr2",))
    assert report["reference_loci"] == 6
    with pytest.raises(ValueError, match="Empty reference sequence identifier"):
        comparison_report(path, tmp_path / "out", target_seqids=(" ",))


def test_reference_must_match_outside_selected_chromosomes(tmp_path):
    a, b = fixture(tmp_path, "a"), fixture(tmp_path, "b")
    other = tmp_path / "other.bed"
    other.write_text(a.target_bed.read_text().replace("chr2\t0\t90", "chr2\t0\t91"))
    path = manifest(tmp_path, [a, replace(b, target_bed=other)])
    with pytest.raises(ValueError, match="Reference BED"):
        comparison_report(path, tmp_path / "out", target_seqids=("chr1",))
    assert not (tmp_path / "out/comparison.report.json").exists()


@pytest.mark.parametrize("separator", ["", "###\n"], ids=["same-block", "different-blocks"])
def test_distinct_native_segments_cannot_share_a_serialized_label(tmp_path, separator):
    item = fixture(tmp_path)
    item.query_bed.write_text(item.query_bed.read_text() + "x:y\t0\t90\tq1\nx\t0\t90\tq2\n")
    item.mapping_file.write_text(item.mapping_file.read_text() + "q1\tG1\tA\tz\nq2\tG1\tA\ty:z\n")
    item.synteny_file.write_text(f"###\nt1_0\tq1\n{separator}t1_1\tq2\n")
    with pytest.raises(ValueError, match="Ambiguous sequence and segment") as exc:
        comparison_report(manifest(tmp_path, [item]), tmp_path / "out")
    error = str(exc.value)
    assert str(item.mapping_file) in error and ".staging-" not in error
    assert "'x:y:z'" in error
    assert "'q1' maps to ('x:y', 'z')" in error
    assert "'q2' maps to ('x', 'y:z')" in error
    item.mapping_file.write_text(item.mapping_file.read_text().replace("q2\tG1\tA", "q2\tG1\tB"))
    _, rows, _ = build_loci(item, raw=True)
    assert rows[0]["copies"] == {"G1:A": 1}
    assert rows[1]["copies"] == {"G1:B": 1}


def test_duplicate_fragment_hits_are_one_copy(tmp_path):
    item = fixture(tmp_path)
    item.query_bed.write_text(item.query_bed.read_text() + "extra_fragment\t0\t90\textra\n")
    item.mapping_file.write_text(item.mapping_file.read_text() + "extra\tG1\tA\textra_fragment\n")
    item.synteny_file.write_text(
        item.synteny_file.read_text() + "###\nt1_0\textra\t100\nt1_0\textra\t100\n"
    )
    _, loci, _ = build_loci(item, minimum_anchors=2, trim=0)
    assert loci[0]["retained_copies"] == 2
    assert loci[0]["copies"]["G1:A"] == 1
    assert loci[0]["segments"]["G1:A"] == ["first_1_A:first_1_A"]

    # The extra fragment spans rank 3 but has no hit there.
    item.synteny_file.write_text(item.synteny_file.read_text() + "t1_5\textra\t100\n")
    _, masked, _ = build_loci(item, minimum_anchors=2, trim=0)
    _, raw, _ = build_loci(item, minimum_anchors=2, trim=0, raw=True)
    assert masked[2]["segments"]["G1:A"] == ["extra_fragment:extra_fragment", "first_1_A:first_1_A"]
    assert raw[2]["segments"]["G1:A"] == ["first_1_A:first_1_A"]
    assert masked[2]["retained_copies"] == raw[2]["retained_copies"] == 1


def test_missing_copy_is_unknown_and_shared_windows_keep_one_denominator(tmp_path):
    a = fixture(tmp_path, "a")
    b = fixture(tmp_path, "b")
    # Keep the independent copy assignment but remove its collinear evidence.
    b.synteny_file.write_text(b.synteny_file.read_text().replace("t2_", "t1_"))
    _, pa, _ = build_loci(a, minimum_anchors=2, trim=0)
    _, pb, _ = build_loci(b, minimum_anchors=2, trim=0)
    windows, shared = aligned_windows(
        [pa, pb], window_size=3, step_size=3, denominator="all", minimum_callable_fraction=1
    )
    assert shared[6:] == [False] * 6
    assert all(r["total_percent"] is None for p in windows for r in p[2:])
    assert [r["common_callable_genes"] for r in windows[0]] == [
        r["common_callable_genes"] for r in windows[1]
    ]


def test_ambiguous_local_groups_are_not_pooled(tmp_path):
    item = fixture(tmp_path)
    item.synteny_file.write_text(
        item.synteny_file.read_text()
        + "###\n"
        + "".join(
            f"t1_{i}\tfirst2{copy}{i}\t100\n"
            for copy, indices in [("A", range(6)), ("B", [0, 1, 3, 5])]
            for i in indices
        )
    )
    _, loci, audit = build_loci(item, minimum_anchors=2, trim=0)
    assert all(not r["callable"] for r in loci[:6])
    assert audit["ambiguous_loci"] == 6

    _, raw, audit = build_loci(item, minimum_anchors=2, trim=0, raw=True)
    assert all(r["callable"] and not r["group_id"] and r["ambiguous_groups"] == 2 for r in raw[:6])
    assert raw[0]["retained_copies"] == 4
    assert audit["ambiguous_loci"] == 6
    assert audit["above_expected_copy_loci"] == 4


def test_native_raw_interiors_are_counted_without_assigning_groups(tmp_path):
    item = replace(fixture(tmp_path), mapping_file=None)
    _, loci, audit = build_loci(item, minimum_anchors=2, trim=0, raw=True)
    assert audit["callable_interiors"] == 4
    assert all(r["callable"] and not r["group_id"] for r in loci)
    assert loci[0]["copies"] == {"all:first_1_A": 1, "all:first_1_B": 1}


def test_syntenic_denominator_is_intersection_and_does_not_cross_chromosomes(tmp_path):
    item = fixture(tmp_path)
    _, p, _ = build_loci(item, minimum_anchors=2, trim=0)
    q = [
        {**r, "retained_copies": 0 if r["target_gene"] == "t1_1" else r["retained_copies"]}
        for r in p
    ]
    windows, _ = aligned_windows(
        [p, q], window_size=3, step_size=1, denominator="syntenic", minimum_callable_fraction=1
    )
    assert len(windows[0]) == 7
    assert windows[0][0]["start_gene"] == "t1_0"
    assert windows[0][0]["end_gene"] == "t1_3"


def test_report_cli_and_hashed_tables(tmp_path):
    item = replace(fixture(tmp_path), species="Espèce β")
    path = manifest(tmp_path, [item])
    out = tmp_path / "output"
    assert (
        main(
            [
                "report",
                "--manifest",
                str(path),
                "--output-dir",
                str(out),
                "--window-size",
                "3",
                "--minimum-anchors",
                "2",
                "--trim",
                "0",
                "--no-plot",
            ]
        )
        == 0
    )
    data = (out / "comparison.report.json").read_bytes()
    summary = json.loads(data)
    assert summary["analyses"][0]["species"] == item.species
    assert data == (json.dumps(summary, indent=2, sort_keys=True) + "\n").encode("utf-8")
    assert summary["estimable_windows_per_analysis"] == 8
    assert summary["common_callable_loci"] == 12
    assert set(summary["output_sha256"]) == {"loci", "windows"}
    assert len(summary["inputs"]) == 5


@pytest.mark.parametrize(
    "scope, entry, command, schema",
    [("shared", main, [], 1), ("pairwise", locuskit_main, ["fractbias"], 2)],
)
def test_gzip_report_matches_plain_tables_and_hashes(tmp_path, scope, entry, command, schema):
    path = manifest(tmp_path, [fixture(tmp_path)])
    plain = tmp_path / "plain"
    out = tmp_path / "compressed"
    comparison_report(path, plain, comparison_scope=scope, window_size=3, minimum_anchors=2, trim=0)
    args = [*command, "report", "--manifest", str(path), "--output-dir", str(out)]
    args.extend(["--comparison-scope", scope, "--window-size", "3", "--minimum-anchors", "2"])
    assert entry([*args, "--trim", "0", "--gzip", "--no-plot"]) == 0
    summary = json.loads((out / "comparison.report.json").read_text())
    assert summary["schema_version"] == schema
    assert set(summary["output_sha256"]) == {"loci", "windows"}
    for key, stem in (("loci", "loci"), ("windows", "report_windows")):
        compressed = out.resolve() / f"comparison.{stem}.tsv.gz"
        assert not compressed.with_suffix("").exists()
        assert summary["outputs"][key] == str(compressed)
        data = compressed.read_bytes()
        assert hashlib.sha256(data).hexdigest() == summary["output_sha256"][key]
        assert gzip.decompress(data) == (plain / f"comparison.{stem}.tsv").read_bytes()
        assert len(table(compressed, {"analysis_id"})) == (12 if key == "loci" else 8)


def test_report_checks_plot_dependency_before_building_loci(tmp_path, monkeypatch, capsys):
    path = manifest(tmp_path, [fixture(tmp_path)])
    out = tmp_path / "out"
    comparison_report(path, out)
    plot = out / "comparison.raw.png"
    plot.write_bytes(b"previous plot")
    previous = {p: p.read_bytes() for p in out.glob("comparison.*")}
    args = ["report", "--manifest", str(path), "--output-dir", str(out)]
    args.extend(["--window-size", "3", "--minimum-anchors", "2", "--trim", "0"])

    def unexpected(*args, **kwargs):
        pytest.fail("report processing started without plotting support")

    monkeypatch.setitem(sys.modules, "matplotlib.backends.backend_agg", None)
    with monkeypatch.context() as guard:
        guard.setattr("kffractbias.comparison.build_loci", unexpected)
        guard.setattr("kffractbias.comparison._write_report_tables", unexpected)
        assert main(args) == 2
    error = capsys.readouterr().err
    assert "Plotting requires matplotlib" in error and "--no-plot" in error
    assert {p: p.read_bytes() for p in out.glob("comparison.*")} == previous
    assert not list(out.glob(".comparison.staging-*"))

    assert main([*args, "--no-plot"]) == 0
    summary = json.loads((out / "comparison.report.json").read_text())
    assert summary["estimable_windows_per_analysis"] == 8
    assert not plot.exists()


@pytest.mark.parametrize(
    "problem", ["unknown_gene", "missing_copy", "reference_coordinates", "ragged", "collision"]
)
def test_invalid_inputs_preserve_existing_report(tmp_path, problem):
    a = fixture(tmp_path, "a")
    b = fixture(tmp_path, "b")
    path = manifest(tmp_path, [a, b])
    out = tmp_path / "output"
    comparison_report(path, out, window_size=3, minimum_anchors=2, trim=0)
    previous = (out / "comparison.report.json").read_bytes()
    if problem == "unknown_gene":
        a.synteny_file.write_text("unknown\ta1A0\t10\n")
    elif problem == "missing_copy":
        a.mapping_file.write_text(a.mapping_file.read_text().replace("\tB\t", "\tA\t"))
    elif problem == "reference_coordinates":
        target = tmp_path / "different.bed"
        target.write_text(a.target_bed.read_text().replace("\t90\t", "\t91\t"))
        path.write_text(path.read_text().replace(str(b.target_bed), str(target), 1))
    elif problem == "ragged":
        path.write_text(path.read_text() + "extra\trow\n")
    else:
        path = out / "comparison.loci.tsv"
    with pytest.raises((ValueError, OSError)) as exc:
        comparison_report(path, out, window_size=3, minimum_anchors=2, trim=0)
    if problem == "missing_copy":
        assert f"{a.mapping_file}:2" in str(exc.value) and "G1" in str(exc.value)
    assert (out / "comparison.report.json").read_bytes() == previous


@pytest.mark.parametrize("scope", ["shared", "pairwise"])
def test_window_write_failure_stops_aggregation_and_preserves_report(tmp_path, monkeypatch, scope):
    from kffractbias import comparison

    path = manifest(tmp_path, [fixture(tmp_path)])
    out = tmp_path / "output"
    comparison_report(path, out, comparison_scope=scope, window_size=3, minimum_anchors=2, trim=1)
    previous = {p: p.read_bytes() for p in out.glob("comparison.*")}
    moves = 0
    move = comparison._CopyCounts.move
    write = csv.DictWriter.writerow

    def count_move(self, *args):
        nonlocal moves
        moves += 1
        move(self, *args)

    def fail_after_first_window(self, row):
        result = write(self, row)
        if row.get("status") == "estimated":
            raise OSError("window write failed")
        return result

    monkeypatch.setattr(comparison._CopyCounts, "move", count_move)
    monkeypatch.setattr(csv.DictWriter, "writerow", fail_after_first_window)
    with pytest.raises(OSError, match="window write failed"):
        comparison_report(
            path, out, comparison_scope=scope, window_size=4, minimum_anchors=2, trim=0
        )
    assert moves == 1  # The writer saw the first window before the second was computed.
    assert {p: p.read_bytes() for p in out.glob("comparison.*")} == previous
    assert not list(out.glob(".comparison.staging-*"))


def test_plots_and_all_reference_pages(tmp_path, monkeypatch):
    font_manager = pytest.importorskip("matplotlib.font_manager")

    def unexpected_font_scan(*args, **kwargs):
        pytest.fail("Default report plots should reuse Matplotlib's font cache")

    monkeypatch.setattr(font_manager.FontManager, "__init__", unexpected_font_scan)
    a = fixture(tmp_path)
    path = manifest(tmp_path, [a])
    summary = comparison_report(
        path,
        tmp_path / "output",
        window_size=3,
        minimum_anchors=2,
        trim=0,
        plot_config={
            "representative_seqids": ["chr1", "chr2"],
            "reference_seqids": ["chr2", "chr1"],
            "width_pt": 650,
            "height_pt": 260,
        },
    )
    assert summary["plot"]["all_reference_pages"] == 2
    assert summary["plot"]["font_size_pt"] == 8
    assert len(summary["output_sha256"]) == 9


def test_callable_windows_select_shared_opportunities_before_ranking(tmp_path):
    item = fixture(tmp_path)
    _, p, _ = build_loci(item, minimum_anchors=2, trim=0)
    q = [{**r, "callable": 0 if r["target_gene"] == "t1_1" else r["callable"]} for r in p]
    windows, _ = aligned_windows(
        [p, q], window_size=3, step_size=1, denominator="callable", minimum_callable_fraction=1
    )
    assert len(windows[0]) == 7
    assert windows[0][0]["common_callable_genes"] == 3
    assert windows[0][0]["start_rank"] == 1 and windows[0][0]["end_rank"] == 4
    assert [r["start_gene"] for r in windows[0]] == [r["start_gene"] for r in windows[1]]


def test_manifest_change_between_discovery_and_snapshot_is_rejected(tmp_path, monkeypatch):
    import kffractbias.comparison as module

    item = fixture(tmp_path)
    path = manifest(tmp_path, [item])
    original = module.read_manifest

    def change_after_discovery(source):
        items = original(source)
        source.write_text(source.read_text().replace("first\tfirst", "other\tother"))
        return items

    monkeypatch.setattr(module, "read_manifest", change_after_discovery)
    with pytest.raises(RuntimeError, match="Manifest changed"):
        comparison_report(path, tmp_path / "out", window_size=3, minimum_anchors=2, trim=0)
    assert not (tmp_path / "out/comparison.report.json").exists()


def test_plot_configuration_file_is_captured_and_validated(tmp_path):
    item = fixture(tmp_path)
    path = manifest(tmp_path, [item])
    config = tmp_path / "plot.json"
    config.write_text("[]")
    with pytest.raises(ValueError, match="object"):
        comparison_report(path, tmp_path / "out", plot_config_file=config)
    config.write_text('{"font_files": null}')
    with pytest.raises(ValueError, match="font_files"):
        comparison_report(path, tmp_path / "out", plot_config_file=config)
    settings = {
        "representative_seqids": ["chr1"],
        "width_pt": "650",
        "height_pt": "260.5",
        "font_size": "8.5",
        "dpi": "72",
    }
    config.write_text(json.dumps(settings))
    report = comparison_report(
        path, tmp_path / "out", window_size=3, minimum_anchors=2, trim=0, plot_config_file=config
    )
    assert report["inputs"]["plot_config"]["path"] == str(config)
    assert settings.items() <= report["parameters"]["plot_config"].items()
    assert report["plot"]["representative_seqids"] == ["chr1"]
    assert report["plot"]["figure_size_pt"] == [650, 260.5]
    assert report["plot"]["font_size_pt"] == 8.5
    from matplotlib.image import imread

    assert imread(tmp_path / "out/comparison.normalised.png").shape[:2] == (260, 650)


@pytest.mark.parametrize(
    ("contents", "key"),
    [
        ('{"dpi":72,"dpi":90}', "Duplicate JSON key 'dpi'"),
        ('{"series_colours":{"first":{},"first":{}}}', "Duplicate JSON key 'first'"),
        (r'{"series_colours":{"first":{"A":"red","\u0041":"blue"}}}', "Duplicate JSON key 'A'"),
        ("null", "object"),
        ('{"widht_pt":600}', "widht_pt"),
        ('{"font_size":true}', "font_size"),
        ('{"width_pt":1e400}', "width_pt"),
        ('{"height_pt":-Infinity}', "height_pt"),
        ('{"dpi":72.5}', "dpi"),
        ('{"series_alpha":NaN}', "series_alpha"),
        ('{"font_files":["."]}', "font_files[0]"),
        ('{"font_files":["missing.ttf"]}', "font_files[0]"),
        (r'{"font_files":["bad\u0000path"]}', "font_files"),
        ('{"series_colours":{"first":{"A":[]}}}', "series_colours['first']['A']"),
        ('{"reference_seqids":[{}]}', "reference_seqids"),
    ],
)
def test_report_cli_rejects_bad_plot_settings_without_replacing_results(
    tmp_path, capsys, contents, key
):
    path = manifest(tmp_path, [fixture(tmp_path)])
    config = tmp_path / "style.json"
    config.write_text(contents)
    out = tmp_path / "report"
    out.mkdir()
    previous = {}
    for suffix in ("loci.tsv", "report_windows.tsv", "report.json", "raw.png", "profiles_all.pdf"):
        result = out / f"comparison.{suffix}"
        previous[result] = f"previous {suffix}".encode()
        result.write_bytes(previous[result])

    args = [
        "report",
        "--manifest",
        str(path),
        "--output-dir",
        str(out),
        "--plot-config",
        str(config),
    ]
    assert main(args) == 2
    captured = capsys.readouterr()
    assert not captured.out
    assert f"--plot-config {config.resolve()}" in captured.err
    assert key in captured.err and "Traceback" not in captured.err
    assert {p: p.read_bytes() for p in out.glob("comparison.*")} == previous
    assert not list(out.glob(".comparison.staging-*"))


def test_report_keeps_unrelated_plot_errors_distinct(tmp_path, monkeypatch):
    def fail_render(*args, **kwargs):
        raise ValueError("Unrelated rendering failure")

    monkeypatch.setattr("kffractbias.comparison_plot.plot_comparison", fail_render)
    path = manifest(tmp_path, [fixture(tmp_path)])
    config = tmp_path / "style.json"
    config.write_text("{}")
    with pytest.raises(ValueError, match="^Unrelated rendering failure$"):
        comparison_report(path, tmp_path / "out", plot_config_file=config)


def test_five_copies_are_normalised_by_five_with_zero_and_duplicate_hits(tmp_path):
    item = fixture(tmp_path)
    original_bed = item.query_bed.read_text()
    original_map = item.mapping_file.read_text().splitlines()[1:]
    original_blocks = item.synteny_file.read_text().split("###\n")[1:]
    for copy in "CDE":
        item.query_bed.write_text(
            item.query_bed.read_text()
            + "".join(
                line.replace("_A", "_" + copy).replace("A", copy)
                for line in original_bed.splitlines(keepends=True)
                if "_A\t" in line
            )
        )
        item.mapping_file.write_text(
            item.mapping_file.read_text()
            + "".join(
                line.replace("A", copy).replace("_A", "_" + copy) + "\n"
                for line in original_map
                if "\tA\t" in line
            )
        )
        item.synteny_file.write_text(
            item.synteny_file.read_text()
            + "".join(
                "###\n" + block.replace("A", copy)
                for block in original_blocks
                if "\tfirst1A" in block or "\tfirst2A" in block
            )
        )
    item.synteny_file.write_text(item.synteny_file.read_text() + "###\nt1_0\tfirst1E0\t100\n")
    _, p, _ = build_loci(replace(item, expected_copies=5), minimum_anchors=2, trim=0)
    assert [r["retained_copies"] for r in p[:6]] == [5, 5, 4, 5, 4, 5]
    windows, _ = aligned_windows(
        [p], window_size=3, step_size=3, denominator="all", minimum_callable_fraction=1
    )
    assert windows[0][0]["normalised_percent"] == pytest.approx(100 * 14 / 15)
    assert windows[0][0]["total_percent"] == pytest.approx(100 * 14 / 3)


def test_no_complete_callable_window_preserves_loci_and_explicit_empty_outputs(tmp_path):
    item = fixture(tmp_path)
    path = manifest(tmp_path, [item])
    out = tmp_path / "output"
    result = comparison_report(
        path,
        out,
        window_size=100,
        minimum_anchors=2,
        trim=0,
        denominator="callable",
        plot_config={
            "reference_seqids": ["chr1", "chr2"],
            "representative_seqids": ["chr1"],
            "width_pt": 650,
            "height_pt": 260,
        },
    )
    assert result["reference_loci"] == result["common_callable_loci"] == 12
    assert result["windows_per_analysis"] == result["estimable_windows_per_analysis"] == 0
    assert len((out / "comparison.report_windows.tsv").read_text().splitlines()) == 1
    assert len((out / "comparison.loci.tsv").read_text().splitlines()) == 13
    assert all(
        (out / ("comparison." + ext)).exists()
        for ext in ["normalised.pdf", "raw.pdf", "profiles_all.pdf"]
    )


def test_empty_plot_uses_selected_reference_and_snapshots(tmp_path, monkeypatch):
    from kffractbias import comparison_plot

    item = fixture(tmp_path)
    path = manifest(tmp_path, [item])
    original = comparison_plot.plot_comparison

    def plot(items, *args, **kwargs):
        assert items[0].target_bed != item.target_bed
        assert items[0].mapping_file != item.mapping_file
        return original(items, *args, **kwargs)

    monkeypatch.setattr(comparison_plot, "plot_comparison", plot)
    report = comparison_report(
        path, tmp_path / "out", target_seqids=("chr2",), window_size=100, plot_config={}
    )
    assert report["plot"]["reference_seqids"] == ["chr2"]
    assert report["plot"]["reference_gene_limits"] == {"chr2": [1, 6]}


@pytest.mark.parametrize(
    "denominator,raw", [("all", False), ("callable", False), ("syntenic", True), ("all", True)]
)
def test_pairwise_windows_are_invariant_to_other_analyses(tmp_path, denominator, raw):
    a, b = fixture(tmp_path, "a"), fixture(tmp_path, "b")
    # The second pair lacks all evidence on chr2 and one reference locus on chr1.
    b.synteny_file.write_text(
        "".join(
            line
            for line in b.synteny_file.read_text().splitlines(keepends=True)
            if not line.startswith(("t2_", "t1_1\t"))
        )
    )
    config = {
        "window_size": 3,
        "minimum_anchors": 2,
        "trim": 0,
        "comparison_scope": "pairwise",
        "denominator": denominator,
        "raw": raw,
    }
    multi = comparison_report(manifest(tmp_path, [b, a]), tmp_path / "multi", **config)
    with (tmp_path / "multi/comparison.report_windows.tsv").open() as stream:
        multi_rows = list(csv.DictReader(stream, delimiter="\t"))
    for item in [a, b]:
        single_dir = tmp_path / item.analysis_id
        single = comparison_report(manifest(tmp_path, [item]), single_dir, **config)
        with (single_dir / "comparison.report_windows.tsv").open() as stream:
            single_rows = list(csv.DictReader(stream, delimiter="\t"))
        assert [r for r in multi_rows if r["analysis_id"] == item.analysis_id] == single_rows
        assert (
            multi["counts_per_analysis"][item.analysis_id]
            == single["counts_per_analysis"][item.analysis_id]
        )
    assert multi["schema_version"] == 2
    assert "common_callable_loci" not in multi
    assert all("common_callable_genes" not in row for row in multi_rows)
    assert multi["counts_per_analysis"]["a"]["selected_reference_loci"] == 12
    if denominator == "syntenic":
        assert multi["counts_per_analysis"]["b"]["selected_reference_loci"] == 5
        assert multi["counts_per_analysis"]["b"]["windows"] == 3
        first = next(r for r in multi_rows if r["analysis_id"] == "b")
        assert first["start_gene"] == "t1_0" and first["end_gene"] == "t1_3"
        assert float(first["normalised_percent"]) == pytest.approx(100 * 5 / 6)


def test_pairwise_copy_curves_do_not_require_all_copies_callable(tmp_path):
    item = fixture(tmp_path)
    item.synteny_file.write_text(
        "".join(
            line
            for line in item.synteny_file.read_text().splitlines(keepends=True)
            if "\tfirst1B" not in line
        )
    )
    _, p, _ = build_loci(item, minimum_anchors=2, trim=0, raw=True)
    assert all(not r["group_id"] for r in p[:6])
    out = tmp_path / "pair"
    comparison_report(
        manifest(tmp_path, [item]),
        out,
        comparison_scope="pairwise",
        raw=True,
        window_size=3,
        denominator="syntenic",
        minimum_anchors=2,
        trim=0,
    )
    with (out / "comparison.report_windows.tsv").open() as stream:
        row = next(csv.DictReader(stream, delimiter="\t"))
    assert json.loads(row["copy_percent"]) == {"G1:A": 100}
    assert float(row["normalised_percent"]) == 50


@pytest.mark.parametrize("scope", ["shared", "pairwise"])
def test_publication_style_does_not_change_locus_or_window_tables(tmp_path, scope):
    item = fixture(tmp_path)
    path = manifest(tmp_path, [item])
    options = {
        "comparison_scope": scope,
        "raw": True,
        "window_size": 3,
        "minimum_anchors": 2,
        "trim": 0,
        "denominator": "syntenic",
    }
    baseline = comparison_report(path, tmp_path / "tables", **options)
    styled = comparison_report(
        path,
        tmp_path / "styled",
        **options,
        plot_config={
            "palette": "pastel",
            "series_colours": {"first": {"A": "#8bb9dc", "B": "#e6b979"}},
            "total_colour": "#b53c31",
            "legend": "graphical",
            "all_profiles_scale": "raw",
            "width_pt": 650,
            "height_pt": 300,
        },
    )
    for suffix in ["loci.tsv", "report_windows.tsv"]:
        assert (tmp_path / "tables" / ("comparison." + suffix)).read_bytes() == (
            tmp_path / "styled" / ("comparison." + suffix)
        ).read_bytes()
    if scope == "pairwise":
        assert baseline["counts_per_analysis"] == styled["counts_per_analysis"]
    else:
        for key in ("windows_per_analysis", "estimable_windows_per_analysis"):
            assert baseline[key] == styled[key] == 8


def test_pairwise_fragment_or_and_native_segment_signature(tmp_path):
    item = fixture(tmp_path)
    item.query_bed.write_text(item.query_bed.read_text() + "fragment\t0\t90\textra\n")
    item.mapping_file.write_text(item.mapping_file.read_text() + "extra\tG1\tA\tfragment\n")
    item.synteny_file.write_text(
        item.synteny_file.read_text() + "###\nt1_0\textra\t100\nt1_0\textra\t100\n"
    )
    _, loci, _ = build_loci(item, raw=True, minimum_anchors=2, trim=0)
    rows, _ = aligned_windows(
        [loci],
        window_size=3,
        step_size=1,
        denominator="syntenic",
        minimum_callable_fraction=1,
        independent_copies=True,
    )
    first, second = rows[0][:2]
    assert first["copy_percent"]["G1:A"] == second["copy_percent"]["G1:A"] == 100
    assert first["retained_copies"] == 5
    assert len(json.loads(first["segment_ids"]["G1:A"])) == 2
    assert first["segment_ids"]["G1:A"] != second["segment_ids"]["G1:A"]


def test_pairwise_cli_and_invalid_scope_before_output(tmp_path):
    item = fixture(tmp_path)
    path = manifest(tmp_path, [item])
    out = tmp_path / "out"
    assert (
        main(
            [
                "report",
                "--manifest",
                str(path),
                "--output-dir",
                str(out),
                "--window-size",
                "3",
                "--comparison-scope",
                "pairwise",
                "--raw-unmasked",
                "--denominator",
                "syntenic",
                "--no-plot",
            ]
        )
        == 0
    )
    summary = json.loads((out / "comparison.report.json").read_text())
    assert summary["parameters"]["comparison_scope"] == "pairwise"
    assert summary["counts_per_analysis"]["first"]["estimable_windows"] == 8
    with pytest.raises(ValueError, match="comparison_scope"):
        comparison_report(path, tmp_path / "bad", comparison_scope="unknown")
    assert not (tmp_path / "bad").exists()


def test_pairwise_plots_allow_different_chromosomes_and_empty_first_pair(tmp_path, monkeypatch):
    import matplotlib.figure

    observed_axes = []
    original = matplotlib.figure.Figure.savefig

    def capture(figure, *args, **kwargs):
        observed_axes.extend(
            (axis.get_title(), axis.get_xlim())
            for axis in figure.axes
            if axis.get_xlabel() == "Gene rank"
        )
        return original(figure, *args, **kwargs)

    monkeypatch.setattr(matplotlib.figure.Figure, "savefig", capture)
    a, b = fixture(tmp_path, "a"), fixture(tmp_path, "b")
    # Keep independent assignments but leave fewer than W detected loci for a.
    a.synteny_file.write_text("###\nt1_0\ta1A0\t100\n")
    summary = comparison_report(
        manifest(tmp_path, [a, b]),
        tmp_path / "out",
        comparison_scope="pairwise",
        raw=True,
        denominator="syntenic",
        window_size=3,
        plot_config={"width_pt": 650, "height_pt": 520},
    )
    assert summary["counts_per_analysis"]["a"]["windows"] == 0
    assert summary["counts_per_analysis"]["b"]["windows"] == 8
    assert summary["plot"]["reference_seqids"] == ["chr1", "chr2"]

    assert observed_axes and all(limits == (1, 6) for _, limits in observed_axes)
    assert summary["plot"]["reference_gene_limits"] == {"chr1": [1, 6], "chr2": [1, 6]}
