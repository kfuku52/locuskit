import csv
import hashlib
import json
from dataclasses import replace
from pathlib import Path

import pytest

from kffractbias.analysis import AnalysisConfig, _write_rows, calculate_fractionation_bias
from kffractbias.io import open_text


def write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


def make_inputs(tmp_path):
    target = write(
        tmp_path / "target.bed",
        "chr1\t0\t10\tt1\t0\t+\n"
        "chr1\t20\t30\tt2\t0\t+\n"
        "chr1\t40\t50\tt3\t0\t+\n"
        "chr1\t60\t70\tt4\t0\t+\n",
    )
    query = write(
        tmp_path / "query.bed",
        "chrA\t0\t10\tq1\t0\t+\nchrA\t20\t30\tq2\t0\t+\nchrB\t0\t10\tq3\t0\t+\n",
    )
    anchors = write(
        tmp_path / "target.query.anchors",
        "###\nt1\tq1\t100\nt2\tq2\t100\n###\nt3\tq3\t100\n",
    )
    return target, query, anchors


def read_tsv(path):
    with open_text(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


@pytest.mark.parametrize("suffix", [".tsv", ".tsv.gz"])
def test_write_rows_preserves_single_column_values(tmp_path, suffix):
    path = tmp_path / f"genes{suffix}"
    rows = ({"gene": "gα"}, {"gene": 42})
    assert _write_rows(path, ("gene",), iter(rows), collect=True) == rows
    assert read_tsv(path) == [{"gene": "gα"}, {"gene": "42"}]


@pytest.mark.parametrize("window_size", [1, 2])
def test_streamed_tsv_bytes_and_hashes_with_quoted_ids(tmp_path, window_size):
    target = write(tmp_path / "target.bed", 'chr1\t0\t3\tt"1\n')
    query = write(tmp_path / "query.bed", "q10\t0\t3\tb\nq2\t0\t3\ta\n")
    anchors = write(tmp_path / "pairs.anchors", 't"1\ta\n')
    result = calculate_fractionation_bias(
        AnalysisConfig(
            anchors,
            "jcvi",
            target,
            query,
            tmp_path / "out",
            window_size=window_size,
            include_unmatched_query_seqids=True,
            make_plot=False,
            collect_rows=False,
        )
    )
    genes = (
        b"target_seqid\ttarget_gene\ttarget_rank\tquery_seqid\tretained\tquery_genes\n"
        b'chr1\t"t""1"\t1\tq2\t1\ta\n'
        b'chr1\t"t""1"\t1\tq10\t0\t\n'
    )
    windows = (
        b"target_seqid\tquery_seqid\twindow_index\tstart_rank\tend_rank\tstart_gene\tend_gene\t"
        b"retained_count\twindow_size\tretention_fraction\tretention_percent\n"
    )
    if window_size == 1:
        windows += (
            b'chr1\tq2\t1\t1\t1\t"t""1"\t"t""1"\t1\t1\t1\t100\n'
            b'chr1\tq10\t1\t1\t1\t"t""1"\t"t""1"\t0\t1\t0\t0\n'
        )
    assert result.genes_path.read_bytes() == genes
    assert result.windows_path.read_bytes() == windows
    hashes = json.loads(result.summary_path.read_text())["output_sha256"]
    assert hashes["genes"] == hashlib.sha256(genes).hexdigest()
    assert hashes["windows"] == hashlib.sha256(windows).hexdigest()


def test_syntenic_denominator_removes_unmatched_target_genes(tmp_path):
    target, query, anchors = make_inputs(tmp_path)
    result = calculate_fractionation_bias(
        AnalysisConfig(
            synteny_path=anchors,
            synteny_format="auto",
            target_bed=target,
            query_bed=query,
            output_dir=tmp_path / "out",
            denominator="syntenic",
            window_size=2,
            make_plot=False,
        )
    )
    summary = json.loads(result.summary_path.read_text(encoding="utf-8"))
    assert summary["counts"]["target_gene_count"] == 4
    assert summary["counts"]["analyzed_target_gene_count"] == 3
    assert len(read_tsv(result.windows_path)) == 4
    assert summary["parameters"]["synteny_format"] == "jcvi"
    assert summary["parameters"]["requested_synteny_format"] == "auto"


def test_exact_sequence_filtering(tmp_path):
    target, query, anchors = make_inputs(tmp_path)
    result = calculate_fractionation_bias(
        AnalysisConfig(
            synteny_path=anchors,
            synteny_format="jcvi",
            target_bed=target,
            query_bed=query,
            output_dir=tmp_path / "out",
            window_size=2,
            query_seqids=("chrA",),
            make_plot=False,
        )
    )
    assert {row["query_seqid"] for row in result.window_rows} == {"chrA"}


def test_filtered_pairs_count_unique_matches_and_keep_explicit_unmatched_sequences(tmp_path):
    target = write(tmp_path / "target.bed", "t1\t0\t3\ta\nt2\t0\t3\tb\nt3\t0\t3\tc\n")
    query = write(tmp_path / "query.bed", "q1\t0\t3\tx\nq2\t0\t3\ty\nq10\t0\t3\tz\n")
    anchors = write(tmp_path / "pairs.anchors", "y\ta\na\ty\nb\tx\nc\tz\nz\tc\n")
    config = AnalysisConfig(
        anchors,
        "jcvi",
        target,
        query,
        tmp_path / "out",
        target_seqids=("t1,t2",),
        query_seqids=("q10,q2",),
        denominator="syntenic",
        window_size=1,
        make_plot=False,
    )
    result = calculate_fractionation_bias(config)
    summary = json.loads(result.summary_path.read_text())
    assert summary["parameters"]["target_seqids"] == ["t1", "t2"]
    assert summary["parameters"]["query_seqids"] == ["q2", "q10"]
    assert summary["counts"] == {
        "input_target_gene_count": 3,
        "input_query_gene_count": 3,
        "target_gene_count": 2,
        "query_gene_count": 2,
        "analyzed_target_gene_count": 1,
        "analyzed_query_sequence_count": 2,
        "input_synteny_record_count": 5,
        "duplicate_synteny_pair_count": 2,
        "sequence_filtered_synteny_pair_count": 2,
        "synteny_pair_count": 1,
        "gene_table_row_count": 2,
        "window_table_row_count": 2,
    }
    assert [(row["query_seqid"], row["query_genes"]) for row in result.gene_rows] == [
        ("q2", "y"),
        ("q10", ""),
    ]
    assert [row["retained_count"] for row in result.window_rows] == [1, 0]
    with pytest.raises(ValueError, match="No synteny pairs remained"):
        calculate_fractionation_bias(replace(config, query_seqids=("q10",)))


@pytest.mark.parametrize("axis", ["target", "query"])
def test_explicit_empty_sequence_selection(tmp_path, axis):
    target, query, anchors = make_inputs(tmp_path)
    config = AnalysisConfig(anchors, "jcvi", target, query, tmp_path / "out", make_plot=False)
    with pytest.raises(ValueError, match=f"Empty {axis} sequence selection"):
        calculate_fractionation_bias(replace(config, **{f"{axis}_seqids": ("", " ,\t,")}))


def test_invalid_exclusion_regex_is_reported_as_value_error(tmp_path):
    target, query, anchors = make_inputs(tmp_path)
    with pytest.raises(ValueError, match="Invalid sequence exclusion regex"):
        calculate_fractionation_bias(
            AnalysisConfig(
                synteny_path=anchors,
                synteny_format="jcvi",
                target_bed=target,
                query_bed=query,
                output_dir=tmp_path / "out",
                exclude_seqid_regex="[",
                make_plot=False,
            )
        )


def test_self_synteny_removes_identity_and_mirrors_then_maps_both_directions(tmp_path):
    bed = write(
        tmp_path / "self.bed",
        "chr1\t0\t10\tg1\nchr1\t20\t30\tg2\nchr2\t0\t10\tg3\nchr2\t20\t30\tg4\n",
    )
    anchors = write(
        tmp_path / "self.self.anchors",
        "###\ng1\tg1\t100\ng1\tg3\t90\ng3\tg1\t90\n###\ng2\tg4\t80\n",
    )
    result = calculate_fractionation_bias(
        AnalysisConfig(
            synteny_path=anchors,
            synteny_format="jcvi",
            target_bed=bed,
            query_bed=bed,
            output_dir=tmp_path / "out",
            analysis_mode="self_synteny_retention",
            window_size=1,
            make_plot=False,
        )
    )
    retained_pairs = {
        (row["target_gene"], row["query_genes"]) for row in result.gene_rows if row["retained"] == 1
    }
    assert retained_pairs == {("g1", "g3"), ("g2", "g4"), ("g3", "g1"), ("g4", "g2")}
    summary = json.loads(result.summary_path.read_text(encoding="utf-8"))
    assert summary["analysis_mode"] == "self_synteny_retention"
    assert summary["counts"]["input_synteny_pair_count"] == 4
    assert summary["counts"]["synteny_pair_count"] == 2
    assert summary["counts"]["directed_synteny_pair_count"] == 4
    assert summary["counts"]["removed_identity_pair_count"] == 1
    assert summary["counts"]["removed_mirrored_pair_count"] == 1
    assert summary["counts"]["interchromosomal_pair_count"] == 2


def test_self_pairs_are_filtered_before_counting_identities_and_mirrors(tmp_path):
    shared = "chr1\t0\t3\ta\nchr1\t5\t8\tb\nchr2\t0\t3\tc\n"
    target = write(tmp_path / "target.bed", shared + "skip\t0\t3\td\n")
    query = write(tmp_path / "query.bed", shared + "skip\t1\t3\td\n")
    anchors = write(tmp_path / "pairs.anchors", "b\ta\nb\ta\na\tb\nc\tb\nc\tc\nd\td\nd\ta\na\td\n")
    config = AnalysisConfig(
        anchors,
        "auto",
        target,
        query,
        tmp_path / "out",
        analysis_mode="self_synteny_retention",
        exclude_seqid_regex="skip",
        make_plot=False,
    )
    result = calculate_fractionation_bias(config)
    counts = json.loads(result.summary_path.read_text())["counts"]
    assert counts["input_synteny_record_count"] == 8
    assert counts["duplicate_synteny_pair_count"] == 1
    assert counts["sequence_filtered_synteny_pair_count"] == 3
    assert counts["input_synteny_pair_count"] == 4
    assert counts["removed_identity_pair_count"] == 1
    assert counts["removed_mirrored_pair_count"] == 1
    assert counts["synteny_pair_count"] == 2
    assert counts["intrachromosomal_pair_count"] == counts["interchromosomal_pair_count"] == 1
    assert counts["directed_synteny_pair_count"] == 4
    assert [
        (row["target_gene"], row["query_genes"]) for row in result.gene_rows if row["retained"]
    ] == [("a", "b"), ("b", "a"), ("b", "c"), ("c", "b")]
    with pytest.raises(ValueError, match="No non-identity self-synteny pairs"):
        calculate_fractionation_bias(replace(config, exclude_seqid_regex="chr1|skip"))


def test_self_synteny_requires_identical_bed_coordinates(tmp_path):
    target = write(tmp_path / "target.bed", "chr1\t0\t10\tg1\nchr2\t0\t10\tg2\n")
    query = write(tmp_path / "query.bed", "chr1\t1\t10\tg1\nchr2\t0\t10\tg2\n")
    anchors = write(tmp_path / "self.anchors", "g1\tg2\t10\n")
    with pytest.raises(ValueError, match="identical target and query BED"):
        calculate_fractionation_bias(
            AnalysisConfig(
                synteny_path=anchors,
                synteny_format="jcvi",
                target_bed=target,
                query_bed=query,
                output_dir=tmp_path / "out",
                analysis_mode="self_synteny_retention",
                make_plot=False,
            )
        )


def test_output_limit_checks_exact_combined_rows_before_replacing_results(tmp_path, capsys):
    target, query, anchors = make_inputs(tmp_path)
    config = AnalysisConfig(
        anchors,
        "jcvi",
        target,
        query,
        tmp_path / "out",
        window_size=2,
        make_plot=False,
        max_output_rows=14,
    )
    result = calculate_fractionation_bias(config)
    before = {
        path: path.read_bytes()
        for path in (result.genes_path, result.windows_path, result.summary_path)
    }
    with pytest.raises(ValueError, match="requires 14 rows.*max-output-rows 13"):
        calculate_fractionation_bias(replace(config, max_output_rows=13))
    assert {path: path.read_bytes() for path in before} == before
    assert "8 gene rows, 6 window rows" in capsys.readouterr().err
    result = calculate_fractionation_bias(
        replace(config, denominator="syntenic", max_output_rows=10)
    )
    assert len(result.gene_rows) + len(result.window_rows) == 10
    assert json.loads(result.summary_path.read_text())["parameters"]["max_output_rows"] == 10
