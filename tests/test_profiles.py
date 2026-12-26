import csv
import json
import os
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import pytest

from kffractbias.analysis import AnalysisConfig, calculate_fractionation_bias
from kffractbias.io import Gene
from kffractbias.profiles import RetentionProfile


def test_gene_rows_preserve_zero_single_and_naturally_sorted_matches():
    genes = [Gene("chr1", i, i + 1, f"t{i}") for i in range(3)]
    mappings = {
        "t1": {"q2": {"g10"}},
        "t2": {"q2": {"g2", "g10", "g02"}, "q10": set()},
    }
    profile = RetentionProfile({"chr1": genes}, ["q2", "q10"], mappings, 1, 1)
    assert [
        (
            row["target_gene"],
            row["target_rank"],
            row["query_seqid"],
            row["retained"],
            row["query_genes"],
        )
        for row in profile.gene_rows()
    ] == [
        ("t0", 1, "q2", 0, ""),
        ("t0", 1, "q10", 0, ""),
        ("t1", 2, "q2", 1, "g10"),
        ("t1", 2, "q10", 0, ""),
        ("t2", 3, "q2", 1, "g02;g2;g10"),
        ("t2", 3, "q10", 0, ""),
    ]


def test_window_text_tracks_repeated_counts_and_window_size():
    genes = [Gene("chr1", i, i + 1, f"t{i}") for i in range(7)]
    mappings = {f"t{i}": {"q": {"a", "b"}} for i in (0, 1, 2, 6)}
    mappings["t3"] = {"q": set()}
    profile = RetentionProfile({"chr1": genes}, ["q"], mappings, 3, 1)
    assert [
        (row["retained_count"], row["retention_fraction"], row["retention_percent"])
        for row in profile.window_rows()
    ] == [
        (3, "1", "100"),
        (2, "0.6666666667", "66.66666667"),
        (1, "0.3333333333", "33.33333333"),
        (0, "0", "0"),
        (1, "0.3333333333", "33.33333333"),
    ]

    # The same counts have different text in a new profile with a smaller denominator.
    shorter = replace(profile, window_size=2, step_size=5)
    assert [
        (
            row["start_rank"],
            row["retained_count"],
            row["retention_fraction"],
            row["retention_percent"],
        )
        for row in shorter.window_rows()
    ] == [(1, 2, "1", "100"), (6, 1, "0.5", "50")]


@pytest.mark.parametrize("step", [1, 17, 300, 353, 10**20])
def test_window_counts_match_binary_gene_rows_across_steps(step):
    # Counts can exceed 255 even though each gene contributes at most one.
    genes = [Gene("chr1", i, i + 1, f"t{i}") for i in range(1003)]
    mappings = {gene.gene_id: {"q": {"a", "b"}} for i, gene in enumerate(genes) if i % 11}
    size = 300
    profile = RetentionProfile({"chr1": genes}, ["q", "unmatched"], mappings, size, step)
    expected = []
    for query in profile.query_seqids:
        flags = [row["retained"] for row in profile.gene_rows() if row["query_seqid"] == query]
        for index, start in enumerate(range(0, len(genes) - size + 1, step), 1):
            count = sum(flags[i] for i in range(start, start + size))
            expected.append((query, index, start + 1, start + size, count))
    assert [
        (r["query_seqid"], r["window_index"], r["start_rank"], r["end_rank"], r["retained_count"])
        for r in profile.window_rows()
    ] == expected


def test_streamed_and_collected_tables_are_identical(tmp_path):
    target = tmp_path / "target.bed"
    query = tmp_path / "query.bed"
    anchors = tmp_path / "pairs.anchors"
    target.write_text("chr1\t0\t3\tt1\nchr1\t10\t13\tt2\nchr2\t0\t3\tt3\n")
    query.write_text("chrA\t0\t3\tq1\nchrB\t0\t3\tq2\n")
    anchors.write_text("t1\tq1\t10\nt3\tq2\t10\n")
    config = AnalysisConfig(
        anchors, "jcvi", target, query, tmp_path / "collected", window_size=2, make_plot=False
    )
    collected = calculate_fractionation_bias(config)
    streamed = calculate_fractionation_bias(
        replace(config, output_dir=tmp_path / "streamed", collect_rows=False)
    )
    assert streamed.gene_rows == streamed.window_rows == ()
    assert collected.genes_path.read_bytes() == streamed.genes_path.read_bytes()
    assert collected.windows_path.read_bytes() == streamed.windows_path.read_bytes()
    assert json.loads(streamed.summary_path.read_text())["counts"]["gene_table_row_count"] == len(
        collected.gene_rows
    )


def _run_benchmark(*args):
    script = Path(__file__).resolve().parents[1] / "scripts/benchmark.py"
    return subprocess.run(
        [sys.executable, script, "--genes", "12", *args], capture_output=True, text=True
    )


@pytest.mark.parametrize("size,step,rows", [(2, 1, 20), (2, 4, 8), (7, 1, 0)])
def test_benchmark_counts_complete_windows(size, step, rows):
    # Two six-gene chromosomes, each profiled against both queries.
    run = _run_benchmark("--queries", "2", "--window-size", str(size), "--step-size", str(step))
    run.check_returncode()
    report = json.loads(run.stdout)
    assert report["gene_rows"] == 24
    assert report["window_rows"] == rows
    assert set(report["tsv_sha256"]) == {"genes", "windows"}


@pytest.mark.parametrize(
    "args,error",
    [
        (["--queries", "13"], "--queries cannot exceed --genes"),
        (["--queries", "2", "--window-size", "0"], "--window-size must be positive"),
        (["--queries", "2", "--step-size", "-1"], "--step-size must be positive"),
    ],
)
def test_benchmark_rejects_invalid_workloads(args, error):
    run = _run_benchmark(*args)
    assert run.returncode == 2
    assert error in run.stderr
    assert not run.stdout


def test_hash_seed_does_not_change_table_order(tmp_path):
    target = tmp_path / "target.bed"
    query = tmp_path / "query.bed"
    anchors = tmp_path / "pairs.anchors"
    target.write_text("chr1\t0\t3\tt1\n")
    query.write_text(
        "Q1\t0\t3\ta\nq1\t0\t3\tb\nq01\t0\t3\tc\nq1\t10\t13\tb01\nq1\t20\t23\tB1\nq1\t30\t33\tb1\n"
    )
    anchors.write_text("".join(f"t1\t{gene}\t10\n" for gene in ("a", "b", "c", "b01", "B1", "b1")))
    results = []
    for seed in (1, 2):
        output = tmp_path / str(seed)
        subprocess.run(
            [
                sys.executable,
                "-m",
                "kffractbias",
                "calculate",
                "--synteny",
                str(anchors),
                "--target-bed",
                str(target),
                "--query-bed",
                str(query),
                "--output-dir",
                str(output),
                "--window-size",
                "1",
                "--no-plot",
            ],
            env={**os.environ, "PYTHONHASHSEED": str(seed)},
            check=True,
            capture_output=True,
        )
        results.append(
            (
                (output / "kffractbias.genes.tsv").read_bytes(),
                (output / "kffractbias.windows.tsv").read_bytes(),
            )
        )
    assert len(set(results)) == 1


@pytest.mark.parametrize(
    "denominator,expected",
    [
        (
            "all",
            [
                ("chrA", "t1", "t3", 1),
                ("chrA", "t3", "t5", 1),
                ("chrB", "t1", "t3", 1),
                ("chrB", "t3", "t5", 1),
            ],
        ),
        ("syntenic", [("chrA", "t1", "t4", 2), ("chrB", "t1", "t4", 1)]),
    ],
)
def test_retention_windows_count_genes_and_apply_step_after_filtering(
    tmp_path, denominator, expected
):
    target, query, anchors = (
        tmp_path / name for name in ("target.bed", "query.bed", "pairs.anchors")
    )
    # Unsorted coordinates, two unmatched genes, and a chromosome shorter than a window.
    target.write_text(
        "chr1\t50\t53\tt6\nchr1\t0\t3\tt1\nchr1\t40\t43\tt5\n"
        "chr1\t20\t23\tt3\nchr2\t0\t3\tt7\nchr1\t30\t33\tt4\nchr1\t10\t13\tt2\n"
    )
    query.write_text("chrA\t10\t13\tqa2\nchrB\t0\t3\tqb\nchrA\t0\t3\tqa1\n")
    # Multiple query hits still count as one retained target; reversed/duplicate pairs agree.
    anchors.write_text(
        "t1\tqa1\t10\nqa2\tt1\t10\nt1\tqa1\t10\nt3\tqb\t10\nt4\tqa1\t10\nqb\tt6\t10\nt7\tqa1\t10\n"
    )
    result = calculate_fractionation_bias(
        AnalysisConfig(
            anchors,
            "auto",
            target,
            query,
            tmp_path / "out",
            window_size=3,
            step_size=2,
            denominator=denominator,
            make_plot=False,
            collect_rows=False,
        )
    )
    with result.windows_path.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert {row["target_seqid"] for row in rows} == {"chr1"}
    assert [
        (row["query_seqid"], row["start_gene"], row["end_gene"], int(row["retained_count"]))
        for row in rows
    ] == expected
    assert [int(row["start_rank"]) for row in rows] == (
        [1, 3, 1, 3] if denominator == "all" else [1, 1]
    )
    assert [row["retention_fraction"] for row in rows] == (
        ["0.3333333333"] * 4 if denominator == "all" else ["0.6666666667", "0.3333333333"]
    )
