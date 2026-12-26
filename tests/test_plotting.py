from pathlib import Path

import pytest

from kffractbias.analysis import AnalysisConfig, calculate_fractionation_bias


def write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


@pytest.fixture
def pages(monkeypatch):
    pytest.importorskip("matplotlib")
    from matplotlib.backends.backend_pdf import PdfPages

    figures = []
    savefig = PdfPages.savefig

    def capture(pdf, figure, **kwargs):
        figures.append(figure)
        return savefig(pdf, figure, **kwargs)

    monkeypatch.setattr(PdfPages, "savefig", capture)
    return figures


@pytest.mark.parametrize("size, midpoint", [(3, 2), (4, 2.5)])
def test_rank_ticks_follow_distinct_window_midpoints(tmp_path, pages, size, midpoint):
    from kffractbias.io import Gene
    from kffractbias.plotting import plot_windows
    from kffractbias.profiles import RetentionProfile

    profile = RetentionProfile(
        {
            chrom: [Gene(chrom, i, i + 1, f"{chrom}_{i}") for i in range(length)]
            for chrom, length in [("a", size), ("b", size + 4), ("c", size + 200)]
        },
        ["q1", "q2"],
        {},
        size,
        2,
    )
    plot_windows(
        profile.window_rows(),
        tmp_path / "plot.pdf",
        tmp_path / "plot.png",
        target_name="T",
        query_name="Q",
        window_size=size,
    )
    single, few, many = pages[0].axes
    for axis, expected in [(single, [midpoint]), (few, [midpoint, midpoint + 2, midpoint + 4])]:
        assert list(axis.get_xticks()) == expected
        assert [t.get_text() for t in axis.get_xticklabels()] == list(map(str, expected))
    ticks = many.get_xticks()
    assert 2 <= len(ticks) <= 10
    assert all(many.get_xlim()[0] <= t <= many.get_xlim()[1] and t.is_integer() for t in ticks)
    assert [t.get_text() for t in many.get_xticklabels()] == [str(int(t)) for t in ticks]


def test_single_window_markers_and_literal_labels(tmp_path, pages):
    import matplotlib as mpl

    from kffractbias.io import Gene
    from kffractbias.plotting import plot_windows
    from kffractbias.profiles import RetentionProfile

    queries = ["_q$1$", "q$2$"]
    profile = RetentionProfile(
        {
            "c$1$": [Gene("c$1$", 0, 3, "t")],
            "d2": [Gene("d2", i, i + 1, str(i)) for i in range(3)],
        },
        queries,
        {"t": {queries[0]: {"hit"}}},
        1,
        1,
    )
    before = mpl.rcParams.copy()
    plot_windows(
        profile.window_rows(),
        tmp_path / "plot.pdf",
        tmp_path / "plot.png",
        target_name="T$1$",
        query_name="Q$2$",
        window_size=1,
    )
    (page,) = pages
    single, dense = page.axes
    assert [line.get_ydata().tolist() for line in single.lines] == [[100], [0]]
    assert all(line.get_marker() == "o" and line.get_markevery() == [0] for line in single.lines)
    assert single.get_ylim() == (-2, 102)
    assert all(line.get_marker() == "None" and line.get_linestyle() == "-" for line in dense.lines)
    for axis in page.axes:
        assert [t.get_text() for t in axis.get_legend().get_texts()] == queries
    labels = [t for t in page.findobj(mpl.text.Text) if "$" in t.get_text()]
    assert {t.get_text() for t in labels} >= {
        "T$1$: c$1$",
        "Q$2$",
        "kfFractBias: T$1$ vs Q$2$ (page 1)",
        *queries,
    }
    assert all(not t.get_parse_math() for t in labels)
    assert mpl.rcParams.copy() == before


def test_plot_outputs_are_created_and_stale_plots_are_removed(tmp_path: Path) -> None:
    pytest.importorskip("matplotlib")
    target = write(tmp_path / "target.bed", "chr2\t0\t10\tt1\nchr10\t0\t10\tt2\n")
    query = write(tmp_path / "query.bed", "chrA\t0\t10\tq1\n")
    anchors = write(tmp_path / "pairs.anchors", "t1\tq1\t10\nt2\tq1\t10\n")
    output_dir = tmp_path / "output"
    plotted = calculate_fractionation_bias(
        AnalysisConfig(
            synteny_path=anchors,
            synteny_format="jcvi",
            target_bed=target,
            query_bed=query,
            output_dir=output_dir,
            window_size=1,
        )
    )

    assert plotted.pdf_path is not None and plotted.pdf_path.stat().st_size > 0
    assert plotted.png_path is not None and plotted.png_path.stat().st_size > 0

    unplotted = calculate_fractionation_bias(
        AnalysisConfig(
            synteny_path=anchors,
            synteny_format="jcvi",
            target_bed=target,
            query_bed=query,
            output_dir=output_dir,
            window_size=1,
            make_plot=False,
        )
    )
    assert unplotted.pdf_path is None
    assert unplotted.png_path is None
    assert not (output_dir / "kffractbias.plot.pdf").exists()
    assert not (output_dir / "kffractbias.plot.png").exists()


def test_plot_failure_preserves_previous_outputs(tmp_path: Path, monkeypatch) -> None:
    target = write(tmp_path / "target.bed", "chr1\t0\t10\tt1\n")
    query = write(tmp_path / "query.bed", "chrA\t0\t10\tq1\n")
    anchors = write(tmp_path / "pairs.anchors", "t1\tq1\t10\n")
    output_dir = tmp_path / "output"
    original = calculate_fractionation_bias(
        AnalysisConfig(
            synteny_path=anchors,
            synteny_format="jcvi",
            target_bed=target,
            query_bed=query,
            output_dir=output_dir,
            window_size=1,
            make_plot=False,
        )
    )
    previous_genes = original.genes_path.read_bytes()
    previous_summary = original.summary_path.read_bytes()

    def fail_plot(*_args, **_kwargs):
        raise RuntimeError("synthetic plot failure")

    monkeypatch.setattr("kffractbias.plotting.plot_windows", fail_plot)
    with pytest.raises(RuntimeError, match="synthetic plot failure"):
        calculate_fractionation_bias(
            AnalysisConfig(
                synteny_path=anchors,
                synteny_format="jcvi",
                target_bed=target,
                query_bed=query,
                output_dir=output_dir,
                window_size=1,
                make_plot=True,
            )
        )

    assert original.genes_path.read_bytes() == previous_genes
    assert original.summary_path.read_bytes() == previous_summary


def test_many_sequences_are_paginated_without_losing_panels(tmp_path):
    pytest.importorskip("matplotlib")
    import re

    import matplotlib.pyplot as plt

    from kffractbias.io import Gene
    from kffractbias.plotting import plot_windows
    from kffractbias.profiles import RetentionProfile

    profile = RetentionProfile(
        {f"t{i}": [Gene(f"t{i}", 0, 3, f"gene{i}")] for i in range(8)},
        [f"q{i}" for i in range(13)],
        {},
        1,
        1,
    )
    pdf, png = tmp_path / "plot.pdf", tmp_path / "plot.png"
    metadata = plot_windows(
        profile.window_rows(), pdf, png, target_name="target", query_name="query", window_size=1
    )
    assert metadata["panels"] == 16
    assert metadata["pdf_pages"] == 3
    assert len(re.findall(rb"/Type /Page\b", pdf.read_bytes())) == 3
    assert png.stat().st_size > 0
    assert not plt.get_fignums()
