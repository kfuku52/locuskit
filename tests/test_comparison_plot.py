"""Publication styling must preserve sequence identity and numerical profiles."""

import json
import os
import subprocess
import sys
import xml.etree.ElementTree as ET
from dataclasses import replace
from hashlib import sha256

import pytest

from kffractbias.comparison import ComparisonInput
from kffractbias.comparison_plot import plot_comparison


def inputs(tmp_path, series_count=12):
    reference = tmp_path / "reference.bed"
    query = tmp_path / "query.bed"
    reference.write_text(
        "".join(f"chr{c}\t{i * 100}\t{i * 100 + 90}\tt{c}_{i}\n" for c in [1, 2] for i in range(6))
    )
    query.write_text("".join(f"q{i}\t0\t10\tg{i}\n" for i in range(1, series_count + 2)))
    item = ComparisonInput("a", "Example_species", 2, reference, query, tmp_path / "anchors", None)
    rows = []
    for chrom, first in [("chr1", 1), ("chr2", 2)]:
        for start in [1, 4]:
            values = {
                f"all:q{i}": (60 if i == 2 else 40 if i == 3 else 1)
                for i in range(first, series_count + 1)
            }
            rows.append(
                {
                    "target_seqid": chrom,
                    "start_rank": start,
                    "end_rank": start + 2,
                    "total_percent": sum(values.values()),
                    "normalised_percent": sum(values.values()) / 2,
                    "copy_percent": values,
                    "segment_ids": {k: k for k in values},
                }
            )
    return item, rows


def draw(tmp_path, config, series_count=12):
    item, rows = inputs(tmp_path, series_count)
    return render(tmp_path, item, rows, {"width_pt": 650, "height_pt": 300, **config})


def figure_paths(out, prefix=""):
    outputs = {
        f"{kind}_{ext}": out / f"{prefix}{kind}.{ext}"
        for kind in ["normalised", "raw"]
        for ext in ["pdf", "png", "svg"]
    }
    outputs["all_pdf"] = out / f"{prefix}profiles_all.pdf"
    return outputs


def render(tmp_path, item, rows, config):
    out = tmp_path / "plots"
    out.mkdir()
    outputs = figure_paths(out)
    return plot_comparison(
        [item],
        [rows],
        {p: p for p in outputs.values()},
        outputs,
        config,
    )


def test_figure_hashes_ignore_staging_paths_and_respect_svg_salt(tmp_path):
    import matplotlib as mpl

    item, rows = inputs(tmp_path, series_count=3)
    outputs = figure_paths(tmp_path)

    def save(name, salt):
        stage = tmp_path / name
        stage.mkdir()
        staged = {p: stage / f"{name}-{p.name}" for p in outputs.values()}
        with mpl.rc_context({"svg.hashsalt": salt}):
            before = mpl.rcParams.copy()
            plot_comparison([item], [rows], staged, outputs, {"dpi": 72})
            assert mpl.rcParams.copy() == before
        hashes = {}
        for key, path in outputs.items():
            data = staged[path].read_bytes()
            if path.suffix == ".pdf":
                assert data.startswith(b"%PDF-")
                assert b"/CreationDate" not in data and b"/ModDate" not in data
            elif path.suffix == ".svg":
                assert ET.fromstring(data).find(".//{*}date") is None
            else:
                assert data.startswith(b"\x89PNG\r\n\x1a\n")
            hashes[key] = sha256(data).hexdigest()
        return hashes

    first = save("first", None)
    assert save("second", None) == first
    # Even an empty string is an explicit salt in Matplotlib.
    custom = save("custom", "")
    assert {k for k in first if first[k] != custom[k]} == {"normalised_svg", "raw_svg"}


def test_report_figure_hashes_across_processes(tmp_path):
    from test_comparison import fixture, manifest

    path = manifest(tmp_path, [fixture(tmp_path)])
    command = [sys.executable, "-m", "kffractbias", "report", "--manifest", str(path)]
    command += ["--window-size", "3", "--minimum-anchors", "2", "--trim", "0"]
    hashes = []
    for seed in ("1", "2"):
        out = tmp_path / seed
        subprocess.run(
            [*command, "--output-dir", str(out)],
            env={**os.environ, "PYTHONHASHSEED": seed},
            check=True,
        )
        summary = json.loads((out / "comparison.report.json").read_text())
        figures = figure_paths(out, "comparison.")
        actual = {k: sha256(p.read_bytes()).hexdigest() for k, p in figures.items()}
        assert actual.items() <= summary["output_sha256"].items()
        hashes.append(actual)
    assert hashes[0] == hashes[1]


@pytest.fixture
def figures(monkeypatch):
    from matplotlib.figure import Figure

    saved = []
    savefig = Figure.savefig

    def capture(figure, path, **kwargs):
        if figure not in saved:
            saved.append(figure)
        return savefig(figure, path, **kwargs)

    monkeypatch.setattr(Figure, "savefig", capture)
    return saved


def test_rank_ticks_on_representative_and_all_reference_plots(tmp_path, figures):
    item, rows = inputs(tmp_path, series_count=2)
    with item.target_bed.open("a") as bed:
        for chrom, length in [("long", 4000), ("cluster", 100), ("wide", 2000), ("tiny", 1)]:
            for i in range(length):
                bed.write(f"{chrom}\t{i}\t{i + 1}\t{chrom}_{i}\n")
    windows = [
        rows[0],  # One midpoint at 2 on a six-gene chromosome.
        *[dict(row, end_rank=row["start_rank"] + 1) for row in rows[2:]],
        *[
            dict(rows[0], target_seqid="long", start_rank=i, end_rank=i + 2)
            for i in range(1, 3999, 100)
        ],
        *[dict(rows[0], target_seqid="cluster", start_rank=i, end_rank=i + 97) for i in (1, 2)],
        dict(rows[0], target_seqid="wide", end_rank=2000),
    ]
    order = ["chr1", "chr2", "long", "cluster", "wide", "tiny"]
    result = render(tmp_path, item, windows, {"reference_seqids": order, "width_pt": 650})
    normalised, raw, *pages, cluster, wide, empty = figures
    assert result["all_reference_pages"] == len(order)

    def check_ticks(axis, limits, positions, labels):
        assert axis.get_xlim() == limits
        assert list(axis.get_xticks()) == positions
        assert [t.get_text() for t in axis.get_xticklabels()] == labels

    check_ticks(cluster.axes[0], (1, 100), [49.5, 100], ["49.5", "100"])
    check_ticks(wide.axes[0], (1, 2000), [1000.5], ["1.0005k"])
    check_ticks(empty.axes[0], (0.5, 1.5), [1], ["1"])
    for axes in [normalised.axes[1:], raw.axes[1:], [page.axes[0] for page in pages]]:
        single, few, many = axes
        assert single.get_ylim() == few.get_ylim() == many.get_ylim()
        check_ticks(single, (1, 6), [2], ["2"])
        check_ticks(few, (1, 6), [1.5, 4.5], ["1.5", "4.5"])
        assert many.get_xlim() == (1, 4000)
        ticks = many.get_xticks()
        assert all(1 <= t <= 4000 and t.is_integer() for t in ticks)
        labels = [t.get_text() for t in many.get_xticklabels()]
        assert len(set(labels)) == len(ticks) >= 2
        assert "4k" in labels


def assert_trace(line, *runs):
    from matplotlib.path import Path

    assert line.get_linestyle() == "-"
    assert [
        (code, tuple(point)) for point, code in line.get_path().iter_segments(simplify=False)
    ] == [
        (Path.MOVETO if i == 0 else Path.LINETO, point)
        for run in runs
        for i, point in enumerate(run)
    ]
    isolated = [run[0] for run in runs if len(run) == 1]
    if isolated:
        assert line.get_marker() == "o" and not line.get_clip_on()
        assert [tuple(line.get_xydata()[i]) for i in line.get_markevery()] == isolated
    else:
        assert line.get_marker() == "None"


def test_isolated_estimates_at_gaps_and_fragment_switches(tmp_path, figures):
    import matplotlib as mpl

    item, _ = inputs(tmp_path, series_count=2)
    item = replace(item, species="Example_sp$1$")
    chrom = "_chr$1$"
    item.target_bed.write_text(item.target_bed.read_text().replace("chr1", chrom))
    rows = []
    for rank, value in enumerate([None, 0, None, 20, 30, 40], 1):
        copies = {} if value is None else {"all:q1": value}
        if rank >= 4:
            copies["all:q2"] = value
        rows.append(
            {
                "target_seqid": chrom,
                "start_rank": rank,
                "end_rank": rank,
                "total_percent": None if value is None else 2 * value,
                "normalised_percent": value,
                "copy_percent": copies,
                "segment_ids": {k: "B" if k == "all:q1" and rank == 5 else "A" for k in copies},
            }
        )
    rows.append({**rows[0], "target_seqid": "chr2"})  # Only a missing window.
    before = mpl.rcParams.copy()
    render(tmp_path, item, rows, {"reference_seqids": [chrom, "chr2"]})
    normalised, raw, first_page, empty_page = figures
    for figure, scale in [(normalised, 1), (raw, 2), (first_page, 1)]:
        axis = next(ax for ax in figure.axes if ax.get_title() == chrom)
        total, a, b, continuous, baseline = axis.lines
        assert axis.get_xlim() == (1, 6) and axis.get_ylim() == (0, 102)
        assert_trace(total, [(2, 0)], [(4, 20 * scale), (5, 30 * scale), (6, 40 * scale)])
        assert_trace(a, [(2, 0)], [(4, 20)], [(6, 40)])
        assert_trace(b, [(5, 30)])
        assert_trace(continuous, [(4, 20), (5, 30), (6, 40)])
        assert a.get_markersize() > total.get_markersize()
        assert baseline.get_marker() == "None"
    empty = empty_page.axes[0]
    assert "Not estimable" in [t.get_text() for t in empty.texts]
    assert all(line.get_marker() == "None" for line in empty.lines)
    assert first_page.axes[0].get_title(loc="left") == f"Example sp$1$: {chrom}"
    for view in ["normalised", "raw"]:
        texts = list(ET.parse(tmp_path / "plots" / f"{view}.svg").getroot().itertext())
        assert texts.count(chrom) == 2  # Boxplot tick and profile title.
        assert "Example sp$1$" in texts
    assert mpl.rcParams.copy() == before


def test_sparse_labels_and_returning_assignments(tmp_path, figures):
    item, _ = inputs(tmp_path, series_count=18)
    item.target_bed.write_text("".join(f"chr1\t{i}\t{i + 1}\tt{i}\n" for i in range(256)))
    rows = []
    for i in range(128):
        # Two groups reuse a copy label and segment ID. Each returns after two windows.
        copies = {f"g{i // 2 % 2}:q1": 60, f"all:q{i % 16 + 2}": 0, "all:q18": 80}
        rows.append(
            {
                "target_seqid": "chr1",
                "start_rank": 2 * i + 1,
                "end_rank": 2 * i + 2,
                "total_percent": 140,
                "normalised_percent": 70,
                "copy_percent": copies,
                # A known segment without an estimate still leaves a gap.
                "segment_ids": dict.fromkeys([*copies, "all:q2"], "A"),
            }
        )
    render(tmp_path, item, rows, {"all_profiles_scale": "raw"})
    midpoints = [1.5 + 2 * i for i in range(128)]
    normalised, raw, page = figures
    for figure, total in [(normalised, 70), (raw, 140), (page, 140)]:
        axis = figure.axes[-1]
        lines = {line.get_label(): line for line in axis.lines[1:-1]}
        assert_trace(axis.lines[0], [(x, total) for x in midpoints])
        assert_trace(lines["all:q18"], [(x, 80) for x in midpoints])
        for group in range(2):
            line = lines[f"g{group}:q1"]
            assert_trace(line, *[[(x, 60), (x + 2, 60)] for x in midpoints[2 * group :: 4]])
        for i in range(16):
            line = lines[f"all:q{i + 2}"]
            assert_trace(line, *[[(x, 0)] for x in midpoints[i::16]])
            assert line.get_path().should_simplify == axis.lines[0].get_path().should_simplify


@pytest.mark.parametrize("palette", ["categorical", "pastel"])
def test_colours_are_unique_above_ten_and_stable_when_a_panel_lacks_a_series(
    tmp_path, monkeypatch, palette
):
    import matplotlib.figure
    from matplotlib.colors import to_hex

    snapshots = []
    original = matplotlib.figure.Figure.savefig

    def capture(figure, *args, **kwargs):
        snapshots.extend(
            (
                axis.get_title(),
                {
                    line.get_label(): to_hex(line.get_color())
                    for line in axis.lines
                    if line.get_label().startswith("all:")
                },
            )
            for axis in figure.axes
            if axis.get_xlabel() == "Gene rank"
        )
        return original(figure, *args, **kwargs)

    monkeypatch.setattr(matplotlib.figure.Figure, "savefig", capture)
    result = draw(tmp_path, {"palette": palette}, series_count=40)
    colours = result["series_colours"]["a"]
    assert len(colours) == len(set(colours.values())) == 40
    assert "q41" not in colours  # No evidence, but its input label remains valid for an override.
    for _, seen in snapshots:
        for key, value in seen.items():
            assert value == colours[key.split(":")[1]]
    assert any(title == "chr1" and "all:q1" in seen for title, seen in snapshots)
    assert any(title == "chr2" and "all:q1" not in seen for title, seen in snapshots)


@pytest.mark.parametrize("scale,total", [("raw", 110), ("normalised", 55)])
def test_graphical_legend_overrides_and_all_reference_scale(tmp_path, monkeypatch, scale, total):
    import matplotlib.backends.backend_pdf
    from matplotlib.colors import to_hex

    pages = []
    original = matplotlib.backends.backend_pdf.PdfPages.savefig

    def capture(pdf, figure, *args, **kwargs):
        pages.append(
            (
                figure.axes[0].lines[0].get_ydata().tolist(),
                [t.get_text() for t in figure.legends[0].get_texts()],
                [
                    (to_hex(line.get_color()), line.get_alpha())
                    for line in figure.axes[0].lines
                    if line.get_label() == "all:q2"
                ],
            )
        )
        return original(pdf, figure, *args, **kwargs)

    monkeypatch.setattr(matplotlib.backends.backend_pdf.PdfPages, "savefig", capture)
    result = draw(
        tmp_path,
        {
            "palette": "pastel",
            "series_colours": {"a": {"q2": "#8bb9dc", "q3": "#e6b979", "q13": "#e6b979"}},
            "total_colour": "#b53c31",
            "series_alpha": 0.6,
            "legend": "graphical",
            "all_profiles_scale": scale,
        },
    )
    assert pages[0][0] == [total, total]
    assert pages[0][1] == [
        "Total" if scale == "raw" else "Total / expected copies",
        "Chromosome/contig",
        "100% reference",
    ]
    assert all(page[2] == [("#8bb9dc", 0.6)] for page in pages)
    assert result["series_colours"]["a"]["q2"] == to_hex("#8bb9dc")
    assert result["unused_series_colour_labels"] == {"a": ["q13"]}
    assert result["total_colour"] == "#b53c31"
    assert result["series_alpha"] == 0.6
    assert result["all_profiles_scale"] == scale


@pytest.mark.parametrize(
    "bad",
    [
        {"palette": "unknown"},
        {"legend": "unknown"},
        {"all_profiles_scale": "unknown"},
        {"series_alpha": 0},
        {"series_alpha": float("nan")},
        {"series_alpha": True},
        {"series_alpha": "0.5"},
        {"font_size": True},
        {"font_size": "nan"},
        {"width_pt": True},
        {"width_pt": 0},
        {"width_pt": "inf"},
        {"width_pt": 1e300},
        {"height_pt": True},
        {"height_pt": 0.001},
        {"height_pt": {}},
        {"font_files": "font.ttf"},
        {"font_files": [None]},
        {"dpi": None},
        {"dpi": True},
        {"dpi": -72},
        {"dpi": 72.5},
        {"dpi": "72.5"},
        {"dpi": float("inf")},
        {"dpi": 10**400},
        {"dpi": 10**100},
        {"reference_seqids": [["chr1"]]},
        {"representative_seqids": 1},
        {"total_colour": "bad colour"},
        {"total_colour": "none"},
        {"series_colours": []},
        {"series_colours": {"a": ["red"]}},
        {"series_colours": {"missing_analysis": {}}},
        {"series_colours": {"a": {"missing_sequence": "red"}}},
        {"series_colours": {"a": {"q1": "#ff000080"}}},
    ],
)
def test_invalid_style_is_rejected(tmp_path, monkeypatch, bad):
    def unexpected_figure(**kwargs):
        pytest.fail("Invalid settings must be rejected before allocating a figure")

    monkeypatch.setattr("kffractbias.plotting._figure", unexpected_figure)
    with pytest.raises(ValueError, match=next(iter(bad))):
        draw(tmp_path, bad)
    assert not list((tmp_path / "plots").iterdir())


@pytest.mark.parametrize("name", ["DejaVu Sans:unknown=bad", "dejavu sans"])
def test_font_family_is_a_literal_name(tmp_path, monkeypatch, name):
    from matplotlib import font_manager

    def use_cached_fonts(self):
        vars(self).update(vars(font_manager.fontManager))

    monkeypatch.setattr(font_manager.FontManager, "__init__", use_cached_fonts)
    with pytest.raises(ValueError, match="font_family"):
        draw(tmp_path, {"font_family": name})


def test_integral_float_dpi_and_tuple_sequence_order(tmp_path):
    from matplotlib.image import imread

    order = ("chr2", "chr1")
    config = {"dpi": 72.0, "reference_seqids": order, "representative_seqids": ("chr2",)}
    result = draw(tmp_path, config)
    assert result["reference_seqids"] == order
    assert result["representative_seqids"] == ("chr2",)
    assert imread(tmp_path / "plots/raw.png").shape[:2] == (300, 650)


def test_palette_is_anchored_to_input_labels_when_evidence_is_filtered(tmp_path):
    item, rows = inputs(tmp_path)
    config = {"width_pt": 650, "height_pt": 300, "legend": "none"}
    outputs = figure_paths(tmp_path)
    paths = {p: p for p in outputs.values()}
    a = plot_comparison([item], [rows], paths, outputs, config)
    b = plot_comparison(
        [item], [[r for r in rows if r["target_seqid"] == "chr2"]], paths, outputs, config
    )
    for label, value in b["series_colours"]["a"].items():
        assert value == a["series_colours"]["a"][label]
    assert b["all_profiles_scale"] == "normalised"  # Backwards-compatible default.
    assert json.loads(json.dumps(b))["legend"] == "none"


def test_filtered_mapping_labels_keep_palette_positions_and_overrides(tmp_path):
    item, rows = inputs(tmp_path, series_count=3)
    mapping = tmp_path / "mapping.tsv"
    mapping.write_text(
        "gene_id\tgroup_id\tcopy\tsegment_id\n"
        "g2\tall\tq2\ts2\ng3\tall\tq3\ts3\n"
        "g1\tother\tA\ts1\ng4\tother\tB\ts4\n"
    )
    filtered = [r for r in rows if r["target_seqid"] == "chr2"]
    config = {"dpi": 72, "series_colours": {"a": {"B": "navy"}}}
    result = render(tmp_path, replace(item, mapping_file=mapping), filtered, config)
    # Both absent copies precede q2 in the palette, even though only B has an override.
    assert result["series_colours"]["a"] == {"B": "#000080", "q2": "#2ca02c", "q3": "#d62728"}
    assert result["unused_series_colour_labels"] == {"a": ["B"]}
