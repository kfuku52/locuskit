"""Publication plots for reference-aligned copy profiles; no inference here."""

from __future__ import annotations

import colorsys
import math
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

from .comparison import ComparisonInput, _font_files, _PlotConfigError, _table_rows
from .io import natural_key, read_bed, sha256_file


def _points(key: str, value: Any) -> float:
    message = f"{key} must be a positive finite number"
    try:
        points = float(value)
    except (ValueError, TypeError, OverflowError) as exc:
        raise _PlotConfigError(message) from exc
    if isinstance(value, bool) or not math.isfinite(points) or points <= 0:
        raise _PlotConfigError(message)
    return points


def _dpi(value: Any) -> int:
    message = "dpi must be a positive finite integer"
    try:
        dpi = int(value)
        finite = math.isfinite(dpi)
    except (ValueError, TypeError, OverflowError) as exc:
        raise _PlotConfigError(message) from exc
    if (
        isinstance(value, bool)
        or not finite
        or dpi <= 0
        or (not isinstance(value, str) and dpi != value)
    ):
        raise _PlotConfigError(message)
    return dpi


def _sequence_ids(key: str, value: Any) -> set[str]:
    if (
        not isinstance(value, (list, tuple))
        or not value
        or not all(isinstance(c, str) for c in value)
    ):
        raise _PlotConfigError(f"{key} must be a nonempty list of sequence IDs")
    ids = set(value)
    if len(ids) != len(value):
        raise _PlotConfigError(f"{key} contains duplicate sequence IDs")
    return ids


def plot_comparison(
    items: list[ComparisonInput],
    windows: list[list[dict[str, Any]]],
    staged: dict[Path, Path | None],
    outputs: dict[str, Path],
    config: dict[str, Any],
    *,
    target_seqids: tuple[str, ...] = (),
) -> dict[str, Any]:
    from .plotting import _figure, _plot_trace, _rank_ticks, preflight_plot

    preflight_plot()
    from matplotlib import colormaps, font_manager, rc_context, rcParams
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.colors import to_hex, to_rgba
    from matplotlib.legend_handler import HandlerTuple
    from matplotlib.lines import Line2D
    from matplotlib.text import Text

    allowed = {
        "font_family",
        "font_size",
        "font_files",
        "width_pt",
        "height_pt",
        "dpi",
        "representative_seqids",
        "reference_seqids",
        "palette",
        "series_colours",
        "total_colour",
        "series_alpha",
        "legend",
        "all_profiles_scale",
    }
    for key in config:
        if key not in allowed:
            raise _PlotConfigError(f"Unsupported comparison plot key {key!r}")
    palette = config.get("palette", "categorical")
    legend = config.get("legend", "text")
    all_scale = config.get("all_profiles_scale", "normalised")
    if palette not in ("categorical", "pastel"):
        raise _PlotConfigError("palette must be categorical or pastel")
    if legend not in ("text", "graphical", "none"):
        raise _PlotConfigError("legend must be text, graphical or none")
    if all_scale not in ("normalised", "raw"):
        raise _PlotConfigError("all_profiles_scale must be normalised or raw")
    alpha = config.get("series_alpha", 0.85)
    if isinstance(alpha, bool) or not isinstance(alpha, (int, float)) or not 0 < alpha <= 1:
        raise _PlotConfigError("series_alpha must be a finite number in (0, 1]")

    size = _points("font_size", config.get("font_size", 8))
    width = _points("width_pt", config.get("width_pt", 518.4))
    height = _points("height_pt", config.get("height_pt", 180 * len(items)))
    dpi = _dpi(config.get("dpi", 300))
    # Agg draws the layout at figure DPI and the PNG at the requested DPI.
    for key, points in (("width_pt", width), ("height_pt", height)):
        for resolution in (rcParams["figure.dpi"], dpi):
            if not 1 <= points / 72 * resolution < 2**23:
                raise _PlotConfigError(
                    f"{key} and dpi must produce at least one pixel and fewer than 2^23 per axis"
                )

    def colour(key: str, value: Any) -> str:
        if not isinstance(value, str):
            raise _PlotConfigError(f"{key} must be an opaque Matplotlib colour string")
        try:
            rgba = to_rgba(value)
        except ValueError as exc:
            raise _PlotConfigError(f"Invalid colour for {key}: {value!r}") from exc
        if rgba[3] != 1:
            raise _PlotConfigError(f"{key} must be opaque. Use series_alpha for transparency")
        return str(to_hex(rgba))

    total_colour = colour("total_colour", config.get("total_colour", "black"))
    overrides = config.get("series_colours", {})
    if not isinstance(overrides, dict):
        raise _PlotConfigError("series_colours must map analysis IDs to colour objects")
    analysis_ids = {i.analysis_id for i in items}
    for name in overrides:
        if name not in analysis_ids:
            raise _PlotConfigError(f"Unknown series_colours analysis ID {name!r}")

    def default_colour(index: int) -> str:
        # Preserve the first ten categorical colours, then extend without cycling.
        rgb = (
            colormaps["tab10"](index)[:3]
            if index < 10
            else colorsys.hls_to_rgb((index * 0.618033988749895) % 1, 0.5, 0.7)
        )
        if palette == "pastel":
            rgb = tuple(0.55 + 0.45 * c for c in rgb)
        return str(to_hex(rgb))

    series_colours: dict[str, dict[str, str]] = {}
    unused_colours: dict[str, list[str]] = {}
    for item, rows in zip(items, windows, strict=True):
        # Use the complete input label universe, not the labels on one reference
        # chromosome. Filtering windows or adding a panel cannot shift a colour.
        labels = (
            {g.seqid for g in read_bed(item.query_bed)}
            if item.mapping_file is None
            else {
                row["copy"]
                for _, row in _table_rows(
                    item.mapping_file, {"gene_id", "group_id", "copy", "segment_id"}
                )
            }
        )
        requested = overrides.get(item.analysis_id, {})
        key = f"series_colours[{item.analysis_id!r}]"
        if not isinstance(requested, dict):
            raise _PlotConfigError(f"{key} must map copy/sequence labels to colours")
        for label in requested:
            if label not in labels:
                raise _PlotConfigError(f"Unknown copy/sequence label in {key}: {label!r}")
        observed_labels = {k.split(":", 1)[1] for r in rows for k in r["copy_percent"]}
        if observed_labels - labels:
            raise ValueError("Plotted copy labels are absent from comparison inputs")
        series_colours[item.analysis_id] = {
            label: colour(f"{key}[{label!r}]", requested[label])
            if label in requested
            else default_colour(index)
            for index, label in enumerate(sorted(labels, key=natural_key))
            if label in observed_labels or label in requested
        }
        unused_colours[item.analysis_id] = sorted(set(requested) - observed_labels, key=natural_key)
    default_family = "DejaVu Sans"
    family = config.get("font_family", default_family)
    if not isinstance(family, str) or not family.strip():
        raise _PlotConfigError("font_family must name a font")
    font_files = _font_files(config.get("font_files", []))
    if family == default_family and not font_files:
        # Matplotlib already indexed its bundled fonts when it loaded the cache.
        selector = font_manager.fontManager
    else:
        selector = font_manager.FontManager()
        for i, font_path in enumerate(font_files):
            try:
                selector.addfont(font_path)
            except (OSError, RuntimeError, ValueError) as exc:
                raise _PlotConfigError(f"Cannot load font_files[{i}]") from exc
    try:
        # Passing a list keeps Matplotlib from parsing the name as a fontconfig pattern.
        selector.findfont(font_manager.FontProperties(family=[family]), fallback_to_default=False)
    except ValueError as exc:
        raise _PlotConfigError(f"Cannot resolve font_family {family!r}") from exc
    observed = {r["target_seqid"] for profile in windows for r in profile}
    reference_counts = Counter(g.seqid for g in read_bed(items[0].target_bed))
    reference_names = set(reference_counts)
    if "reference_seqids" in config:
        chromosomes = config["reference_seqids"]
    else:
        chromosomes = sorted(set(target_seqids) or observed or reference_names, key=natural_key)
    displayed = _sequence_ids("reference_seqids", chromosomes)
    if observed - displayed or displayed - reference_names:
        raise _PlotConfigError("reference_seqids must list known sequences and cover all windows")
    representatives = config.get("representative_seqids", chromosomes[:3])
    if _sequence_ids("representative_seqids", representatives) - displayed:
        raise _PlotConfigError("representative_seqids must be a subset of reference_seqids")
    fonts: dict[str, str] = {}

    def finish(figure: Any) -> None:
        for text in figure.findobj(Text):
            prop = text.get_fontproperties().copy()
            prop.set_size(size)
            prop.set_family(family)
            prop.set_file(selector.findfont(prop, fallback_to_default=False))
            text.set_fontproperties(prop)
        figure.canvas.draw()
        renderer = figure.canvas.get_renderer()
        unused = set()
        for axis in figure.axes:
            # Long literal chromosome ticks can push the panel up. Constrained
            # layout ignores the height of the rotated y label.
            label = axis.yaxis.label
            overflow = label.get_window_extent(renderer).y1 - figure.bbox.y1
            if overflow > 0 and axis.bbox.height > 0:
                margin = renderer.points_to_pixels(size / 2)
                label.set_y(0.5 - (overflow + margin) / axis.bbox.height)
            for ticks, limits in [(axis.xaxis, axis.get_xlim()), (axis.yaxis, axis.get_ylim())]:
                low, high = sorted(limits)
                for tick in ticks.get_major_ticks() + ticks.get_minor_ticks():
                    if not low <= tick.get_loc() <= high:
                        unused.update([tick.label1, tick.label2])
        for text in figure.findobj(Text):
            if not text.get_visible() or not text.get_text() or text in unused:
                continue
            path = text.get_fontproperties().get_file()
            if path is None:
                raise ValueError("Figure resolved an unexpected font")
            if path not in fonts:
                resolved = font_manager.FontProperties(fname=path).get_name()
                if resolved != family:
                    raise _PlotConfigError(f"font_family {family!r} resolved to {resolved!r}")
                fonts[path] = sha256_file(path)
            box = text.get_window_extent(renderer)
            if (
                box.x0 < -1
                or box.y0 < -1
                or box.x1 > figure.bbox.width + 1
                or box.y1 > figure.bbox.height + 1
            ):
                raise ValueError(
                    f"Text outside figure: {text.get_text()}; increase plot dimensions"
                )

    def curves(
        axis: Any,
        item: ComparisonInput,
        rows: list[dict[str, Any]],
        chrom: str,
        normalised: bool,
        *,
        bins: int = 4,
    ) -> None:
        selected = [r for r in rows if r["target_seqid"] == chrom]
        x = [(r["start_rank"] + r["end_rank"]) / 2 for r in selected]
        field = "normalised_percent" if normalised else "total_percent"
        y = [r[field] if r[field] is not None else math.nan for r in selected]
        # The numerical rank remains fixed; NA windows leave visible gaps.
        total = _plot_trace(
            axis,
            x,
            y,
            marker_size=2.5,
            color=total_colour,
            linewidth=1.1,
            zorder=3,
            label="Total / expected copies" if normalised else "Total",
        )
        positions: dict[str, dict[str, list[int]]] = defaultdict(lambda: defaultdict(list))
        for i, row in enumerate(selected):
            segments = row["segment_ids"]
            for key in row["copy_percent"]:
                if key in segments:
                    positions[key][segments[key]].append(i)
        for key in sorted(positions, key=natural_key):
            for segment in sorted(positions[key]):
                ranks: list[float] = []
                values: list[float] = []
                previous = -1
                for i in positions[key][segment]:
                    # One gap suffices even if the same assignment returns much later.
                    if ranks and i != previous + 1:
                        ranks.append(x[i - 1])
                        values.append(math.nan)
                    ranks.append(x[i])
                    values.append(selected[i]["copy_percent"][key])
                    previous = i
                line = _plot_trace(
                    axis,
                    ranks,
                    values,
                    # Keep a rim of colour when the total coincides, including at zero.
                    marker_size=4,
                    color=series_colours[item.analysis_id][key.split(":", 1)[1]],
                    linewidth=0.55,
                    alpha=alpha,
                    label=key,
                )
                # Matplotlib chooses path simplification by length. Keep the
                # full profile's setting even for compact copies.
                line.get_path().should_simplify = total.get_path().should_simplify
        axis.axhline(100, color=".6", linestyle=":", linewidth=0.5)
        axis.set_title(chrom)
        axis.set_xlabel("Gene rank")
        count = reference_counts[chrom]
        axis.set_xlim((1, count) if count > 1 else (0.5, 1.5))
        _rank_ticks(axis, x, bins=bins, abbreviate=True)
        axis.spines[["top", "right"]].set_visible(False)
        if not any(math.isfinite(v) for v in y):
            axis.text(0.5, 0.5, "Not estimable", transform=axis.transAxes, ha="center")
        upper = normalised_upper if normalised else raw_upper
        axis.set_ylim(0, upper)

    def add_legend(figure: Any, normalised: bool) -> None:
        if legend == "text":
            name = "Black" if total_colour == "#000000" else "Total"
            figure.supxlabel(
                f"{name}: sum / expected depth; colours: local copies (unphased)"
                if normalised
                else f"{name}: summed copies; colours: local copies (unphased)"
            )
        elif legend == "graphical":
            samples = list(dict.fromkeys(c for m in series_colours.values() for c in m.values()))[
                :3
            ]
            if not samples:
                samples = [default_colour(0)]
            handles = [
                Line2D([], [], color=total_colour, linewidth=1.1),
                tuple(Line2D([], [], color=c, alpha=alpha, linewidth=0.8) for c in samples),
                Line2D([], [], color=".6", linestyle=":", linewidth=0.5),
            ]
            figure.legend(
                handles=handles,
                labels=[
                    "Total / expected copies" if normalised else "Total",
                    "Chromosome/contig"
                    if all(i.mapping_file is None for i in items)
                    else "Local copy",
                    "100% reference",
                ],
                handler_map={tuple: HandlerTuple(ndivide=None)},
                loc="outside lower center",
                ncol=3,
                frameon=False,
            )

    style = {
        "font.family": family,
        "font.size": size,
        "axes.labelsize": size,
        "axes.titlesize": size,
        "xtick.labelsize": size,
        "ytick.labelsize": size,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
    }
    # Matplotlib randomises SVG element IDs when no salt is configured.
    if rcParams["svg.hashsalt"] is None:
        style["svg.hashsalt"] = "kffractbias"
    metadata = {
        "pdf": {"CreationDate": None, "ModDate": None},
        "png": None,
        "svg": {"Date": None},
    }
    with rc_context(style):
        normalised_upper = max(
            102,
            max(
                (
                    r["normalised_percent"]
                    for p in windows
                    for r in p
                    if r["normalised_percent"] is not None
                ),
                default=100,
            )
            * 1.1,
        )
        raw_upper = max(
            102,
            max(
                (r["total_percent"] for p in windows for r in p if r["total_percent"] is not None),
                default=100,
            )
            * 1.1,
        )
        for normalised in [True, False]:
            kind = "normalised" if normalised else "raw"
            with _figure(figsize=(width / 72, height / 72), layout="constrained") as figure:
                grid = figure.add_gridspec(len(items), 2, width_ratios=[1.15, 1])
                for index, (item, rows) in enumerate(zip(items, windows, strict=True)):
                    axis = figure.add_subplot(grid[index, 0])
                    field = "normalised_percent" if normalised else "total_percent"
                    values = [
                        [
                            r[field]
                            for r in rows
                            if r["target_seqid"] == chrom and r[field] is not None
                        ]
                        for chrom in chromosomes
                    ]
                    axis.boxplot(
                        [v or [math.nan] for v in values],
                        tick_labels=chromosomes,
                        showfliers=False,
                        widths=0.6,
                        medianprops={"color": "black"},
                        patch_artist=True,
                        boxprops={"facecolor": "white"},
                    )
                    axis.tick_params(axis="x", labelrotation=90)
                    axis.set_title(item.species.replace("_", " "), fontstyle="italic", loc="left")
                    axis.set_ylabel(
                        "Expected-copy detection (%)"
                        if normalised
                        else "Summed syntelog detection (%)"
                    )
                    axis.set_xlabel("Reference chromosome")
                    axis.spines[["top", "right"]].set_visible(False)
                    if normalised:
                        axis.set_ylim(0, normalised_upper)
                    else:
                        axis.set_ylim(0, raw_upper)
                    if not any(values):
                        axis.text(0.5, 0.5, "Not estimable", transform=axis.transAxes, ha="center")
                    sub = grid[index, 1].subgridspec(1, len(representatives))
                    for j, chrom in enumerate(representatives):
                        trace = figure.add_subplot(sub[0, j])
                        curves(trace, item, rows, chrom, normalised, bins=2)
                        if j == 0:
                            trace.set_ylabel("Syntelog detection (%)")
                add_legend(figure, normalised)
                finish(figure)
                for ext, info in metadata.items():
                    path = staged[outputs[kind + "_" + ext]]
                    if path is None:
                        raise ValueError("Missing staged figure path")
                    figure.savefig(path, dpi=dpi, metadata=info)
        all_path = staged[outputs["all_pdf"]]
        if all_path is None:
            raise ValueError("Missing all-chromosome PDF path")
        with PdfPages(all_path, metadata=metadata["pdf"]) as pdf:
            for chrom in chromosomes:
                with _figure(figsize=(width / 72, height / 72), layout="constrained") as figure:
                    axes = figure.subplots(len(items), 1, squeeze=False)
                    for item, rows, axis in zip(items, windows, axes[:, 0], strict=True):
                        curves(axis, item, rows, chrom, all_scale == "normalised")
                        axis.set_title(
                            item.species.replace("_", " ") + ": " + chrom,
                            fontstyle="italic",
                            loc="left",
                        )
                        axis.set_ylabel("Syntelog detection (%)")
                    add_legend(figure, all_scale == "normalised")
                    finish(figure)
                    pdf.savefig(figure)
    return {
        "font_family": family,
        "font_size_pt": size,
        "font_hashes": fonts,
        "figure_size_pt": [width, height],
        "representative_seqids": representatives,
        "reference_seqids": chromosomes,
        "all_reference_pages": len(chromosomes),
        "copies_are_local": True,
        "reference_gene_limits": {chrom: [1, reference_counts[chrom]] for chrom in chromosomes},
        "rank_tick_labels": "k denotes 1000 reference genes; axes retain full reference ranks",
        "total_black": "normalised total divides the copy count by expected_copies",
        "coloured_tracks": "individual local copies; lines break at native segment changes and missing windows",
        "palette": palette,
        "series_colours": series_colours,
        "unused_series_colour_labels": unused_colours,
        "total_colour": total_colour,
        "series_alpha": alpha,
        "legend": legend,
        "all_profiles_scale": all_scale,
    }
