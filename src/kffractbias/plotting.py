from __future__ import annotations

import math
from array import array
from collections.abc import Iterable, Iterator, Sequence
from contextlib import contextmanager
from itertools import groupby, islice
from pathlib import Path
from typing import Any

from .profiles import WindowRow

MAX_PANELS_PER_PAGE = 6
MAX_QUERIES_PER_PANEL = 12


def preflight_plot() -> None:
    try:
        import matplotlib.backends.backend_agg  # noqa: F401
        import matplotlib.figure  # noqa: F401
    except ImportError as exc:
        raise RuntimeError(
            "Plotting requires matplotlib; rerun with --no-plot to omit figures"
        ) from exc


@contextmanager
def _figure(*, figsize: tuple[float, float], layout: str | None = None) -> Iterator[Any]:
    from matplotlib import rc_context, rcParams
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    # Boxplot iterates rcParams, which can select a GUI backend. Preserve even
    # an unresolved backend explicitly because rc_context does not restore it.
    backend = rcParams._get("backend")
    try:
        with rc_context({"backend": "Agg", "text.parse_math": False, "text.usetex": False}):
            figure = Figure(figsize=figsize, layout=layout)
            FigureCanvasAgg(figure)
            yield figure
    finally:
        rcParams._set("backend", backend)


def _plot_trace(
    axis: Any, x: Sequence[float], y: Sequence[float], *, marker_size: float = 3, **style: Any
) -> Any:
    # Only a finite run of length one has no line segment to draw.
    isolated = [
        i
        for i, value in enumerate(y)
        if math.isfinite(value)
        and (i == 0 or not math.isfinite(y[i - 1]))
        and (i + 1 == len(y) or not math.isfinite(y[i + 1]))
    ]
    if isolated:
        # A zero can sit exactly on the lower spine of a comparison panel.
        style.update(marker="o", markersize=marker_size, markevery=isolated, clip_on=False)
    return axis.plot(x, y, **style)[0]


def _rank_ticks(
    axis: Any, midpoints: Iterable[float], *, bins: int = 8, abbreviate: bool = False
) -> None:
    from matplotlib.ticker import MaxNLocator

    low, high = axis.get_xlim()
    low = max(1, low)
    # Queries can share midpoints. Stop collecting once we need a regular scale.
    max_midpoints = 6
    distinct: set[float] = set()
    for rank in midpoints:
        if low <= rank <= high:
            distinct.add(rank)
            if len(distinct) > max_midpoints:
                break
    ticks: list[float] = []
    if len(distinct) <= max_midpoints:
        # A few windows can be crowded together on a full reference chromosome.
        for rank in sorted(distinct):
            if not ticks or rank - ticks[-1] > (high - low) / (bins + 1):
                ticks.append(rank)
    if not ticks:
        locator = MaxNLocator(bins, integer=True, min_n_ticks=1)
        # set_xticks expands the view for any locator ticks outside the limits.
        ticks = [t for t in locator.tick_values(low, high) if low <= t <= high]
    # Keep a second point of reference if thinning or clipping left just one tick.
    if len(ticks) == 1 and len(distinct) != 1:
        end = math.floor(high) if ticks[0] <= (low + high) / 2 else math.ceil(low)
        ticks = sorted({ticks[0], end})

    def label(rank: float) -> str:
        if abbreviate and rank >= 1000:
            return str(rank / 1000).removesuffix(".0") + "k"
        return str(rank).removesuffix(".0")

    axis.set_xticks(ticks, labels=[label(t) for t in ticks])


def _panels(rows: Iterable[WindowRow]) -> Iterator[tuple[str, list[tuple[str, array, array]]]]:
    # RetentionProfile emits target, query, window order. Retain numeric arrays
    # for one bounded page, never a copy of the entire window table.
    for target, target_rows in groupby(rows, key=lambda row: row["target_seqid"]):
        series: list[tuple[str, array, array]] = []
        for query, query_rows in groupby(target_rows, key=lambda row: row["query_seqid"]):
            x, y = array("d"), array("d")
            for row in query_rows:
                x.append((row["start_rank"] + row["end_rank"]) / 2)
                y.append(float(row["retention_percent"]))
            series.append((query, x, y))
            if len(series) == MAX_QUERIES_PER_PANEL:
                yield target, series
                series = []
        if series:
            yield target, series


def plot_windows(
    rows: Iterable[WindowRow],
    pdf_path: str | Path,
    png_path: str | Path,
    *,
    target_name: str,
    query_name: str,
    window_size: int,
) -> dict[str, int]:
    preflight_plot()
    from matplotlib import colormaps
    from matplotlib.backends.backend_pdf import PdfPages

    panels = _panels(rows)
    page_count = panel_count = 0
    with PdfPages(pdf_path, metadata={"CreationDate": None, "ModDate": None}) as pdf:
        while True:
            page = list(islice(panels, MAX_PANELS_PER_PAGE))
            if not page and page_count:
                break
            count = len(page)
            columns = 1 if count < 4 else 2
            plot_rows = max(1, math.ceil(count / columns))
            with _figure(figsize=(7 * columns, 3.2 * plot_rows)) as figure:
                axes = figure.subplots(plot_rows, columns, squeeze=False)
                flat_axes = list(axes.flat)
                if not page:
                    flat_axes[0].text(
                        0.5,
                        0.5,
                        "No target sequence contained enough genes for a complete window.",
                        ha="center",
                        va="center",
                    )
                for axis, (target, series) in zip(flat_axes[:count], page, strict=True):
                    color_map = colormaps["turbo"].resampled(len(series))
                    for index, (query, x, y) in enumerate(series):
                        _plot_trace(axis, x, y, linewidth=1.5, label=query, color=color_map(index))
                    _rank_ticks(axis, (rank for _, x, _ in series for rank in x))
                    axis.set_title(f"{target_name}: {target}", loc="left", fontweight="bold")
                    axis.set_xlabel(f"Target gene rank (window={window_size})")
                    axis.set_ylabel("Retention (%)")
                    axis.set_ylim(-2, 102)
                    axis.grid(axis="y", alpha=0.25)
                    # Matplotlib 3.9 filters even explicit labels beginning with "_".
                    legend = axis.legend(
                        axis.lines,
                        [""] * len(series),
                        title=query_name,
                        fontsize="small",
                        frameon=False,
                        ncol=2,
                    )
                    for text, line in zip(legend.get_texts(), axis.lines, strict=True):
                        text.set_text(line.get_label())
                for axis in flat_axes[count:]:
                    axis.axis("off")
                page_count += 1
                panel_count += count
                figure.suptitle(
                    f"kfFractBias: {target_name} vs {query_name} (page {page_count})",
                    fontweight="bold",
                )
                figure.tight_layout()
                pdf.savefig(figure, bbox_inches="tight")
                if page_count == 1:
                    figure.savefig(png_path, dpi=180, bbox_inches="tight")
            if not page:
                break
    return {
        "pdf_pages": page_count,
        "png_page": 1,
        "panels": panel_count,
        "max_panels_per_page": MAX_PANELS_PER_PAGE,
        "max_queries_per_panel": MAX_QUERIES_PER_PANEL,
    }
