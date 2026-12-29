"""Copy-aware, reference-aligned fractionation reports from closed JCVI anchors.

Local copy labels are supplied independently of the measured outcome. Native
segments belonging to one copy are combined by logical OR before windowing.
"""

from __future__ import annotations

import csv
import json
from bisect import bisect_left, bisect_right
from collections import defaultdict
from collections.abc import Iterable, Iterator, Set
from contextlib import contextmanager
from dataclasses import dataclass, replace
from itertools import chain
from pathlib import Path
from typing import Any

from locuskit.tables import open_output

from . import __version__
from .io import Gene, natural_key, open_text, read_bed, resolve_input_file, sha256_file, tsv_suffix
from .provenance import source_metadata
from .run import analysis_run, validate_prefix


def _table_rows(
    path: Path, required: set[str], *, optional: set[str] | None = None
) -> Iterator[tuple[int, dict[str, str]]]:
    """Yield each data record with its first physical line. Allow extras unless specified."""
    with open_text(path) as handle:
        reader = csv.reader(handle, delimiter="\t", strict=True)

        def record(line: int) -> list[str] | None:
            try:
                return next(reader, None)
            except csv.Error as exc:
                kind = "header" if line == 1 else "record"
                reason = str(exc)
                if reason == "unexpected end of data":
                    reason += " (unclosed quoted field)"
                raise ValueError(f"Invalid TSV {kind} at {path}:{line}: {reason}") from exc

        header = record(1)
        if not header:
            raise ValueError(f"Missing table header at {path}:1")
        names: set[str] = set()
        for index, name in enumerate(header, 1):
            if not name.strip():
                raise ValueError(f"Empty header in column {index} at {path}:1")
            if name in names:
                raise ValueError(f"Duplicate header {name!r} at {path}:1")
            names.add(name)
        if missing := required - names:
            raise ValueError(f"Missing columns {sorted(missing)} at {path}:1")
        if optional is not None and (extra := names - required - optional):
            raise ValueError(f"Unsupported comparison manifest columns {sorted(extra)} at {path}:1")

        found = False
        while True:
            line = reader.line_num + 1
            fields = record(line)
            if fields is None:
                break
            if not fields:
                continue
            if len(fields) != len(header):
                raise ValueError(
                    f"Ragged table at {path}:{line}: expected {len(header)} columns, "
                    f"got {len(fields)}"
                )
            found = True
            yield line, dict(zip(header, fields, strict=True))
        if not found:
            raise ValueError(f"Empty table at {path}:1: no data rows after header")


def table(path: Path, required: set[str]) -> list[dict[str, str]]:
    return [row for _, row in _table_rows(path, required)]


@dataclass(frozen=True)
class ComparisonInput:
    analysis_id: str
    species: str
    expected_copies: int
    target_bed: Path
    query_bed: Path
    synteny_file: Path
    mapping_file: Path | None


def read_manifest(path: Path) -> list[ComparisonInput]:
    resolve_input_file(path)
    required = {
        "analysis_id",
        "species",
        "expected_copies",
        "target_bed",
        "query_bed",
        "synteny_file",
    }
    result = []
    seen = set()
    for line, row in _table_rows(path, required, optional={"mapping_file"}):
        name = row["analysis_id"]
        try:
            validate_prefix(name)
        except ValueError as exc:
            raise ValueError(f"Invalid analysis_id {name!r} at {path}:{line}: {exc}") from exc
        if name in seen:
            raise ValueError(f"Duplicate analysis_id {name!r} at {path}:{line}")
        if not row["species"].strip():
            raise ValueError(f"Empty species at {path}:{line}")
        seen.add(name)
        value = row["expected_copies"]
        try:
            copies = int(value)
            if copies < 1 or str(copies) != value:
                raise ValueError
        except ValueError as exc:
            raise ValueError(
                f"Invalid expected_copies {value!r} at {path}:{line}: "
                "expected a positive integer without leading zeros"
            ) from exc
        paths = {}
        for key in ["target_bed", "query_bed", "synteny_file", "mapping_file"]:
            value = row.get(key, "")
            try:
                paths[key] = (
                    resolve_input_file(path.parent / value, allow_missing=True) if value else None
                )
            except ValueError as exc:
                raise ValueError(f"Invalid {key} at {path}:{line}: {exc}") from exc
            if key != "mapping_file" and paths[key] is None:
                raise ValueError(f"Missing {key} at {path}:{line}")
        target, query, synteny = (paths[k] for k in ["target_bed", "query_bed", "synteny_file"])
        assert target is not None and query is not None and synteny is not None
        result.append(
            ComparisonInput(
                name, row["species"], copies, target, query, synteny, paths["mapping_file"]
            )
        )
    return result


def anchor_blocks(path: Path, target: Set[str], query: Set[str]) -> Iterator[list[tuple[str, str]]]:
    if target & query:
        raise ValueError("Target and query gene identifiers must be disjoint")
    block: list[tuple[str, str]] = []
    with open_text(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if line.startswith("#"):
                if block:
                    yield block
                block = []
            elif line.strip():
                fields = line.split()
                if len(fields) < 2:
                    raise ValueError(f"Invalid JCVI anchor: {path}:{line_number}")
                a, b = fields[:2]
                if a in query and b in target:
                    a, b = b, a
                if a not in target or b not in query:
                    raise ValueError(f"Unknown anchor identifiers: {path}:{line_number}")
                block.append((a, b))
    if block:
        yield block


def _read_mapping(
    item: ComparisonInput, query: dict[str, str], *, raw: bool
) -> tuple[dict[str, tuple[str, str, str]], dict[str, set[str]]]:
    """Return gene assignments and the validated copy labels for each group."""
    path = item.mapping_file
    if path is None:
        if not raw:
            raise ValueError("A copy mapping is required for callable profiles")
        return {g: ("all", seqid, seqid) for g, seqid in query.items()}, {}

    mapping: dict[str, tuple[str, str, str]] = {}
    labels: dict[str, set[str]] = defaultdict(set)
    first_lines: dict[str, int] = {}
    for line, row in _table_rows(path, {"gene_id", "group_id", "copy", "segment_id"}):
        gene, segment = row["gene_id"], row["segment_id"]
        if gene not in query:
            raise ValueError(f"Unknown mapping gene {gene!r} at {path}:{line}")
        if gene in mapping:
            raise ValueError(f"Duplicate mapping gene {gene!r} at {path}:{line}")
        if not segment:
            raise ValueError(f"Empty segment_id for {gene!r} at {path}:{line}")
        for key in ("group_id", "copy"):
            label = row[key]
            if not label or any(c.isspace() or c in ":;|" for c in label):
                raise ValueError(
                    f"Invalid {key} label {label!r} at {path}:{line}: "
                    "must be nonempty, without whitespace or :;|"
                )
        group, copy = row["group_id"], row["copy"]
        mapping[gene] = (group, copy, segment)
        first_lines.setdefault(group, line)
        labels[group].add(copy)
        if len(labels[group]) > item.expected_copies:
            raise ValueError(
                f"Unexpected copy {copy!r} in group {group!r} at {path}:{line}: "
                f"expected_copies is {item.expected_copies}"
            )
    for group, copies in labels.items():
        if len(copies) < item.expected_copies:
            raise ValueError(
                f"Group {group!r} at {path}:{first_lines[group]} has {len(copies)} "
                f"distinct copy labels, expected_copies is {item.expected_copies}"
            )
    return mapping, labels


def build_loci(
    item: ComparisonInput, *, minimum_anchors: int = 10, trim: int = 5, raw: bool = False
) -> tuple[tuple[Gene, ...], list[dict[str, Any]], dict[str, int]]:
    target = read_bed(item.target_bed)
    query = {g.gene_id: g.seqid for g in read_bed(item.query_bed)}
    mapping, labels = _read_mapping(item, query, raw=raw)
    ranks = {}
    chromosomes: dict[str, list[str]] = defaultdict(list)
    for locus in target:
        ranks[locus.gene_id] = (locus.seqid, len(chromosomes[locus.seqid]))
        chromosomes[locus.seqid].append(locus.gene_id)

    # Masked rows report interior segments and only need hit presence per copy.
    # Raw rows report hit segments and only need copy membership for callability.
    by_copy: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    by_segment: dict[str, dict[str, dict[str, set[str]]]] = defaultdict(
        lambda: defaultdict(lambda: defaultdict(set))
    )
    segment_genes: dict[tuple[str, str, str], str] = {}
    anchors = unassigned = interiors = 0
    for block in anchor_blocks(item.synteny_file, ranks.keys(), query.keys()):
        buckets: dict[tuple[str, str, str, str], set[int]] = defaultdict(set)
        for ref, gene in set(block):
            anchors += 1
            if gene not in mapping:
                unassigned += 1
                continue
            group, copy, segment_id = mapping[gene]
            seqid = query[gene]
            segment = f"{seqid}:{segment_id}"
            # With the same combined label, equal sequence IDs imply equal segment IDs.
            other = segment_genes.setdefault((group, copy, segment), gene)
            if query[other] != seqid:
                raise ValueError(
                    f"Ambiguous sequence and segment identifier {segment!r} in {item.mapping_file}: "
                    f"{gene!r} maps to ({seqid!r}, {segment_id!r}) and "
                    f"{other!r} maps to ({query[other]!r}, {mapping[other][2]!r})"
                )
            chrom, rank = ranks[ref]
            if raw:
                by_segment[ref][group][copy].add(segment)
            else:
                by_copy[ref][group].add(copy)
            buckets[group, copy, chrom, segment].add(rank)
        for (group, copy, chrom, segment), rr in buckets.items():
            if len(rr) < minimum_anchors:
                continue
            lo, hi = min(rr) + trim, max(rr) - trim
            if lo > hi:
                continue
            interiors += 1
            if not labels:
                # Native raw reports audit interiors but have no assigned groups.
                continue
            for ref in chromosomes[chrom][lo : hi + 1]:
                if raw:
                    by_copy[ref][group].add(copy)
                else:
                    by_segment[ref][group][copy].add(segment)
    if not anchors:
        raise ValueError("No JCVI anchors")
    mapped_query_genes, query_genes = len(mapping), len(query)
    del mapping, query, segment_genes, chromosomes, block, buckets
    loci: list[dict[str, Any]] = []
    for locus in target:
        ref = locus.gene_id
        local_copies = by_copy.pop(ref, {})
        local_segments = by_segment.pop(ref, {})
        calls = local_copies if raw else local_segments
        # All calls come from the validated copy labels for their group.
        candidates = [g for g, copies in calls.items() if len(copies) == item.expected_copies]
        group = candidates[0] if len(candidates) == 1 else ""
        if raw:
            segments = {
                f"{g}:{c}": sorted(s)
                for g, copies in local_segments.items()
                for c, s in copies.items()
            }
            values = dict.fromkeys(segments, 1)
        elif group:
            hits = local_copies.get(group, ())
            values = {f"{group}:{c}": int(c in hits) for c in sorted(labels[group])}
            segments = {f"{group}:{c}": sorted(s) for c, s in local_segments[group].items()}
        else:
            values, segments = {}, {}
        loci.append(
            {
                "target_seqid": locus.seqid,
                "target_gene": ref,
                "target_rank": ranks[ref][1] + 1,
                "group_id": group,
                "callable": int(raw or bool(group)),
                "retained_copies": sum(values.values()),
                "expected_copies": item.expected_copies,
                "copies": values,
                "segments": segments,
                "ambiguous_groups": len(candidates) if len(candidates) > 1 else 0,
            }
        )
    audit = {
        "anchors": anchors,
        "unassigned_anchors": unassigned,
        "callable_interiors": interiors,
        "mapped_query_genes": mapped_query_genes,
        "query_genes": query_genes,
        "ambiguous_loci": sum(bool(r["ambiguous_groups"]) for r in loci),
        "above_expected_copy_loci": sum(r["retained_copies"] > item.expected_copies for r in loci),
    }
    return target, loci, audit


class _CopyCounts:
    """Copy hits and segment multiplicities in a sliding range of callable loci."""

    def __init__(self) -> None:
        self.left = self.right = 0
        self.present: dict[str, int] = defaultdict(int)
        self.hits: dict[str, int] = defaultdict(int)
        self.segments: dict[str, dict[str, int]] = defaultdict(dict)

    def move(self, profile: list[dict[str, Any]], valid: list[int], lo: int, hi: int) -> None:
        # Skipped windows (insufficient coverage or mixed groups) can leave a gap.
        for i in valid[self.left : min(lo, self.right)]:
            self._update(profile[i], -1)
        for i in valid[max(self.right, lo) : hi]:
            self._update(profile[i], 1)
        self.left, self.right = lo, hi

    def _update(self, row: dict[str, Any], delta: int) -> None:
        # A copy can be assessed at several loci with zero detections.
        for key, hit in row["copies"].items():
            self.present[key] += delta
            self.hits[key] += delta * hit
            if not self.present[key]:
                del self.present[key], self.hits[key]
        for key, labels in row["segments"].items():
            native = self.segments[key]
            for label in labels:
                native[label] = native.get(label, 0) + delta
                if not native[label]:
                    del native[label]
            if not native:
                del self.segments[key]


class _WindowAxis:
    """Reference selection shared by all aligned profiles, or local to one pair."""

    def __init__(
        self,
        profiles: list[list[dict[str, Any]]],
        *,
        window_size: int,
        step_size: int,
        denominator: str,
        minimum_callable_fraction: float,
    ) -> None:
        if window_size < 1 or step_size < 1 or denominator not in {"all", "syntenic", "callable"}:
            raise ValueError("Invalid window/step/denominator")
        if not 0 < minimum_callable_fraction <= 1:
            raise ValueError("minimum callable fraction must be in (0,1]")

        def identity(rows: list[dict[str, Any]]) -> list[tuple[Any, Any, Any]]:
            return [(r["target_seqid"], r["target_gene"], r["target_rank"]) for r in rows]

        if not profiles or any(identity(p) != identity(profiles[0]) for p in profiles[1:]):
            raise ValueError("Profiles must have identical reference loci, coordinates and order")
        shared = [all(p[i]["callable"] for p in profiles) for i in range(len(profiles[0]))]
        by_chr: dict[str, list[int]] = defaultdict(list)
        for i, called in enumerate(shared):
            if (
                denominator == "all"
                or (denominator == "callable" and called)
                or (
                    denominator == "syntenic" and all(p[i]["retained_copies"] > 0 for p in profiles)
                )
            ):
                by_chr[profiles[0][i]["target_seqid"]].append(i)
        self.mask = shared
        self.selected_loci = sum(map(len, by_chr.values()))
        self.chromosomes = {
            chrom: (indices, [i for i in indices if shared[i]])
            for chrom, indices in by_chr.items()
            if len(indices) >= window_size
        }
        self.window_size = window_size
        self.step_size = step_size
        self.minimum_callable_fraction = minimum_callable_fraction

    def iter_windows(
        self, profile: list[dict[str, Any]], *, independent_copies: bool
    ) -> Iterator[dict[str, Any]]:
        window_size = self.window_size
        for chrom, (indices, valid) in self.chromosomes.items():
            starts = range(0, len(indices) - window_size + 1, self.step_size)
            # Updating both edges costs more than a direct scan for small overlaps.
            reuse = len(starts) > 1 and 4 * self.step_size <= window_size
            totals = [0]
            group_starts = []
            group_start = 0
            for j, i in enumerate(valid):
                totals.append(totals[-1] + profile[i]["retained_copies"])
                if not independent_copies:
                    # The group at the last callable locus must extend back to the first.
                    if j and profile[i]["group_id"] != profile[valid[j - 1]]["group_id"]:
                        group_start = j
                    group_starts.append(group_start)
            window = _CopyCounts() if reuse else None
            for start in starts:
                end = start + window_size
                first, last = indices[start], indices[end - 1]
                # Keep endpoints on the selected axis, even when they are uncallable.
                lo, hi = start, end
                if len(valid) != len(indices):
                    lo, hi = bisect_left(valid, first), bisect_right(valid, last)
                n = hi - lo
                estimable = n / window_size >= self.minimum_callable_fraction
                count = totals[hi] - totals[lo]
                copies: dict[str, float] = {}
                segments: dict[str, str] = {}
                if estimable and (independent_copies or group_starts[hi - 1] <= lo):
                    if window is not None:
                        window.move(profile, valid, lo, hi)
                        keys = sorted(window.hits)
                    else:
                        rows = [profile[i] for i in valid[lo:hi]]
                        keys = sorted({k for r in rows for k in r["copies"]})
                    for key in keys:
                        native = (
                            window.segments.get(key)
                            if window is not None
                            else {s for r in rows for s in r["segments"].get(key, [])}
                        )
                        if native and (independent_copies or len(native) == 1):
                            hits = (
                                window.hits[key]
                                if window is not None
                                else sum(r["copies"].get(key, 0) for r in rows)
                            )
                            copies[key] = 100 * hits / n
                            # A changing evidence signature breaks the plotted curve.
                            # Fragment OR does not imply physical or parental phasing.
                            segments[key] = (
                                json.dumps(sorted(native))
                                if independent_copies
                                else next(iter(native))
                            )
                yield {
                    "target_seqid": chrom,
                    "start_gene": profile[first]["target_gene"],
                    "end_gene": profile[last]["target_gene"],
                    "start_rank": profile[first]["target_rank"],
                    "end_rank": profile[last]["target_rank"],
                    "window_size": window_size,
                    "common_callable_genes": n,
                    "retained_copies": count if estimable else None,
                    "total_percent": 100 * count / n if estimable else None,
                    "normalised_percent": 100 * count / (n * profile[0]["expected_copies"])
                    if estimable
                    else None,
                    "copy_percent": copies,
                    "segment_ids": segments,
                    "status": "estimated" if estimable else "insufficient_common_callable",
                }


def aligned_windows(
    profiles: list[list[dict[str, Any]]],
    *,
    window_size: int,
    step_size: int,
    denominator: str,
    minimum_callable_fraction: float,
    independent_copies: bool = False,
) -> tuple[list[list[dict[str, Any]]], list[bool]]:
    axis = _WindowAxis(
        profiles,
        window_size=window_size,
        step_size=step_size,
        denominator=denominator,
        minimum_callable_fraction=minimum_callable_fraction,
    )
    return [
        list(axis.iter_windows(profile, independent_copies=independent_copies))
        for profile in profiles
    ], axis.mask


def write_rows(path: Path, rows: Iterable[dict[str, Any]], fields: list[str] | None = None) -> None:
    if fields is None:
        iterator = iter(rows)
        first = next(iterator, None)
        if first is None:
            raise ValueError("No rows to write")
        fields = list(first)
        rows = chain((first,), iterator)
    with open_output(path) as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    k: json.dumps(v, sort_keys=True) if isinstance(v, (dict, list)) else v
                    for k, v in row.items()
                }
            )


def _write_report_tables(
    loci_path: Path,
    windows_path: Path,
    items: list[ComparisonInput],
    profiles: list[list[dict[str, Any]]],
    *,
    options: dict[str, Any],
    pairwise: bool,
    raw: bool,
    collect: bool,
) -> tuple[list[list[dict[str, Any]]], dict[str, Any]]:
    shared = None if pairwise else _WindowAxis(profiles, **options)
    write_rows(
        loci_path,
        (
            {
                "analysis_id": item.analysis_id,
                **row,
                **({"common_callable": int(shared.mask[i])} if shared is not None else {}),
            }
            for item, profile in zip(items, profiles, strict=True)
            for i, row in enumerate(profile)
        ),
    )
    windows: list[list[dict[str, Any]]] = [[] for _ in items] if collect else []
    counts: dict[str, Any] = {}

    def window_rows() -> Iterator[dict[str, Any]]:
        for a, (item, profile) in enumerate(zip(items, profiles, strict=True)):
            axis = shared or _WindowAxis([profile], **options)
            total = estimable = 0
            for row in axis.iter_windows(profile, independent_copies=pairwise and raw):
                if pairwise:
                    row["callable_genes"] = row.pop("common_callable_genes")
                    if row["status"] == "insufficient_common_callable":
                        row["status"] = "insufficient_callable"
                total += 1
                estimable += row["status"] == "estimated"
                if collect:
                    windows[a].append(row)
                yield {"analysis_id": item.analysis_id, **row}
            if pairwise:
                counts[item.analysis_id] = {
                    "callable_loci": sum(axis.mask),
                    "selected_reference_loci": axis.selected_loci,
                    "windows": total,
                    "estimable_windows": estimable,
                }
            elif a == 0:
                counts.update(
                    common_callable_loci=sum(axis.mask),
                    windows_per_analysis=total,
                    estimable_windows_per_analysis=estimable,
                )

    write_rows(
        windows_path,
        window_rows(),
        fields=[
            "analysis_id",
            "target_seqid",
            "start_gene",
            "end_gene",
            "start_rank",
            "end_rank",
            "window_size",
            "callable_genes" if pairwise else "common_callable_genes",
            "retained_copies",
            "total_percent",
            "normalised_percent",
            "copy_percent",
            "segment_ids",
            "status",
        ],
    )
    return windows, {"counts_per_analysis": counts} if pairwise else counts


class _PlotConfigError(ValueError):
    """A setting error, distinct from an input table or rendering failure."""


@contextmanager
def _plot_config_context(path: Path | None) -> Iterator[None]:
    try:
        yield
    except _PlotConfigError as exc:
        if path is None:
            raise
        raise ValueError(f"--plot-config {path}: {exc}") from exc


def _plot_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    # json.loads calls this for every object, including each series colour map.
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate JSON key {key!r}")
        result[key] = value
    return result


def _font_files(value: Any) -> list[str]:
    if not isinstance(value, (list, tuple)):
        raise _PlotConfigError("font_files must be a list of font paths")
    paths = []
    for i, name in enumerate(value):
        path = str(name) if isinstance(name, (str, Path)) else ""
        if not path.strip() or "\0" in path:
            raise _PlotConfigError(f"font_files[{i}] must be a nonempty font path without NUL")
        paths.append(path)
    return paths


def comparison_report(
    manifest: Path,
    output_dir: Path,
    *,
    prefix: str = "comparison",
    window_size: int = 100,
    step_size: int = 1,
    denominator: str = "all",
    comparison_scope: str = "shared",
    minimum_callable_fraction: float = 1.0,
    minimum_anchors: int = 10,
    trim: int = 5,
    raw: bool = False,
    target_seqids: tuple[str, ...] = (),
    plot_config: dict[str, Any] | None = None,
    plot_config_file: Path | None = None,
    gzip: bool = False,
) -> dict[str, Any]:
    if comparison_scope not in {"shared", "pairwise"}:
        raise ValueError("comparison_scope must be shared or pairwise")
    if minimum_anchors < 1 or trim < 0:
        raise ValueError("Invalid callable-interior criteria")
    if any(not name.strip() for name in target_seqids):
        raise ValueError("Empty reference sequence identifier")
    resolve_input_file(manifest)
    manifest_digest = sha256_file(manifest)
    items = read_manifest(manifest)
    sources = {"manifest": manifest}
    config_digest = None
    if plot_config_file is not None:
        if plot_config is not None:
            raise ValueError("Specify a plot configuration object or file, not both")
        resolve_input_file(plot_config_file)
        config_digest = sha256_file(plot_config_file)
        try:
            plot_config = json.loads(
                plot_config_file.read_text(encoding="utf-8"), object_pairs_hook=_plot_object
            )
        except (ValueError, RecursionError) as exc:
            raise ValueError(
                f"{exc} (check --plot-config {plot_config_file} for valid UTF-8 JSON)"
            ) from exc
        if not isinstance(plot_config, dict):
            raise ValueError(f"--plot-config {plot_config_file} must be a JSON object")
        sources["plot_config"] = plot_config_file
    for item in items:
        for key in ["target_bed", "query_bed", "synteny_file", "mapping_file"]:
            value = getattr(item, key)
            if value is not None:
                sources[item.analysis_id + ":" + key] = value
    config = dict(plot_config or {})
    base = plot_config_file.parent if plot_config_file else Path.cwd()
    font_sources = {}
    with _plot_config_context(plot_config_file):
        for i, name in enumerate(_font_files(config.get("font_files", []))):
            try:
                path = resolve_input_file(base / name)
            except ValueError as exc:
                raise _PlotConfigError(f"font_files[{i}]: {exc}") from exc
            font_sources[f"font:{i}"] = path
    sources.update(font_sources)
    if plot_config_file is not None or "font_files" in config:
        config["font_files"] = [str(path) for path in font_sources.values()]
    validate_prefix(prefix)
    suffix = tsv_suffix(gzip)
    outputs = {
        "loci": output_dir.resolve() / f"{prefix}.loci{suffix}",
        "windows": output_dir.resolve() / f"{prefix}.report_windows{suffix}",
    }
    for kind in ["normalised", "raw"]:
        for ext in ["pdf", "png", "svg"]:
            outputs[kind + "_" + ext] = output_dir.resolve() / f"{prefix}.{kind}.{ext}"
    outputs["all_pdf"] = output_dir.resolve() / f"{prefix}.profiles_all.pdf"
    outputs["summary"] = output_dir.resolve() / f"{prefix}.report.json"
    with analysis_run(output_dir, prefix, sources, result_paths=outputs) as run:
        frozen = run.capture_inputs(sources)
        if sha256_file(frozen["manifest"]) != manifest_digest:
            raise RuntimeError("Manifest changed during preparation")
        if config_digest is not None and sha256_file(frozen["plot_config"]) != config_digest:
            raise RuntimeError("Plot configuration changed during preparation")
        if plot_config is not None:
            from .plotting import preflight_plot

            preflight_plot()
        profiles, audits, reference = [], [], None
        captured_items = []
        for item in items:
            label = item.analysis_id + ":"
            captured = replace(
                item,
                target_bed=frozen[label + "target_bed"],
                query_bed=frozen[label + "query_bed"],
                synteny_file=frozen[label + "synteny_file"],
                mapping_file=frozen.get(label + "mapping_file"),
            )
            captured_items.append(captured)
            genes, loci, audit = build_loci(
                captured, minimum_anchors=minimum_anchors, trim=trim, raw=raw
            )
            if reference is not None and genes != reference:
                raise ValueError("Reference BED coordinates differ across analyses")
            reference = genes
            if target_seqids:
                missing = set(target_seqids) - {g.seqid for g in genes}
                if missing:
                    names = ", ".join(sorted(missing, key=natural_key))
                    raise ValueError(f"Unknown requested reference sequences: {names}")
                loci = [r for r in loci if r["target_seqid"] in target_seqids]
            profiles.append(loci)
            audits.append({"analysis_id": item.analysis_id, **audit})
        options: dict[str, Any] = {
            "window_size": window_size,
            "step_size": step_size,
            "denominator": denominator,
            "minimum_callable_fraction": minimum_callable_fraction,
        }
        stage = {outputs[k]: run.staging_dir / outputs[k].name for k in outputs}
        commit_paths: dict[Path, Path | None] = dict(stage)
        windows, counts = _write_report_tables(
            stage[outputs["loci"]],
            stage[outputs["windows"]],
            items,
            profiles,
            options=options,
            pairwise=comparison_scope == "pairwise",
            raw=raw,
            collect=plot_config is not None,
        )
        plot = {}
        if plot_config is not None:
            from .comparison_plot import plot_comparison

            with _plot_config_context(plot_config_file):
                plot = plot_comparison(
                    captured_items,
                    windows,
                    commit_paths,
                    outputs,
                    {**config, "font_files": [str(frozen[label]) for label in font_sources]},
                    target_seqids=target_seqids,
                )
            font_names = {str(frozen[label]): str(path) for label, path in font_sources.items()}
            plot["font_hashes"] = {
                font_names.get(name, name): digest for name, digest in plot["font_hashes"].items()
            }
        else:
            for key in list(outputs):
                if key not in {"loci", "windows", "summary"}:
                    commit_paths[outputs[key]] = None
        output_hashes = {
            key: sha256_file(staged)
            for key, path in outputs.items()
            if (staged := commit_paths[path]) is not None and key != "summary"
        }
        summary = {
            "schema_version": 1 if comparison_scope == "shared" else 2,
            "program": "kfFractBias",
            "program_version": __version__,
            "analysis_mode": "reference_aligned_copy_profiles",
            "source": source_metadata(),
            "inputs": run.inputs,
            "parameters": {
                "window_size": window_size,
                "step_size": step_size,
                "denominator": denominator,
                "comparison_scope": comparison_scope,
                "minimum_callable_fraction": minimum_callable_fraction,
                "minimum_anchors": minimum_anchors,
                "trim": trim,
                "raw_unmasked": raw,
                "target_seqids": target_seqids,
                "plot_config": config if plot_config is not None else None,
            },
            "analyses": [
                {
                    "analysis_id": i.analysis_id,
                    "species": i.species,
                    "expected_copies": i.expected_copies,
                }
                for i in items
            ],
            "audits": audits,
            "reference_loci": len(profiles[0]),
            "interpretation": "Exploratory syntelog detection conditional on annotation, alignments and local assignments; not validated ancestral gene loss.",
            "plot": plot,
            "output_sha256": output_hashes,
        }
        if gzip:
            summary["outputs"] = {key: str(outputs[key]) for key in output_hashes}
        summary.update(counts)
        stage[outputs["summary"]].write_text(
            json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
        run.commit(commit_paths)
    return summary
