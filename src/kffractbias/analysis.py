from __future__ import annotations

import csv
import json
import platform
import re
import sys
from collections import defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from importlib.metadata import PackageNotFoundError, version
from operator import itemgetter
from pathlib import Path
from typing import Any, TypeVar

from locuskit.tables import open_output

from . import __version__
from .io import (
    Gene,
    detect_synteny_format,
    natural_key,
    parse_synteny_pairs,
    read_bed,
    resolve_input_file,
    sha256_file,
    validate_disjoint_identifiers,
)
from .profiles import GENE_FIELDS, WINDOW_FIELDS, GeneRow, RetentionProfile, WindowRow
from .provenance import source_metadata
from .run import RunContext, analysis_run, output_paths, validate_prefix, validate_separation


@dataclass(frozen=True)
class AnalysisConfig:
    synteny_path: Path
    synteny_format: str
    target_bed: Path
    query_bed: Path
    output_dir: Path
    prefix: str = "kffractbias"
    target_name: str = "target"
    query_name: str = "query"
    window_size: int = 100
    step_size: int = 1
    denominator: str = "all"
    analysis_mode: str = "pairwise_fractionation_bias"
    target_seqids: tuple[str, ...] = ()
    query_seqids: tuple[str, ...] = ()
    exclude_seqid_regex: str = ""
    include_unmatched_query_seqids: bool = False
    make_plot: bool = True
    collect_rows: bool = True
    keep_failed_work: bool = False
    metadata: dict[str, Any] = field(default_factory=dict)
    additional_inputs: dict[str, Path] = field(default_factory=dict)
    max_output_rows: int | None = None
    gzip: bool = False


@dataclass(frozen=True)
class AnalysisResult:
    genes_path: Path
    windows_path: Path
    summary_path: Path
    pdf_path: Path | None
    png_path: Path | None
    gene_rows: tuple[GeneRow, ...]
    window_rows: tuple[WindowRow, ...]


Row = TypeVar("Row", bound=Mapping[str, object])


def _write_rows(
    path: Path, fieldnames: tuple[str, ...], rows: Iterable[Row], *, collect: bool
) -> tuple[Row, ...]:
    collected: list[Row] = []
    values = itemgetter(*fieldnames)
    single_column = len(fieldnames) == 1  # itemgetter returns a scalar for one field.
    with open_output(path) as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fieldnames)
        for row in rows:
            fields = values(row)
            writer.writerow((fields,) if single_column else fields)
            if collect:
                collected.append(row)
    return tuple(collected)


def _write_json(path: Path, value: dict[str, Any]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        json.dump(value, handle, indent=2, sort_keys=True)
        handle.write("\n")


def _parse_seqids(values: Sequence[str], label: str) -> tuple[str, ...]:
    names = (item.strip() for value in values for item in value.split(","))
    parsed = tuple(name for name in names if name)
    if values and not parsed:
        raise ValueError(f"Empty {label} sequence selection: specify at least one identifier")
    return parsed


def _filter_genes(
    genes: tuple[Gene, ...],
    requested_seqids: tuple[str, ...],
    exclude_seqid_regex: str,
    label: str,
) -> tuple[Gene, ...]:
    if genes and not requested_seqids and not exclude_seqid_regex:
        return genes
    requested = set(_parse_seqids(requested_seqids, label))
    available = {gene.seqid for gene in genes}
    missing = requested - available
    if missing:
        raise ValueError(
            f"Unknown {label} sequence identifiers: {', '.join(sorted(missing, key=natural_key))}"
        )
    try:
        pattern = re.compile(exclude_seqid_regex) if exclude_seqid_regex else None
    except re.error as exc:
        raise ValueError(f"Invalid sequence exclusion regex: {exc}") from exc
    selected = tuple(
        gene
        for gene in genes
        if (not requested or gene.seqid in requested)
        and (pattern is None or pattern.search(gene.seqid) is None)
    )
    if not selected:
        raise ValueError(f"No {label} genes remained after sequence filtering")
    return selected


def _validate_config(config: AnalysisConfig) -> None:
    if config.window_size < 1:
        raise ValueError("window size must be at least 1")
    if config.step_size < 1:
        raise ValueError("step size must be at least 1")
    if config.max_output_rows is not None and config.max_output_rows < 1:
        raise ValueError("maximum output rows must be at least 1")
    if config.denominator not in {"all", "syntenic"}:
        raise ValueError("denominator must be 'all' or 'syntenic'")
    if config.analysis_mode not in {"pairwise_fractionation_bias", "self_synteny_retention"}:
        raise ValueError(
            "analysis mode must be 'pairwise_fractionation_bias' or 'self_synteny_retention'"
        )
    validate_prefix(config.prefix)
    reserved_inputs = {"synteny", "target_bed", "query_bed"}
    conflicts = reserved_inputs.intersection(config.additional_inputs)
    if conflicts:
        raise ValueError(f"Additional input labels are reserved: {', '.join(sorted(conflicts))}")


def _input_paths(config: AnalysisConfig) -> dict[str, Path]:
    return {
        "synteny": Path(config.synteny_path),
        "target_bed": Path(config.target_bed),
        "query_bed": Path(config.query_bed),
        **{label: Path(path) for label, path in sorted(config.additional_inputs.items())},
    }


def _runtime_metadata() -> dict[str, Any]:
    packages: dict[str, str | None] = {}
    for distribution in ("locuskit", "kffractbias", "jcvi", "matplotlib", "ortools"):
        try:
            packages[distribution] = version(distribution)
        except PackageNotFoundError:
            packages[distribution] = None
    return {
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "packages": packages,
        "source": source_metadata(),
    }


def _validate_pairwise_identifiers(
    analysis_mode: str,
    target_ids: Iterable[str],
    query_ids: Iterable[str],
) -> None:
    if analysis_mode != "pairwise_fractionation_bias":
        return
    validate_disjoint_identifiers(target_ids, query_ids, "BED gene")


def _build_mappings(
    pairs: tuple[tuple[str, str], ...],
    query_seqid_by_id: dict[str, str],
    *,
    self_synteny: bool,
) -> tuple[dict[str, dict[str, set[str]]], dict[str, int]]:
    mappings: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    identities = mirrors = intrachromosomal = 0
    for target_id, query_id in pairs:
        if self_synteny and target_id == query_id:
            identities += 1
            continue
        query_seqid = query_seqid_by_id[query_id]
        matches = mappings[target_id][query_seqid]
        if self_synteny:
            # The parser removed exact duplicates. A match already inserted here
            # can only be the reverse of an earlier pair.
            if query_id in matches:
                mirrors += 1
                continue
            target_seqid = query_seqid_by_id[target_id]
            mappings[query_id][target_seqid].add(target_id)
            if target_seqid == query_seqid:
                intrachromosomal += 1
        matches.add(query_id)

    if not self_synteny:
        return mappings, {"synteny_pair_count": len(pairs)}
    retained = len(pairs) - identities - mirrors
    if not retained:
        raise ValueError("No non-identity self-synteny pairs remained after filtering")
    return mappings, {
        "input_synteny_pair_count": len(pairs),
        "removed_identity_pair_count": identities,
        "removed_mirrored_pair_count": mirrors,
        "synteny_pair_count": retained,
        "directed_synteny_pair_count": 2 * retained,
        "intrachromosomal_pair_count": intrachromosomal,
        "interchromosomal_pair_count": retained - intrachromosomal,
    }


def preflight_analysis(
    config: AnalysisConfig, target_genes: tuple[Gene, ...], query_genes: tuple[Gene, ...]
) -> dict[str, int]:
    """Validate selectors and estimate dense output before expensive alignment."""
    _validate_config(config)
    for path in _input_paths(config).values():
        resolve_input_file(path, allow_missing=True)
    target = _filter_genes(target_genes, config.target_seqids, config.exclude_seqid_regex, "target")
    query = _filter_genes(query_genes, config.query_seqids, config.exclude_seqid_regex, "query")
    _validate_pairwise_identifiers(
        config.analysis_mode,
        {g.gene_id: g for g in target_genes},
        {g.gene_id: g for g in query_genes},
    )
    grouped: dict[str, list[Gene]] = defaultdict(list)
    for gene in target:
        grouped[gene.seqid].append(gene)
    profile = RetentionProfile(
        grouped,
        sorted({g.seqid for g in query}, key=natural_key),
        {},
        config.window_size,
        config.step_size,
    )
    genes, windows = profile.row_counts()
    return {"gene_table_rows_upper_bound": genes, "window_table_rows_upper_bound": windows}


def calculate_fractionation_bias(
    config: AnalysisConfig, *, run: RunContext | None = None
) -> AnalysisResult:
    _validate_config(config)
    inputs = _input_paths(config)
    outputs = output_paths(config.output_dir, config.prefix, gzip=config.gzip)
    validate_separation(inputs, outputs)
    if run is None:
        with analysis_run(
            config.output_dir,
            config.prefix,
            inputs,
            keep_failed_work=config.keep_failed_work,
            gzip=config.gzip,
        ) as owned_run:
            return calculate_fractionation_bias(config, run=owned_run)
    run.require_active(config.output_dir, config.prefix, result_paths=outputs)
    inputs = run.capture_inputs(inputs)
    if config.make_plot:
        from .plotting import preflight_plot

        preflight_plot()
    return _calculate(config, run, inputs, outputs)


def _prepare_profile(
    config: AnalysisConfig, inputs: dict[str, Path]
) -> tuple[RetentionProfile, dict[str, Any], dict[str, int]]:
    self_synteny = config.analysis_mode == "self_synteny_retention"
    all_target_genes = read_bed(inputs["target_bed"])
    all_query_genes = (
        all_target_genes
        if inputs["query_bed"] == inputs["target_bed"]
        else read_bed(inputs["query_bed"])
    )
    target_genes = _filter_genes(
        all_target_genes, config.target_seqids, config.exclude_seqid_regex, "target"
    )
    query_genes = _filter_genes(
        all_query_genes, config.query_seqids, config.exclude_seqid_regex, "query"
    )

    # Even excluded genes participate in validation and pair orientation.
    target_ids = {gene.gene_id for gene in all_target_genes}
    query_ids = (
        target_ids
        if all_query_genes is all_target_genes
        else {gene.gene_id for gene in all_query_genes}
    )
    del all_target_genes, all_query_genes
    _validate_pairwise_identifiers(config.analysis_mode, target_ids, query_ids)
    resolved_synteny_format = (
        detect_synteny_format(inputs["synteny"])
        if config.synteny_format == "auto"
        else config.synteny_format
    )
    parsed = parse_synteny_pairs(
        inputs["synteny"],
        resolved_synteny_format,
        target_ids,
        query_ids,
        allow_ambiguous_orientation=self_synteny,
    )

    # BED identifiers are unique. Only a smaller selection can discard pairs.
    input_target_count, input_query_count = len(target_ids), len(query_ids)
    del query_ids
    pairs = parsed.pairs
    query_seqid_by_id = {gene.gene_id: gene.seqid for gene in query_genes}
    target_filtered = len(target_genes) < input_target_count
    if target_filtered:
        target_ids = {gene.gene_id for gene in target_genes}
    if target_filtered or len(query_genes) < input_query_count:
        pairs = tuple(
            pair for pair in pairs if pair[0] in target_ids and pair[1] in query_seqid_by_id
        )
        if not pairs:
            raise ValueError("No synteny pairs remained after target/query sequence filtering")
    # read_bed sorts by sequence, coordinates and ID. Selection preserves that order.
    if self_synteny and target_genes != query_genes:
        raise ValueError(
            "Self-synteny retention requires identical target and query BED gene sets and coordinates"
        )
    counts = {
        "input_target_gene_count": input_target_count,
        "input_query_gene_count": input_query_count,
        "target_gene_count": len(target_genes),
        "query_gene_count": len(query_genes),
        "input_synteny_record_count": parsed.record_count,
        "duplicate_synteny_pair_count": parsed.duplicate_pair_count,
        "sequence_filtered_synteny_pair_count": len(parsed.pairs) - len(pairs),
    }
    del target_ids, query_genes, parsed

    mappings, pair_counts = _build_mappings(pairs, query_seqid_by_id, self_synteny=self_synteny)
    counts.update(pair_counts)
    query_seqids = (
        set(query_seqid_by_id.values())
        if config.include_unmatched_query_seqids or config.query_seqids
        else {seqid for matches in mappings.values() for seqid in matches}
    )
    del pairs, query_seqid_by_id

    target_by_seqid: dict[str, list[Gene]] = defaultdict(list)
    for gene in target_genes:
        if config.denominator == "syntenic" and not mappings.get(gene.gene_id):
            continue
        target_by_seqid[gene.seqid].append(gene)
    profile = RetentionProfile(
        target_by_seqid,
        sorted(query_seqids, key=natural_key),
        mappings,
        config.window_size,
        config.step_size,
    )
    counts["analyzed_target_gene_count"] = sum(map(len, target_by_seqid.values()))
    counts["analyzed_query_sequence_count"] = len(profile.query_seqids)
    parameters = {
        "window_size": config.window_size,
        "step_size": config.step_size,
        "denominator": config.denominator,
        "synteny_format": resolved_synteny_format,
        "requested_synteny_format": config.synteny_format,
        "target_seqids": sorted({gene.seqid for gene in target_genes}, key=natural_key),
        "query_seqids": profile.query_seqids,
        "exclude_seqid_regex": config.exclude_seqid_regex,
        "include_unmatched_query_seqids": config.include_unmatched_query_seqids,
        "max_output_rows": config.max_output_rows,
    }
    return profile, parameters, counts


def _calculate(
    config: AnalysisConfig, run: RunContext, inputs: dict[str, Path], outputs: dict[str, Path]
) -> AnalysisResult:
    metadata = dict(config.metadata)
    if config.analysis_mode == "self_synteny_retention":
        metadata.setdefault(
            "interpretation",
            "Within-genome self-synteny retention conditional on extant annotated genes; not an outgroup-based fractionation-bias estimate.",
        )
    with run.stage("parse_and_prepare_profile"):
        profile, parameters, counts = _prepare_profile(config, inputs)
    gene_count, window_count = profile.row_counts()
    print(
        f"kffractbias: dense output: {gene_count:,} gene rows, {window_count:,} window rows",
        file=sys.stderr,
    )
    if config.max_output_rows is not None and gene_count + window_count > config.max_output_rows:
        raise ValueError(
            f"Dense output requires {gene_count + window_count:,} rows, "
            f"exceeding --max-output-rows {config.max_output_rows:,}; "
            "narrow sequence selection or increase the limit"
        )
    staging_dir = run.staging_dir
    staged_genes = staging_dir / outputs["genes"].name
    staged_windows = staging_dir / outputs["windows"].name
    staged_summary = staging_dir / outputs["summary"].name
    staged_pdf = staging_dir / outputs["plot_pdf"].name
    staged_png = staging_dir / outputs["plot_png"].name
    with run.stage("tables"):
        gene_rows = _write_rows(
            staged_genes, GENE_FIELDS, profile.gene_rows(), collect=config.collect_rows
        )
        window_rows = _write_rows(
            staged_windows, WINDOW_FIELDS, profile.window_rows(), collect=config.collect_rows
        )

    pdf_path: Path | None = None
    png_path: Path | None = None
    plot_metadata: dict[str, int] = {}
    if config.make_plot:
        from .plotting import plot_windows

        with run.stage("plot"):
            plot_metadata = plot_windows(
                profile.window_rows(),
                staged_pdf,
                staged_png,
                target_name=config.target_name,
                query_name=config.query_name,
                window_size=config.window_size,
            )
        pdf_path = outputs["plot_pdf"]
        png_path = outputs["plot_png"]
    del profile
    output_hashes = {
        "genes": sha256_file(staged_genes),
        "windows": sha256_file(staged_windows),
        "plot_pdf": sha256_file(staged_pdf) if config.make_plot else None,
        "plot_png": sha256_file(staged_png) if config.make_plot else None,
    }
    summary = {
        "schema_version": 3,
        "program": "kfFractBias",
        "program_version": __version__,
        "analysis_mode": config.analysis_mode,
        "target_name": config.target_name,
        "query_name": config.query_name,
        "runtime": _runtime_metadata(),
        "parameters": parameters,
        "counts": {
            **counts,
            "gene_table_row_count": gene_count,
            "window_table_row_count": window_count,
        },
        "inputs": run.inputs,
        "outputs": {
            "genes": str(outputs["genes"]),
            "windows": str(outputs["windows"]),
            "plot_pdf": str(pdf_path) if pdf_path else None,
            "plot_png": str(png_path) if png_path else None,
        },
        "output_sha256": output_hashes,
        "timings_seconds": run.timings,
        "plot": plot_metadata,
        "metadata": run.published_metadata(metadata),
    }
    _write_json(staged_summary, summary)
    run.commit(
        {
            outputs["genes"]: staged_genes,
            outputs["windows"]: staged_windows,
            outputs["plot_pdf"]: staged_pdf if config.make_plot else None,
            outputs["plot_png"]: staged_png if config.make_plot else None,
            outputs["summary"]: staged_summary,
        }
    )
    return AnalysisResult(
        genes_path=outputs["genes"],
        windows_path=outputs["windows"],
        summary_path=outputs["summary"],
        pdf_path=pdf_path,
        png_path=png_path,
        gene_rows=gene_rows,
        window_rows=window_rows,
    )
