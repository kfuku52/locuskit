import csv
import hashlib
import json
import re
import shutil
import xml.etree.ElementTree as ET
from importlib.util import find_spec
from operator import itemgetter
from pathlib import Path
from urllib.parse import unquote, urlsplit

import pytest
from documentation import (
    ANNOTATION_TUTORIAL,
    DOCUMENTS,
    MARKDOWN,
    MINIMAL_TUTORIAL,
    ROOT,
    cli_commands,
    example_arguments,
    generate_annotation_inputs,
    prepare_plot_example,
)

from kffractbias.cli import build_parser, main
from locuskit.cli import main as locuskit_main
from locuskit.cli import parser as locuskit_parser


@pytest.mark.parametrize("document", DOCUMENTS, ids=lambda path: str(path.relative_to(ROOT)))
def test_documented_cli_commands_parse(document, monkeypatch):
    # Most README paths are placeholders; syntax checks must not require real genomes.
    monkeypatch.setattr("kffractbias.cli._path", Path)
    fractbias = build_parser()
    for name, parser in [("kffractbias", fractbias), ("locuskit", locuskit_parser())]:
        for command in cli_commands(document, name):
            args = command.argv
            try:
                if name == "locuskit" and args[:1] == ("fractbias",):
                    fractbias.parse_args(args[1:])
                else:
                    parser.parse_args(args)
            except SystemExit as exc:
                if exc.code:
                    pytest.fail(f"Invalid CLI example at {document}:{command.line}: {exc}")


def heading_ids(path):
    identifiers = set()
    tokens = MARKDOWN.parse(path.read_text(encoding="utf-8"))
    for index, token in enumerate(tokens):
        if token.type != "heading_open":
            continue
        text = "".join(
            child.content
            for child in tokens[index + 1].children or []
            if child.type in {"text", "code_inline"}
        )
        base = re.sub(r"[^\w\s-]", "", text.lower()).replace(" ", "-")
        identifier, suffix = base, 0
        while identifier in identifiers:
            suffix += 1
            identifier = f"{base}-{suffix}"
        identifiers.add(identifier)
    return identifiers


@pytest.mark.parametrize("document", DOCUMENTS, ids=lambda path: str(path.relative_to(ROOT)))
def test_internal_document_links_exist(document):
    for token in MARKDOWN.parse(document.read_text(encoding="utf-8")):
        for child in token.children or []:
            if child.type not in {"link_open", "image"}:
                continue
            href = child.attrGet("href" if child.type == "link_open" else "src")
            url = urlsplit(href)
            if url.scheme or url.netloc:
                continue
            target = (document.parent / unquote(url.path)).resolve() if url.path else document
            assert target.is_relative_to(ROOT), f"Link escapes repository: {document}: {href}"
            assert target.exists(), f"Broken link: {document}: {href}"
            if url.fragment and target.suffix == ".md":
                assert unquote(url.fragment) in heading_ids(target), (
                    f"Broken heading link: {document}: {href}"
                )


def test_minimal_documented_command_produces_expected_retention(tmp_path, monkeypatch):
    shutil.copytree(ROOT / "examples" / "minimal", tmp_path / "examples" / "minimal")
    monkeypatch.chdir(tmp_path)
    arguments = example_arguments(MINIMAL_TUTORIAL, "calculate")
    options = build_parser().parse_args(arguments)
    # The verification example uses these fixed names.
    assert options.output_dir == (tmp_path / "example-output").resolve()
    assert options.prefix == "minimal"
    assert main(arguments) == 0
    output = options.output_dir
    summary = json.loads((output / f"{options.prefix}.summary.json").read_text())
    assert summary["schema_version"] == 3
    hashes = summary["output_sha256"]
    for key in ("genes", "windows"):
        path = output / f"{options.prefix}.{key}.tsv"
        with path.open("rb") as handle:
            assert hashlib.file_digest(handle, "sha256").hexdigest() == hashes[key], path
    assert hashes["plot_pdf"] is None
    assert hashes["plot_png"] is None
    assert summary["parameters"]["denominator"] == "all"
    assert summary["parameters"]["synteny_format"] == "jcvi"
    assert summary["counts"]["synteny_pair_count"] == 3
    assert summary["counts"]["gene_table_row_count"] == 8
    assert summary["counts"]["window_table_row_count"] == 6
    with (output / f"{options.prefix}.windows.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert {
        (row["query_seqid"], int(row["start_rank"])): float(row["retention_percent"])
        for row in rows
    } == {
        ("chrA", 1): 100,
        ("chrA", 2): 50,
        ("chrA", 3): 0,
        ("chrB", 1): 0,
        ("chrB", 2): 50,
        ("chrB", 3): 50,
    }
    assert not list(output.glob("*.plot.*"))


def test_neighborhood_quick_start(tmp_path, monkeypatch, capsys):
    shutil.copytree(ROOT / "examples/neighborhoods", tmp_path / "examples/neighborhoods")
    monkeypatch.chdir(tmp_path)
    commands = [
        cmd.argv
        for cmd in cli_commands(ROOT / "README.md", "locuskit")
        if cmd.argv[0] in {"loci", "neighbors", "validate"}
    ]
    assert [cmd[0] for cmd in commands] == ["loci", "neighbors", "validate"]
    for args in commands:
        assert locuskit_main([arg.replace("$work/", str(tmp_path) + "/") for arg in args]) == 0
    assert "2 focal records, 4 neighbor records" in capsys.readouterr().out

    locus = itemgetter("species_id", "assembly_id", "seqid", "gene_id", "start", "end", "strand")
    assert [locus(row) for row in read_tsv(tmp_path / "loci.tsv")] == [
        ("alpha", "alpha1", "chr1", "alpha_left", "100", "200", "+"),
        ("alpha", "alpha1", "chr1", "alpha_focal", "300", "400", "+"),
        ("alpha", "alpha1", "chr1", "alpha_right", "500", "600", "+"),
        ("beta", "beta1", "chr1", "beta_left", "100", "200", "-"),
        ("beta", "beta1", "chr1", "beta_focal", "300", "400", "-"),
        ("beta", "beta1", "chr1", "beta_right", "500", "600", "-"),
    ]

    rows = read_tsv(tmp_path / "family.context.tsv")
    for row in rows:
        assert row["schema_version"] == "1"
        assert row["group_method"] == "provided_groups"
        assert row["evalue_cutoff"] == ""

    focals = [row for row in rows if row["record_type"] == "focal"]
    focal = itemgetter("focal_id", "strand", "start", "end")
    assert [focal(row) for row in focals] == [
        ("alpha_focal", "+", "300", "400"),
        ("beta_focal", "-", "300", "400"),
    ]
    for row in focals:
        assert row["status"] == "observed"
        assert row["window"] == row["observed_upstream"] == row["observed_downstream"] == "1"
        assert row["offset"] == row["neighbor_id"] == row["group_id"] == row["group_size"] == ""

    neighbors = [row for row in rows if row["record_type"] == "neighbor"]
    neighbor = itemgetter(
        "focal_id", "offset", "neighbor_id", "start", "end", "strand", "group_id", "group_size"
    )
    assert [neighbor(row) for row in neighbors] == [
        ("alpha_focal", "-1", "alpha_left", "100", "200", "+", "group1", "2"),
        ("alpha_focal", "1", "alpha_right", "500", "600", "+", "group2", "2"),
        ("beta_focal", "-1", "beta_right", "500", "600", "-", "group1", "2"),
        ("beta_focal", "1", "beta_left", "100", "200", "-", "group2", "2"),
    ]
    for row in neighbors:
        assert row["status"] == row["window"] == ""
        assert row["observed_upstream"] == row["observed_downstream"] == ""


def test_annotation_generator_and_documented_validation(tmp_path, monkeypatch, capsys):
    generate_annotation_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)
    assert main(example_arguments(ANNOTATION_TUTORIAL, "validate")) == 0
    result = json.loads(capsys.readouterr().out)
    for label, count in (("target", 8), ("query", 16)):
        assert result[label]["matched_gene_count"] == count
        assert result[label]["selected_gene_count"] == count
        assert result[label]["collapsed_isoform_count"] == 0
        assert result[label]["unresolved_locus_count"] == 0


PLOT_STYLE = {"legend": "graphical", "height_pt": 420, "font_size": 9, "dpi": 180}


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_plot_tutorial_inputs(tmp_path):
    prepare_plot_example(tmp_path)
    inputs = tmp_path / "inputs"
    # Count the documented rank pairs directly, without running either analysis.
    anchors = (inputs / "query-a.anchors").read_text().splitlines()
    pairs = {tuple(line.split()[:2]) for line in anchors if not line.startswith("#")}
    for copy, count in (("A", 35), ("B", 15)):
        window = {(f"ref_chr1_{i}", f"query-a_chr1{copy}_{i}") for i in range(6, 46)}
        assert len(pairs & window) == count
    manifest = read_tsv(inputs / "comparisons.tsv")
    copies = {r["analysis_id"]: int(r["expected_copies"]) for r in manifest}
    assert copies == {"query-a": 2, "query-b": 2}
    assert json.loads((tmp_path / "style.json").read_text()) == PLOT_STYLE


@pytest.mark.skipif(find_spec("matplotlib") is None, reason="plot tutorial requires matplotlib")
def test_plot_tutorial_figures(tmp_path, monkeypatch):
    from matplotlib.image import imread

    monkeypatch.chdir(tmp_path)
    output = tmp_path / "results"
    for args in prepare_plot_example(tmp_path):
        options = build_parser().parse_args(args)
        assert options.output_dir == output
        paths = (v for v in vars(options).values() if isinstance(v, Path))
        assert all(path.is_relative_to(tmp_path) for path in paths)
        assert main(args) == 0

    retention = json.loads((output / "retention.summary.json").read_text())
    assert retention["plot"]["pdf_pages"] == 1
    assert len(read_tsv(output / "retention.genes.tsv")) == 640
    rows = read_tsv(output / "retention.windows.tsv")
    assert len(rows) == 114
    assert {
        r["query_seqid"]: (int(r["retained_count"]), float(r["retention_percent"]))
        for r in rows
        if (r["target_seqid"], r["start_rank"], r["end_rank"]) == ("chr1", "6", "45")
    } == {"chr1A": (35, 87.5), "chr1B": (15, 37.5)}

    summary = json.loads((output / "shared-reference.report.json").read_text())
    assert summary["parameters"]["comparison_scope"] == "shared"
    assert PLOT_STYLE.items() <= summary["parameters"]["plot_config"].items()
    assert summary["plot"]["reference_seqids"] == ["chr1", "chr2"]
    assert summary["plot"]["all_reference_pages"] == 2
    assert summary["plot"]["all_profiles_scale"] == "normalised"
    assert len(read_tsv(output / "shared-reference.loci.tsv")) == 1280
    rows = read_tsv(output / "shared-reference.report_windows.tsv")
    assert len(rows) == 228
    windows = {
        (r["start_rank"], r["end_rank"]): r
        for r in rows
        if r["analysis_id"] == "query-a" and r["target_seqid"] == "chr1"
    }
    edge = windows["1", "40"]
    assert edge["status"] == "insufficient_common_callable"
    assert edge["common_callable_genes"] == "35"
    assert edge["total_percent"] == edge["normalised_percent"] == ""
    window = windows["6", "45"]
    assert window["status"] == "estimated" and window["common_callable_genes"] == "40"
    assert window["retained_copies"] == "50"
    assert float(window["total_percent"]) == 125
    assert float(window["normalised_percent"]) == 62.5

    previews = ("retention.plot", "shared-reference.raw", "shared-reference.normalised")
    for name in previews:
        pixels = imread(output / f"{name}.png")
        assert (pixels != pixels[0, 0]).any()
    for name in (*previews, "shared-reference.profiles_all"):
        pdf = (output / f"{name}.pdf").read_bytes()
        assert pdf.startswith(b"%PDF-") and pdf.rstrip().endswith(b"%%EOF")
    for view, label in (("raw", "Total"), ("normalised", "Total / expected copies")):
        svg = ET.parse(output / f"shared-reference.{view}.svg")
        assert {"Query A", "Query B", label} <= set(svg.getroot().itertext())
