"""Test built wheel without dependencies and the sdist in a separate environment."""

from __future__ import annotations

import csv
import json
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
import tomllib
from pathlib import Path

from kffractbias.provenance import capture_source_metadata


def source_hash(package: Path) -> str:
    digest = capture_source_metadata(package)["python_source_sha256"]
    assert digest is not None, f"Cannot fingerprint Python sources in {package}"
    return digest


def check_rows(path: Path, columns: tuple[str, ...], expected: list[tuple[str, ...]]) -> None:
    """Compare selected columns in file order, including missing or extra rows."""
    with path.open(encoding="utf-8", newline="") as handle:
        rows = [
            tuple(row[key] for key in columns) for row in csv.DictReader(handle, delimiter="\t")
        ]
    assert rows == expected, (path.name, columns, rows)


def check_neighborhood(loci: Path, context: Path, validation: str) -> None:
    assert validation == "LOCUSKIT context v1: 2 focal records, 4 neighbor records", validation
    check_rows(
        loci,
        ("gene_id", "start", "end", "strand"),
        [
            ("alpha_left", "100", "200", "+"),
            ("alpha_focal", "300", "400", "+"),
            ("alpha_right", "500", "600", "+"),
            ("beta_left", "100", "200", "-"),
            ("beta_focal", "300", "400", "-"),
            ("beta_right", "500", "600", "-"),
        ],
    )
    check_rows(
        context,
        ("record_type", "focal_id", "strand", "offset", "neighbor_id", "group_id", "group_size"),
        [
            ("focal", "alpha_focal", "+", "", "", "", ""),
            ("neighbor", "alpha_focal", "+", "-1", "alpha_left", "group1", "2"),
            ("neighbor", "alpha_focal", "+", "1", "alpha_right", "group2", "2"),
            ("focal", "beta_focal", "-", "", "", "", ""),
            ("neighbor", "beta_focal", "-", "-1", "beta_right", "group1", "2"),
            ("neighbor", "beta_focal", "-", "1", "beta_left", "group2", "2"),
        ],
    )


def check_calculation(
    output: Path, version: str, expected_source: str, *, shim: bool
) -> tuple[bytes, bytes]:
    summary = json.loads((output / "kffractbias.summary.json").read_text(encoding="utf-8"))
    assert summary["schema_version"] == 3
    assert summary["program_version"] == version
    packages = summary["runtime"]["packages"]
    assert packages["locuskit"] == version
    assert packages["kffractbias"] == (version if shim else None)
    source_identity = summary["runtime"]["source"]
    assert source_identity["python_source_sha256"] == expected_source
    assert source_identity["git_commit"] is None
    assert source_identity["git_dirty"] is None

    counts = summary["counts"]
    assert counts["synteny_pair_count"] == 3, counts
    assert counts["gene_table_row_count"] == 8, counts
    assert counts["window_table_row_count"] == 6, counts
    genes = output / "kffractbias.genes.tsv"
    windows = output / "kffractbias.windows.tsv"
    check_rows(
        genes,
        ("target_gene", "query_seqid", "retained", "query_genes"),
        [
            ("t1", "chrA", "1", "q1"),
            ("t1", "chrB", "0", ""),
            ("t2", "chrA", "1", "q2"),
            ("t2", "chrB", "0", ""),
            ("t3", "chrA", "0", ""),
            ("t3", "chrB", "1", "q3"),
            ("t4", "chrA", "0", ""),
            ("t4", "chrB", "0", ""),
        ],
    )
    check_rows(
        windows,
        ("query_seqid", "start_rank", "retained_count", "retention_fraction", "retention_percent"),
        [
            ("chrA", "1", "2", "1", "100"),
            ("chrA", "2", "1", "0.5", "50"),
            ("chrA", "3", "0", "0", "0"),
            ("chrB", "1", "0", "0", "0"),
            ("chrB", "2", "1", "0.5", "50"),
            ("chrB", "3", "1", "0.5", "50"),
        ],
    )
    assert not list(output.glob("*.plot.*"))
    return genes.read_bytes(), windows.read_bytes()


def main() -> None:
    if not __debug__:
        raise SystemExit(
            "Distribution checks require assertions. Remove -O/-OO and unset PYTHONOPTIMIZE."
        )

    root = Path(__file__).resolve().parents[1]
    version = tomllib.loads((root / "pyproject.toml").read_text())["project"]["version"]
    (wheel,) = (root / "dist").glob(f"locuskit-{version}-*.whl")
    archive = root / "dist" / f"locuskit-{version}.tar.gz"
    expected_source = source_hash(root / "src/kffractbias")
    expected_locuskit = source_hash(root / "src/locuskit")
    environment = {
        key: value
        for key, value in os.environ.items()
        if key
        not in {
            "PYTHONPATH",
            "VIRTUAL_ENV",
            "UV_PROJECT_ENVIRONMENT",
            "KFFRACTBIAS_RUN_INTEGRATION",
        }
    }
    environment["PYTHONNOUSERSITE"] = "1"
    with tempfile.TemporaryDirectory(prefix="kffractbias-dist-") as temporary:
        work = Path(temporary)

        def run(command: list[str | Path], cwd: Path = work, *, capture: bool = False) -> str:
            result = subprocess.run(  # nosec B603
                command,
                cwd=cwd,
                env=environment,
                check=True,
                text=True,
                stdout=subprocess.PIPE if capture else None,
            )
            return result.stdout.strip() if capture else ""

        venv = work / "wheel-env"
        run(["uv", "venv", "--python", sys.executable, venv])
        python = venv / "bin" / "python"
        locuskit = venv / "bin" / "locuskit"
        kffractbias = venv / "bin" / "kffractbias"

        def install(path: Path) -> None:
            run(["uv", "pip", "install", "--python", python, "--no-deps", "--no-index", path])

        install(wheel)
        installed_locuskit = run(
            [
                python,
                "-I",
                "-c",
                "import importlib.util, pathlib, sys, kffractbias, locuskit\n"
                "for package in (kffractbias, locuskit):\n"
                "    assert pathlib.Path(package.__file__).is_relative_to(sys.prefix)\n"
                "assert importlib.util.find_spec('matplotlib') is None\n"
                "print(pathlib.Path(locuskit.__file__).parent)",
            ],
            capture=True,
        )
        assert source_hash(Path(installed_locuskit)) == expected_locuskit, (
            "Installed wheel locuskit sources differ from checkout"
        )
        for command, name in (
            ([python, "-I", "-m", "locuskit"], "LOCUSKIT"),
            ([locuskit], "LOCUSKIT"),
            ([locuskit, "fractbias"], "kfFractBias"),
            ([kffractbias], "kfFractBias"),
        ):
            reported = run([*command, "--version"], capture=True)
            assert reported == f"{name} {version}", (command, reported)

        neighborhood = shutil.copytree(root / "examples/neighborhoods", work / "neighborhoods")
        loci = work / "loci.tsv"
        context = work / "family.context.tsv"
        mapping = neighborhood / "mapping.tsv"
        run([locuskit, "loci", "--manifest_tsv", neighborhood / "genomes.tsv", "--out_file", loci])
        run(
            [
                locuskit,
                "neighbors",
                "--loci_tsv",
                loci,
                "--focal_tsv",
                mapping,
                "--groups_tsv",
                neighborhood / "groups.tsv",
                "--window",
                "1",
                "--out_file",
                context,
            ]
        )
        validation = run(
            [locuskit, "validate", "--in_file", context, "--focal_tsv", mapping], capture=True
        )
        check_neighborhood(loci, context, validation)

        example = shutil.copytree(root / "examples/minimal", work / "minimal")

        def calculate(
            command: list[str | Path], output: Path, *, shim: bool = False
        ) -> tuple[bytes, bytes]:
            run(
                [
                    *command,
                    "calculate",
                    "--target-bed",
                    example / "target.bed",
                    "--query-bed",
                    example / "query.bed",
                    "--synteny",
                    example / "pairs.anchors",
                    "--window-size",
                    "2",
                    "--output-dir",
                    output,
                    "--no-plot",
                ]
            )
            return check_calculation(output, version, expected_source, shim=shim)

        tables = calculate([locuskit, "fractbias"], work / "locuskit-result")
        legacy_tables = calculate([kffractbias], work / "legacy-result")
        assert legacy_tables == tables, "Console scripts produced different FractBias TSVs"

        compat = work / "compat"
        run(["uv", "build", "--wheel", "--out-dir", compat, root / "compat/kffractbias"])
        (compat_wheel,) = compat.glob(f"kffractbias-{version}-*.whl")
        install(compat_wheel)
        run(
            [
                python,
                "-I",
                "-c",
                "from importlib.metadata import version; assert version('kffractbias') == version('locuskit')",
            ]
        )
        module_tables = calculate(
            [python, "-I", "-m", "kffractbias"], work / "module-result", shim=True
        )
        assert module_tables == tables, "Module produced different FractBias TSVs"

        with tarfile.open(archive) as source:
            source.extractall(work / "source", filter="data")
        (extracted,) = (work / "source").iterdir()
        for path in (
            "README.md",
            "LICENSE",
            "SECURITY.md",
            "CITATION.cff",
            "CONTRIBUTING.md",
            "CHANGELOG.md",
            "uv.lock",
            "scripts/benchmark.py",
            "scripts/check.py",
            "scripts/check_distribution.py",
            "scripts/generate_example.py",
            "scripts/generate_plot_example.py",
            "tests/documentation.py",
            "tests/test_documentation.py",
            "tests/test_metadata.py",
            "tests/test_locuskit.py",
            "compat/kffractbias/pyproject.toml",
            "docs/neighborhoods.md",
            "docs/fractbias.md",
            "docs/assets/locuskit-banner.png",
            "examples/neighborhoods/alpha.gff3",
            "examples/neighborhoods/beta.gff3",
            "examples/neighborhoods/genomes.tsv",
            "examples/neighborhoods/mapping.tsv",
            "examples/neighborhoods/groups.tsv",
            "examples/minimal/README.md",
            "examples/minimal/target.bed",
            "examples/minimal/query.bed",
            "examples/minimal/pairs.anchors",
            "examples/annotations/README.md",
            "examples/plots/README.md",
            "examples/plots/retention.png",
            "examples/plots/shared-reference.png",
            "docs/README.md",
            "docs/comparison.md",
            "docs/formats.md",
            "docs/methods.md",
            "docs/migration.md",
            "docs/troubleshooting.md",
        ):
            assert (extracted / path).is_file(), f"sdist missing {path}"
        assert source_hash(extracted / "src/kffractbias") == expected_source, (
            "sdist kffractbias sources differ from checkout"
        )
        assert source_hash(extracted / "src/locuskit") == expected_locuskit, (
            "sdist locuskit sources differ from checkout"
        )
        run(
            [
                "uv",
                "sync",
                "--locked",
                "--extra",
                "test",
                "--extra",
                "plot",
                "--python",
                sys.executable,
            ],
            cwd=extracted,
        )
        run([extracted / ".venv/bin/python", "-I", "-m", "pytest", "-q"], cwd=extracted)
    print("Wheel and sdist passed isolated checks.")


if __name__ == "__main__":
    main()
