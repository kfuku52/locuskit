"""Strict TSV boundaries shared by the LOCUSKIT commands."""

from __future__ import annotations

import csv
import gzip
import io
import math
import os
import re
import stat
import tempfile
import zlib
from collections.abc import Iterable, Iterator
from contextlib import contextmanager
from pathlib import Path
from typing import TextIO

_CONTROL = re.compile(r"[\x00-\x1f\x7f]")
_BAD_IDENTIFIER = re.compile(r"[\s\x00-\x1f\x7f]")
_INTEGER = re.compile(r"-?[0-9]+")


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return path.open("r", encoding="utf-8", newline="")


def _input_lines(path: Path, stream: TextIO) -> Iterator[str]:
    """Annotate decoding failures only while reading, outside the caller's work."""
    try:
        yield from stream
    except UnicodeDecodeError as error:
        raise ValueError(f"{path}: invalid UTF-8: {error}") from error
    except (gzip.BadGzipFile, EOFError, zlib.error) as error:
        if path.suffix != ".gz":
            raise
        # Batch protein selection retries ValueError per family. Gzip failures are fatal.
        problem = "truncated" if isinstance(error, EOFError) else "invalid"
        raise type(error)(f"{path}: {problem} gzip input: {error}") from error


@contextmanager
def open_output(path: Path) -> Iterator[TextIO]:
    if path.suffix != ".gz":
        with path.open("w", encoding="utf-8", newline="") as stream:
            yield stream
        return
    with (
        path.open("wb") as raw,
        gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as zipped,
    ):
        with io.TextIOWrapper(zipped, encoding="utf-8", newline="") as stream:
            yield stream


def _tsv_rows(path: Path, stream: TextIO) -> Iterator[list[str]]:
    reader = csv.reader(
        _input_lines(path, stream), delimiter="\t", quoting=csv.QUOTE_NONE, quotechar=None
    )
    try:
        yield from reader
    except csv.Error as error:
        raise csv.Error(f"{path}:{reader.line_num}: {error}") from error


@contextmanager
def _open_numbered_table(
    path: Path, required: tuple[str, ...], *, exact: bool = False, alternate: tuple[str, ...] = ()
) -> Iterator[tuple[tuple[str, ...], Iterator[tuple[int, dict[str, str]]]]]:
    with open_text(path) as stream:
        reader = _tsv_rows(path, stream)
        header = next(reader, [])
        if (
            not header
            or len(header) != len(set(header))
            or not all(header)
            or not set(required).issubset(header)
            or (exact and tuple(header) != required and tuple(header) != alternate)
        ):
            raise ValueError(f"{path}:1: invalid header, expected {', '.join(required)}")

        def rows() -> Iterator[tuple[int, dict[str, str]]]:
            for line, row in enumerate(reader, 2):
                if not row:
                    continue
                if len(row) != len(header):
                    raise ValueError(
                        f"{path}:{line}: expected {len(header)} columns, got {len(row)}"
                    )
                if _CONTROL.search(" ".join(row)):
                    raise ValueError(f"{path}:{line}: control character in TSV field")
                yield line, dict(zip(header, row, strict=True))

        yield tuple(header), rows()


@contextmanager
def open_table(
    path: Path, required: tuple[str, ...], *, exact: bool = False, alternate: tuple[str, ...] = ()
) -> Iterator[tuple[tuple[str, ...], Iterator[dict[str, str]]]]:
    with _open_numbered_table(path, required, exact=exact, alternate=alternate) as (header, rows):
        yield header, (row for _, row in rows)


def read_table(
    path: Path, required: tuple[str, ...], *, exact: bool = False, alternate: tuple[str, ...] = ()
) -> Iterator[dict[str, str]]:
    with open_table(path, required, exact=exact, alternate=alternate) as (_, rows):
        yield from rows


def file_identity(path: Path, *, output: bool = False) -> tuple[int, int] | None:
    """Follow input links, but only allow a missing or regular output leaf."""
    try:
        info = path.stat(follow_symlinks=not output)
    except FileNotFoundError:
        if output:
            return None
        raise
    if output and not stat.S_ISREG(info.st_mode):
        raise ValueError(f"Invalid neighborhood output (expected a regular file): {path}")
    return info.st_dev, info.st_ino


def plan_output(path: Path) -> tuple[Path, list[Path]]:
    """Locate the output without following its final name or creating directories."""
    path = path.absolute()
    if path.name in {"", ".."}:
        raise ValueError(f"Invalid neighborhood output: {path}")
    if path.parent.is_dir():
        return path.parent.resolve(strict=True) / path.name, []

    # For 'new/../file', stat of the full path misses an existing file until
    # mkdir creates 'new'. Reserve that directory too when checking a batch.
    missing: list[Path] = []
    directory = Path(path.anchor)
    for part in path.parent.parts[1:]:
        if part == "..":
            directory = directory.parent
            continue
        directory /= part
        if directory.is_dir():
            if directory.is_symlink():
                directory = directory.resolve(strict=True)
        elif directory.is_symlink() or directory.exists():
            raise ValueError(f"Invalid neighborhood output directory: {directory}")
        else:
            missing.append(directory)
    return directory / path.name, missing


@contextmanager
def staged_text(path: Path, inputs: Iterable[Path]) -> Iterator[TextIO]:
    sources = {file_identity(source) for source in inputs}
    destination, missing = plan_output(path)
    original = file_identity(destination, output=True)
    if original in sources:
        raise ValueError(f"Output would overwrite an input: {path}")
    if missing:
        path.parent.mkdir(parents=True, exist_ok=True)
        destination = path.parent.resolve(strict=True) / path.name
    # A resolved parent keeps mkstemp's lexical handling of '..' from moving
    # the temporary file outside the actual destination directory.
    descriptor, name = tempfile.mkstemp(
        dir=destination.parent, prefix=".locuskit-", suffix=".gz" if path.suffix == ".gz" else ""
    )
    staged = Path(name)
    try:
        os.close(descriptor)
        with open_output(staged) as stream:
            yield stream
        if file_identity(destination, output=True) != original:
            raise ValueError(f"Neighborhood output changed while writing: {path}")
        os.replace(staged, destination)
    finally:
        staged.unlink(missing_ok=True)


def write_table(
    path: Path, header: tuple[str, ...], rows: Iterable[Iterable[object]], inputs: Iterable[Path]
) -> None:
    path = path.absolute()
    with staged_text(path, inputs) as stream:
        writer = csv.writer(
            stream, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE, quotechar=None
        )
        writer.writerow(header)
        for row in rows:
            fields = ["" if value is None else str(value) for value in row]
            if len(fields) != len(header) or any(_CONTROL.search(value) for value in fields):
                raise ValueError(f"{path}: output row has invalid width or control characters")
            writer.writerow(fields)


def identifier(value: str, field: str) -> str:
    if not value or _BAD_IDENTIFIER.search(value):
        raise ValueError(f"{field} must be a nonempty identifier without whitespace: {value!r}")
    return value


def integer(value: str, field: str, *, minimum: int | None = None) -> int:
    if not _INTEGER.fullmatch(value):
        raise ValueError(f"{field} must be an integer: {value!r}")
    number = int(value)
    if minimum is not None and number < minimum:
        raise ValueError(f"{field} must be at least {minimum}: {value!r}")
    return number


def evalue(value: str, field: str) -> float:
    try:
        result = float(value)
    except ValueError:
        raise ValueError(f"{field} must be a finite nonnegative E-value: {value!r}") from None
    if not math.isfinite(result) or result < 0:
        raise ValueError(f"{field} must be a finite nonnegative E-value: {value!r}")
    return result
