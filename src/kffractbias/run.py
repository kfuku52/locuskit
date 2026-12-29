"""Own one locked run, immutable input copies, and recoverable output commits."""

from __future__ import annotations

import errno
import fcntl
import json
import os
import shutil
import stat
import sys
import tempfile
import time
from collections.abc import Callable, Iterable, Iterator, Mapping
from contextlib import contextmanager
from dataclasses import dataclass, field
from functools import cache
from pathlib import Path
from typing import Any

from .io import resolve_input_file, sha256_file, tsv_suffix


def validate_prefix(prefix: str) -> None:
    if (
        not prefix
        or Path(prefix).name != prefix
        or prefix in {".", ".."}
        or any(ord(character) < 32 or ord(character) == 127 for character in prefix)
    ):
        raise ValueError("prefix must be a non-empty filename component")


def output_paths(output_dir: Path, prefix: str, *, gzip: bool = False) -> dict[str, Path]:
    validate_prefix(prefix)
    directory = output_dir.resolve()
    suffix = tsv_suffix(gzip)
    return {
        "genes": directory / f"{prefix}.genes{suffix}",
        "windows": directory / f"{prefix}.windows{suffix}",
        "summary": directory / f"{prefix}.summary.json",
        "plot_pdf": directory / f"{prefix}.plot.pdf",
        "plot_png": directory / f"{prefix}.plot.png",
        "lock": directory / f".{prefix}.lock",
    }


def validate_separation(inputs: Mapping[str, Path], outputs: Mapping[str, Path]) -> None:
    # Cache by supplied path only for this preflight. Look up destinations lazily
    # so a later error cannot mask an earlier collision.
    resolve_source = cache(resolve_input_file)

    @cache
    def resolved_output(path: Path) -> Path:
        return path.resolve()

    @cache
    def output_stat(path: Path) -> os.stat_result | None:
        try:
            return path.stat()
        except FileNotFoundError:
            return None

    for input_label, input_path in inputs.items():
        source = resolve_source(input_path)
        source_stat = None
        for output_label, output_path in outputs.items():
            if source != resolved_output(output_path):
                # Match samefile() on the supplied paths, including hard links.
                try:
                    destination = output_stat(output_path)
                    if destination is None:
                        continue
                    if source_stat is None:
                        source_stat = input_path.stat()
                except OSError:
                    continue
                if not os.path.samestat(source_stat, destination):
                    continue
            raise ValueError(
                f"Input {input_label!r} and output {output_label!r} refer to the same path: {input_path}"
            )


def _inside_directory(path: Path, directory: Path) -> bool:
    path, directory = path.resolve(), directory.resolve()
    if path.is_relative_to(directory):
        return True
    # resolve() does not normalize spelling on case-insensitive filesystems.
    for parent in path.parents:
        try:
            if parent.samefile(directory):
                return True
        except OSError:
            pass
    return False


def _check_work_sources(work: Path, sources: Iterable[Path]) -> None:
    if any(_inside_directory(path, work) for path in sources):
        raise ValueError(
            "Input files must not be located inside the replaceable synteny work directory"
        )


@contextmanager
def _held_output_lock(lock_path: Path) -> Iterator[Callable[[], tuple[int, int]]]:
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    # Do not follow links, open special files in blocking mode, or truncate an
    # existing inode. The file remains in place after unlock to avoid split locks.
    descriptor = os.open(lock_path, os.O_CREAT | os.O_RDWR | os.O_NOFOLLOW | os.O_NONBLOCK, 0o600)
    try:
        info = os.fstat(descriptor)
        if not stat.S_ISREG(info.st_mode) or info.st_nlink != 1:
            raise ValueError(f"Lock must be a regular file without hard links: {lock_path}")
        try:
            fcntl.flock(descriptor, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError(
                f"Another analysis is writing the same output prefix: {lock_path}"
            ) from exc

        def verify_lock() -> tuple[int, int]:
            # Compare with the held inode. Never open or lock a replacement.
            try:
                current = lock_path.lstat()
            except FileNotFoundError as exc:
                raise RuntimeError(f"Lock file disappeared: {lock_path}") from exc
            if not os.path.samestat(info, current) or current.st_nlink != 1:
                raise RuntimeError(f"Lock file was replaced or linked: {lock_path}")
            return info.st_dev, info.st_ino

        verify_lock()
        yield verify_lock
    finally:
        os.close(descriptor)


@contextmanager
def exclusive_output_lock(lock_path: Path) -> Iterator[None]:
    with _held_output_lock(lock_path):
        yield


def _destination_state(path: Path, *, directory: bool = False) -> tuple[int, ...] | None:
    """Check the leaf without following links. Ignore access times from readers."""
    try:
        info = path.lstat()
    except FileNotFoundError:
        return None
    if directory:
        if not stat.S_ISDIR(info.st_mode):
            raise ValueError(f"Refusing to replace unsafe synteny work directory: {path}")
    elif not stat.S_ISREG(info.st_mode):
        raise ValueError(f"Output must be a regular file, not a directory or symlink: {path}")
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns


class RecoveryRequired(RuntimeError):
    """A rollback failed; never automatically delete the recovery directory."""


def _fits_name(directory: Path, name: str) -> bool:
    limit = os.pathconf(directory, "PC_NAME_MAX")
    return limit == -1 or len(os.fsencode(name)) <= limit


def _private_path(directory: Path, tag: str, name: str) -> Path:
    """Keep the leaf intact for suffix-sensitive readers and manual recovery."""
    tagged = f"{tag}-{name}"
    if _fits_name(directory, tagged):
        return directory / tagged
    # Move the unique counter to its own component when the combined name won't fit.
    slot = directory / tag
    slot.mkdir()
    return slot / name


def _make_staging_dir(output_dir: Path, prefix: str) -> Path:
    # Avoid repeating a large multibyte prefix in every staged result path.
    stem = f".{prefix}.staging-"
    if _fits_name(output_dir, stem):
        try:
            return Path(tempfile.mkdtemp(prefix=stem, dir=output_dir))
        except OSError as exc:
            # mkdtemp adds its own random suffix of unspecified length.
            if exc.errno != errno.ENAMETOOLONG:
                raise
    return Path(tempfile.mkdtemp(prefix=".staging-", dir=output_dir))


def commit_outputs(staged: dict[Path, Path | None], staging_dir: Path) -> None:
    backups: dict[Path, Path] = {}
    installed: dict[Path, Path] = {}
    for final_path, staged_path in staged.items():
        _destination_state(final_path, directory=staged_path is not None and staged_path.is_dir())
    try:
        for index, (final_path, staged_path) in enumerate(staged.items()):
            if final_path.exists():
                backup = _private_path(staging_dir, f"backup-{index}", final_path.name)
                os.replace(final_path, backup)
                backups[final_path] = backup
            if staged_path is not None:
                os.replace(staged_path, final_path)
                installed[final_path] = staged_path
    except BaseException as exc:
        errors: list[str] = []
        for final_path, staged_path in reversed(installed.items()):
            try:
                os.replace(final_path, staged_path)
            except OSError as rollback_error:
                errors.append(str(rollback_error))
        for final_path, backup in backups.items():
            try:
                os.replace(backup, final_path)
            except OSError as rollback_error:
                errors.append(str(rollback_error))
        if errors:
            raise RecoveryRequired(
                f"Output rollback failed; recovery files are in {staging_dir}: {'; '.join(errors)}"
            ) from exc
        raise


@dataclass
class RunContext:
    output_dir: Path
    prefix: str
    staging_dir: Path
    synteny: bool = False
    inputs: dict[str, dict[str, str]] = field(default_factory=dict)
    timings: dict[str, float] = field(default_factory=dict)
    _reads: dict[str, Path] = field(default_factory=dict)
    _snapshots: dict[Path, Path] = field(default_factory=dict)
    _checks: dict[Path, str] = field(default_factory=dict)
    _verify_lock: Callable[[], tuple[int, int]] = field(init=False, repr=False, compare=False)
    _destinations: dict[Path, tuple[int, ...] | None] = field(init=False, repr=False, compare=False)
    _active: bool = field(default=False, init=False)
    _committed: bool = field(default=False, init=False)

    @property
    def work_dir(self) -> Path:
        return self.staging_dir / f"{self.prefix}.synteny"

    @property
    def final_work_dir(self) -> Path:
        return self.output_dir / self.work_dir.name

    def published_path(self, path: Path) -> Path:
        if self.synteny and path.is_relative_to(self.work_dir):
            return self.final_work_dir / path.relative_to(self.work_dir)
        return path

    def published_metadata(self, value: Any) -> Any:
        if isinstance(value, dict):
            return {key: self.published_metadata(item) for key, item in value.items()}
        if isinstance(value, (list, tuple)):
            return [self.published_metadata(item) for item in value]
        if isinstance(value, str) and self.synteny:
            return value.replace(str(self.work_dir), str(self.final_work_dir))
        return value

    def _source_error(self, error: BaseException) -> BaseException:
        # Parsers report a full path, often followed by a line number. Only
        # translate known copies, never generated work or rollback locations.
        if type(error) is not ValueError:
            return error
        message = str(error)
        for source, frozen in self._snapshots.items():
            if source == frozen:
                continue
            before, match, after = message.partition(str(frozen))
            if match and before.endswith(" ") and (not after or after.startswith((":", " ("))):
                return ValueError(f"{before}{source}{after}")
        return error

    def capture_inputs(self, inputs: Mapping[str, Path]) -> dict[str, Path]:
        """Freeze outside sources; watch already-private generated inputs."""
        self.require_active(self.output_dir, self.prefix)
        for label, source in inputs.items():
            source = resolve_input_file(source)
            if label in self.inputs:
                if self.inputs[label]["path"] != str(self.published_path(source)):
                    raise ValueError(f"Input label was reused for a different path: {label}")
                continue
            if source in self._snapshots:
                frozen = self._snapshots[source]
                expected = self._checks[source]
            else:
                expected = sha256_file(source)
                frozen = source
                if not source.is_relative_to(self.staging_dir):
                    directory = self.staging_dir / "inputs"
                    directory.mkdir(exist_ok=True)
                    frozen = _private_path(directory, str(len(self.inputs)), source.name)
                    try:
                        shutil.copyfile(source, frozen)
                    except OSError as exc:
                        if exc.filename != str(frozen):
                            raise
                        reason = f"Could not snapshot input {source}: {exc.strerror}"
                        raise OSError(exc.errno, reason, exc.filename) from exc
                    if sha256_file(frozen) != expected or sha256_file(source) != expected:
                        raise RuntimeError(f"Input files changed while taking a snapshot: {label}")
                self._snapshots[source] = frozen
                self._checks[source] = self._checks[frozen] = expected
            self.inputs[label] = {"path": str(self.published_path(source)), "sha256": expected}
            self._reads[label] = frozen
        return {label: self._reads[label] for label in inputs}

    def verify_inputs(self) -> None:
        for path, expected in self._checks.items():
            try:
                unchanged = sha256_file(path) == expected
            except OSError:
                unchanged = False
            if not unchanged:
                raise RuntimeError(f"Input files changed during analysis: {path}")

    @contextmanager
    def stage(self, name: str) -> Iterator[None]:
        start = time.perf_counter()
        try:
            yield
        finally:
            self.timings[name] = self.timings.get(name, 0.0) + time.perf_counter() - start

    def require_active(
        self, output_dir: Path, prefix: str, *, result_paths: Mapping[str, Path] | None = None
    ) -> None:
        if (
            not self._active
            or self._committed
            or self.output_dir != output_dir.resolve()
            or self.prefix != prefix
        ):
            raise RuntimeError("Analysis must use its active, matching run context")
        if result_paths is not None and any(
            path not in self._destinations for key, path in result_paths.items() if key != "lock"
        ):
            raise RuntimeError("Analysis output paths do not match the active run's preflight")

    def commit(self, staged: dict[Path, Path | None]) -> None:
        self.require_active(self.output_dir, self.prefix)
        self.verify_inputs()
        if self.synteny:
            staged = {self.final_work_dir: self.work_dir, **staged}
            _check_work_sources(self.final_work_dir, self._snapshots)
        with self.stage("commit"):
            # Check the whole set, including deletions, before moving any old result.
            protected = {(info.st_dev, info.st_ino) for info in map(Path.stat, self._checks)}
            protected.add(self._verify_lock())
            for path in staged:
                current = _destination_state(
                    path, directory=self.synteny and path == self.final_work_dir
                )
                if current is not None and current[:2] in protected:
                    raise ValueError(f"Output refers to the same file as an input or lock: {path}")
                if path in self._destinations and current != self._destinations[path]:
                    raise RuntimeError(f"Output changed during analysis: {path}")
            commit_outputs(staged, self.staging_dir)
        self._committed = True


@contextmanager
def analysis_run(
    output_dir: Path,
    prefix: str,
    sources: Mapping[str, Path],
    *,
    synteny: bool = False,
    force: bool = False,
    keep_failed_work: bool = False,
    result_paths: Mapping[str, Path] | None = None,
    gzip: bool = False,
) -> Iterator[RunContext]:
    outputs = output_paths(output_dir, prefix, gzip=gzip)
    output_dir = outputs["genes"].parent
    if result_paths is not None:
        outputs = {**result_paths, "lock": outputs["lock"]}
    validate_separation(sources, outputs)
    with _held_output_lock(outputs["lock"]) as verify_lock:
        destinations = {
            path: _destination_state(path) for label, path in outputs.items() if label != "lock"
        }
        work = output_dir / f"{prefix}.synteny"
        if synteny:
            destinations[work] = _destination_state(work, directory=True)
            _check_work_sources(work, sources.values())
            if destinations[work] is not None and not force:
                raise ValueError(
                    f"Synteny work directory already exists: {work}; use --force to replace it"
                )
        staging = _make_staging_dir(output_dir, prefix)
        run = RunContext(output_dir, prefix, staging, synteny)
        run._verify_lock = verify_lock
        run._destinations = destinations
        run._active = True
        retain = False
        try:
            with run.stage("snapshot"):
                run.capture_inputs(sources)
            yield run
        except BaseException as exc:
            diagnostic = run._source_error(exc)
            retain = keep_failed_work or isinstance(exc, RecoveryRequired)
            if retain:
                # Keep this run's directory under its unique name, including any
                # rollback backups. Never rename or remove another run's work.
                try:
                    (staging / "failure.json").write_text(
                        json.dumps(
                            {
                                "error": str(diagnostic),
                                "inputs": run.inputs,
                                "timings_seconds": run.timings,
                            },
                            indent=2,
                            sort_keys=True,
                        )
                        + "\n",
                        encoding="utf-8",
                    )
                except OSError as log_error:
                    print(f"kffractbias: could not write failure log: {log_error}", file=sys.stderr)
                print(f"kffractbias: failed work retained at {staging}", file=sys.stderr)
            if diagnostic is not exc:
                raise diagnostic from exc
            raise
        finally:
            run._active = False
            if not retain:
                try:
                    shutil.rmtree(staging)
                except OSError as cleanup_error:
                    # A cleanup failure must not turn a successful commit into
                    # an apparent failed analysis, or mask its original error.
                    print(
                        f"kffractbias: could not remove staging directory {staging}: {cleanup_error}",
                        file=sys.stderr,
                    )
