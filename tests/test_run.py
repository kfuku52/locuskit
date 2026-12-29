import errno
import gzip
import hashlib
import json
import multiprocessing
import os
from dataclasses import replace
from pathlib import Path

import pytest

from kffractbias.analysis import AnalysisConfig, calculate_fractionation_bias, preflight_analysis
from kffractbias.cli import main
from kffractbias.io import read_bed
from kffractbias.run import (
    RecoveryRequired,
    analysis_run,
    commit_outputs,
    exclusive_output_lock,
    validate_separation,
)


def stem_at_limit(directory, suffix, start=""):
    limit = os.pathconf(directory, "PC_NAME_MAX")
    return start + "x" * (limit - len(os.fsencode(start + suffix)))


def calculation(tmp_path, prefix, bed_name="genes.bed.gz"):
    target = tmp_path / "target" / bed_name
    query = tmp_path / "query" / bed_name
    for bed, row in ((target, b"chr1\t0\t3\tt1\n"), (query, b"chrA\t0\t3\tq1\n")):
        bed.parent.mkdir()
        bed.write_bytes(gzip.compress(row))
    anchors = tmp_path / "pairs.anchors"
    anchors.write_text("t1\tq1\t10\n")
    return AnalysisConfig(
        anchors, "jcvi", target, query, tmp_path / "out", prefix, window_size=1, make_plot=False
    )


@pytest.mark.parametrize("key", ["target_bed", "query_bed", "synteny_path", "additional_inputs"])
@pytest.mark.parametrize("component", ["missing", "file"])
def test_invalid_input_traversal_fails_before_publication(tmp_path, key, component):
    config = calculation(tmp_path, "demo")
    source = getattr(config, key) if key != "additional_inputs" else config.target_bed
    if component == "file":
        (source.parent / component).touch()
    invalid = source.parent / component / ".." / source.name
    bad = replace(config, **{key: {"extra": invalid} if key == "additional_inputs" else invalid})
    with pytest.raises(ValueError) as error:
        preflight_analysis(bad, read_bed(config.target_bed), read_bed(config.query_bed))
    assert str(invalid) in str(error.value)

    config.output_dir.mkdir()
    old = config.output_dir / "demo.genes.tsv"
    old.write_text("previous")
    with pytest.raises(ValueError) as error:
        calculate_fractionation_bias(bad)
    assert str(invalid) in str(error.value)
    assert old.read_text() == "previous"
    assert list(config.output_dir.iterdir()) == [old]


def test_input_parent_follows_directory_symlink_before_dotdot(tmp_path):
    config = calculation(tmp_path, "demo")
    nested = config.target_bed.parent / "nested"
    nested.mkdir()
    link = tmp_path / "link"
    link.symlink_to(nested)
    source = link / ".." / config.target_bed.name
    result = calculate_fractionation_bias(
        replace(config, target_bed=source, output_dir=tmp_path / "future/../out")
    )
    summary = json.loads(result.summary_path.read_text())
    assert summary["inputs"]["target_bed"]["path"] == str(config.target_bed.resolve())
    assert result.genes_path.read_text().splitlines()[1:] == ["chr1\tt1\t1\tchrA\t1\tq1"]


def test_separation_checks_resolved_output_before_its_parent_exists(tmp_path):
    source = tmp_path / "reference.bed"
    source.touch()
    output = tmp_path / "future" / ".." / source.name
    with pytest.raises(ValueError, match="Input 'reference' and output 'loci'"):
        validate_separation({"reference": source}, {"loci": output})


def test_separation_rechecks_links_and_reports_first_collision(tmp_path):
    manifest = tmp_path / "manifest.tsv"
    source = tmp_path / "reference.bed"
    manifest.touch()
    source.touch()
    inputs = {"manifest": manifest, "first": source, "second": source}
    outputs = {"loci": tmp_path / "loci.tsv", "windows": tmp_path / "windows.tsv"}
    validate_separation(inputs, outputs)

    outputs["loci"].hardlink_to(source)
    outputs["windows"].symlink_to(source)
    with pytest.raises(ValueError, match="Input 'first' and output 'loci'"):
        validate_separation(inputs, outputs)


def test_snapshot_rejects_invalid_traversal_even_for_a_known_label(tmp_path):
    source = tmp_path / "input"
    source.write_text("original")
    with analysis_run(tmp_path / "out", "demo", {"a": source}) as run:
        invalid = tmp_path / "missing/../input"
        with pytest.raises(ValueError) as error:
            run.capture_inputs({"a": invalid})
        assert str(invalid) in str(error.value)


def test_long_gzip_snapshots_keep_distinct_sources_and_hashes(tmp_path):
    name = stem_at_limit(tmp_path, ".bed.gz") + ".bed.gz"
    config = calculation(tmp_path, "demo", name)
    result = calculate_fractionation_bias(config)
    assert result.genes_path.read_text().splitlines()[1:] == ["chr1\tt1\t1\tchrA\t1\tq1"]
    summary = json.loads(result.summary_path.read_text())
    for label, source in (("target_bed", config.target_bed), ("query_bed", config.query_bed)):
        assert summary["inputs"][label] == {
            "path": str(source.resolve()),
            "sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        }


def test_gzip_requires_matching_preflight_for_supplied_run(tmp_path):
    config = replace(calculation(tmp_path, "demo"), gzip=True)
    with analysis_run(config.output_dir, config.prefix, {}) as run:
        untracked = config.output_dir / "demo.genes.tsv.gz"
        untracked.write_bytes(b"other writer")
        with pytest.raises(RuntimeError, match="output paths"):
            calculate_fractionation_bias(config, run=run)
    assert untracked.read_bytes() == b"other writer"


def test_gzip_rerun_rolls_back_tables_if_summary_install_fails(tmp_path, monkeypatch):
    config = replace(calculation(tmp_path, "demo"), gzip=True)
    first = calculate_fractionation_bias(config)
    assert first.gene_rows[0]["retained"] == 1
    assert first.window_rows[0]["retention_percent"] == "100"
    output = config.output_dir
    previous = {p: p.read_bytes() for p in output.glob("demo.*")}
    rename = os.replace

    def fail_summary(source, destination):
        if destination == first.summary_path and source.name == first.summary_path.name:
            assert gzip.decompress(first.windows_path.read_bytes()).count(b"\n") == 1
            raise OSError("summary install failed")
        rename(source, destination)

    monkeypatch.setattr(os, "replace", fail_summary)
    with pytest.raises(OSError, match="summary install failed"):
        calculate_fractionation_bias(replace(config, window_size=2, collect_rows=False))
    assert {p: p.read_bytes() for p in output.glob("demo.*")} == previous
    assert not list(output.glob(".demo.staging-*"))


def test_long_font_and_short_input_snapshots(tmp_path):
    font = tmp_path / (stem_at_limit(tmp_path, ".ttf", "λ") + ".ttf")
    font.write_bytes(b"font fixture")
    short = tmp_path / "input.bed"
    short.write_bytes(b"short")
    sources = {"bed": short, "font:0": font}
    with analysis_run(tmp_path / "out", "demo", sources) as run:
        copies = run.capture_inputs(sources)
        assert copies["bed"] == run.staging_dir / "inputs" / "0-input.bed"
        assert copies["font:0"].suffix == ".ttf"
        assert copies["font:0"].read_bytes() == font.read_bytes()
        assert not copies["font:0"].samefile(font)


@pytest.mark.parametrize("reserve", [".report_windows.tsv", ".summary.json"])
def test_rerun_with_long_prefix_preserves_public_names_and_lock(tmp_path, reserve):
    # The larger reserve leaves room for ordinary staging, but not a summary backup.
    prefix = stem_at_limit(tmp_path, reserve, "λ")
    config = calculation(tmp_path, prefix)
    output = config.output_dir.resolve()
    lock = output / f".{prefix}.lock"
    first = calculate_fractionation_bias(config)
    locked_inode = lock.stat()
    genes = first.genes_path.read_bytes()
    first.genes_path.write_bytes(b"old table")
    (output / f"{prefix}.plot.pdf").write_bytes(b"old plot")
    with exclusive_output_lock(lock), pytest.raises(RuntimeError, match="Another analysis"):
        with analysis_run(output, prefix, {}, synteny=True, force=True):
            pytest.fail("force bypassed the lock")
    result = calculate_fractionation_bias(config)
    assert result.genes_path.read_bytes() == genes
    assert result.summary_path == output / f"{prefix}.summary.json"
    summary = json.loads(result.summary_path.read_text())
    for label in ("genes", "windows"):
        path = output / f"{prefix}.{label}.tsv"
        assert summary["outputs"][label] == str(path)
        assert summary["output_sha256"][label] == hashlib.sha256(path.read_bytes()).hexdigest()
    assert os.path.samestat(locked_inode, lock.stat())
    assert set(output.iterdir()) == {
        lock,
        result.genes_path,
        result.windows_path,
        result.summary_path,
    }


def compare_inputs(tmp_path):
    paths = {}
    for label, gene, chrom in (("target", "t1", "chr1"), ("query", "q1", "chrA")):
        cds = tmp_path / f"{label}.fa"
        cds.write_text(f">{gene}\nATG\n")
        gff = tmp_path / f"{label}.gff"
        gff.write_text(f"{chrom}\ttest\tmRNA\t1\t3\t.\t+\t.\tID={gene}\n")
        paths[f"{label}_cds"], paths[f"{label}_gff"] = cds, gff
    return paths


def compare_args(paths, output):
    args = [
        "compare",
        "--quota",
        "1:1",
        "--no-plot",
        "--output-dir",
        str(output),
        "--prefix",
        "demo",
    ]
    for label, path in paths.items():
        args.extend(("--" + label.replace("_", "-"), str(path)))
    return args


def hold_run(output, ready, release):
    with analysis_run(Path(output), "demo", {}, synteny=True, force=True) as run:
        run.work_dir.mkdir()
        marker = run.work_dir / "running.txt"
        marker.write_text("owned by first process")
        ready.put(str(marker))
        if not release.wait(15):
            raise RuntimeError("test parent did not release worker")


def test_shared_input_labels_use_the_same_snapshot_and_reject_changes(tmp_path):
    source = tmp_path / "reference.bed"
    source.write_text("original")
    with analysis_run(tmp_path / "out", "demo", {"a": source}) as run:
        source.write_text("changed")
        paths = run.capture_inputs({"a": source, "b": source})
        assert paths["a"] == paths["b"]
        assert paths["b"].read_text() == "original"
        assert run.inputs["a"] == run.inputs["b"]
        with pytest.raises(RuntimeError, match="changed"):
            run.commit({})


def commit_with_fifo(source, result, change):
    with pytest.raises(RuntimeError, match="Input files changed during analysis") as error:
        with analysis_run(result.parent, "demo", {}) as run:
            snapshot = run.capture_inputs({"extra": source})["extra"]
            staged = run.staging_dir / result.name
            staged.write_text("pending")
            path = source if change == "source" else snapshot
            path.unlink()
            os.mkfifo(path)
            run.commit({result: staged})
    assert str(path) in str(error.value)


@pytest.mark.parametrize("change", ["source", "snapshot"])
def test_commit_rejects_fifo_without_writer_and_allows_retry(tmp_path, change):
    # A nonblocking FIFO read could otherwise match the digest of an empty file.
    source = tmp_path / "input"
    source.touch()
    result = tmp_path / "demo.genes.tsv"
    result.write_text("previous")
    worker = multiprocessing.get_context("spawn").Process(
        target=commit_with_fifo, args=(source, result, change)
    )
    worker.start()
    try:
        worker.join(10)
        assert not worker.is_alive(), "verification blocked on a FIFO without a writer"
        assert worker.exitcode == 0
    finally:
        if worker.is_alive():
            worker.kill()
            worker.join(5)

    assert result.read_text() == "previous"
    assert not list(tmp_path.glob(".demo.staging-*"))
    if change == "source":
        assert source.is_fifo()
        source.unlink()
        source.touch()
    lock = tmp_path / ".demo.lock"
    original_lock = lock.stat()
    with analysis_run(tmp_path, "demo", {"extra": source}) as retry:
        staged = retry.staging_dir / result.name
        staged.write_text("new")
        retry.commit({result: staged})
    assert result.read_text() == "new"
    assert os.path.samestat(original_lock, lock.stat())


@pytest.mark.parametrize("command", ["compare", "selfcompare", "calculate"])
def test_all_commands_hold_the_same_lock_before_touching_work(tmp_path, command, capsys):
    paths = compare_inputs(tmp_path)
    output = tmp_path / "output"
    old = output / "demo.synteny" / "old.txt"
    old.parent.mkdir(parents=True)
    old.write_text("old work")
    context = multiprocessing.get_context("spawn")
    ready, release = context.Queue(), context.Event()
    process = context.Process(target=hold_run, args=(str(output), ready, release))
    process.start()
    try:
        marker = Path(ready.get(timeout=15))
        if command == "compare":
            args = compare_args(paths, output)
        elif command == "selfcompare":
            args = [
                command,
                "--cds",
                str(paths["target_cds"]),
                "--gff",
                str(paths["target_gff"]),
                "--depth",
                "1",
                "--output-dir",
                str(output),
                "--prefix",
                "demo",
                "--no-plot",
            ]
        else:
            bed = tmp_path / "target.bed"
            bed.write_text("chr1\t0\t3\tt1\n")
            query = tmp_path / "query.bed"
            query.write_text("chrA\t0\t3\tq1\n")
            pairs = tmp_path / "pairs.anchors"
            pairs.write_text("t1\tq1\t10\n")
            args = [
                command,
                "--synteny",
                str(pairs),
                "--target-bed",
                str(bed),
                "--query-bed",
                str(query),
                "--output-dir",
                str(output),
                "--prefix",
                "demo",
                "--no-plot",
            ]
        if command != "calculate":
            args.append("--force")
        assert main(args) == 2
        assert "Another analysis" in capsys.readouterr().err
        assert marker.read_text() == "owned by first process"
        assert old.read_text() == "old work"
    finally:
        release.set()
        process.join(15)
        if process.is_alive():
            process.terminate()
            process.join(5)
    assert process.exitcode == 0


@pytest.mark.parametrize("link_type", ["symlink", "hardlink"])
def test_lock_links_do_not_modify_unrelated_files(tmp_path, link_type):
    sentinel = tmp_path / "sentinel"
    sentinel.write_text("do not overwrite")
    output = tmp_path / "output"
    output.mkdir()
    lock = output / ".demo.lock"
    if link_type == "symlink":
        lock.symlink_to(sentinel)
    else:
        os.link(sentinel, lock)
    with pytest.raises((OSError, ValueError)):
        with analysis_run(output, "demo", {}):
            pytest.fail("unsafe lock acquired")
    assert sentinel.read_text() == "do not overwrite"


def test_replaced_lock_stops_stale_writer_after_newer_run(tmp_path):
    lock = tmp_path / ".demo.lock"
    result = tmp_path / "demo.genes.tsv"
    with analysis_run(tmp_path, "demo", {}) as stale:
        pending = stale.staging_dir / result.name
        pending.write_text("stale")
        # Simulate external replacement only in this isolated fixture.
        lock.rename(tmp_path / "displaced.lock")
        with analysis_run(tmp_path, "demo", {}) as newer:
            current = newer.staging_dir / result.name
            current.write_text("newer")
            newer.commit({result: current})
        replacement = lock.stat()
        with pytest.raises(RuntimeError, match="^Lock file"):
            stale.commit({result: pending})
        assert pending.read_text() == "stale"
    assert result.read_text() == "newer"
    assert os.path.samestat(lock.stat(), replacement)
    assert not list(tmp_path.glob(".demo.staging-*"))
    with analysis_run(tmp_path, "demo", {}) as clean:
        current = clean.staging_dir / result.name
        current.write_text("clean")
        clean.commit({result: current})
    assert result.read_text() == "clean"


def test_custom_result_cannot_delete_held_lock(tmp_path):
    lock = tmp_path / ".demo.lock"
    with analysis_run(tmp_path, "demo", {}, result_paths={"plot": lock}) as run:
        with pytest.raises(ValueError, match="input or lock"):
            run.commit({lock: None})
        with pytest.raises(RuntimeError, match="Another analysis"):
            with exclusive_output_lock(lock):
                pytest.fail("the original lock must still be held")
    with exclusive_output_lock(lock) as acquired:
        assert acquired is None


@pytest.mark.parametrize("force", [False, True])
def test_late_work_directory_is_preserved_even_with_force(tmp_path, force):
    work = tmp_path / "demo.synteny"
    summary = tmp_path / "demo.summary.json"
    summary.write_text("previous")
    if force:
        work.mkdir()
    with analysis_run(tmp_path, "demo", {}, synteny=True, force=force) as run:
        run.work_dir.mkdir()
        pending = run.staging_dir / summary.name
        pending.write_text("pending")
        if force:
            work.rename(tmp_path / "displaced")
        work.mkdir()
        (work / "marker").write_text("newer work")
        with pytest.raises(RuntimeError, match=r"Output changed.*demo\.synteny"):
            run.commit({summary: pending})
    assert (work / "marker").read_text() == "newer work"
    assert summary.read_text() == "previous"
    with analysis_run(tmp_path, "demo", {}, synteny=True, force=True) as clean:
        clean.work_dir.mkdir()
        (clean.work_dir / "marker").write_text("clean")
        clean.commit({})
    assert (work / "marker").read_text() == "clean"


def test_commit_outputs_refuses_fifo_before_any_replacement(tmp_path):
    staging = tmp_path / "staging"
    staging.mkdir()
    result = tmp_path / "result"
    result.write_text("old")
    pending = staging / "result"
    pending.write_text("new")
    plot = tmp_path / "plot"
    os.mkfifo(plot)
    with pytest.raises(ValueError, match="regular file"):
        commit_outputs({result: pending, plot: None}, staging)
    assert plot.is_fifo()
    assert result.read_text() == "old"
    assert pending.read_text() == "new"


def test_input_snapshot_rejects_changes_during_copy(tmp_path, monkeypatch):
    from kffractbias import run as run_module

    source = tmp_path / "source"
    source.write_text("before")
    copy = run_module.shutil.copyfile

    def mutate(source_path, destination):
        copy(source_path, destination)
        source.write_text("after")

    monkeypatch.setattr(run_module.shutil, "copyfile", mutate)
    with pytest.raises(RuntimeError, match="while taking a snapshot"):
        with analysis_run(tmp_path / "out", "demo", {"source": source}):
            pytest.fail("changing source accepted")
    assert not list((tmp_path / "out").glob(".demo.staging-*"))


def test_snapshot_destination_error_includes_original_path(tmp_path, monkeypatch):
    source = tmp_path / "input.bed"
    source.write_text("chr1\t0\t3\tt1\n")

    def fail_copy(src, dest):
        raise OSError(errno.ENAMETOOLONG, "File name too long", str(dest))

    monkeypatch.setattr("kffractbias.run.shutil.copyfile", fail_copy)
    with pytest.raises(OSError, match="File name too long") as caught:
        with analysis_run(tmp_path / "out", "demo", {"target": source}):
            pytest.fail("snapshot failed")
    assert caught.value.errno == errno.ENAMETOOLONG
    assert str(source.resolve()) in str(caught.value)


@pytest.mark.parametrize("long_name", [False, True])
@pytest.mark.parametrize(
    ("data", "reason"),
    [(b"# header\ninvalid\n", "Expected 9 GFF columns"), (b"\xff", "UTF-8")],
)
def test_failed_comparison_names_original_input_in_cli_and_log(
    tmp_path, capsys, data, reason, long_name
):
    paths = compare_inputs(tmp_path)
    name = stem_at_limit(tmp_path, ".gff") + ".gff" if long_name else paths["target_gff"].name
    source = tmp_path / "other" / name
    source.parent.mkdir()
    source.write_bytes(data)
    paths["query_gff"] = source
    output = tmp_path / "out"
    assert main(compare_args(paths, output) + ["--keep-failed-work"]) == 2
    stderr = capsys.readouterr().err
    (staging,) = output.glob(".demo.staging-*")
    assert f"failed work retained at {staging}" in stderr
    failure = json.loads((staging / "failure.json").read_text())
    message = failure["error"]
    assert f"kffractbias: error: {message}" in stderr
    assert reason in message and str(source.resolve()) in message
    assert str(staging) not in message
    if reason != "UTF-8":
        assert f"{source.resolve()}:2" in message


def test_compare_uses_frozen_source_and_rejects_late_mutation(tmp_path, monkeypatch, capsys):
    paths = compare_inputs(tmp_path)
    output = tmp_path / "output"
    old = output / "demo.synteny" / "old.txt"
    old.parent.mkdir(parents=True)
    old.write_text("previous work")
    summary = output / "demo.summary.json"
    summary.write_text("previous summary")
    copied = []

    def fake_command(command, *, cwd, description):
        copied.append((cwd / "target.cds").read_text())
        paths["target_cds"].write_text(">t1\nCCC\n")
        (cwd / "target.query.lifted.1x1.anchors").write_text("t1\tq1\t10\n")

    monkeypatch.setattr("kffractbias.jcvi._run_checked", fake_command)
    monkeypatch.setattr("kffractbias.jcvi.preflight_tools", lambda _aligner: None)
    assert main(compare_args(paths, output) + ["--force", "--keep-failed-work"]) == 2
    assert copied == [">t1\nATG\n"]
    assert old.read_text() == "previous work"
    assert summary.read_text() == "previous summary"
    assert "Input files changed during analysis" in capsys.readouterr().err
    retained = list(output.glob(".demo.staging-*"))
    assert len(retained) == 1
    assert (retained[0] / "demo.synteny" / "target.cds").read_text() == copied[0]
    failure = json.loads((retained[0] / "failure.json").read_text())
    assert failure["inputs"]["source_target_cds"]["path"] == str(paths["target_cds"].resolve())


@pytest.mark.parametrize("long_prefix", [False, True])
@pytest.mark.parametrize("operation", ["backup", "install"])
def test_commit_failure_restores_work_and_all_outputs(
    tmp_path, monkeypatch, operation, long_prefix
):
    from kffractbias import run as run_module

    output = tmp_path / "out"
    output.mkdir()
    prefix = stem_at_limit(output, ".summary.json") if long_prefix else "demo"
    old_work = output / f"{prefix}.synteny"
    old_work.mkdir()
    (old_work / "marker").write_text("old work")
    for name in ("genes.tsv", "summary.json"):
        (output / f"{prefix}.{name}").write_text(f"old {name}")
    replace = run_module.os.replace
    failed = False
    final_summary = output / f"{prefix}.summary.json"

    def fail_once(source, destination):
        nonlocal failed
        # Fail after work and the gene table have been installed, so rollback
        # must restore both completed outputs and the interrupted summary.
        affected = source if operation == "backup" else destination
        if not failed and affected == final_summary:
            failed = True
            raise OSError("injected commit failure")
        replace(source, destination)

    with pytest.raises(OSError, match="injected commit"):
        with analysis_run(output, prefix, {}, synteny=True, force=True) as run:
            run.work_dir.mkdir()
            (run.work_dir / "marker").write_text("new work")
            staged = {}
            for name in ("genes.tsv", "summary.json"):
                path = run.staging_dir / name
                path.write_text("new")
                staged[output / f"{prefix}.{name}"] = path
            monkeypatch.setattr(run_module.os, "replace", fail_once)
            run.commit(staged)
    assert failed
    assert (old_work / "marker").read_text() == "old work"
    for name in ("genes.tsv", "summary.json"):
        assert (output / f"{prefix}.{name}").read_text() == f"old {name}"
    assert not run.staging_dir.exists()
    assert not list(output.glob(f".{prefix}.staging-*"))


@pytest.mark.parametrize("long_prefix", [False, True])
def test_failed_rollback_keeps_recovery_files(tmp_path, monkeypatch, capsys, long_prefix):
    from kffractbias import run as run_module

    output = tmp_path / "out"
    output.mkdir()
    prefix = stem_at_limit(output, ".summary.json") if long_prefix else "demo"
    final = output / f"{prefix}.genes.tsv"
    final.write_text("old")
    replace = run_module.os.replace

    def fail_install_and_restore(source, destination):
        if destination == final:
            raise OSError("filesystem unavailable")
        replace(source, destination)

    with pytest.raises(RecoveryRequired) as caught:
        with analysis_run(output, prefix, {}) as run:
            staged = run.staging_dir / "new.tsv"
            staged.write_text("new")
            monkeypatch.setattr(run_module.os, "replace", fail_install_and_restore)
            run.commit({final: staged})
    pattern = ".staging-*" if long_prefix else ".demo.staging-*"
    (recovery,) = output.glob(pattern)
    assert f"failed work retained at {recovery}" in capsys.readouterr().err
    assert str(recovery) in str(caught.value)
    backup = (
        recovery / "backup-0" / final.name if long_prefix else recovery / f"backup-0-{final.name}"
    )
    assert backup.read_text() == "old"
    assert json.loads((recovery / "failure.json").read_text())["error"] == str(caught.value)


def test_force_cannot_remove_source_through_case_alias(tmp_path):
    output = tmp_path / "out"
    work = output / "demo.synteny"
    work.mkdir(parents=True)
    source = work / "source.fa"
    source.write_text(">x\nATG\n")
    if not (output / "DEMO.synteny").exists():
        pytest.skip("requires a case-insensitive filesystem")
    with pytest.raises(ValueError, match="inside the replaceable"):
        with analysis_run(output, "DEMO", {"source": source}, synteny=True, force=True):
            pytest.fail("would replace an input-containing directory")
    assert source.read_text() == ">x\nATG\n"
