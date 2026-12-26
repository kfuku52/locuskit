# Contributing

From the LOCUSKIT source checkout, use Python 3.11 or newer with the locked
development environment.

```bash
uv sync --locked --extra test --extra plot
```

Run the standard checks before submitting changes:

```bash
uv run --no-sync python scripts/check.py
```

For coverage, wheel/sdist build, and isolated distribution tests, use
`uv run --no-sync python scripts/check.py --full`. For changes to synteny,
install the locked `test` and `all` extras and LAST, then add `--integration`.
Install BLAST+ as well to exercise both aligners as CI does. BLAST tests skip
when `blastn` is absent; a local run with skips is not a check of that aligner.
Use `--no-sync` while checking so an invocation does not remove optional
packages from an already prepared integration environment.
When repeating `uv sync` in that environment, retain `--extra all`: selecting
only `plot` removes the comparison dependencies. Initial sync may download
packages; `--offline` can be added when the required packages are already cached.

## Choosing checks

All commands below run from the repository root in the environment above.
For a focused check, use `uv run --no-sync python -m pytest -q -rs` followed
by the test paths in the table. These are starting points during editing;
the standard `scripts/check.py` check is still required before push.

| Change | Focused tests | Additional verification |
| --- | --- | --- |
| CLI options, README, docs, examples | `tests/test_cli.py tests/test_documentation.py` | Real comparison examples require the integration tier below. |
| Neighborhood extraction, groups, protein mapping or legacy tables | `tests/test_locuskit.py tests/test_replicons.py` | Check single and batch output, orientation and circular boundaries. |
| BED/FASTA/GFF/synteny parsing or isoform selection | `tests/test_io.py tests/test_analysis.py tests/test_preflight.py` | Include malformed, ambiguous, and duplicate input cases. |
| Retention, windows, sequence selection, denominator or streaming | `tests/test_profiles.py tests/test_analysis.py` | Check known numerical results, not just successful output. |
| Output safety, locks, snapshots, provenance | `tests/test_run.py tests/test_safety.py tests/test_provenance.py` | Filesystem behavior also runs on Linux and macOS in CI. |
| FractBias plots and comparison reports | `tests/test_plotting.py tests/test_comparison.py tests/test_comparison_plot.py tests/test_documentation.py` | Install the plot or all extra and confirm the figure tests ran. |
| JCVI orchestration, self filtering/depth, compatibility adapter | `tests/test_jcvi.py tests/test_selfscan.py tests/test_preflight.py` | Use all extras for JCVI/solver tests, then real integration. |
| Packaging, version, lockfile, distribution contents | `tests/test_metadata.py` | Run `scripts/check.py --full`; follow the version procedure below when applicable. |

Verification tiers:

- **Fast, local:** `uv run --no-sync python scripts/check.py` checks Ruff lint
  and formatting, mypy, and pytest. After environment setup it needs no network,
  real genomes, or external aligners, provided `KFFRACTBIAS_RUN_INTEGRATION`
  is unset. Pytest examples use temporary directories and assert exact results.
  To see skip reasons, use `uv run --no-sync python -m pytest -q -rs`.
- **Distributions:** `uv run --no-sync python scripts/check.py --full` adds
  coverage (80% threshold), wheel/sdist builds, and isolated installation/tests.
  The checker requires Python assertions. Run it without `-O` or `-OO` and
  leave `PYTHONOPTIMIZE` unset. In both the installed wheel and the extracted
  sdist, it compares the relative paths and bytes of every `.py` file in
  `locuskit` and `kffractbias` against the checkout. The FractBias summary
  fingerprint still covers only `kffractbias`.
  Before installing the optional metadata shim, the dependency-free wheel must
  run the [neighborhood quick start](README.md#try-a-gene-neighborhood) and the
  [minimal calculation](examples/minimal/README.md) through its installed
  commands. The check verifies strand orientation, group assignments and
  validation counts. It checks versions, counts and retention values for
  both `locuskit fractbias` and `kffractbias`. After installing the shim, it
  repeats the calculation with `python -m kffractbias`. All three runs must
  produce byte-identical gene and window TSVs. The sdist must include
  `scripts/benchmark.py` and the example files (including the
  [plots tutorial](examples/plots/README.md)). The check runs pytest from
  the extracted sdist with the test and plot extras.
  The command writes `.coverage` and `dist/`. Isolated environments and example
  outputs use temporary directories. Build/setup can access package indexes
  unless the caches and offline configuration suffice.
- **Real alignment:** after `uv sync --locked --extra test --extra all` and
  installing LAST/BLAST+ as described in [troubleshooting](docs/troubleshooting.md),
  run `uv run --no-sync python scripts/check.py --integration` (add `--full`
  when distribution checks are also needed). It uses small synthetic inputs
  in temporary directories, without genomic downloads. Check both LAST
  executables and both BLAST+ executables first. BLAST skips are not success
  for that aligner; missing required tools must be reported, not bypassed.

For a documentation check, run
`uv run --no-sync python -m pytest -q -rs tests/test_documentation.py`.
It checks local links and both CLIs' syntax. Temporary-directory tests run
the neighborhood quick start, minimal calculation, annotation validation and
the [plots tutorial](examples/plots/README.md). The tutorial input test
checks synthetic anchors, expected copy counts and the JSON style even
without Matplotlib. With Matplotlib, the figure test runs the documented
`calculate` and `report` commands. It checks the example window and coverage
gap in the TSVs, the two-page count in the report JSON, PNG pixels, SVG
labels and PDF headers and end markers. A skipped figure test leaves
rendering unverified. These tests do not execute arbitrary shell commands,
fetch remote links or run aligners.

Benchmarks, real-genome runs, and the network-dependent CI dependency audit
are separate from the fast suite. Do not use them as an automatic smoke check.

## Test and contribution conventions

Changes to synteny generation should also pass the real JCVI/LAST integration
test documented in the README. New parsing behavior must include malformed,
ambiguous, and duplicate-input tests. Never commit biological input data,
generated result directories, credentials, or local environments.

Synteny tests assert known pair sets, depth, diagonal boundaries, and retention
values, not just nonempty files. The fast suite includes explicit retention
expectations for windowing and denominator selection, README CLI parsing,
subprocess hash-seed checks, multiprocess locking, input mutation, source
provenance, documentation examples/links, and
commit/rollback failure injection. The optional JCVI core
tests do not require LAST. Use synthetic fixture generators for new tests.

Keep runnable commands in bash/sh/shell/console fences so they can be checked.
The annotation integration tests use the documented generator and comparison
commands, including the optional plot and BLAST variants, and check known pairs,
table sizes, and retention values.

CI preserves the existing Linux/Python 3.11–3.14 check names and adds a
macOS/Python 3.12 fast job for filesystem/locking behavior. The Linux/Python 3.14
job installs the comparison extras as well; external LAST/BLAST integration
runs on Linux/Python 3.12 and 3.14. Distribution checks compare source fingerprints
between checkout, wheel, and sdist, including a wheel without Git provenance.

Run the dense synthetic benchmark in the locked environment above. It streams
rows by default for 10,000 genes and 100 queries. Each query needs a match,
so keep `--queries` at or below `--genes`.

```bash
uv run --no-sync python scripts/benchmark.py --window-size 100 --step-size 1    # overlap (defaults)
uv run --no-sync python scripts/benchmark.py --window-size 100 --step-size 150  # gaps
```

Add `--collect-rows` to retain rows in memory. Run `--trace-memory` separately
for peak Python allocations because tracing slows the run. Save each command
with its JSON, which omits window settings. Repeat the same command across
revisions on the same machine with identical Python and dependencies. Verify
row counts and both TSV hashes match before comparing elapsed time and peak
RSS. Keep timing thresholds out of CI.

The quality job caches the same locked optional environment as integration.
Inspect setup/cache, aligner installation, and test-step durations separately
when assessing CI latency. A cache hit is not a guarantee of a fixed speedup.

Keep `pyproject.toml`, `CITATION.cff`, and `CHANGELOG.md` synchronized when
changing the version. `uv.lock` and installed package metadata must also match;
the metadata test checks consistency rather than a fixed version string.

For a version change or release preparation:

1. Set the intended version in `pyproject.toml`, `CITATION.cff` and the
   version and dependency entries in `compat/kffractbias/pyproject.toml`. Development
   snapshots use a `.devN` suffix. For a release, move the relevant Unreleased
   changes into a dated version section and update the README release-status
   text. Historical untagged milestones must remain labeled as such.
2. Regenerate the lockfile and reinstall this checkout, without upgrading
   unrelated dependencies:

   ```bash
   uv lock
   uv sync --locked --extra test --extra all
   uv run --no-sync locuskit --version
   ```

3. Inspect the lockfile diff. With LAST and BLAST+ installed, run
   `uv run --no-sync python scripts/check.py --full --integration`. This checks
   version consistency, builds the selected version, and tests its distributions.
   Run both [worked examples](docs/README.md) when changing user-facing behavior.
4. Before publishing, enable private vulnerability reporting in the destination
   repository. Check how the README renders on each
   publication site, including images and documentation links.

The maintained user documentation lives in [docs](docs/README.md). Update it,
the README, and the examples together when inputs, outputs, or CLI behavior
change. Keep any future Wiki navigation pointed at these files rather than
maintaining a second copy of the instructions.
