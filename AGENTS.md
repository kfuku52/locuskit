<!-- BEGIN KF AGENT POLICY: source=https://github.com/kfuku52/kf-agent-policy; version=14; sha256=797b50c1d11bb656731d0e3ea2f4d5f47d56bd715badc5aabe89fe00d8f36369 -->
# Common agent policy

Repository-specific instructions refine or override these defaults.

## Goal and deliverables

Identify the requested outcome, deliverables and observable acceptance criteria.
Use relevant examples and contracts to choose a check that could fail. For a review,
investigation or plan, deliver that analysis. For implementation, keep working
through verification within the authorized scope. Resolve routine choices
without asking for approval of intermediate steps.

## Execution and verification

- Choose the simplest approach that meets the criteria. For long work, check
  progress against them and resume unfinished items after interruptions.
- Exercise affected behavior in the actual target. Use the repository's checks
  for the change and phase. On failure, diagnose the cause, correct it within
  scope and rerun affected checks. Change approach if progress stalls. Never
  weaken checks or hide errors to get a pass.
- If a decision, permission or dependency blocks one part, finish independent
  work. Verify the outcome of an uncertain external write before retrying.
  Stop at verified completion, an explicit limit or a concrete blocker
  with no authorized way forward.
- Finish by checking each deliverable and reviewing the diff. Report results,
  evidence and any unmet criteria, including skipped checks and blockers.

## Repository constraints

- Inspect the worktree and preserve unrelated edits. Keep the task branch or
  use the default branch for new work unless directed otherwise.
- Preserve public APIs, formats and saved data unless a breaking change is
  authorized. Update affected consumers, tests and docs together.
- Validate at trust boundaries and after relevant mutation. Reuse internal
  guarantees. Add runtime checks for concrete failure modes or requirements.
  Keep one-off audits out of normal runs.
- Require demonstrated incompatibility for library pins or upper bounds.
  Keep reproducibility locks separate.

Use the matching skill in `.agents/skills/` for the work in scope.

| Work | Skill | Acceptance |
| --- | --- | --- |
| GitHub push or release | `prepare-github-push` | Version bumped for push, protections and scope preserved |
| Software performance | `benchmark-performance` | Comparable measurements and equivalent results |
| GitHub Actions | `optimize-github-actions` | Required coverage retained, no untrusted PR code on self-hosted runners |
<!-- END KF AGENT POLICY -->

# Working in LOCUSKIT

## Start here

Use [CONTRIBUTING.md](CONTRIBUTING.md) for setup and check selection, and
[README.md](README.md) for the affected CLI behavior.
For numerical changes read [methods](docs/methods.md); for parsing or output
changes read [formats](docs/formats.md) and [migration](docs/migration.md).
Use [the documentation index](docs/README.md) for other topics, not the upstream
CoGe web-tool instructions.

The LOCUSKIT CLI starts at `src/locuskit/cli.py`. Read [the neighborhood format](docs/neighborhoods.md) for locus or context changes.
The FractBias execution path starts at `src/kffractbias/cli.py`; `analysis.py` orchestrates
calculation and `profiles.py` produces retention rows. `io.py` owns input
validation, `run.py` owns locking/staging/rollback, and `jcvi.py` delegates
self-synteny to `selfscan.py`. Start with the module relevant to the change.

## Run and verify

Work from the repository root, with Python 3.11+ on Linux/macOS and a local
POSIX filesystem. Initial setup: `uv sync --locked --extra test --extra plot`.
Keep an existing comparison environment with `--extra all` instead of `plot`;
syncing fewer extras removes optional packages. Subsequent checks use
`uv run --no-sync` to preserve the prepared environment.

- Standard check before push: `uv run --no-sync python scripts/check.py`.
- Small CLI execution with temporary outputs:
  `uv run --no-sync python -m pytest -q -rs tests/test_documentation.py`.
- Lint: `uv run --no-sync ruff check src tests scripts`.
- Format check: `uv run --no-sync ruff format --check src tests scripts`.
- Types: `uv run --no-sync mypy src`.

Use the [change-to-test table](CONTRIBUTING.md#choosing-checks) to select focused
tests and decide whether distribution or real-alignment checks are needed.
The standard check covers lint, format, types and the fast test suite. Verify
optional functionality separately when affected. For CLI/documentation changes, the local
[check-cli-docs skill](.agents/skills/check-cli-docs/SKILL.md) describes the
existing example checks and their limits.

## Preserve scientific and compatibility contracts

- Preserve gene-based complete windows, denominator filtering before ranking,
  binary retention per query sequence, and deterministic dense TSV rows.
  BED coordinates and output ranks use different conventions; see methods.
- Quota is target:query. Self retention has a different interpretation from
  outgroup fractionation; its diagonal filter is chromosome-local and its
  depth constraint combines both arms. Do not tune biological defaults to
  make a test pass or infer a user's quota/depth.
- Preserve CLI options, TSV columns/order/precision, summary schema and hashes,
  and the Python `AnalysisConfig`/`AnalysisResult` behavior (library collection
  defaults differ from CLI streaming). Intentional compatibility changes need
  corresponding tests and updates to formats/migration documentation.
- Preserve input snapshots, per-prefix locking, and rollback. Never bypass
  an active lock; file existence alone does not indicate lock ownership.

## Boundaries and completion

Keep existing user edits. Do not edit biological inputs, retained synteny work,
result/staging/lock files, local environments, caches, `dist/`, or `build/` as
source. Run examples through the temporary-directory tests; standalone CLI
examples can replace results with the same prefix. Do not introduce real data
downloads or long analyses into routine verification. Change dependency locks,
versions, or research parameters only when the task calls for it, following
CONTRIBUTING for version changes.

Verify affected outputs in temporary directories. Distinguish the local checks
from CI platform coverage and identify any untested compatibility boundary.
