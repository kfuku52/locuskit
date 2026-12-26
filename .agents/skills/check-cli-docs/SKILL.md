---
name: check-cli-docs
description: Verify LOCUSKIT and FractBias CLI documentation against their parsers and temporary-directory example tests.
---

# Check CLI documentation

Inputs: the changed CLI/document/example paths and the intended behavior.
Run from the repository root. Read the relevant diff and
[CONTRIBUTING](../../../CONTRIBUTING.md#choosing-checks) for setup and test tiers.

1. Identify affected commands and expected values in the maintained Markdown.
   Compare flags/defaults with `src/locuskit/cli.py` or `src/kffractbias/cli.py`; for changed numerical
   claims consult `docs/methods.md` and `docs/formats.md`.
2. Run the existing checks:

   ```bash
   uv run --no-sync python -m pytest -q -rs tests/test_documentation.py tests/test_cli.py
   ```

   `tests/documentation.py` discovers root, docs, and examples Markdown.
   It parses CLI examples without requiring placeholder input files.
   `tests/test_documentation.py` runs the neighborhood quick start, minimal
   calculation and annotation validation in pytest temporary directories.
   For the [plots tutorial](../../../examples/plots/README.md), it runs the
   synthetic generator and checks the anchors, manifest and literal JSON style
   without requiring Matplotlib. Confirm `test_plot_tutorial_figures` ran with
   Matplotlib. It executes `calculate` and `report`, checks the example window
   and coverage gap in the TSVs, and inspects PNG pixels, SVG labels and PDF
   headers and end markers. The report JSON supplies the all-reference page count.
   A skip leaves rendering unverified. Avoid running the shell commands in
   the checkout, since named output directories can persist or be overwritten.
3. Review the coverage boundary. Shell fences must be bash/sh/shell/console.
   The parser checks recognized CLI invocations, not arbitrary shell programs;
   internal-link checks do not fetch external URLs. Hidden `.agents` Markdown
   is not discovered. Inspect its links manually when editing this skill.
   For plot or report changes, also run `tests/test_plotting.py`,
   `tests/test_comparison.py` and `tests/test_comparison_plot.py` with the
   plot or all extra. For compare/selfcompare or aligner changes, select the
   additional tests from CONTRIBUTING. Do not interpret parsed examples as executed
   alignments. Avoid weakening assertions to accommodate a regression.
4. Once edits are complete, run the standard check from CONTRIBUTING before
   push. No need to repeat a check already passed on the final diff.

Deliver a short verification record: changed documents/commands, exact check
command, pass/fail/skip results, and what was only inspected. Success requires
zero exit status and the relevant execution tests passing. If dependencies
are missing, use the documented locked environment; retain all extras in an
existing comparison environment. If required tools cannot be installed within
the task's scope, report that portion unverified and continue independent
checks. On failure, report the failing test and resolve the cause; never
suppress the failure or replace expected scientific results without evidence.
