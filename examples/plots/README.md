# FractBias example plots

Run from the repository root with an active environment that has the `plot`
extra installed. The [input generator](../../scripts/generate_plot_example.py)
creates two synthetic reference chromosomes and two synthetic queries with two
local copies each. The commands use precomputed anchors.

```bash
work=$(mktemp -d)
python scripts/generate_plot_example.py --output-dir "$work/inputs"

kffractbias calculate \
  --format jcvi \
  --synteny "$work/inputs/query-a.anchors" \
  --target-bed "$work/inputs/reference.bed" \
  --query-bed "$work/inputs/query-a.bed" \
  --target-name Reference --query-name "Query A" --target-seqids chr1 \
  --window-size 40 --step-size 5 \
  --output-dir "$work/results" --prefix retention

printf '%s\n' '{"legend": "graphical", "height_pt": 420, "font_size": 9, "dpi": 180}' \
  > "$work/style.json"
kffractbias report \
  --manifest "$work/inputs/comparisons.tsv" \
  --window-size 40 --step-size 5 --denominator all \
  --plot-config "$work/style.json" \
  --output-dir "$work/results" --prefix shared-reference
```

## Check one window

In `$work/results`, find **chr1 ranks 6–45** in `retention.windows.tsv`.
Query A has matches for 35 of 40 genes on chr1A (87.5%) and 15 on chr1B
(37.5%). These are the second points in `retention.plot.png` and
`retention.plot.pdf`, at window midpoint 25.5.

In `shared-reference.report_windows.tsv`, find `query-a`, `chr1`, start rank 6.
This is the first window with all 40 genes callable in both queries. The
preceding window has only 35, so its gap means insufficient coverage.

- In `shared-reference.raw.png`, the black line sums both copies. The 50
  detections give **125%**, or 1.25 detected copies per reference gene.
- In `shared-reference.normalised.png`, the black line divides by two
  expected copies, giving **62.5%**. The coloured copy traces stay the same.

Both report views also have PDF and SVG versions. Open
`shared-reference.profiles_all.pdf` for normalised profiles of both queries
on chr1 (page 1) and chr2 (page 2). See the [example figures](../../docs/fractbias.md#example-plots)
and [report settings](../../docs/comparison.md).
