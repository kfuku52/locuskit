# Shared-reference copy profiles

`report` compares independently assigned local copies on identical reference BED coordinates. It consumes closed JCVI anchors, not sequence alignments or a SynMap JSON export.

```bash
kffractbias report --manifest comparisons.tsv --output-dir report --prefix comparison \
  --window-size 100 --step-size 1 --denominator all
```

The TSV manifest has `analysis_id`, `species`, `expected_copies`, `target_bed`,
`query_bed`, `synteny_file` and `mapping_file`. With `--raw-unmasked` you can
omit `mapping_file` or leave it empty. No other manifest columns are allowed.
Relative paths start in the manifest's directory. Each input must lead to a
regular file. In `data/../genes.bed`, `data` must be a directory or a symlink
to one. The filesystem follows the symlink before stepping up to the parent.

Analysis IDs must be unique. Write
`expected_copies` as a positive integer without leading zeros. Every target BED
must contain identical genes, sequence identifiers, coordinates, strands and order.

Omit `--target-seqids` to report all reference sequences. To select a subset,
repeat the option or separate names with commas, as in
`--target-seqids "chr1, chr2"`. The CLI trims whitespace around names and
ignores empty entries. A supplied list must contain at least one name.
Errors list the unknown reference names. In Python, `comparison_report` treats
each element of `target_seqids` as one literal name. Use `()` for all sequences.

A mapping TSV requires `gene_id`, `group_id`, `copy` and `segment_id`. Extra
named columns are allowed. Each gene must occur in the query BED and may be
mapped only once. Each local group must contain every expected copy label.
Assignment must be independent of the measured retention outcome. Unassigned
query genes are excluded and counted in the audit. Query sequences and
contiguous assignment segments remain separate. The report does not infer
physical joining or genome-wide copy phasing.

Both tables accept UTF-8 text and gzip files ending in `.gz`. Put the header
first, in any column order. Use unique, nonblank column names and the same
number of fields in every record. Empty lines between records are ignored.
Double quotes can enclose fields containing tabs or newlines. Inside a quoted
field, write a literal double quote twice, as in `"Species ""A"""`.

The reader now rejects blank column names, unclosed quoted fields and stray
text after a closing quote. Earlier versions could silently absorb later rows
into an unclosed field. Header and record errors identify the original file
and the first physical line of the record, counting blank lines and lines
inside quoted fields. A missing copy label points to the group's first record.

Within each group and copy, distinct sequence and segment pairs must have
unique combined `sequence:segment` labels. If two pairs produce the same label
when the report processes anchors, the error names the mapping file, both
genes and their sequence and segment pairs. Rename one of the segment IDs
to make the labels distinct.

Within each native JCVI block and assignment segment, at least 10 distinct reference anchors define a callable interior, trimmed by five reference-gene ranks at each end. A reference locus is callable only if exactly one local group has evidence for every expected copy. Missing or ambiguous groups remain unknown. Absence of an anchor inside a callable interior is zero detection. Fragment hits are combined by logical OR per local copy before summing.

In masked locus tables (shared schema 1 and pairwise schema 2), read
`callable` before interpreting `retained_copies`. A row with `callable=0`
stores a zero placeholder, even if one copy has a hit. A row with `callable=1`
and `retained_copies=0` means the locus was assessed and no copy was detected.
For example, to list assessed loci with zero detected copies per analysis:

```python
import csv

with open("report/comparison.loci.tsv", encoding="utf-8", newline="") as stream:
    for row in csv.DictReader(stream, delimiter="\t"):
        if row["callable"] == "1" and row["retained_copies"] == "0":
            print(row["analysis_id"], row["target_gene"])
```

For comparisons restricted to jointly callable loci in a shared report,
filter on `common_callable=1`. In masked reports the `syntenic` denominator
requires a positive retained-copy count in each participating analysis.
Both the placeholder zero and an assessed zero are excluded.

All species share one callable mask. Complete windows never cross reference sequences. `all` uses every reference gene in window construction; `syntenic` selects genes detected in every analysis before ranking. `callable` selects the common callable loci before constructing windows, regardless of their detected copy count. Thus every callable-based 100-gene window has exactly 100 shared opportunities, but can span more than 100 original reference ranks. Start/end ranks always retain the original reference coordinates. These plots describe the callable subset, not the whole reference genome. The default `all` requires all window loci to be jointly callable. `--minimum-callable-fraction` explicitly permits partial coverage, with only shared callable genes in the denominator. Report this threshold and the coverage distribution when using partial windows. Unknown loci never become zeros.

Outputs are `<prefix>.loci.tsv`, `.report_windows.tsv`, `.report.json`, `.normalised.{pdf,png,svg}`, `.raw.{pdf,png,svg}`, and `.profiles_all.pdf`. Tables include explicit status, shared callable counts, copy values and segment IDs. JSON records source/input/output hashes, settings and coverage audits. `--no-plot` skips figures. Publication uses per-prefix locking, input snapshots and rollback.

In either scope, `report --gzip` writes `<prefix>.loci.tsv.gz` and
`<prefix>.report_windows.tsv.gz`. The report JSON then lists the published
paths under `outputs` and hashes the compressed files. For the example above,
use `gzip.open("report/comparison.loci.tsv.gz", "rt", encoding="utf-8", newline="")`
after importing `gzip`.

With identical inputs, settings and rendering environment, reruns should give
the same SHA-256 hashes for the normalised and raw PDF, PNG and SVG files.
PDF and SVG omit timestamps. SVG uses a fixed salt for element IDs unless
you set Matplotlib's `svg.hashsalt`. Hashes can differ across platforms,
library versions, fonts or rendering settings.

With `--no-plot`, shared and pairwise reports write and count windows as they
are calculated. Memory still depends on the input data, per-analysis locus
profiles and reference indices. Plotting and the Python `aligned_windows`
function retain all window rows, including copy and segment details.

When no reference sequence contains enough eligible genes for a complete window, the locus table and summary are still published. The window table contains its header and zero rows, and figures explicitly show "Not estimable". This does not relax callability or window size.

With an explicit `--target-seqids` selection, the default figure includes those
sequences even when they have no complete windows.

The black trace shows total detected copies divided by expected depth in normalised figures. Coloured traces show individual local-copy detection without dividing by depth. Raw figures retain the summed percentage, which can exceed 100. Boxplots describe overlapping windows and do not constitute independent statistical observations. All plots use common vertical limits across species. Profile x axes use the full reference chromosome ranks for every species; `k` in a tick label denotes 1000 genes.

Missing windows leave gaps in the profiles. Copy traces also break at native
segment or assignment changes. A dot marks an isolated estimate on either
trace, including an estimated zero on the baseline.

`--plot-config` takes a UTF-8 JSON object. Use each key only once per object,
including analysis IDs and copy labels inside `series_colours`. Unknown keys
and invalid settings stop the report and leave existing results in place.

- `font_family` must match the font's exact name (default DejaVu Sans).
  `font_files` is an optional array of nonempty font paths relative to the
  JSON file.
- `font_size` (8 pt), `width_pt` (518.4 pt) and `height_pt` (180 pt per species)
  accept positive finite numbers or numeric strings. `dpi` (300) accepts a
  positive whole number or an integer string. Booleans are invalid for all
  four settings. Each dimension must span at least one pixel and fewer than
  8,388,608 pixels in both the layout and the saved PNG.
  Text bounds and resolved fonts are checked before publication.
- `reference_seqids` orders the displayed reference sequences and preserves
  empty chromosomes as not estimable. Include every sequence with windows
  and use only IDs from the reference BED. `representative_seqids` selects
  the profile panels from this order (default first three). Both arrays
  must be nonempty and contain distinct strings.

### Publication styles and stable series colours

The plot configuration also accepts:

| Key | Default | Meaning |
| --- | --- | --- |
| `palette` | `categorical` | `categorical` preserves the first ten category colours and extends without cycling; `pastel` mixes the category colours with white. |
| `series_colours` | `{}` | Nested `analysis_id` → copy/sequence label → opaque Matplotlib colour string overrides. |
| `total_colour` | `black` | Colour of the total trace. |
| `series_alpha` | `0.85` | Individual trace opacity as a JSON number greater than zero and at most one. |
| `legend` | `text` | `text`, `graphical` (line samples), or `none`. |
| `all_profiles_scale` | `normalised` | `normalised` divides totals by expected copies; `raw` uses the summed percentage in every all-reference PDF page. |

Colours are assigned once per analysis from its complete input label order,
then reused in all reference panels, normalised/raw figures and all-reference
pages. A label retains its colour when a panel lacks another series or when
window filtering removes that series. In native unmasked mode, labels are
query BED sequence IDs. With a mapping file, labels are its `copy` values,
shared across local groups; they do not imply genome-wide parental phasing.
Unknown analysis IDs or labels and invalid/transparent colour strings are
rejected. An override for a valid input label without plotted evidence is
recorded in `unused_series_colour_labels`.

For example, a plot configuration for a manifest analysis named `query_a`
with native query sequences `chr8` and `chr17` can contain:

```json
{
  "width_pt": 518.4,
  "height_pt": 518.4,
  "palette": "pastel",
  "series_colours": {
    "query_a": {"chr8": "#e6b979", "chr17": "#8bb9dc"}
  },
  "total_colour": "#b53c31",
  "series_alpha": 0.9,
  "legend": "graphical",
  "all_profiles_scale": "raw"
}
```

Replace the IDs with labels from the supplied inputs. The same configuration
can be passed as the Python API's `plot_config` object. Box interiors are
white. No global heading is added; report the window size, denominator and
total normalisation in the figure caption. The report JSON records resolved
colours, opacity, legend mode and all-reference scale in `plot`, alongside
the requested configuration in `parameters.plot_config`. Styling does not
alter locus/window TSVs or denominator selection. The legacy `total_black`
metadata key retains its normalisation description; `total_colour` records
the actual line colour.

`--raw-unmasked` is a separate descriptive historical mode: it counts native query sequences (or provided copy mappings) without callable-interior masking. It must not be interpreted as a matched absence analysis. Modern JCVI anchors do not reproduce an older CoGe/SynMap analysis merely because window parameters agree.

## Independent pairwise reports

Use `--comparison-scope pairwise` to aggregate each reference/query comparison
independently while keeping the same reference BED coordinates. The default
`shared` retains the existing common-mask behavior and schema 1.

```bash
kffractbias report --manifest comparisons.tsv --output-dir pairwise_report \
  --comparison-scope pairwise --raw-unmasked --denominator syntenic \
  --window-size 100 --step-size 1
```

Each pair selects its own denominator before windowing: `syntenic` uses that
pair's detected reference loci, `all` uses every selected reference locus, and
`callable` uses that pair's callable loci. The masked mode retains the existing
within-pair callability rules. `--raw-unmasked` instead counts observed local
copies without requiring all expected copies to be callable. An absent match
means no syntelog detected, not demonstrated gene loss. Raw copy curves are
computed independently of other copies; native segment signatures break curves
when their evidence changes, including fragment-set changes. Fragment hits are
still combined by OR for each reference gene/local copy. Copies remain local,
not genome-wide phased parental identities.

Pairwise reports use **schema 2**. Locus rows retain the per-analysis `callable`
field and omit `common_callable`. Window rows use `callable_genes` and status
`insufficient_callable` in place of their `common` counterparts. In unmasked
mode every selected reference locus is countable, including a locus with no
detected match when the denominator is `all`. The summary's
`counts_per_analysis` maps each analysis ID to `callable_loci`,
`selected_reference_loci`, `windows`, and `estimable_windows`. It omits the
shared scalar counts because denominators and window counts can differ.
Single-pair and multi-pair runs give identical numerical rows for each pair,
regardless of other pairs' evidence or order. Original reference ranks and
window endpoint genes remain in the output to locate independently chosen
windows. Their physical spans can differ across pairs.

Boxplots summarize each pair's own windows. They are descriptive, not matched
observations for species-level inference. Display the per-pair denominator and
window counts, and assess `all` as a denominator sensitivity analysis.
