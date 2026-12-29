# FractBias user guide

`kfFractBias` is a Python 3 command-line program for calculating and plotting
gene-retention and fractionation-bias profiles. It is a maintained fork and
offline redesign of
[`SynMapFractBiasAnalysis`](https://github.com/bjoyce3/SynMapFractBiasAnalysis).

The original FractBias implementation was developed by Blake L. Joyce, Asher
Haug-Baltzell, Sean Davey, Matthew Bomhoff, James C. Schnable, and Eric Lyons.
This repository contains the maintained Python 3 implementation; the original
Python 2 and notebook sources remain available in the Git history.

Use `locuskit fractbias` or `kffractbias` with the same subcommands. Record the
package version and source revision with reported results. See the
[migration guide](migration.md) for historical snapshots and the
[format reference](formats.md#source-identity) for provenance fields.

## Features

- Python 3 package and the `kffractbias` executable
- no CoGe account, genome ID, API, or JWT requirement
- calculation from either JCVI anchors or legacy SynMap/DAGCHAINER output
- end-to-end local comparison from target/query CDS FASTA and GFF annotations
- within-genome self-synteny retention with chromosome-aware JCVI chaining
- local JCVI MCscan and QUOTA-ALIGN execution
- explicit target:query syntenic-depth quota
- long-form gene and sliding-window TSV outputs
- JSON provenance with input hashes, parameters, and source-code identity
- non-interactive PDF and PNG plots
- [shared-reference publication plots](comparison.md#publication-styles-and-stable-series-colours)
  with stable sequence colours, explicit overrides, line-sample legends and selectable total scale

After the software and its dependencies are installed, analysis does not need
network access.

## Example plots

These figures use synthetic synteny and 40-gene sliding windows. See the
[plot example](../examples/plots/README.md) for the inputs and commands.

### Chromosome retention profiles (`calculate`)

Each line shows the percentage of reference genes in the window with a
syntenic match on one query chromosome. A single complete window appears as
a dot at its midpoint, even at 0% retention. The legend preserves query
sequence IDs, including leading underscores. `compare` and `selfcompare` use
the same figure format.

![Sliding-window retention for query chromosomes chr1A and chr1B](../examples/plots/retention.png)

### Shared-reference copy profiles (`report`)

Boxplots summarize windows by reference chromosome for each query. The right
panels show individual local copies in colour and their summed detection rate
in black. A total of 150% corresponds to 1.5 detected copies per reference gene
on average in that window.

![Chromosome boxplots and summed copy detection profiles for two synthetic queries](../examples/plots/shared-reference.png)

## Installation

Python 3.11 or newer on Linux or macOS is required. Output locking and replacement
are supported on local POSIX filesystems; Windows and network filesystems are
not supported or tested.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install '.[plot]'
kffractbias version
```

Run the commands from the root of the LOCUSKIT source checkout. Use a Python
3.11+ interpreter for `python3` and activate the environment before running
the examples.

The base installation has no third-party runtime dependencies and supports
`calculate --no-plot`, `validate`, `formats`, and `version`. Use `.[plot]` for
plots or `.[compare]` for plots plus the end-to-end JCVI commands. The `.[all]`
extra installs the same runtime dependencies as `.[compare]`.

For a locked environment, install
[uv](https://docs.astral.sh/uv/) and use the locked comparison environment:

```bash
uv sync --locked --extra all
source .venv/bin/activate
kffractbias version
```

Without activation, prefix each command with `uv run --no-sync`, for example
`uv run --no-sync kffractbias version`. Choose `--extra plot` instead of
`--extra all` for the smaller plotting environment, or omit extras for base use.

The `compare` extra includes JCVI, but its default `last` aligner also requires
the external `lastal` and `lastdb` executables. JCVI QUOTA-ALIGN uses the
OR-Tools SCIP solver backend, installed through the comparison dependency tree.
For `--aligner blast`, install NCBI BLAST+ (`blastn` and `makeblastdb`) instead.
Make the selected executables available on `PATH` in the same shell; pip/uv
do not install them. For example, CI installs `last-align` and `ncbi-blast+`
with apt on Ubuntu. See [troubleshooting](troubleshooting.md) for checks.
The search task is explicitly `blastn` for divergent CDS; choose
`--blast-task dc-megablast` or `--blast-task megablast` if those search heuristics
are appropriate. The latter can miss short or regularly diverged sequences
without a long exact seed. The task and all external commands are recorded;
nonzero BLAST exit codes stop the run before JCVI processing.
Executable, JCVI/solver, plot, mapping, sequence-selection, and output-path
checks run before alignment. A dense output row-count upper bound is printed
and saved as `preflight.json` in the synteny directory.

## Commands

Use `kffractbias COMMAND --help` for each command's options. The
[`report` command](comparison.md) takes a manifest and an output directory
and accepts a JSON plot configuration. `PATH` determines which aligner is used.

`calculate`, `compare`, and `selfcompare` default to the current directory with prefix
`kffractbias`, use denominator `all`, and generate plots (requiring the plot
extra). Window/step defaults and selection rules are in
[calculation rules](methods.md). Comparison commands default to one CPU,
C-score 0.7, and LAST. Supply a quota for `compare` and a depth for
`selfcompare` with quota screening.
`--cscore` and `--minimum-mapping-fraction` accept values greater than zero and
at most one, not percentages. `--self-hit-percent` instead uses (0, 100].

The generic filenames in the command overview below are placeholders for your
inputs. For commands with bundled or generated inputs, start with the
[minimal example](../examples/minimal/README.md) or
[annotation tutorial](../examples/annotations/README.md).

### Calculate from precomputed synteny

`calculate` accepts a JCVI `.anchors` file or the legacy SynMap extended
DAGCHAINER format with `||` subfields; see [input formats](formats.md).
Generic DAGCHAINER output is not interchangeable with that SynMap format. The
target and query BED identifiers must match the synteny identifiers. BED
coordinates use the standard zero-based, half-open convention. Target and
query gene identifier sets must be disjoint for pairwise analysis so pair
orientation cannot be guessed incorrectly.

Gene IDs in FASTA, mapped GFF attributes, and BED must not start with `#` or
contain whitespace, control characters, `;`, or `||`. These characters conflict
with comments, output ID lists, or SynMap delimiters and are rejected with the
source line instead of silently dropping or merging identifiers.

```bash
kffractbias calculate \
  --synteny target.query.lifted.1x2.anchors \
  --format jcvi \
  --target-bed target.bed \
  --query-bed query.bed \
  --target-name Sorghum_bicolor \
  --query-name Zea_mays \
  --window-size 100 \
  --denominator all \
  --output-dir results \
  --prefix sorghum_maize
```

### Compare two annotations end-to-end

`compare` detects matching GFF feature/attribute identifiers, prepares JCVI
BED and CDS inputs, runs MCscan and QUOTA-ALIGN, and then calculates the
fractionation profile.

```bash
kffractbias compare \
  --target-cds target.cds.fa \
  --target-gff target.gff3 \
  --query-cds query.cds.fa \
  --query-gff query.gff3 \
  --target-name Sorghum_bicolor \
  --query-name Zea_mays \
  --quota 1:2 \
  --window-size 100 \
  --cpus 8 \
  --output-dir results \
  --prefix sorghum_maize
```

The quota is always explicit: `1:2` means one expected target region for two
expected query regions. Reversing target and query also requires reversing the
quota.

For runnable synthetic CDS/GFF inputs and expected results, use the
[annotation tutorial](../examples/annotations/README.md).

CDS-to-GFF mapping is strict by default: every FASTA identifier must map to the
selected GFF feature and attribute. If incomplete mapping is intentional, set
`--minimum-mapping-fraction` explicitly; the matched and total counts are
recorded in the summary.

Use one representative CDS per gene locus. When `Parent` in GFF3 or `gene_id`
in GTF identifies multiple mapped isoforms of a locus, the default
`--isoform-policy error` rejects the input. Choose `--isoform-policy longest`
to select the longest input CDS per locus; equal lengths use deterministic
identifier order. `--isoform-policy all` explicitly counts each mapped
identifier, including separate transcripts of the same locus. The mapping
fraction is checked **before** isoform selection, so intentional selection does
not look like missing annotation.

GTF quoted attribute values are matched literally, including commas, equals
signs, and percent sequences. GFF3 values use percent decoding instead.
GTF gene IDs and transcript IDs with the same spelling remain separate;
identifier spelling alone does not establish an isoform relationship.

The selected identifiers remain unchanged in BED and anchors. Windows and
denominators count these selected BED rows. Parent relationships are resolved
through transcript/CDS hierarchies, not inferred from identifier spelling.
Where the annotation supplies no gene relationship, an identifier remains a
separate unit; the summary reports `unresolved_locus_count`. In that case,
provide representative CDS inputs yourself to ensure a gene-locus analysis.
The summary also records the policy, original match count, selected count,
collapsed isoform count, and counting unit. Representative-only inputs retain
their previous identifiers and counts.

### Compare a genome to itself

`selfcompare` measures within-genome retention across non-redundant self-synteny
blocks. It uses JCVI for alignment, C-score/tandem filtering, chaining, and
liftover. A local adapter removes identity and mirrored hits and applies the
diagonal distance **only within the same chromosome**, before both chaining
and liftover. Interchromosomal pairs are independent of concatenated BED ranks
and unrelated chromosomes.

```bash
kffractbias selfcompare \
  --cds polyploid.cds.fa \
  --gff polyploid.gff3 \
  --name Polyploid_species \
  --depth 1 \
  --window-size 100 \
  --cpus 8 \
  --output-dir results \
  --prefix polyploid_self
```

`--depth N` applies a symmetric `N:N` maximum block depth. Overlap constraints
combine both arms on the same genome, including regions that appear on the
query side of one block and the target side of another. Block intervals use
inclusive gene ranks without an overlap tolerance. It must be chosen
from the expected homeologous structure rather than inferred automatically.
If both arms of one block overlap on the same chromosome, their overlap counts
twice toward depth; such a block cannot be selected at depth 1.
For discovery without an expected depth, use `--screening none` and omit
`--depth`. This retains all prequota blocks; it does not infer ploidy.
Both modes publish [prequota block and coverage audits](formats.md#prequota-self-evidence)
in the retained synteny directory.
The default `--self-hit-percent 98` is JCVI's near-self identity cutoff and can
be changed for unusually recent polyploidy. The default `--diagonal-bound 300`
excludes intrachromosomal anchors whose gene-rank difference is **less than**
300; a difference of exactly 300 is allowed. Change that option for a different
intrachromosomal diagonal definition. There is no additional hidden 40- or
300-rank cutoff in the adapter or quota screen. JCVI's upstream alignment and
tandem filtering still apply independently.

The result is explicitly recorded as `self_synteny_retention`. It measures
retention asymmetry conditional on genes present in the annotated genome; it
cannot observe ancestral loci for which every descendant copy was lost and is
therefore not equivalent to outgroup-based fractionation bias from `compare`.

### Validate annotations

```bash
kffractbias validate --pairwise \
  --target-cds target.cds.fa --target-gff target.gff3 \
  --query-cds query.cds.fa --query-gff query.gff3
```

Use `--target-feature` with `--target-attribute`, and the corresponding query
options, when automatic GFF identifier detection is not appropriate.
`--pairwise` additionally checks that selected target/query IDs are disjoint,
as required by `compare`. Omit it to validate mappings for self-comparison or
to check each annotation independently. Validation does not run alignment.
`validate` also checks FASTA headers, duplicate identifiers, nonempty sequences,
and nucleotide IUPAC characters. Wrapped, lowercase, and gzip-compressed FASTA
are accepted; it does not validate translation, reading frame, or annotation
biological correctness. It supports the same `--isoform-policy` as comparison.

Every non-comment synteny row is validated. A malformed row or a row that does
not contain one target and one query identifier stops the analysis with its
line number instead of being silently discarded. Duplicate valid pairs are
deduplicated and counted in the summary.

Other commands are `kffractbias formats` and `kffractbias version`.

## Outputs

For a prefix such as `sorghum_maize`, kfFractBias writes the following files.
The [format reference](formats.md) defines every TSV column and the
versioned summary JSON.

- `sorghum_maize.genes.tsv`: retention and matching query IDs for each target
  gene and query sequence combination
- `sorghum_maize.windows.tsv`: sliding-window retention fractions and percent
- `sorghum_maize.summary.json`: parameters, counts, input hashes, and outputs
- `sorghum_maize.plot.pdf`: all chromosome-wise profiles, paginated at six
  panels per page and twelve query sequences per panel
- `sorghum_maize.plot.png`: a preview of the first PDF page; the summary records
  page/panel counts (use the PDF for all profiles)
- `sorghum_maize.synteny/`: retained JCVI working data from `compare` or `selfcompare`

With `--gzip`, the gene and window tables end in `.genes.tsv.gz` and
`.windows.tsv.gz`. For `selfcompare`, this also compresses the block and depth
audit TSVs in `.synteny/`. JSON, plots and JCVI files such as BED, CDS and
anchors keep their usual names and formats. [Reports](comparison.md) accept
the same flag. In Python, pass `gzip=True` to `AnalysisConfig` or `comparison_report`.

A successful run replaces existing result files with the same output directory
and prefix. Switching compression leaves earlier top-level tables with the
other extension in place. Use the current summary to identify the new files.
`calculate` does not require an overwrite flag. `--no-plot` omits
new figures and removes any old PDF/PNG for that prefix on success. Use a new
prefix or output directory to preserve an earlier result. `--force` on the
comparison commands controls replacement of the synteny working directory.
It starts a fresh alignment in private staging; it does not resume failed work
or reuse a previous alignment cache. To reuse existing anchors, use the
`calculate` commands below.

`selfcompare` writes the same output set and records identity/mirror filtering,
interchromosomal and intrachromosomal pair counts, symmetric depth, and the
interpretation limitation in the JSON summary.
It also records the screening mode and hashes of prequota evidence.

`--denominator all` uses every target gene in each window. `--denominator
syntenic` first removes target genes without any retained query match, matching
the two denominator choices exposed by the original FractBias implementation.
Ranks are then assigned again within each target sequence. Window and step sizes
count these analyzed genes, not bases. Only complete windows are written;
sequences shorter than the window and incomplete trailing windows produce no
window rows. Output ranks start at one and include the ending rank, unlike BED
coordinates. Multiple matches on one query sequence count once per target gene.
See [calculation rules](methods.md) for the formulas and worked examples.

By default, output tables include only query sequences represented by retained
synteny pairs. Rows still form a dense product of analyzed target genes and
those query sequences. Streaming limits memory use, not output size. Use
`--include-unmatched-query-seqids` for zero-retention profiles of all selected
query sequences. An explicit `--query-seqids` selection also includes its
unmatched sequences; `--seqids` does the same for self-comparison. At least one
synteny pair must survive selection, even when unmatched sequences are included.

All analysis commands print the exact gene/window row counts before writing
tables. Set `--max-output-rows N` to limit their combined data rows (excluding
headers); exceeding the limit fails without replacing earlier results. On
comparison commands, the pre-alignment upper bound is advisory: the limit is
checked against the actual profile after alignment and filtering.

The summary schema records input and output SHA-256 hashes, input and selected
gene counts, synteny record and duplicate counts, Python/platform/package
versions, and JCVI/aligner versions when available. `runtime.source` records
the import-time Git commit/dirty state and Python-source SHA-256 fingerprint;
Git fields are null for a normal wheel installation. See the
[source identity fields](formats.md#source-identity) for scope and limitations.
Inputs are hashed before
any preparation and verified again before output commit. Each run reads fixed,
private copies of its original inputs; source and prepared BED/CDS hashes are
recorded separately. Dense TSV rows are streamed without removing zero rows.
The library still returns collected rows by default; use
`AnalysisConfig(collect_rows=False, ...)` for CLI-like memory usage.

One per-prefix lock protects preparation, alignment, calculation, and commit.
`--force` permits replacement of existing synteny work only after the new run
succeeds; it never bypasses the lock. Results and synteny work are staged in a
private directory and replaced together with rollback on ordinary failures.
Keep enough disk space for the input copies, new results, and old results.
Locks refuse symlinks and hardlinks and remain on disk after release. They do
not promise power-loss/SIGKILL atomicity across multiple output files.
Individual renames are atomic; readers needing a consistent output set should
wait for completion. The summary is installed last and includes TSV/plot hashes.

For diagnostics, add `--keep-failed-work`. On failure, the CLI prints its unique
`.PREFIX.staging-*` directory containing fixed inputs, partial work, and
`failure.json`. Successful comparisons retain per-command stdout/stderr logs,
commands, exit codes, and elapsed times in `PREFIX.synteny/logs/`; stage timings
are recorded in the summary. Recovery files are always retained if rollback
itself fails. These directories can contain genomic data; remove them manually
after diagnosis when they are no longer needed.

Successful CLI analyses also print total elapsed seconds, including output
commit and cleanup. Summary stage times can overlap (preflight is inside
synteny) and exclude commit; they must not be summed as total elapsed time.

To change the window, sequence selection, or plotting without rerunning an
expensive pairwise alignment, reuse the retained inputs with a new prefix:

```bash
kffractbias calculate \
  --synteny results/sorghum_maize.synteny/target.query.lifted.1x2.anchors \
  --target-bed results/sorghum_maize.synteny/target.bed \
  --query-bed results/sorghum_maize.synteny/query.bed \
  --window-size 50 --step-size 5 \
  --output-dir results --prefix sorghum_maize_window50
```

For existing **self** anchors, add `--self` and supply the same BED on both axes.
This preserves self-retention interpretation, identity/mirror removal, and
bidirectional counting without another alignment. It does not apply a new quota
or diagonal bound; regenerate anchors with `selfcompare` to change those.

```bash
kffractbias calculate --self \
  --synteny results/polyploid_self.synteny/self.self.lifted.1x1.anchors \
  --target-bed results/polyploid_self.synteny/self.bed \
  --query-bed results/polyploid_self.synteny/self.bed \
  --window-size 50 --output-dir results --prefix polyploid_self_window50
```

Without `--self`, `calculate` requires disjoint target/query gene IDs.

A small current-format example is available in [`examples/minimal`](../examples/minimal).

## Copy-aware reports

Shared-reference copy-aware reports are available with `kffractbias report`; see [the comparison guide](comparison.md). Existing `calculate`, `compare` and `selfcompare` outputs are unchanged.

Independent outgroup/query reports are available with
`report --comparison-scope pairwise`; see [pairwise report denominators and
outputs](comparison.md#independent-pairwise-reports).

## Development and citation

See [Contributing](../CONTRIBUTING.md) for development checks and
[CITATION.cff](../CITATION.cff) for the original FractBias paper.
