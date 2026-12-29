# Changelog

All notable changes are documented here. This project follows Semantic
Versioning after the first tagged release. Earlier 0.1.x headings identify
untagged development milestones, not published release artifacts. See the
[migration guide](docs/migration.md) when updating an older checkout.

## Unreleased

### LOCUSKIT and compatibility

- Introduce the LOCUSKIT distribution and CLI for strand-aware genomic
  neighborhoods and GeneGalleon tree-plot TSV conversion. Keep the
  `kffractbias` command and Python package alongside `locuskit fractbias`.
- Identify the affected neighborhood TSV, hit table or protein FASTA file
  when reporting invalid UTF-8 or damaged gzip input.
- Distinguish the `0.2.0.dev0` development line from the untagged 0.1.4
  implementation. Keep citation and lockfile versions in sync.
- Add a README banner, a synthetic neighborhood
  [quick start](README.md#try-a-gene-neighborhood) and separate
  [citations](CITATION.cff) for LOCUSKIT and the original FractBias paper.
- Add a square project logo for software listings.

### FractBias input changes

- Reject `--target-seqids`, `--query-seqids` and `selfcompare --seqids` lists
  containing only whitespace or commas. These could silently select all
  sequences. Omit the option to leave selection unrestricted. The `report`
  CLI trims whitespace around names and lists unknown references in errors.
- Reject empty or malformed nucleotide FASTA. In FASTA, mapped GFF and BED,
  reject gene IDs starting with `#` or containing whitespace, control
  characters, semicolons or `||`. Errors identify the file and line.
- Reject empty or invalid GFF and BED sequence IDs and strands. Flag
  opposite strands for one mapped ID with the file and line. Keep merging
  compatible CDS segments and normalise `?` to `.`.
- Preserve literal quotes in GFF3 identifiers and recognise `##FASTA` only as
  a complete directive. Preserve literal GTF attribute values and quoted
  notes, and report malformed attributes with source lines.
- Prevent matching GTF gene and transcript names from merging independent
  loci. Add `--isoform-policy` choices `error` (default), `longest` and
  `all`, and record the counting unit.
- Add `validate --pairwise` to reject IDs shared by selected target and
  query genes.
- Reject paths that use `..` to skip a missing directory or regular file.
  Report inaccessible paths, corrupt gzip streams and invalid UTF-8 through
  both FractBias CLIs, naming the original file even for private copies.

### Output safety and reruns

- In `0.2.0.dev20`, add `--gzip` to FractBias `calculate`, `compare`,
  `selfcompare` and `report` for reproducible `.tsv.gz` results. Plain TSV
  remains the default. The Python BED writer also honors `.gz` paths.
- Lock the output prefix throughout FractBias comparisons. Use private
  input snapshots and work directories. Replace synteny work and results
  together with [rollback on ordinary failures](docs/formats.md#publication).
- Reject unsafe lock files. Stop if the lock was replaced or a destination
  changed. Recheck input aliases, plots due for deletion and synteny work
  before replacing results, even with `--force`.
- If a FIFO replaces an input or snapshot before verification, report the
  change without waiting for a writer or disturbing previous results.
- Shorten private paths for long FractBias input and result filenames during
  snapshots, staging and reruns. Keep result and lock paths unchanged.
- Protect neighborhood and GeneGalleon inputs and existing outputs when
  paths cross missing directories or symbolic links. Reject non-regular
  output files and detect name collisions on the destination filesystem.

### Neighborhoods and GeneGalleon

- Preserve multipart locus intervals and wrap neighborhoods on explicitly
  [circular replicons](docs/neighborhoods.md#circular-organelle-genomes).
- Reject inconsistent contexts, including v1 or v2 records that mix
  `annotation_missing` and `locus_missing` for one species.
- Reject observed windows that skip a locus shown elsewhere in the table or
  stop short despite known loci beyond the boundary. Check both strands on
  linear and circular contigs.
- Report the path and physical line for context parse errors and invalid
  focal mappings, loci and precomputed hits, including gzip files. Report
  corrupt gzip streams as CLI errors.
- Support explicit representative protein IDs. With `--protein_fasta`, use
  `--require_protein_match` to flag families with annotated neighbors but no
  matching FASTA IDs. Document the built-in DIAMOND hit limit and how to use
  [precomputed hits](docs/neighborhoods.md#generate-and-validate).
- Report the failing DIAMOND step even when its output contains invalid UTF-8.
- Let `neighbors-batch` run up to `--jobs` family searches concurrently and
  start another after each table is written in manifest order. Share locus
  tables, sorted contigs, staged proteins, hit tables and homology groups.
- Reduce memory in `neighbors` and `neighbors-batch` by reusing species,
  assembly and contig names and indexing only contigs with requested genes.
  Speed up `neighbors-batch --hits_tsv` by indexing each observed ID once
  and reading fewer hits per family for highly connected IDs.

### FractBias comparisons and self-synteny

- Prevent invalid UTF-8 in LAST or BLAST version output from stopping a comparison.
- Check dependencies and sequence selection early. Validate annotations
  without temporary BED/FASTA output. Collect mapped coordinates and parents
  in one scan to reduce memory. Resolve deep GFF chains without hitting
  Python's recursion limit and reuse results for shared parents.
- Set the BLAST nucleotide task explicitly to `blastn`, allow `--blast-task`
  overrides and check exit codes. Adapt JCVI 1.6.6 quota help strings
  for Python 3.14 argparse.
- Fix loss of interchromosomal self matches at the default diagonal bound.
  Enforce self quota across both arms of the genome, counting overlapping
  arms of one block separately. Regenerate self anchors to apply these fixes.
- Export [prequota evidence](docs/formats.md#prequota-self-evidence) for
  blocks and depth in both `selfcompare` modes. Default quota screening
  requires `--depth`. Unquota mode (`--screening none`) keeps all lifted
  blocks and does not accept `--depth`.
- Support optional protein self-alignment in `selfscan`. Expose the full
  annotation locus order via `annotation_locus_order` for native WGD workflows.
- Reuse self anchors with `calculate --self` and the same BED on both axes
  to change windows, sequence selection or plots without repeating alignment.

### FractBias retention and run summaries

- Print exact gene and window row counts. Limit their combined total with
  `--max-output-rows`. Include commit and cleanup in successful CLI timings.
- Record comparison command timings. Use `--keep-failed-work` to retain
  failure diagnostics.
- Stabilise natural-sort ties across hash seeds. Stream every dense TSV row
  in the CLI, reusing formatted values and column selections. The Python API
  still collects rows by default, releasing temporary indexes and pairs first.
- Reduce peak memory when sorting BEDs, preparing profiles from large BED
  and synteny tables and processing long sequences. Skip genes in gaps
  between windows when counting retained genes.
- Avoid sorting empty or singleton matches and scanning all queries for the
  syntenic denominator. Sweep block spans for self depth. Preserve table
  contents, order, precision and summary schemas.
- Speed up CLI help, version and `formats` by deferring analysis and
  neighborhood imports. Capture source identity before analysis.
  [`runtime.source`](docs/formats.md#source-identity) records the import-time
  Git revision and dirty state when available, plus a Python source
  fingerprint that also works in Git-free wheel and sdist installs.

### FractBias comparison reports

- Add `report --comparison-scope pairwise` with per-analysis denominators,
  counts and independently detected local-copy tracks in
  [schema 2](docs/comparison.md#independent-pairwise-reports). Shared reports
  remain the default with schema 1 and unchanged numerical behavior.
- Include windows exactly at the callable-fraction threshold. Check reference
  BEDs for agreement across the full genome. In masked locus tables, document
  that a zero means no copies detected when `callable=1` and unknown copy
  count when `callable=0`.
- Reject blank column names and malformed quoted fields in manifests and
  mappings with file and line diagnostics. Identify invalid references by
  manifest record and column, and both genes and their assignments when
  segment labels collide.
- Check manifests and plot configuration files before hashing. Reject duplicate
  JSON keys, boolean sizes, fractional DPI and nonfinite settings in
  `report --plot-config`, identifying the file and offending key.
- Check for Matplotlib before `report` builds loci or writes tables when plots
  are requested. Use `--no-plot` to generate tables without Matplotlib.
- Reduce peak memory by streaming mappings, keeping only the segment details
  each mode needs and releasing evidence as locus rows are built. Reuse copy
  counts and segment evidence across overlapping windows. Write and count
  one window at a time in shared and pairwise `report --no-plot` runs.

### FractBias plots

- Paginate retention plots without dropping PDF panels. Mark isolated window
  estimates with dots and label short retention and comparison plots at
  distinct window midpoints, including half ranks. Preserve leading underscores
  in retention legends and show dollar signs literally in labels.
- Use captured inputs for `report` plots. Keep axes at full reference
  chromosome length across species and abbreviate long rank labels on narrow
  panels. Speed up plotting and reduce memory for profiles with many short
  segments or sparse copy labels.
- Keep `report` series colours stable across the full input without cycling
  after ten. Offer pastel palettes, per-analysis overrides, total colour and
  series opacity settings, graphical legends and raw or normalised
  all-reference pages. Record resolved styles without changing numerical
  profiles or TSV schemas.
- Stabilise `report` figure hashes on reruns in the same environment by
  omitting PDF and SVG timestamps and using repeatable SVG IDs by default.

### Documentation and development checks

- Complete source installation and release instructions, correct dependency
  guidance and document windows, ranks, output replacement, formats and
  migration. Add [annotation examples](examples/annotations/README.md) with
  reproducible inputs and expected retention values. Enable private
  vulnerability reporting.
- Include documentation in the complete sdist manifest and test distributions
  in isolation. Automatically check Markdown examples and internal links and
  run tutorials in numerical and integration tests.
- Add fast local checks, independent numerical oracles and scientific
  integration assertions. Check self depth against direct interval coverage
  and add regression tests for the default diagonal bound.
- Cache locked CI dependencies, add macOS coverage and install comparison
  extras on Python 3.14.
- Check `lastdb`, `lastal`, `makeblastdb` and `blastn` versions before CI
  integration tests. Verify known pair sets with real LAST and BLAST+
  comparisons on Python 3.12 and 3.14.
- Add the synthetic benchmark [`scripts/benchmark.py`](scripts/benchmark.py)
  with positive `--window-size` and `--step-size` controls and optional
  `--collect-rows` and `--trace-memory` flags. Each query needs a match,
  so `--queries` cannot exceed `--genes`.
- Address reported advisories with the earlier development and integration
  lock update to pypdf 6.19.0 and urllib3 2.8.0 without weakening audit checks.
- Add a linked GitHub Actions test status badge for `main` to the README.
- Update the locked pypdf version from 6.21.4 to 7.2.0 (PR #6).
- Use Dependabot's uv updater for Python dependencies so version updates
  include the lockfile required by CI.

## 0.2.0.dev10 - 2026-11-02

- Dependabot dependency update (automated metadata).

## 0.2.0.dev6 - 2026-10-29

- Preserve locus tables, summary counts and explicit not-estimable figures when a shared callable set cannot support complete windows.

## 0.2.0.dev5 - 2026-10-29

- Refresh locked Brotli, certifi, filelock, msgpack, Pillow, pypdf and setuptools to resolve integration-environment audit findings.
- Numerical fractionation calculations are unchanged.

## 0.2.0.dev4 - 2026-10-29

- Add shared-reference, copy-aware reports with explicit callability, fragment deduplication and depth normalisation.
- Add comparison boxplots, local-copy profiles and all-reference pages with font and bounds validation.
- Preserve existing commands and output formats.

## 0.2.0.dev3 - 2026-10-13

- Notify the central Dependabot controller after prepared updates finish CI.

## 0.1.4 - 2026-08-19 (untagged development milestone)

- Reject input/output path collisions and unsafe `--force` work-directory use.
- Validate every synteny row and reject ambiguous pairwise gene identifiers.
- Stage output sets transactionally, lock concurrent prefixes, and record
  input/output hashes plus runtime versions.
- Make annotation mapping strict by default and reduce fragmented-assembly
  output expansion.
- Split optional runtime dependencies, add a lock file, and expand CI coverage.
- Add current examples and repository maintenance documentation.

## 0.1.3 (untagged development milestone)

- Provide the maintained offline Python 3 CLI with pairwise and self-synteny
  analysis.
