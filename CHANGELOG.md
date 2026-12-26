# Changelog

All notable changes are documented here. This project follows Semantic
Versioning after the first tagged release. Earlier 0.1.x headings identify
untagged development milestones, not published release artifacts. See the
[migration guide](docs/migration.md) when updating an older checkout.

## Unreleased

- Reduce peak memory when FractBias prepares retention profiles from large BED
  and synteny tables. The Python API also releases temporary indexes and pairs
  before collecting result rows.
- Prevent FractBias from waiting for a writer if a FIFO replaces an input
  or its snapshot before verification. The run reports an input change and
  leaves previous results intact.
- Reject v1 and v2 contexts that mix `annotation_missing` and `locus_missing`
  for one species. Context parse errors now include the file and physical line.
- Reject FractBias `--target-seqids`, `--query-seqids` and `selfcompare --seqids`
  lists containing only whitespace or commas. These could silently select all
  sequences. The `report` CLI now trims whitespace around reference names and
  lists unknown names in errors.
- Speed up CLI help, version and `formats` by deferring analysis and
  neighborhood imports. FractBias still captures source identity before
  analysis starts.
- Reject FractBias input paths that skip a missing directory or a regular
  file with `..`. Identify the manifest record and column for invalid report
  references and check manifest and plot configuration files before hashing.
- Let parallel `neighbors-batch` runs start another family after each table
  is written in manifest order, keeping the same `--jobs` limit.
- Stream FractBias `report` mapping rows to reduce peak memory. Reject blank
  column names and malformed quoted fields. Report the source file and line
  for invalid manifest and mapping records, and identify both genes and
  their assignments when segment labels collide.
- Reduce memory use for FractBias retention windows on long sequences and
  skip genes in gaps between windows when counting retained genes.
- Report the input path and physical line number for invalid focal mappings,
  loci and precomputed hits, including in gzip-compressed tables.
- Stabilise FractBias `report` figure hashes on reruns in the same environment
  by omitting PDF and SVG timestamps and using repeatable SVG IDs by default.
- Speed up FractBias `report` plots and reduce memory use for profiles with
  many short segments or sparsely observed copy labels.
- Reduce memory use in `neighbors` and `neighbors-batch` by reusing species,
  assembly and contig names and indexing only contigs with requested genes.
- Handle long FractBias input and result filenames during snapshots, staging
  and reruns. Long prefixes can use a shorter private directory name while
  results and locks keep their original paths.
- Reject duplicate JSON keys, boolean sizes, fractional DPI and nonfinite
  settings in FractBias `report --plot-config`. Identify the configuration
  file and offending key in diagnostics.
- Reduce peak memory when building FractBias report loci by keeping only the
  segment details needed for each mode and releasing evidence as rows are built.
- Reduce peak memory for shared and pairwise FractBias `report --no-plot`
  runs by writing and counting each window as it is calculated.
- Resolve deep GFF parent chains without hitting Python's recursion limit
  and reuse resolved loci when multiple paths share parents.
- Label short FractBias retention and comparison plots at distinct window
  midpoints, including half ranks. Keep comparison axes at full reference length.
- Show isolated FractBias window estimates as dots in retention and comparison
  plots. Preserve leading underscores in retention legends and display dollar
  signs literally in figure labels.
- Speed up `neighbors-batch --hits_tsv` by indexing each observed ID once and
  limiting how many hits each family reads for highly connected IDs.
- Stop publication when FractBias detects a replaced prefix lock or a changed
  destination. Recheck input aliases, plots due for deletion and synteny work
  before replacing any results.
- Reject observed neighborhood windows that skip a locus shown elsewhere in
  the table or report a short window despite known loci beyond its boundary.
  This check covers linear and circular contigs on both strands.
- Speed up overlapping FractBias report windows by reusing copy counts and
  segment evidence across adjacent windows.
- Speed up dense FractBias TSV output by reusing formatted retention values
  and preparing the column selector once per table.
- Report corrupt gzip streams, invalid UTF-8 and inaccessible input paths
  through both FractBias commands. Identify the source file in diagnostics
  for private input copies.
- Protect neighborhood and GeneGalleon inputs and existing outputs when paths
  traverse missing directories or symbolic links. Reject non-regular output
  files and report corrupt gzip streams as CLI errors.
- Apply the inclusive callable-fraction threshold at its boundary, validate
  complete reference BEDs, and use captured inputs for comparison plots.
  Document assessed and unknown zeros in masked locus tables.
- Detect colliding neighborhood output names on the destination filesystem and
  inconsistent context records. Reduce memory use when gathering batch
  neighbors and sorting BEDs, and skip temporary BED/FASTA output during
  annotation validation. Document the DIAMOND hit limit and precomputed-hit workflow.

- Preserve literal quotes in GFF3 identifiers and recognize `##FASTA` only as
  a complete directive. Collect mapped coordinates and parent relationships
  in a single annotation scan to reduce repeated reads and peak memory.

- Preserve multipart locus intervals and wrap neighborhoods on explicitly circular replicons. Reuse sorted contigs across batch jobs.

- Share locus tables, staged protein sequences, hit tables, and homology groups
  across neighborhood jobs to reduce repeated I/O.
- Support bounded concurrent neighborhood searches, explicit representative
  protein IDs, and optional reporting of unmatched protein identifiers.

- Introduce the LOCUSKIT distribution and CLI for strand-aware genomic
  neighborhoods and GeneGalleon tree-plot TSV conversion. Keep the
  `kffractbias` command and Python package available.
- Add a synthetic neighborhood quick start, a README banner, and separate
  citation entries for LOCUSKIT and the original FractBias publication.

- Add stable input-wide series colours without ten-colour cycling, optional
  pastel palettes and per-analysis overrides, total colour/opacity settings,
  graphical legends, and raw or normalised all-reference pages. Record resolved
  styles without changing numerical profiles or TSV schemas.

- Fix comparison profile axes to the full reference chromosome ranks across
  species and abbreviate long rank labels for narrow publication panels.

- Add independent pairwise report scope with per-analysis denominators/counts,
  independently detected local-copy tracks, and explicit schema 2; retain
  shared-report defaults, schema 1 and numerical behavior.

- Avoid sorting empty/singleton retention matches and scanning all query
  sequences for the syntenic denominator. Sweep self-evidence block spans
  during depth output instead of visiting every covered gene in every block;
  table contents, ordering, precision, and summary schemas are unchanged.

- Refresh the development/integration lock to pypdf 6.19.0 and urllib3 2.8.0
  to resolve their reported security advisories without weakening audit checks.

- Export unquota self-synteny block/depth evidence, support protein self-alignment,
  and expose complete annotation locus ordering for native WGD workflows.

- Preserve literal GTF attribute values and quoted notes, reject malformed
  attributes with source lines, and prevent gene/transcript name collisions
  from merging independent loci during isoform selection.
- Count overlapping arms of the same self-synteny block separately in depth
  constraints, with interval-coverage oracle and default-bound regressions.
- Reject gene IDs that collide with comments or ID-list/format delimiters,
  with consistent FASTA, mapped GFF, and BED diagnostics.
- Add `validate --pairwise`, exact output row counts and `--max-output-rows`,
  and successful CLI elapsed time including commit and cleanup.
- Adapt JCVI 1.6.6 quota help strings for Python 3.14 argparse and exercise
  real LAST/BLAST comparisons on Python 3.12 and 3.14 in CI.

- Reject empty/invalid GFF and BED sequence IDs and strand values, and reject
  opposite-strand segments for one mapped identifier with file/line diagnostics.
  Preserve valid multi-segment CDS merging and normalize unknown strands.
- Record import-time Git revision/dirty state and a Python-source fingerprint
  in `runtime.source`; preserve source identity in Git-free wheel/sdist installs.
- Check maintained Markdown examples and internal links automatically, run
  tutorial examples in the existing numeric/integration checks, and add macOS
  coverage plus comparison-extra installation on Python 3.14.
- Identify the source development line as `0.2.0.dev0`, distinct from the old
  untagged 0.1.4 implementation; keep citation and lockfile versions in sync.
- Complete source-install and release instructions, repair dependency guidance,
  and document window/rank semantics, output replacement, formats, and migration.
- Add reproducible annotation examples and expected retention values, include
  documentation in the sdist, and enable private vulnerability reporting.
- Fix interchromosomal self-synteny loss at the default diagonal bound and
  enforce self quota across both arms of the same genome.
- Specify the BLAST nucleotide search task explicitly, support task overrides,
  check BLAST exit codes, and test known pair sets with both LAST and BLAST+.
- Hold the output lock across the entire comparison; use private input
  snapshots and work directories, safe lock files, and recoverable replacement
  of work and results together.
- Validate malformed/empty nucleotide FASTA and add explicit error/longest/all
  isoform policies with counting-unit metadata.
- Stabilize natural-sort ties across hash seeds; stream dense tables and
  paginate plots without discarding output rows or PDF panels.
- Add early dependency/selection checks, retained failure diagnostics and
  command timings, isolated distribution checks, and a complete sdist manifest.
- Reuse self-synteny anchors with `calculate --self` when changing windows,
  selected sequences, or plotting without repeating alignment.
- Cache locked CI dependencies and add fast development checks, independent
  numeric oracles, scientific integration assertions, and a synthetic benchmark.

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
