# Input and output formats

Text inputs and TSV outputs use UTF-8. Text input files ending in `.gz` are
read as gzip-compressed text. Blank lines and lines beginning with `#` are
ignored in BED and synteny input. See [calculation rules](methods.md) for the
meaning of retention and the [minimal example](../examples/minimal/README.md)
for a complete runnable dataset.

Result TSVs are plain by default. With `--gzip`, append `.gz` to the TSV
filenames below, including the self-comparison audits. Decompression restores
the same UTF-8 bytes, column order and precision. Summary paths refer to the
files on disk and `output_sha256` hashes their compressed bytes. The Python
`write_bed` function also compresses output paths ending in `.gz`.

Gene identifiers in FASTA, mapped annotation attributes (after decoding), and
BED must not start with `#` or contain whitespace, control characters, `;`, or
`||`. This keeps comment detection and semicolon-separated `query_genes`
unambiguous and avoids collision with SynMap format detection. Invalid IDs
are rejected with a source path and line number. FASTA description text after
the identifier is still allowed.

**CDS FASTA and annotations**

FASTA identifiers are the first whitespace-delimited token after `>`. They
must be unique and have nonempty nucleotide sequences. Wrapped sequences,
lowercase letters, and IUPAC symbols `ACGTURYSWKMBDHVN` are accepted. Empty
headers/records, sequence before the first header, and other characters are
errors. The parser checks syntax, not reading frames, translations, or
biological correctness.

GFF3/GTF requires exactly nine tab-delimited columns with one-based inclusive coordinates;
prepared BED converts them to zero-based half-open coordinates. FASTA IDs must
map to a selected feature/attribute pair. Automatic detection considers mRNA,
transcript, gene, and CDS; explicit feature/attribute overrides must be paired.
Pairwise overrides are `--target-feature`/`--target-attribute` and their query
equivalents; selfcompare uses `--feature`/`--attribute`.

Detection chooses the single feature/attribute pair matching the most distinct
FASTA IDs, rather than combining matches from different pairs. Ties prefer
features in the order mRNA, transcript, gene, CDS, then attributes in the order
ID, Name, transcript_id, gene_id, protein_id, locus_tag, Parent, coge_fid.
Matching is case-sensitive. GFF3 `key=value` attributes are split on commas
before percent-decoding each value. Quotes and apostrophes in GFF3 values remain
literal, including at the ends of identifiers. GTF uses scalar `key "value"`
attributes. Quoted GTF values preserve commas, equals signs, and percent
sequences. Semicolons inside quoted GTF notes do not start new
attributes. Malformed attribute syntax reports the source path and line.
Missing selected attributes contribute no match. If the mapping threshold is
explicitly lowered, unmatched FASTA records are omitted from prepared BED/CDS.
Zero matches always fail, even with a lowered threshold.

An embedded GFF3 `##FASTA` section ends annotation parsing; its sequences are
not used as CDS input. Supply the separate CDS FASTA required by the command.

Sequence IDs must be nonempty, must not start with `#`, and contain no literal
whitespace or control characters. Strand must be `+`, `-`, `.`, or `?`; unknown `?` is normalized to
`.` in prepared BED. These checks apply to every annotation row, even if a
different feature is selected. See the
[GFF3 specification](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md)
for the source format; this program does not perform a complete GFF3 ontology,
phase, or biological-validity check.

Multiple segments of a mapped identifier must share a sequence and cannot
have conflicting known strands. Compatible CDS segments are merged into their
outer interval. A known strand is retained when other segments have unknown
strand; unknown rows cannot hide a `+`/`-` conflict. Invalid fields and conflicts
report the annotation file and line number before alignment starts.

The default mapping fraction is 1.0. The fraction is checked before isoform
selection. GFF3 Parent/GTF gene_id relationships determine known loci; missing
relationships are reported rather than guessed. GTF gene IDs remain distinct
from transcript IDs with the same spelling. See the
[FractBias guide](fractbias.md#compare-two-annotations-end-to-end) for isoform policies and the
[annotation tutorial](../examples/annotations/README.md) for a synthetic example.

**BED**

BED input is tab-delimited, with at least four columns:

| Position | Field | Requirement |
| --- | --- | --- |
| 1 | sequence ID | Nonempty chromosome/contig name, not starting with `#`, without whitespace or control characters. |
| 2 | start | Integer, zero-based, at least zero. |
| 3 | end | Integer, exclusive endpoint, greater than start. |
| 4 | gene ID | Nonempty, unique within that BED; follows the identifier restrictions above. |
| 5 | score | Optional; not used in retention calculations. |
| 6 | strand | Optional `+`, `-`, `.`, or `?`; absent or unknown `?` is stored as `.`. |

Missing numeric coordinates (including `.`) are errors, not missing-value
sentinels. Omit an optional strand column or use `.`/`?` for unknown strand;
an empty sixth column is an error. IDs are matched literally and
case-sensitively; there is no automatic prefix or transcript-suffix removal.

Additional columns are not used. Multiple exons must not be supplied as
separate BED rows with the same ID. The program orders rows; the input does not
need to be sorted. Pairwise target/query ID sets must be disjoint across the
complete BEDs. With `calculate --self`, selected genes and their sequence,
start, end, and strand must be identical on both axes.

**JCVI anchors**

The first two tab-delimited columns are gene IDs; additional score columns are
not used by `calculate`. Both target-query and query-target orientations are
accepted when membership is unambiguous. Block comments such as `###` do not
affect profiling. Duplicate pairs are counted in the summary and contribute
only once to retention.

```text
###
t1	q1	100
t2	q2	90
```

Every data row must resolve to the complete BED identifier sets, including
rows on sequences that will later be excluded. The parser does not perform
alignment quality or quota screening on supplied anchors.

**Legacy SynMap extended DAGCHAINER**

`--format synmap` accepts SynMap's genomic-coordinate records with embedded
`||` subfields. It does not accept every generic DAGCHAINER layout. After
expanding `||` to tabs, at least 20 fields are required. The one-based candidate
ID positions are 5 and 8 on the left, 17 and 20 on the right. These correspond
to the annotation name or CoGe numeric feature ID in the supported layout.
Each side must resolve unambiguously against the supplied BEDs.

For example, this is one record with literal tabs between the outer fields:

```text
a1_chr1	chr1||1||2||t1||1||CDS||101||1||99	1	2	b2_chrA	chrA||3||4||q1||1||CDS||202||1||99	3	4	1e-20	10
```

It can resolve to BED IDs t1/q1 or 101/202, depending on the BEDs. If both
candidate IDs match distinct genes in the same BED, the row is ambiguous and
is rejected. The names and numeric IDs are not obtained from a CoGe API.

`--format auto` inspects the first data row: `||` selects SynMap, otherwise
JCVI. Use an explicit format for known input. `kffractbias formats` prints a
short format summary.

**genes.tsv**

Each analyzed target gene has one row per output query sequence, including
zero-retention rows. Column order is fixed:

| Column | Meaning |
| --- | --- |
| target_seqid | Target chromosome/contig. |
| target_gene | Unchanged target BED identifier. |
| target_rank | One-based rank among analyzed genes on this target sequence. |
| query_seqid | Query chromosome/contig. |
| retained | Integer 0 or 1: at least one retained pair on this query sequence. |
| query_genes | Naturally sorted matching query IDs, separated by `;`; empty when retained is 0. |

Rows are ordered by target sequence, target rank, then query sequence. Ranks
refer to the genes remaining after the selected denominator filter. These are
not BED coordinates or stable ranks across differently filtered runs.

**windows.tsv**

| Column | Meaning |
| --- | --- |
| target_seqid | Target chromosome/contig. |
| query_seqid | Query chromosome/contig. |
| window_index | One-based index within this target/query sequence combination. |
| start_rank | One-based rank of the first analyzed gene in the window. |
| end_rank | One-based inclusive rank of the final analyzed gene. |
| start_gene | Identifier at start_rank. |
| end_gene | Identifier at end_rank. |
| retained_count | Sum of binary per-gene retention in this window and query sequence. |
| window_size | Number of analyzed genes in the complete window. |
| retention_fraction | retained_count / window_size, in [0, 1]. |
| retention_percent | 100 × retention_fraction, in [0, 100]. |

Rows are ordered by target sequence, query sequence, then window index.
Fractions and percentages are decimal text with up to ten significant digits;
counts permit independent recalculation. There are no partial-window rows.
A successful analysis can write only the header if no complete windows exist.

**summary.json, schema version 3**

Read `schema_version` before consuming the remaining keys. Package version and
JSON schema version are separate; a development package update need not change
the schema. Consumers should use field names rather than JSON member order.

| Top-level key | Contents |
| --- | --- |
| schema_version | Integer 3 for this schema. |
| program, program_version | Program name and installed package version. |
| analysis_mode | `pairwise_fractionation_bias` or `self_synteny_retention`. |
| target_name, query_name | User-facing genome labels. |
| runtime | Python/platform, installed package versions, and source identity. The LOCUSKIT distribution and optional `kffractbias` metadata shim are recorded separately. Unavailable packages are null. |
| parameters | Window/step, denominator, resolved and requested synteny formats, resolved sequence lists, exclusion regex, unmatched-query flag, max_output_rows (combined data-row limit or null). |
| counts | Input, selected, analyzed, pair, and output-row counts described below. |
| inputs | Input labels mapped to original/final prepared paths and raw-file SHA-256 hashes. Source FASTA/GFF and prepared BED/CDS are recorded separately for comparisons. |
| outputs | genes/windows TSV and PDF/PNG paths; plot paths are null when plotting is off. |
| output_sha256 | SHA-256 of the TSV/plot files; plot hashes are null when plotting is off. The summary does not hash itself. |
| timings_seconds | Measured stage times. Nested synteny/preflight stages overlap; do not sum them as elapsed wall time. The successful summary is written before commit, so it does not include commit time. The CLI prints total elapsed time including commit and cleanup on success. |
| plot | Page/panel counts and limits, including png_page 1; empty when plotting is off. |
| metadata | Comparison-generation details, tools, quota, annotation mapping, and self interpretation where applicable; empty for a basic pairwise calculate run. |

### Source identity

`runtime.source` identifies the package files at import time (normally CLI
startup), independently of the directory containing input files:

| Key | Meaning |
| --- | --- |
| git_commit | Commit of the Git checkout tracking the imported package; null when Git is unavailable or the package is not tracked. |
| git_dirty | Whether that repository has staged, unstaged, or non-ignored untracked changes at import time; null without Git information. This is repository-wide, so documentation changes also make it true. |
| python_source_sha256 | Fingerprint of the package's Python source filenames and bytes; available without Git, or null if the sources cannot be read. It excludes bytecode, inputs, dependencies, and files outside the package. |
| hash_format | `kffractbias-python-source-v1`, the fingerprint format. |

The fingerprint starts with the ASCII format name plus a NUL byte. For each
`.py` file, sorted by its package-relative POSIX path, append the UTF-8 path
plus NUL and the 32 raw SHA-256 digest bytes of the file contents; take SHA-256
of the resulting byte sequence. Matching wheel/sdist/checkouts have the same
fingerprint when their Python source bytes match. Git information is not
inferred from a user's current directory or from a repository containing an
untracked virtual environment, and a wheel does not claim a build commit.

Do not edit or dynamically patch the package while an analysis is running.
This records an import-time disk snapshot, not later edits or in-memory code
patches. Retain the package/checkout, environment, and inputs as well as the
summary to reproduce a run. Older schema-3 summaries may lack `runtime.source`;
consumers must tolerate that missing additive field.

### Counts

Common counts have these meanings:

| Key in counts | Meaning |
| --- | --- |
| input_target_gene_count, input_query_gene_count | BED rows before sequence selection. |
| target_gene_count, query_gene_count | BED rows after sequence selection, before the target denominator filter. |
| analyzed_target_gene_count | Target rows after the denominator filter. |
| analyzed_query_sequence_count | Number of query sequences actually emitted. |
| input_synteny_record_count | Non-comment/nonblank rows read, including duplicate records. |
| duplicate_synteny_pair_count | Repeated valid pairs collapsed by the parser. |
| sequence_filtered_synteny_pair_count | Unique parsed pairs discarded by sequence selection. |
| synteny_pair_count | Selected pairs; in self mode, unique undirected nonidentity pairs. |
| gene_table_row_count, window_table_row_count | Data rows written, excluding headers. |

Self mode adds input_synteny_pair_count (after sequence selection, before
identity/mirror removal), removed_identity_pair_count,
removed_mirrored_pair_count, directed_synteny_pair_count, and the
intrachromosomal_pair_count/interchromosomal_pair_count split of undirected
retained pairs. Exact duplicate rows are already accounted for by the parser.

Comparison mapping metadata includes feature, attribute, fasta_gene_count,
matched_gene_count (before isoform selection), selected_gene_count,
collapsed_isoform_count, unresolved_locus_count, isoform_policy, and counting_unit.
An unresolved locus means the annotation did not establish a known gene locus;
it is not evidence that the identifier is biologically an independent gene.

**Working files and publication**

### Prequota Self Evidence

Every `selfcompare` publishes these files inside `PREFIX.synteny/`, independently
of the requested quota. They describe the full prepared BED, before profiling
sequence selection or denominator filtering:

| File | Meaning |
| --- | --- |
| `self.self.anchors` | Chained nonidentity/nonmirrored self anchors before liftover and quota. |
| `self.self.lifted.anchors` | All lifted self blocks before quota, with the same block order as the audits. |
| `self.self.raw.blocks.tsv` | One row per lifted block: 1-based ordinal block ID, anchor-row/unique-pair counts, chromosome-local inclusive gene-rank spans and endpoint IDs for both arms; genomic spans are zero-based half-open. |
| `self.self.raw.depth.tsv` | One row per prepared gene, including zero rows: chromosome-local rank, genomic interval, overlapping block-arm depth, unique direct anchor partners and partner-chromosome count. |
| `self.self.raw.summary.json` | Schema 1 audit counts, full-BED gene-span/anchor coverage, block-arm depth distribution, output filenames and SHA-256 hashes. |

The block TSV columns are `block_id,num_anchor_rows,num_unique_anchor_pairs`,
then each arm's `a_`/`b_` fields: `seqid,start_rank,end_rank,start_gene,end_gene,
start,end,num_anchor_genes,span_genes`. Block IDs correspond to ordinal `###`
blocks in the lifted anchors, not permanent IDs across changed inputs.

The depth columns are `seqid,gene_id,gene_rank,start,end,block_arm_depth,
num_anchor_partners,num_partner_chromosomes`. Overlapping arms count separately,
including both arms of the same block. Duplicate anchor rows do not increase
direct partner counts. Block spans include genes between anchors, even when
they are not directly anchored.

These are observed raw-block statistics, not genome multiplication factors,
ancestral copy numbers, homoeology calls or WGD tests. Redundant blocks and
local segmental duplications can increase depth. A large block-span coverage
also does not establish genome-wide coordinated duplication.

`--screening none` keeps lifted anchors without quota and does not accept
`--depth`. The default `quota` mode still requires positive `--depth N` and
keeps its previous selected-anchor path. The Python result adds `screening`
and `prequota_outputs`; `depth` is nullable only for the explicit unquota mode.
Summary schema 3 adds these paths/hashes under
`metadata.synteny_generation.prequota_evidence`. Readers of older summaries
must tolerate their absence. The raw summary has its own schema version.

The low-level `python -m kffractbias.selfscan align` accepts
`--sequence-type prot` for a prepared `self.pep`; nucleotide `self.cds` remains
the default. The low-level `scan --screening none --allow-empty` explicitly
permits a valid zero-block result with header-only audits and zero coverage.
Default scans and `selfcompare` still require retained evidence. Alignment or
parsing failures are never converted into zero-block results.

The Python `annotation_locus_order(gff, feature=..., attribute=...)` helper
returns all resolved annotation loci in chromosome/coordinate order, including
gene-only loci and loci without supplied FASTA sequences. It merges isoforms
and rejects incompatible chromosomes/strands. Its full-annotation universe is
distinct from the prepared-BED universe in these raw self-synteny audits.

### Publication

Comparisons retain `PREFIX.synteny/`, including prepared BED/CDS, anchors,
`preflight.json` output-row upper bounds, and `logs/` command output. Each
command log has a JSON record with its command, working directory, return code,
elapsed seconds, and log path. Failed work is kept when requested; see
[troubleshooting](troubleshooting.md).

FractBias stages results under a per-prefix lock. A successful rerun replaces
existing results and `--no-plot` removes old plots for that prefix. The lock
file stays after release, so its presence alone does not indicate an active
run. Never remove or replace it while a run may be active.

Before moving any results, the run checks that the lock name still identifies
the file it locked and that this file still has only one link. It compares
each planned destination with its state at preflight, including plots due
for deletion and the `PREFIX.synteny/` directory even with `--force`. A change
in presence, type, device, inode, size, modification time or status change
time stops publication. Result files must be regular files and cannot alias
an input or the lock. Symlinks are refused at the destination itself.

These checks use local POSIX file metadata. They do not inspect the work
directory recursively or detect every edit between checks. Another process
can still change a path after it is checked. Publication installs the summary
last and attempts rollback on ordinary failures. It is not an atomic multi-file
transaction. Wait for completion and verify the summary hashes before using
the results, especially after an interruption or power loss. The minimal
example shows how to [verify both TSV files](../examples/minimal/README.md#verify-the-tsv-files)
against `output_sha256` with Python's standard library.

**Copy-aware comparison reports**

The separate `report` command has shared schema 1 and opt-in independent
pairwise schema 2. Their locus/window fields, counts and missingness are
described in [comparison reports](comparison.md). The `calculate`, `compare`
and `selfcompare` formats above are unchanged.

The optional replicon manifest, extended locus intervals and circular context
schema 2 are described in [Circular organelle genomes](neighborhoods.md#circular-organelle-genomes).
