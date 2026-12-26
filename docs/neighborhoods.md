# LOCUSKIT neighborhood tables

LOCUSKIT uses explicit gene-to-species mappings and reports what was observed
around each requested gene. It accepts precomputed homology groups or DIAMOND hits and can run DIAMOND
on a supplied protein FASTA. Coordinate-only extraction uses the Python standard library and the
inherited FractBias annotation reader.

## Read the quick-start tables

In the [quick start](../README.md#try-a-gene-neighborhood), `$work/loci.tsv`
lists three genes in coordinate order on `chr1` for each assembly in
[genomes.tsv](../examples/neighborhoods/genomes.tsv). The
[focal mapping](../examples/neighborhoods/mapping.tsv) selects the middle genes,
`alpha_focal` (`+`) and `beta_focal` (`-`). Both span bases 300–400 (1-based,
inclusive).

In `$work/family.context.tsv` (context v1), find the two `record_type=focal` rows.
Both have `status=observed`. The requested `window` and the actual counts
(`observed_upstream`, `observed_downstream`) are all 1. Match the four
`neighbor` rows to their focal rows by `focal_id`.

| focal_id | offset | neighbor_id | start | end | group_id | group_size |
| --- | ---: | --- | ---: | ---: | --- | ---: |
| alpha_focal | -1 | alpha_left | 100 | 200 | group1 | 2 |
| alpha_focal | 1 | alpha_right | 500 | 600 | group2 | 2 |
| beta_focal | -1 | beta_right | 500 | 600 | group1 | 2 |
| beta_focal | 1 | beta_left | 100 | 200 | group2 | 2 |

`start`, `end` and `strand` describe the gene on that row. Each step in
`offset` moves one gene along the **focal strand**, regardless of the distance
in bases. On the reverse strand, `beta_right` at higher coordinates is upstream
(rank `-1`) and `beta_left` at lower coordinates is downstream (rank `1`).

With `--groups_tsv` (`group_method=provided_groups`), `group_size` counts
distinct `(species_id, gene_id)` pairs per group in the full
[groups.tsv](../examples/neighborhoods/groups.tsv), including members outside
the window. A neighbor with a blank `group_id` is present but unassigned.

Coverage cells are blank on neighbor rows. On a focal row, `0` means no
annotated neighbor on that side. A blank count means coverage is unknown,
as with [`orientation_unknown`](#shared-context-v1). Neither proves gene loss.

Keep the context TSV. [`export-legacy`](#use-existing-genegalleon-output)
writes only grouped neighbors (all four here), dropping focal rows, ungrouped
neighbors, coordinates, status, window and coverage.

## Generate and validate

A genome manifest has the tab-separated columns species_id, assembly_id and
gff. Paths resolve relative to the manifest. Optional feature and attribute
columns default to gene and ID. Use one assembly per species. The locus table
includes annotated genes without sequence data. If a tree uses representative
transcript IDs, supply an alias table with species_id, locus_id and gene_id to
map physical loci to those exact tree labels. Collisions and unknown source loci
are errors.

~~~bash
locuskit loci --manifest_tsv genomes.tsv --aliases_tsv aliases.tsv --out_file loci.tsv
locuskit neighbors --focal_tsv mapping.tsv --loci_tsv loci.tsv --groups_tsv homology.tsv \
  --window 20 --out_file family.context.tsv
locuskit validate --in_file family.context.tsv --focal_tsv mapping.tsv
locuskit export-legacy --in_file family.context.tsv --out_file family_synteny.tsv
~~~

If the protein FASTA uses different IDs from the locus table, provide a TSV
with `protein_id` and `gene_id` columns. Choose one representative protein per
locus in this table. Both sets of IDs must be unique and every selected protein
must occur once in the supplied FASTA files.

~~~bash
locuskit map-proteins --protein_fasta species-a.faa.gz --protein_fasta species-b.faa.gz \
  --aliases_tsv protein-to-gene.tsv --out_file loci.faa
~~~

The command keeps the selected sequences in input order and uses their gene IDs
as FASTA headers. Pass the result to `neighbors --protein_fasta` or
`neighbors-batch --protein_fasta`.

For multiple families using the same annotation, pass a TSV manifest with
`focal_tsv` and `out_file` columns. Both paths resolve relative to the manifest.

~~~bash
locuskit neighbors-batch --manifest_tsv families.tsv --loci_tsv loci.tsv \
  --protein_fasta proteins.faa --window 20
~~~

The manifest command reads the locus table once and uses the same neighborhood
and homology options as `neighbors`. Each family uses its own set of proteins
for DIAMOND. With a shared FASTA, the batch first streams the proteome into a
temporary FASTA containing only proteins found in the requested windows.
With `--hits_tsv`, the batch validates the shared hit file once and builds a
temporary index. Each family forms groups using its own neighbors.
With `--groups_tsv`, the batch reads the table once and keeps group sizes
from the full table.
Before writing any family table, LOCUSKIT checks all output paths against
each other and every input, including the other families' focal tables.
If a later job fails, earlier completed tables remain available. The failed
job and subsequent jobs keep their previous outputs, if any.
Use `--jobs 2 --threads 1` to run up to two family searches at once.
`--threads` applies to each DIAMOND search. The default processes one family
at a time. LOCUSKIT writes tables in manifest order. Families waiting to
be written still count toward `--jobs`. With `--jobs 2`, the third family
can start as soon as the first table is written, even if the second family
is still running.

The focal mapping uses gene and species as in aioi. The locus table has
species_id, assembly_id, gene_id, seqid, start, end and strand. Existing
normalized coordinates can be passed directly. Use positive, one-based,
inclusive intervals and one row per gene locus. Strand is +, -, . or ?.

The optional homology table uses species_id, gene_id and group_id. A group
membership is scoped to its input table. To use existing DIAMOND hits instead,
pass --hits_tsv with headerless qseqid, sseqid and evalue columns. The default
cutoff is 0.01. All selected neighbor sequence IDs must be unique across
species. LOCUSKIT takes connected components of admitted hits among observed
neighbors. A gene that occurs in the hit file without a retained link gets a
singleton group. A gene with no hit record keeps its coordinate and an empty
group. To run the search, use --protein_fasta and optionally --threads. LOCUSKIT
selects the neighborhood proteins, runs DIAMOND from PATH in temporary
storage, and retains their groups. Genes missing from the protein FASTA keep
their coordinates and an empty group. These groups describe sequence similarity. Locus conservation, event
assignment and homology probabilities need further evidence.

The built-in DIAMOND search uses `--max-target-seqs 2000` per query. This
setting also affects which candidate alignments DIAMOND explores. To compare
limits, use the same family neighborhood proteins as both database and query,
keep the E-value cutoff fixed, and pass the resulting three-column hit table
to LOCUSKIT. For example, with those proteins in `family.faa`, use `-k 0`
to report all targets for which DIAMOND finds alignments:

~~~bash
diamond makedb --in family.faa --db family-db
diamond blastp --query family.faa --db family-db --evalue 0.01 -k 0 \
  --outfmt 6 qseqid sseqid evalue --out family.hits.tsv
locuskit neighbors --focal_tsv mapping.tsv --loci_tsv loci.tsv --window 20 \
  --hits_tsv family.hits.tsv --evalue_cutoff 0.01 --out_file family.context.tsv
~~~

Record the DIAMOND version and hit limit alongside the hit table.
With `--hits_tsv`, only IDs present in the file provide evidence of a search.

Add `--require_protein_match` with `--protein_fasta` to detect a mismatch
between locus and FASTA identifiers. If a family has annotated neighbors, at
least one must match a FASTA identifier. Families with partial protein coverage
keep their blank groups, and families with no annotated neighbors keep their
annotation status.

TSV files (including hit tables) and protein FASTA files use UTF-8 and may
be gzip-compressed (`.gz`). If LOCUSKIT encounters invalid UTF-8 or a corrupt
or truncated gzip stream, it reports the input path and the decoder's reason.

For these commands and the GeneGalleon conversions below, choose a new filename
or an existing regular file. LOCUSKIT rejects symbolic links as output files. An output
must not refer to any input, including a GFF named in a genome manifest,
even through a hard link, an alternative spelling on the same filesystem,
or a path containing `..`.

LOCUSKIT writes each result to a temporary file in the destination directory
and replaces the named file atomically after validation and successful close.
This applies to both plain and `.gz` outputs. Avoid concurrent changes to
the input and output paths during a run.

## Shared context v1

All rows begin with schema_version 1. A record_type of focal records the
requested ID and species, annotation status, requested window and the observed
number of annotated positions on each side when known. A record_type of
neighbor adds the neighbor ID and signed rank relative to the transcription
direction of its focal gene. Rank -1 is the nearest upstream gene and +1 is the
nearest downstream gene. Positions are ordered by start, end and gene ID on
each contig. Intervals describe the gene on the row. The assembly and contig are
shared between a focal gene and its neighbors. Coverage counts reflect the
supplied annotation and can be zero.

Repeated appearances of a locus must agree on coordinates. Validation
checks signed ranks against the focal strand and the order of distinct
positioned loci on the same contig in the same species. An observed window
reports every rank out to each observed limit. It therefore cannot skip a
known locus, even one shown only as another gene's neighbor or as a focal
gene of unknown orientation.

On a linear contig, a side shorter than the requested window must reach
the last known locus in that direction. Loci beyond a full window need
not appear in the table. Validation cannot detect a locus absent from
every row.

| Field | Meaning |
|---|---|
| focal_id, species_id | Exact identifiers from the focal mapping. |
| assembly_id, seqid, start, end, strand | Coordinates of the focal or neighbor in its assembly. All five are blank if unavailable. |
| window, observed_upstream, observed_downstream | Requested and observed annotated ranks. Focal rows only. |
| status | observed, annotation_missing, locus_missing, orientation_unknown or legacy_unknown. Focal rows only. |
| offset, neighbor_id | Signed rank and gene identifier. Neighbor rows only. |
| group_id, group_size | Optional sequence similarity group and its unique gene count. |
| evalue_cutoff, group_method | Optional cutoff and source. Methods are provided_groups, similarity_hits, diamond and legacy. |

`annotation_missing` means the species had no rows in the supplied locus table.
`locus_missing` means the species had rows but the focal ID was absent. In a
v1 or v2 context, either status can repeat for a species. The two statuses
can occur together only for different species.

`orientation_unknown` retains the known interval, with no signed ranks.
`legacy_unknown` makes no claim about annotation availability. It preserves
old offsets and group memberships while leaving coordinates, window size and
coverage blank. Missing context is unknown evidence for downstream callers.

When reading a context TSV, `validate` and `export-legacy` report the input
path and physical line for parse errors, counting blank lines even in gzip
files. A conflict between the two missing statuses identifies the file,
species and a focal gene for each status.

## Use existing GeneGalleon output

~~~bash
locuskit import-legacy --in_file family_synteny.tsv --focal_tsv mapping.tsv \
  --out_file family.context.tsv
locuskit export-legacy --in_file family.context.tsv --out_file family_tree_plot.tsv
~~~

Both seven-column legacy output and the variant with evalue_cutoff can be
imported. The original producer already attaches species names. The optional
mapping covers older tables without a species column and adds missing focal
records with legacy_unknown status. The legacy export contains only grouped
neighbors, which the existing tree_plot reader can use directly.

## Circular organelle genomes

Pass `--replicons_tsv replicons.tsv` to `locuskit loci`. Supply one row per
annotated replicon with columns `species_id`, `assembly_id`, `seqid`,
`topology` (`linear` or `circular`) and `length` in bases. Use distinct GFF IDs
for physical copies, including inverted repeats. For example, to declare an
Arabidopsis plastome, use the assembly and sequence ID from the GFF and length
154478 for NC_000932.1. The resulting loci TSV is accepted directly by both
neighborhood commands. Without this option the original linear format is used.

Intervals are 1-based, inclusive and ordered around the shortest arc that
contains the annotated parts, reversed on the minus strand. The largest
uncovered gap separates the last and first parts. Equal gaps favor the
lowest start. This is genomic order, not a reconstruction of trans-splicing.
A span crossing the origin has an end greater than the replicon length.
The intervals column gives each physical segment within the replicon.
Multiple copies are identified by their physical locus IDs. Compare their
signed neighbors and homology assignments when assessing copy identity.

On a circle the nearest loci wrap across the origin. At most one offset is
reported per other locus, with an evenly distant opposite locus assigned
downstream. The actual upstream and downstream counts are reported separately.
If either count falls short of the requested window, the two sides together
must include every other known locus on that circle. For example, with four
loci and a window of two, the opposite locus takes rank +2 and the only
upstream rank is -1.

Tables containing circular positions use context schema 2, which adds
`circular_length`; the command continues to read and write schema 1 for
ordinary linear neighborhoods.

## FractBias compatibility

The LOCUSKIT distribution includes the kffractbias Python package and legacy
command. Use locuskit fractbias with the existing subcommands and options.
Applications that inspect the old distribution metadata can install the
metadata-only project under compat/kffractbias alongside LOCUSKIT. In a migration
environment, remove the previous full kffractbias distribution before installing
LOCUSKIT and its metadata shim so that a single wheel owns the Python files.
The [FractBias user guide](fractbias.md) describes the analyses and citation.
