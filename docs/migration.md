# Updating an older checkout

Comparison plots now keep a sequence/copy colour fixed across reference panels
and extend categorical colours beyond ten series. These visual corrections do
not change retention calculations or TSV schemas. The optional publication
settings and resolved colour metadata are documented in
[comparison styles](comparison.md#publication-styles-and-stable-series-colours).
The all-reference PDF still defaults to expected-copy normalisation; select
`all_profiles_scale: "raw"` for summed percentages.

The LOCUSKIT `main` branch uses a `.dev` version for development snapshots.
Historical 0.1.3 and 0.1.4 were untagged milestones; different commits could
report the same version while implementing different behavior. The
[changelog](../CHANGELOG.md) describes those milestones without presenting them
as published releases. Tagged releases, when published, use `vX.Y.Z`.

Keep the old input files, output files, summary JSON, command, and dependency
environment before changing an analysis. Record the exact old commit as well
as the displayed package version. To record the source revision of a checkout:

```bash
git rev-parse HEAD
kffractbias version
```

For uv without activation, use `uv run --no-sync kffractbias version`.
Save the matching `uv.lock` and external aligner versions. Summary JSON records
package/tool versions and input hashes. New summaries also include
`runtime.source`: the package's import-time Git revision/dirty state, when
available, plus a Python-source fingerprint that also works without Git.
Earlier summaries lack this field. See the [source identity reference](formats.md#source-identity)
for what the fingerprint covers and why an installed wheel's Git fields are null.

| Older behavior or assumption | Current behavior and migration |
| --- | --- |
| FractBias result tables always end in `.tsv` | Plain output remains the default. With [`--gzip`](fractbias.md#outputs), verify the stored bytes against `output_sha256` before reading `.tsv.gz` as gzip text. |
| Python 3.9+ in the old metadata | Use Python 3.11+ on Linux/macOS with a local POSIX output filesystem. |
| JCVI and matplotlib installed as base dependencies | Select plot or compare/all extras as described in the [README](../README.md). Base calculate needs `--no-plot`. |
| The same gene IDs used in two genomes | Pairwise IDs must be disjoint. Prefix IDs consistently in each genome's FASTA/GFF/BED/anchors; do not rename only one file. |
| Gene IDs starting with `#` or containing whitespace, control characters, semicolons, or double pipes | These IDs are now rejected before analysis. Rename them consistently in FASTA/GFF/BED/anchors to avoid comment and delimiter ambiguity. |
| `validate` success treated as pairwise readiness | Add `--pairwise` to check disjoint selected IDs. Mapping-only validation still permits self-comparison inputs. |
| Partial CDS-to-annotation mapping accepted | Mapping defaults to 100%. Inspect the missing IDs first; use an explicit minimum fraction only if loss is intentional. |
| Multiple transcript IDs counted as independent genes | Choose representative input or `--isoform-policy longest`; use `all` only when identifier-level counting is intended. |
| GTF attribute values split at commas or decoded as GFF3 values | GTF quoted values now remain literal, including `,`, `=`, and percent sequences. Regenerate prepared inputs and anchors if earlier mapping selected the wrong identifiers. Malformed attributes now fail with a source line. |
| A GTF gene_id followed as though it were another transcript_id | Gene and transcript namespaces remain separate. Regenerate comparisons if this previously merged independent loci or removed a representative under `longest`. |
| Empty sequence names, arbitrary strand values, or opposite-strand segments silently accepted | Correct the annotation/BED fields. Unknown `?` is normalized to `.`, and conflicting known strands for one mapped ID are rejected. |
| Blank or comma-only sequence options could silently select all sequences | Omit the option to leave an axis unrestricted, or supply at least one name. Check the selected sequences in old summaries if a script passed a blank value. |
| Malformed synteny rows silently skipped | Every data row must have valid structure and resolve to the supplied BEDs, even if its sequence is later excluded. |
| Native JCVI self filtering and quota behavior | The chromosome-aware adapter fixes interchromosomal filtering and shares self depth constraints across both axes. Regenerate old self anchors to obtain these corrections. |
| Overlapping arms of one self block counted once | Both arms now count toward depth in their shared interval. Regenerate self anchors; depth 1 rejects such blocks. |
| A self depth must be assumed before inspecting raw coverage | `--screening none` without `--depth` retains all lifted self blocks. Both modes publish prequota block/depth audits; these are not ploidy or WGD estimates. |
| Native BLAST search-task defaults | BLAST searches explicitly use `blastn`; overrides are recorded. Regenerate anchors if the old task missed divergent matches. |
| One PNG represents the entire analysis | PNG shows only the first PDF page. Use the PDF for every chromosome/query panel. |
| Legacy Python 2 scripts, notebooks, and bundled biological datasets in the checkout | They remain in [the pre-removal Git tree](https://github.com/kfuku52/kfFractBias/tree/af8130640d3d097b8038b291b9dd40e6a6d5050e). Current examples use small synthetic data. |

Schema version 3 is described in [formats](formats.md). Downstream programs
should inspect `schema_version`, use column/key names, and distinguish input,
selected, and analyzed counts. Do not infer genomic coordinates from ranks or
assume ranks are stable when changing the denominator or sequence selection.

Use a new result prefix while comparing old and new runs. Compare parameters,
counting units, selected sequence sets, and anchor provenance before attributing
retention changes to biology. Different isoform choices, anchors, or denominator
filters can intentionally change results.

Retained pairwise anchors can be reused with `calculate`; retained self anchors
require `calculate --self` and the same BED on both axes. That reuse changes
profiling only. It cannot repair anchors lost or incorrectly selected by an
older aligner, self filter, or quota stage. See the reuse commands in the
[FractBias output guide](fractbias.md#outputs) and [calculation rules](methods.md).

## Independent reports in 0.2.0.dev7

`report --comparison-scope pairwise` is an opt-in schema-2 report. Existing
shared reports keep schema 1, their columns, and numerical behavior. Consumers
of pairwise reports must read per-analysis counts and `callable_genes`; see
[comparison reports](comparison.md#independent-pairwise-reports).

When rerunning reports with partial coverage, windows exactly at the requested
callable fraction now pass the inclusive threshold. Earlier versions could
drop such windows through floating-point rounding. All reference BEDs must
agree across the full genome even when only selected chromosomes are reported.
