![LOCUSKIT. Genomic neighborhoods and synteny analysis. On each genome track, introns connect exons across adjacent letters. Synteny ribbons join the tracks.](docs/assets/locuskit-banner.png)

[![Tests](https://github.com/kfuku52/locuskit/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/kfuku52/locuskit/actions/workflows/tests.yml)

LOCUSKIT extracts genomic loci and strand-aware gene neighborhoods, converts
GeneGalleon tree-plot synteny tables, and runs FractBias analyses of gene
retention and fractionation after genome duplication.

## Install from source

On Linux or macOS, use Python 3.11 or newer.

```bash
git clone https://github.com/kfuku52/locuskit.git
cd locuskit
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
locuskit --version
```

The base installation has no third-party Python runtime dependencies. Use
`python -m pip install '.[plot]'` for FractBias plots or
`python -m pip install '.[compare]'` for JCVI comparisons. The
[FractBias guide](docs/fractbias.md#installation) lists the external aligners
required for end-to-end comparison.

## Try a gene neighborhood

From the checkout root, find the nearest upstream and downstream genes in the
[synthetic alpha and beta inputs](examples/neighborhoods). The base installation
is enough. The commands write to a temporary directory.

```bash
work=$(mktemp -d)
locuskit loci --manifest_tsv examples/neighborhoods/genomes.tsv --out_file "$work/loci.tsv"
locuskit neighbors --loci_tsv "$work/loci.tsv" --focal_tsv examples/neighborhoods/mapping.tsv \
  --groups_tsv examples/neighborhoods/groups.tsv --window 1 --out_file "$work/family.context.tsv"
locuskit validate --in_file "$work/family.context.tsv" --focal_tsv examples/neighborhoods/mapping.tsv
```

Validation reports two focal records and four neighbor records. In
`$work/loci.tsv`, `beta_right` follows `beta_focal` in coordinate order.
In `$work/family.context.tsv` it is upstream (`offset=-1`) because
`beta_focal` is on the reverse strand.
[Check both tables against the worked example](docs/neighborhoods.md#read-the-quick-start-tables).

| Task | Guide |
| --- | --- |
| Prepare loci or add groups from a table, DIAMOND hits or proteins | [Neighborhood inputs](docs/neighborhoods.md#generate-and-validate) |
| Extract neighbors across the origin of a plastid or mitochondrion | [Circular organelle genomes](docs/neighborhoods.md#circular-organelle-genomes) |
| Convert to or from the GeneGalleon tree-plot TSV | [GeneGalleon interchange](docs/neighborhoods.md#use-existing-genegalleon-output) |
| Run FractBias or migrate an existing `kffractbias` workflow | [FractBias user guide](docs/fractbias.md) |
| Reproduce retention profiles from bundled BED and anchors | [Minimal FractBias example](examples/minimal/README.md) |
| Compare two annotations or a genome to itself | [Synthetic annotation tutorial](examples/annotations/README.md) |
| Compare copy profiles across analyses with `report` | [Comparison reports](docs/comparison.md) |
| Find additional examples, methods, and troubleshooting | [Documentation index](docs/README.md) |

## FractBias example

`locuskit fractbias` and the compatibility command `kffractbias` run the same
analysis. The synthetic example shows sliding-window retention on two query
chromosomes. [Reproduce the retention and comparison plots](examples/plots/README.md).

Add `--gzip` to `calculate`, `compare`, `selfcompare` or `report` to write
[`.tsv.gz` results](docs/fractbias.md#outputs). Both commands write plain
TSVs by default. Try the bundled data without plotting dependencies.

```bash
work=$(mktemp -d)
locuskit fractbias calculate --synteny examples/minimal/pairs.anchors \
  --target-bed examples/minimal/target.bed --query-bed examples/minimal/query.bed \
  --window-size 2 --output-dir "$work" --prefix minimal --gzip --no-plot
```

![Sliding-window retention profiles for two synthetic query chromosomes](examples/plots/retention.png)

## Cite and contribute

Cite LOCUSKIT using [CITATION.cff](CITATION.cff). For FractBias analyses, also
cite the [original FractBias paper](https://doi.org/10.1093/bioinformatics/btw666).

LOCUSKIT uses the [MIT License](LICENSE), which retains the
original FractBias copyright. See [Contributing](CONTRIBUTING.md), the
[Changelog](CHANGELOG.md), and the [Security policy](SECURITY.md).
