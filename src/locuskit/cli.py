"""Command line for LOCUSKIT and the inherited FractBias commands."""

from __future__ import annotations

import argparse
import csv
import sys
import zlib
from collections.abc import Sequence
from pathlib import Path

from . import __version__

_CONTEXT_INPUT = "LOCUSKIT context TSV (v1 or v2)"


def _neighborhood_options(command: argparse.ArgumentParser) -> None:
    command.add_argument(
        "--loci_tsv",
        required=True,
        type=Path,
        help="Loci TSV as written by 'locuskit loci' (1-based inclusive coordinates)",
    )
    command.add_argument(
        "--window",
        default=5,
        type=int,
        help="Maximum loci per side (default %(default)s). Ranks follow the focal strand "
        "(-1 upstream, +1 downstream).",
    )
    homology = command.add_mutually_exclusive_group()
    homology.add_argument(
        "--groups_tsv", type=Path, help="Headered TSV with species_id, gene_id and group_id"
    )
    homology.add_argument(
        "--hits_tsv", type=Path, help="Headerless DIAMOND TSV (qseqid, sseqid, evalue)"
    )
    homology.add_argument(
        "--protein_fasta", type=Path, help="Run DIAMOND on neighbor proteins matched by gene_id"
    )
    command.add_argument(
        "--require_protein_match",
        action="store_true",
        help="With --protein_fasta, require at least one matching FASTA ID per family "
        "with annotated neighbors.",
    )
    command.add_argument(
        "--threads", type=int, default=1, help="Threads per DIAMOND search (default %(default)s)"
    )
    command.add_argument(
        "--evalue_cutoff",
        help="Maximum E-value for hits or FASTA (default 0.01). Use a positive value for "
        "FASTA. With --groups_tsv, record the cutoff without filtering.",
    )


def parser() -> argparse.ArgumentParser:
    root = argparse.ArgumentParser(
        prog="locuskit",
        description="LOCUSKIT: genomic neighborhoods, collinearity and fractionation analysis.",
    )
    root.add_argument("--version", action="version", version=f"LOCUSKIT {__version__}")
    commands = root.add_subparsers(dest="command", required=True)

    loci = commands.add_parser("loci", help="Export ordered loci from a genome annotation manifest")
    loci.add_argument(
        "--manifest_tsv",
        required=True,
        type=Path,
        help="Genome TSV with species_id, assembly_id and gff (paths relative to manifest). "
        "Optional feature and attribute default to gene and ID.",
    )
    loci.add_argument(
        "--replicons_tsv",
        type=Path,
        help="Contig TSV with species_id, assembly_id, seqid, topology (linear or circular) "
        "and length in bases. Contigs default to linear.",
    )
    loci.add_argument(
        "--aliases_tsv", type=Path, help="TSV mapping locus_id to gene_id within each species_id"
    )
    loci.add_argument(
        "--out_file", required=True, type=Path, help="Write ordered loci TSV (1-based, inclusive)"
    )

    proteins = commands.add_parser("map-proteins", help="Select proteins and name them by gene ID")
    proteins.add_argument(
        "--protein_fasta",
        required=True,
        action="append",
        type=Path,
        help="Input protein FASTA (plain or .gz, repeatable)",
    )
    proteins.add_argument(
        "--aliases_tsv",
        required=True,
        type=Path,
        help="One-to-one TSV mapping protein_id to gene_id. Each selected protein must occur once.",
    )
    proteins.add_argument(
        "--out_file",
        required=True,
        type=Path,
        help="Write selected proteins as FASTA with gene_id headers",
    )

    neighbors = commands.add_parser("neighbors", help="Build a versioned family neighborhood table")
    neighbors.add_argument(
        "--focal_tsv",
        required=True,
        type=Path,
        help="Focal mapping TSV with gene and species columns",
    )
    neighbors.add_argument(
        "--out_file", required=True, type=Path, help="Write a versioned LOCUSKIT context TSV"
    )
    _neighborhood_options(neighbors)

    batch = commands.add_parser(
        "neighbors-batch", help="Build neighborhood tables from a job manifest"
    )
    batch.add_argument(
        "--manifest_tsv",
        required=True,
        type=Path,
        help="Job TSV with focal_tsv and out_file paths relative to the manifest. "
        "Each focal TSV maps gene to species.",
    )
    batch.add_argument(
        "--jobs", type=int, default=1, help="Concurrent family jobs (default %(default)s)"
    )
    _neighborhood_options(batch)

    validate = commands.add_parser("validate", help="Check a versioned family neighborhood table")
    validate.add_argument("--in_file", required=True, type=Path, help=_CONTEXT_INPUT)
    validate.add_argument(
        "--focal_tsv",
        type=Path,
        help="Check focal IDs and species for an exact match to this mapping TSV (gene, species)",
    )

    importer = commands.add_parser(
        "import-legacy", help="Import the GeneGalleon tree_plot synteny TSV"
    )
    importer.add_argument(
        "--in_file",
        required=True,
        type=Path,
        help="GeneGalleon tree_plot TSV with optional evalue_cutoff",
    )
    importer.add_argument(
        "--focal_tsv",
        type=Path,
        help="Mapping TSV (gene, species) required for missing species. "
        "Also adds absent focal genes.",
    )
    importer.add_argument(
        "--out_file",
        required=True,
        type=Path,
        help="Write context TSV with legacy_unknown focal status. "
        "Coordinates, window and coverage stay blank.",
    )

    exporter = commands.add_parser(
        "export-legacy", help="Export the GeneGalleon tree_plot synteny TSV"
    )
    exporter.add_argument("--in_file", required=True, type=Path, help=_CONTEXT_INPUT)
    exporter.add_argument(
        "--out_file",
        required=True,
        type=Path,
        help="GeneGalleon tree_plot TSV of grouped neighbors only. "
        "Omits focal rows, coordinates, window and coverage.",
    )

    commands.add_parser("fractbias", help="Run the kfFractBias comparison and retention commands")
    return root


def main(argv: Sequence[str] | None = None) -> int:
    arguments = list(sys.argv[1:] if argv is None else argv)
    if arguments and arguments[0] == "fractbias":
        from kffractbias.cli import main as fractbias

        return fractbias(arguments[1:])
    args = parser().parse_args(arguments)
    try:
        if args.command == "loci":
            from .loci import extract_loci

            extract_loci(args.manifest_tsv, args.out_file, args.aliases_tsv, args.replicons_tsv)
        elif args.command == "map-proteins":
            from .proteins import map_proteins

            map_proteins(args.protein_fasta, args.aliases_tsv, args.out_file)
        elif args.command in {"neighbors", "neighbors-batch"}:
            from .neighbors import build_batch, build_context
            from .tables import evalue

            cutoff = (
                evalue(args.evalue_cutoff, "evalue_cutoff")
                if args.evalue_cutoff is not None
                else None
            )
            options = (
                args.window,
                args.groups_tsv,
                args.hits_tsv,
                cutoff,
                args.protein_fasta,
                args.threads,
            )
            if args.command == "neighbors":
                build_context(
                    args.focal_tsv,
                    args.loci_tsv,
                    args.out_file,
                    *options,
                    require_protein_match=args.require_protein_match,
                )
            else:
                build_batch(
                    args.manifest_tsv,
                    args.loci_tsv,
                    *options,
                    jobs=args.jobs,
                    require_protein_match=args.require_protein_match,
                )
        elif args.command == "validate":
            from .context import read_versioned_context
            from .loci import read_focals

            mapping = read_focals(args.focal_tsv) if args.focal_tsv else None
            version, rows = read_versioned_context(args.in_file, mapping)
            count = sum(row.record_type == "focal" for row in rows)
            print(
                f"LOCUSKIT context v{version}: {count} focal records, {len(rows) - count} neighbor records"
            )
        elif args.command == "import-legacy":
            from .legacy import import_legacy

            import_legacy(args.in_file, args.out_file, args.focal_tsv)
        else:
            from .legacy import export_legacy

            export_legacy(args.in_file, args.out_file)
    except (OSError, ValueError, EOFError, csv.Error, zlib.error) as error:
        print(f"locuskit: {error}", file=sys.stderr)
        return 2
    return 0
