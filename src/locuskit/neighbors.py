"""Extract local neighborhoods with optional precomputed homology evidence."""

from __future__ import annotations

import subprocess
import tempfile
from collections import Counter, deque
from collections.abc import Iterable, Iterator
from concurrent.futures import Future, ThreadPoolExecutor
from contextlib import ExitStack, nullcontext
from dataclasses import replace
from functools import partial
from pathlib import Path

from .context import ContextRow, positioned, write_context
from .hits import GeneKey, GroupMap, groups_from_index, index_hits
from .hits import groups_from_hits as groups_from_hits
from .loci import Locus, read_focals, read_loci
from .proteins import select_proteins as select_proteins
from .tables import file_identity, identifier, plan_output, read_table

PositionIndex = dict[GeneKey, tuple[list[Locus], int]]


def _index(loci: list[Locus], wanted: set[GeneKey]) -> tuple[PositionIndex, set[str]]:
    annotated_species: set[str] = set()
    contigs: dict[tuple[str, str], list[Locus]] = {}
    for locus in loci:
        annotated_species.add(locus.species_id)
        if (locus.species_id, locus.gene_id) in wanted:
            contigs[locus.species_id, locus.seqid] = []
    # Include every neighbor on a focal contig, even those preceding the focal in the file.
    for locus in loci:
        contig = contigs.get((locus.species_id, locus.seqid))
        if contig is not None:
            contig.append(locus)
    positions: PositionIndex = {}
    for contig in contigs.values():
        contig.sort(key=lambda loc: (loc.start, loc.end, loc.gene_id))
        for index, locus in enumerate(contig):
            key = locus.species_id, locus.gene_id
            if key in wanted:
                positions[key] = contig, index
    return positions, annotated_species


def extract(
    focals: dict[str, str],
    loci: list[Locus],
    window: int,
    *,
    index_data: tuple[PositionIndex, set[str]] | None = None,
) -> list[ContextRow]:
    if window < 1:
        raise ValueError("Window must be a positive integer")
    positions, annotated_species = (
        index_data
        if index_data is not None
        else _index(loci, {(species, gene) for gene, species in focals.items()})
    )
    result: list[ContextRow] = []
    for gene, species in sorted(focals.items()):
        position = positions.get((species, gene))
        if position is None:
            status = "locus_missing" if species in annotated_species else "annotation_missing"
            result.append(ContextRow("focal", gene, species, window=window, status=status))
            continue
        contig, index = position
        focal = positioned("focal", gene, contig[index])
        if focal.strand not in {"+", "-"}:
            result.append(replace(focal, window=window, status="orientation_unknown"))
            continue
        up, down, neighbors = _neighborhood(contig, index, window)
        result.append(
            replace(
                focal,
                window=window,
                status="observed",
                observed_upstream=up,
                observed_downstream=down,
            )
        )
        for offset, neighbor in neighbors:
            result.append(
                replace(
                    positioned("neighbor", gene, neighbor),
                    offset=offset,
                    neighbor_id=neighbor.gene_id,
                )
            )
    return result


def _neighborhood(
    contig: list[Locus], index: int, window: int
) -> tuple[int, int, Iterator[tuple[int, Locus]]]:
    focal = contig[index]
    sign = 1 if focal.strand == "+" else -1
    if focal.circular_length is not None:
        up, down = min(window, (len(contig) - 1) // 2), min(window, len(contig) // 2)
    else:
        left, right = min(window, index), min(window, len(contig) - index - 1)
        up, down = (left, right) if sign == 1 else (right, left)
    return (
        up,
        down,
        (
            (offset, contig[(index + sign * offset) % len(contig)])
            for offset in range(-up, down + 1)
            if offset
        ),
    )


def read_groups(path: Path) -> GroupMap:
    assignments: dict[GeneKey, str] = {}
    for row in read_table(path, ("species_id", "gene_id", "group_id")):
        key = identifier(row["species_id"], "species_id"), identifier(row["gene_id"], "gene_id")
        if key in assignments:
            raise ValueError(f"{path}: repeated homology assignment for {key}")
        assignments[key] = identifier(row["group_id"], "group_id")
    counts = Counter(assignments.values())
    return {key: (group, counts[group]) for key, group in assignments.items()}


def groups_from_proteins(
    source: Path, neighbors: set[GeneKey], cutoff: float, threads: int
) -> GroupMap:
    with tempfile.TemporaryDirectory(prefix="locuskit-diamond-") as temp:
        directory = Path(temp)
        proteins = directory / "neighbors.faa"
        selected = select_proteins(source, proteins, {gene for _, gene in neighbors})
        hits = directory / "hits.tsv"
        if len(selected) < 2:
            hits.touch()
        else:
            database = directory / "neighbors"
            commands = [
                [
                    "diamond",
                    "makedb",
                    "--in",
                    str(proteins),
                    "--db",
                    str(database),
                    "--threads",
                    str(threads),
                ],
                [
                    "diamond",
                    "blastp",
                    "--query",
                    str(proteins),
                    "--db",
                    str(database),
                    "--out",
                    str(hits),
                    "--outfmt",
                    "6",
                    "qseqid",
                    "sseqid",
                    "evalue",
                    "--evalue",
                    str(cutoff),
                    "--max-target-seqs",
                    "2000",
                    "--threads",
                    str(threads),
                ],
            ]
            for command in commands:
                result = subprocess.run(
                    command, capture_output=True, encoding="utf-8", errors="replace", check=False
                )
                if result.returncode:
                    raise ValueError(f"DIAMOND {command[1]} failed: {result.stderr.strip()}")
        return groups_from_hits(hits, neighbors, cutoff, searched=selected)


def build_context(
    focal_path: Path,
    locus_path: Path,
    output: Path,
    window: int,
    groups: Path | None = None,
    hits: Path | None = None,
    cutoff: float | None = None,
    proteins: Path | None = None,
    threads: int = 1,
    *,
    require_protein_match: bool = False,
) -> None:
    sources = _homology_inputs(groups, hits, cutoff, proteins, threads, require_protein_match)
    focals = read_focals(focal_path)
    # Raw hit endpoints omit species, so collision checking needs all loci.
    species = None if hits is not None or proteins is not None else set(focals.values())
    loci = read_loci(locus_path, species)
    rows = _family_context(
        focals,
        loci,
        window,
        groups,
        hits,
        cutoff,
        proteins,
        threads,
        require_protein_match=require_protein_match,
    )
    write_context(output, rows, [focal_path, locus_path, *sources])


def _homology_inputs(
    groups: Path | None,
    hits: Path | None,
    cutoff: float | None,
    proteins: Path | None,
    threads: int,
    require_protein_match: bool,
) -> list[Path]:
    sources = [path for path in (groups, hits, proteins) if path is not None]
    if len(sources) > 1:
        raise ValueError("Choose one homology input")
    if cutoff is not None and not sources:
        raise ValueError("evalue_cutoff requires a homology input")
    if threads < 1:
        raise ValueError("threads must be positive")
    if proteins is not None and cutoff == 0:
        raise ValueError("DIAMOND evalue_cutoff must be positive")
    if require_protein_match and proteins is None:
        raise ValueError("require_protein_match requires protein_fasta")
    return sources


def _family_context(
    focals: dict[str, str],
    loci: list[Locus],
    window: int,
    groups: Path | None,
    hits: Path | None,
    cutoff: float | None,
    proteins: Path | None,
    threads: int,
    *,
    shared_index: tuple[PositionIndex, set[str]] | None = None,
    duplicate_ids: set[str] | None = None,
    shared_groups: GroupMap | None = None,
    search_proteins: Path | None = None,
    hit_index: Path | None = None,
    require_protein_match: bool = False,
) -> list[ContextRow]:
    rows = extract(focals, loci, window, index_data=shared_index)
    assignments: GroupMap = {}
    method = ""
    if groups is not None:
        assignments = read_groups(groups) if shared_groups is None else shared_groups
        method = "provided_groups"
    elif hits is not None or proteins is not None:
        if cutoff is None:
            cutoff = 0.01
        keys = {(row.species_id, row.neighbor_id) for row in rows if row.record_type == "neighbor"}
        selected = {gene for _, gene in keys}
        if duplicate_ids is None:
            counts = Counter(loc.gene_id for loc in loci if loc.gene_id in selected)
            duplicate_ids = {gene for gene, count in counts.items() if count > 1}
        conflicts = sorted(selected & duplicate_ids)
        if conflicts:
            raise ValueError(
                f"{hits or proteins}: repeated sequence ID across species: {conflicts[0]!r}"
            )
        if hits is not None:
            if hit_index is None:
                assignments = groups_from_hits(hits, keys, cutoff)
            else:
                assignments = groups_from_index(hit_index, hits, keys)
            method = "similarity_hits"
        else:
            assert proteins is not None
            assignments = groups_from_proteins(search_proteins or proteins, keys, cutoff, threads)
            if require_protein_match and keys and not assignments:
                raise ValueError(
                    f"{proteins}: no FASTA IDs match {len(keys)} annotated neighbors "
                    f"in the family containing {min(focals)!r}"
                )
            method = "diamond"
    if method:
        for i, row in enumerate(rows):
            group, size = assignments.get((row.species_id, row.neighbor_id), ("", None))
            rows[i] = replace(
                row, group_id=group, group_size=size, evalue_cutoff=cutoff, group_method=method
            )
    return rows


def _check_batch_outputs(outputs: list[Path], inputs: list[Path]) -> None:
    identities = {file_identity(path) for path in inputs}
    with ExitStack() as stack:
        probes: dict[tuple[int, int], Path] = {}

        def probe(path: Path) -> Path:
            # Ask the destination filesystem to compare names even if neither exists yet.
            parent = next(p for p in path.parents if p.exists())
            stat = parent.stat()
            key = stat.st_dev, stat.st_ino
            if key not in probes:
                probes[key] = Path(stack.enter_context(tempfile.TemporaryDirectory(dir=parent)))
            return probes[key] / path.relative_to(parent)

        for output in outputs:
            try:
                destination, missing = plan_output(output)
                for directory in missing:
                    probe(directory).mkdir(exist_ok=True)
                identity = file_identity(destination, output=True)
                if identity is None:
                    probe(destination).touch(exist_ok=False)
                elif identity in identities:
                    raise ValueError(
                        f"Neighborhood output aliases another output or an input: {output}"
                    )
                else:
                    identities.add(identity)
            except (FileExistsError, NotADirectoryError) as exc:
                raise ValueError(f"Conflicting neighborhood output path: {output}") from exc


def _batch_neighbor_ids(
    positions: PositionIndex,
    window: int,
) -> set[str]:
    return {
        neighbor.gene_id
        for contig, index in positions.values()
        if contig[index].strand in {"+", "-"}
        for _, neighbor in _neighborhood(contig, index, window)[2]
    }


def build_batch(
    manifest: Path,
    locus_path: Path,
    window: int,
    groups: Path | None = None,
    hits: Path | None = None,
    cutoff: float | None = None,
    proteins: Path | None = None,
    threads: int = 1,
    *,
    jobs: int = 1,
    require_protein_match: bool = False,
) -> None:
    """Write independent neighborhood tables using one shared locus read."""
    if jobs < 1:
        raise ValueError("jobs must be positive")
    if window < 1:
        raise ValueError("Window must be a positive integer")
    sources = _homology_inputs(groups, hits, cutoff, proteins, threads, require_protein_match)
    tasks: list[tuple[Path, Path]] = []
    for row in read_table(manifest, ("focal_tsv", "out_file")):
        if not row["focal_tsv"] or not row["out_file"]:
            raise ValueError(f"{manifest}: expected focal_tsv and out_file paths")
        tasks.append((manifest.parent / row["focal_tsv"], manifest.parent / row["out_file"]))
    if not tasks:
        raise ValueError(f"{manifest}: no neighborhood jobs")
    shared = [manifest, locus_path, *sources]
    _check_batch_outputs([output for _, output in tasks], [*shared, *(f for f, _ in tasks)])
    mappings = [read_focals(focal_path) for focal_path, _ in tasks]
    species = None
    if hits is None and proteins is None:
        species = {taxon for mapping in mappings for taxon in mapping.values()}
    loci = read_loci(locus_path, species)
    shared_index = _index(
        loci, {(species, gene) for mapping in mappings for gene, species in mapping.items()}
    )
    shared_groups = read_groups(groups) if groups is not None else None
    workspace = (
        tempfile.TemporaryDirectory(prefix="locuskit-batch-")
        if (proteins is not None or hits is not None) and len(tasks) > 1
        else nullcontext()
    )
    with workspace as temp:
        selected = None
        hit_index = None
        duplicate_ids = None
        if temp is not None:
            wanted = _batch_neighbor_ids(shared_index[0], window)
            counts = Counter(locus.gene_id for locus in loci if locus.gene_id in wanted)
            duplicate_ids = {gene for gene, count in counts.items() if count > 1}
            if hits is not None:
                hit_index = Path(temp) / "hits.sqlite"
                index_hits(hits, hit_index, wanted, 0.01 if cutoff is None else cutoff)
            else:
                assert proteins is not None
                shared_proteins = Path(temp) / "selected.faa"
                try:
                    select_proteins(proteins, shared_proteins, wanted)
                except ValueError:
                    # Report malformed input at its original family, after earlier outputs.
                    pass
                else:
                    selected = shared_proteins
        compute = partial(
            _family_context,
            loci=loci,
            window=window,
            groups=groups,
            hits=hits,
            cutoff=cutoff,
            proteins=proteins,
            threads=threads,
            shared_index=shared_index,
            duplicate_ids=duplicate_ids,
            shared_groups=shared_groups,
            search_proteins=selected,
            hit_index=hit_index,
            require_protein_match=require_protein_match,
        )

        def write_results(results: Iterable[list[ContextRow]]) -> None:
            for (focal_path, output), rows in zip(tasks, results, strict=True):
                write_context(output, rows, [focal_path, *shared])

        def parallel_results(pool: ThreadPoolExecutor) -> Iterator[list[ContextRow]]:
            pending: deque[Future[list[ContextRow]]] = deque()
            for mapping in mappings:
                if len(pending) == jobs:
                    # Refill only after write_results has published the oldest result.
                    yield pending.popleft().result()
                pending.append(pool.submit(compute, mapping))
            while pending:
                yield pending.popleft().result()

        if jobs == 1 or len(tasks) == 1:
            write_results(map(compute, mappings))
        else:
            with ThreadPoolExecutor(max_workers=min(jobs, len(tasks))) as pool:
                write_results(parallel_results(pool))
