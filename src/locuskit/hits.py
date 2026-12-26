"""Cluster similarity hits for the genes observed in a family neighborhood."""

from __future__ import annotations

import sqlite3
from collections import defaultdict
from collections.abc import Iterable, Iterator
from contextlib import closing
from pathlib import Path

from .tables import _input_lines, evalue, identifier, open_text

GeneKey = tuple[str, str]
GroupMap = dict[GeneKey, tuple[str, int]]


def _read_hits(path: Path) -> Iterator[tuple[int, str, str, float]]:
    with open_text(path) as stream:
        for line_number, line in enumerate(_input_lines(path, stream), 1):
            if line.isspace():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 3:
                raise ValueError(f"{path}:{line_number}: expected qseqid, sseqid and evalue")
            a, b, value = fields
            try:
                a = identifier(a, "qseqid")
                b = identifier(b, "sseqid")
                score = evalue(value, "hit evalue")
            except ValueError as error:
                raise ValueError(f"{path}:{line_number}: {error}") from error
            yield line_number, a, b, score


def _genes_by_id(source: Path, neighbors: set[GeneKey]) -> dict[str, GeneKey]:
    by_id: dict[str, GeneKey] = {}
    for key in sorted(neighbors):
        gene = key[1]
        if gene in by_id:
            raise ValueError(f"{source}: hit format needs unique sequence IDs, repeated {gene!r}")
        by_id[gene] = key
    return by_id


def _components(
    by_id: dict[str, GeneKey], parent: dict[str, str], edges: Iterable[tuple[str, str]]
) -> GroupMap:
    def root(gene: str) -> str:
        while parent[gene] != gene:
            parent[gene] = parent[parent[gene]]
            gene = parent[gene]
        return gene

    for a, b in edges:
        aa, bb = sorted((root(a), root(b)))
        if aa != bb:
            parent[bb] = aa
    components: dict[str, list[str]] = defaultdict(list)
    for gene in sorted(parent):
        components[root(gene)].append(gene)
    ordered = sorted(components.values(), key=lambda genes: (-len(genes), genes[0]))
    return {
        by_id[gene]: (f"SG{index:06d}", len(genes))
        for index, genes in enumerate(ordered, 1)
        for gene in genes
    }


def groups_from_hits(
    path: Path, neighbors: set[GeneKey], cutoff: float, *, searched: set[str] | None = None
) -> GroupMap:
    """Cluster observed neighbors using headerless DIAMOND qseqid/sseqid/evalue."""
    by_id = _genes_by_id(path, neighbors)
    parent = {gene: gene for gene in (searched or ())}

    def edges() -> Iterator[tuple[str, str]]:
        for line_number, a, b, score in _read_hits(path):
            if searched is None:
                for endpoint in (a, b):
                    if endpoint in by_id:
                        parent.setdefault(endpoint, endpoint)
            elif a not in searched or b not in searched:
                raise ValueError(
                    f"{path}:{line_number}: DIAMOND returned an unexpected sequence ID"
                )
            if score <= cutoff and a in parent and b in parent:
                yield a, b

    return _components(by_id, parent, edges())


def index_hits(source: Path, index: Path, wanted: set[str], cutoff: float) -> None:
    """Validate the shared input once and store the part relevant to the batch."""
    # Keep first-seen order for locality when the input is already sorted by ID.
    observed: dict[str, None] = {}

    def edges() -> Iterator[tuple[str, str]]:
        for _, a, b, score in _read_hits(source):
            keep_a = a in wanted
            keep_b = b in wanted
            if keep_a:
                observed[a] = None
            if keep_b:
                observed[b] = None
            if keep_a and keep_b and a != b and score <= cutoff:
                yield (a, b) if a < b else (b, a)

    with closing(sqlite3.connect(index)) as db, db:
        db.execute("CREATE TABLE observed (gene TEXT PRIMARY KEY) WITHOUT ROWID")
        db.execute("CREATE TABLE edge (a TEXT, b TEXT, PRIMARY KEY (a, b)) WITHOUT ROWID")
        db.executemany("INSERT OR IGNORE INTO edge VALUES (?, ?)", edges())
        db.executemany("INSERT INTO observed VALUES (?)", ((gene,) for gene in observed))


def _family_edges(db: sqlite3.Connection, parent: dict[str, str]) -> Iterator[tuple[str, str]]:
    """Read at most a family-sized prefix of each endpoint's ordered edges."""
    for a in parent:
        rows = db.execute("SELECT b FROM edge WHERE a = ? ORDER BY b", (a,)).fetchmany(len(parent))
        for (b,) in rows:
            if b in parent:
                yield a, b
        if len(rows) < len(parent):
            continue
        # A shared endpoint may have many more hits outside this family.
        last = rows[-1][0]
        for b in parent:
            if b <= last:
                continue
            if db.execute("SELECT 1 FROM edge WHERE a = ? AND b = ?", (a, b)).fetchone():
                yield a, b


def groups_from_index(index: Path, source: Path, neighbors: set[GeneKey]) -> GroupMap:
    by_id = _genes_by_id(source, neighbors)
    with closing(sqlite3.connect(index)) as db, db:
        # Keep the family's lookups in one read transaction.
        db.execute("BEGIN")
        parent = {
            gene: gene
            for gene in by_id
            if db.execute("SELECT 1 FROM observed WHERE gene = ?", (gene,)).fetchone()
        }
        return _components(by_id, parent, _family_edges(db, parent))
