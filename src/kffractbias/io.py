from __future__ import annotations

import errno
import gzip
import hashlib
import os
import re
import shlex
import stat
import zlib
from collections import defaultdict
from collections.abc import Iterable, Iterator
from contextlib import contextmanager
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import TextIO
from urllib.parse import unquote

from locuskit.tables import open_output


@dataclass(frozen=True)
class Gene:
    seqid: str
    start: int
    end: int
    gene_id: str
    strand: str = "."


@dataclass(frozen=True)
class AnnotationMapping:
    feature: str
    attribute: str
    genes: tuple[Gene, ...]
    fasta_gene_count: int
    matched_gene_count: int
    locus_by_id: dict[str, str] = field(default_factory=dict)
    isoform_policy: str = "error"
    collapsed_isoform_count: int = 0
    unresolved_locus_count: int = 0

    def metadata(self) -> dict[str, str | int]:
        return {
            "feature": self.feature,
            "attribute": self.attribute,
            "fasta_gene_count": self.fasta_gene_count,
            "matched_gene_count": self.matched_gene_count,
            "selected_gene_count": len(self.genes),
            "isoform_policy": self.isoform_policy,
            "collapsed_isoform_count": self.collapsed_isoform_count,
            "unresolved_locus_count": self.unresolved_locus_count,
            "counting_unit": "mapped_identifier"
            if self.isoform_policy == "all"
            else (
                "representative_per_known_locus"
                if self.unresolved_locus_count
                else "representative_per_locus"
            ),
        }


@dataclass(frozen=True)
class SyntenyParseResult:
    pairs: tuple[tuple[str, str], ...]
    record_count: int
    duplicate_pair_count: int


@dataclass(frozen=True)
class _GffRecord:
    seqid: str
    feature: str
    start: int
    end: int
    strand: str
    attributes: dict[str, tuple[str, ...]]
    line_number: int


FEATURE_PRIORITY = ("mRNA", "transcript", "gene", "CDS")
ATTRIBUTE_PRIORITY = (
    "ID",
    "Name",
    "transcript_id",
    "gene_id",
    "protein_id",
    "locus_tag",
    "Parent",
    "coge_fid",
)


def tsv_suffix(compressed: bool) -> str:
    return ".tsv.gz" if compressed else ".tsv"


@contextmanager
def open_text(path: str | Path) -> Iterator[TextIO]:
    path = Path(path)
    try:
        if path.suffix == ".gz":
            with gzip.open(path, "rt", encoding="utf-8") as handle:
                yield handle
        else:
            with path.open("r", encoding="utf-8") as handle:
                yield handle
    except UnicodeDecodeError as exc:
        raise ValueError(f"Invalid UTF-8 in {path}: {exc}") from exc
    except (gzip.BadGzipFile, EOFError, zlib.error) as exc:
        if path.suffix != ".gz":
            raise
        problem = "Truncated" if isinstance(exc, EOFError) else "Invalid"
        raise ValueError(f"{problem} gzip input {path}: {exc}") from exc


def natural_key(value: str) -> tuple[object, ...]:
    parts = tuple(
        int(token) if token.isdecimal() else token.lower() for token in re.split(r"(\d+)", value)
    )
    return parts, value


def resolve_input_file(path: Path, *, allow_missing: bool = False) -> Path:
    """Check the supplied traversal before resolve() can discard a component before '..'."""
    try:
        try:
            info = path.stat()
        except FileNotFoundError:
            if not allow_missing:
                raise
            # Discovery can name future files, but must reach the last '..'.
            for parent in path.parents:
                if parent.name == "..":
                    parent.stat()
                    break
            resolved = path.resolve()
            if resolved.exists():  # A symlink can itself contain a broken traversal.
                raise
            return resolved
        if stat.S_ISREG(info.st_mode):
            return path.resolve(strict=True)
    except (OSError, RuntimeError, ValueError) as exc:
        reason = exc.strerror if isinstance(exc, OSError) else str(exc)
        raise ValueError(f"Cannot access input {path}: {reason}") from exc
    raise ValueError(f"Input must be a regular file: {path}")


def sha256_file(path: str | Path) -> str:
    # A previously checked path can now be a FIFO. Check the descriptor we read.
    with open(
        path, "rb", opener=lambda name, flags: os.open(name, flags | os.O_NONBLOCK)
    ) as handle:
        if not stat.S_ISREG(os.fstat(handle.fileno()).st_mode):
            raise OSError(errno.EINVAL, "Expected a regular file", os.fspath(path))
        return hashlib.file_digest(handle, "sha256").hexdigest()


def validate_gene_identifier(value: str, format_name: str, location: str) -> None:
    if not value:
        raise ValueError(f"Empty {format_name} gene identifier at {location}")
    if (
        value.startswith("#")
        or ";" in value
        or "||" in value
        or any(c.isspace() or ord(c) < 32 or ord(c) == 127 for c in value)
    ):
        raise ValueError(
            f"Invalid {format_name} gene identifier {value!r} at {location}; "
            "identifiers must not start with # or contain whitespace, control characters, ; or ||"
        )


def validate_disjoint_identifiers(
    target_ids: Iterable[str], query_ids: Iterable[str], label: str
) -> None:
    if not isinstance(target_ids, set):
        target_ids = set(target_ids)
    overlapping = target_ids.intersection(query_ids)
    if overlapping:
        examples = ", ".join(sorted(overlapping, key=natural_key)[:10])
        raise ValueError(
            f"Pairwise target and query {label} identifiers must be disjoint; "
            f"found {len(overlapping)} overlapping identifier(s), including: {examples}"
        )


def iter_fasta(path: str | Path) -> Iterator[tuple[str, str, str]]:
    """Validate nucleotide FASTA while retaining at most one sequence record."""
    identifiers: set[str] = set()
    identifier = header = ""
    header_line = 0
    sequence: list[str] = []
    with open_text(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            if line.startswith(">"):
                if identifier:
                    if not sequence:
                        raise ValueError(
                            f"Empty FASTA sequence for {identifier!r} at {path}:{header_line}"
                        )
                    yield identifier, header, "".join(sequence)
                header = line[1:].strip()
                if not header:
                    raise ValueError(f"Empty FASTA identifier at {path}:{line_number}")
                identifier = header.split(None, 1)[0]
                validate_gene_identifier(identifier, "FASTA", f"{path}:{line_number}")
                if identifier in identifiers:
                    raise ValueError(
                        f"Duplicate FASTA identifier {identifier!r} at {path}:{line_number}"
                    )
                identifiers.add(identifier)
                header_line = line_number
                sequence = []
            else:
                if not identifier:
                    raise ValueError(f"Sequence before first FASTA header at {path}:{line_number}")
                bases = "".join(line.split())
                if re.search(r"[^ACGTURYSWKMBDHVNacgturyswkmbdhvn]", bases):
                    raise ValueError(f"Invalid nucleotide FASTA sequence at {path}:{line_number}")
                sequence.append(bases)
    if not identifiers:
        raise ValueError(f"No FASTA records found in {path}")
    if not sequence:
        raise ValueError(f"Empty FASTA sequence for {identifier!r} at {path}:{header_line}")
    yield identifier, header, "".join(sequence)


def read_fasta_ids(path: str | Path) -> set[str]:
    return {identifier for identifier, _header, _sequence in iter_fasta(path)}


def select_isoforms(
    mapping: AnnotationMapping, lengths: dict[str, int], policy: str
) -> AnnotationMapping:
    if policy not in {"error", "longest", "all"}:
        raise ValueError("isoform policy must be 'error', 'longest', or 'all'")
    loci: dict[str, list[Gene]] = defaultdict(list)
    for gene in mapping.genes:
        loci[mapping.locus_by_id.get(gene.gene_id, gene.gene_id)].append(gene)
    duplicated = {locus: genes for locus, genes in loci.items() if len(genes) > 1}
    if duplicated and policy == "error":
        examples = ", ".join(sorted(duplicated, key=natural_key)[:5])
        raise ValueError(
            f"Multiple CDS isoforms map to {len(duplicated)} gene loci ({examples}); use --isoform-policy longest to select one CDS per locus, or all to count identifiers separately"
        )
    selected = mapping.genes
    if policy == "longest":
        for locus, genes in duplicated.items():
            if (
                len({gene.seqid for gene in genes}) > 1
                or len({gene.strand for gene in genes} - {"."}) > 1
            ):
                raise ValueError(
                    f"Isoforms of locus {locus!r} occur on incompatible sequences or strands"
                )
        ids = {
            min(genes, key=lambda gene: (-lengths[gene.gene_id], natural_key(gene.gene_id))).gene_id
            for genes in loci.values()
        }
        selected = tuple(gene for gene in selected if gene.gene_id in ids)
    return replace(
        mapping,
        genes=selected,
        isoform_policy=policy,
        collapsed_isoform_count=len(mapping.genes) - len(selected),
    )


def parse_attributes(value: str) -> dict[str, tuple[str, ...]]:
    parsed: dict[str, list[str]] = defaultdict(list)
    value = value.strip()
    if value in {"", "."}:
        return {}
    if re.match(r"[^\s=;]+=", value):
        for attribute_field in value.strip(";").split(";"):
            attribute_field = attribute_field.strip()
            if not attribute_field:
                continue
            if "=" not in attribute_field:
                raise ValueError("Expected a GFF key=value attribute")
            key, raw = attribute_field.split("=", 1)
            for item in raw.split(","):
                item = unquote(item.strip())
                if item:
                    parsed[key].append(item)
    else:
        # GTF values are quoted scalars, not percent-encoded GFF3 lists.
        lexer = shlex.shlex(value, posix=True, punctuation_chars=";")
        lexer.whitespace_split = True
        lexer.commenters = ""
        tokens = iter(lexer)
        for key in tokens:
            scalar = next(tokens, None)
            if scalar is None:
                raise ValueError(f"Missing GTF attribute value for {key!r}")
            separator = next(tokens, None)
            if separator is not None and separator != ";":
                raise ValueError(f"Expected ';' after GTF attribute {key!r}")
            if scalar:
                parsed[key].append(scalar)
    return {key: tuple(values) for key, values in parsed.items()}


def _validate_seqid(value: str, format_name: str, location: str) -> None:
    if not value.strip():
        raise ValueError(f"Empty {format_name} sequence identifier at {location}")
    if value.startswith("#") or any(
        character.isspace() or ord(character) < 32 or ord(character) == 127 for character in value
    ):
        raise ValueError(f"Invalid {format_name} sequence identifier at {location}")


def _parse_strand(value: str, format_name: str, location: str) -> str:
    if value not in {"+", "-", ".", "?"}:
        raise ValueError(f"Invalid {format_name} strand {value!r} at {location}")
    return "." if value == "?" else value


def _iter_gff(path: str | Path) -> Iterator[_GffRecord]:
    with open_text(path) as handle:
        for line_number, line in enumerate(handle, start=1):
            if line.startswith("##FASTA") and line.strip() == "##FASTA":
                break
            if not line.strip() or line.startswith("#"):
                continue
            columns = line.rstrip("\n").split("\t")
            if len(columns) != 9:
                raise ValueError(
                    f"Expected 9 GFF columns at {path}:{line_number}; found {len(columns)}"
                )
            _validate_seqid(columns[0], "GFF", f"{path}:{line_number}")
            strand = _parse_strand(columns[6], "GFF", f"{path}:{line_number}")
            try:
                start = int(columns[3]) - 1
                end = int(columns[4])
            except ValueError as exc:
                raise ValueError(f"Invalid GFF coordinates at {path}:{line_number}") from exc
            if start < 0 or end <= start:
                raise ValueError(f"Invalid GFF interval at {path}:{line_number}")
            try:
                attributes = parse_attributes(columns[8])
            except ValueError as exc:
                raise ValueError(
                    f"Invalid annotation attributes at {path}:{line_number}: {exc}"
                ) from exc
            yield _GffRecord(
                columns[0],
                columns[2],
                start,
                end,
                strand,
                attributes,
                line_number,
            )


def _select_gff_mapping(
    gff_path: str | Path,
    fasta_ids: set[str],
    features: tuple[str, ...],
    attributes: tuple[str, ...],
) -> tuple[str, str, set[str]]:
    matches: dict[tuple[str, str], set[str]] = {
        (candidate_feature, candidate_attribute): set()
        for candidate_feature in features
        for candidate_attribute in attributes
    }
    observed_features: set[str] = set()
    observed_attributes: set[str] = set()

    for row in _iter_gff(gff_path):
        observed_features.add(row.feature)
        observed_attributes.update(row.attributes)
        if row.feature not in features:
            continue
        for candidate_attribute in attributes:
            for candidate_id in row.attributes.get(candidate_attribute, ()):
                if candidate_id in fasta_ids:
                    matches[(row.feature, candidate_attribute)].add(candidate_id)

    selected_pair, selected_matches = max(
        matches.items(),
        key=lambda item: (
            len(item[1]),
            -features.index(item[0][0]),
            -attributes.index(item[0][1]),
        ),
    )
    if not selected_matches:
        raise _no_annotation_match(observed_features, observed_attributes)

    return selected_pair[0], selected_pair[1], selected_matches


def _no_annotation_match(features: set[str], attributes: set[str]) -> ValueError:
    feature_text = ", ".join(sorted(features, key=natural_key)) or "none"
    attribute_text = ", ".join(sorted(attributes, key=natural_key)) or "none"
    return ValueError(
        "No GFF identifiers matched the CDS FASTA. "
        f"Observed features: {feature_text}. Observed attributes: {attribute_text}."
    )


def _gene_locus_ids(row: _GffRecord) -> tuple[str, ...]:
    attrs = row.attributes
    return next(
        (attrs[key] for key in ("ID", "gene_id", "locus_tag", "Name") if attrs.get(key)), ()
    )


def _ordered_genes(genes: Iterable[Gene]) -> tuple[Gene, ...]:
    sequence_keys: dict[str, tuple[object, ...]] = {}

    def key(gene: Gene) -> tuple[tuple[object, ...], int, int, str]:
        if gene.seqid not in sequence_keys:
            sequence_keys[gene.seqid] = natural_key(gene.seqid)
        return sequence_keys[gene.seqid], gene.start, gene.end, gene.gene_id

    return tuple(sorted(genes, key=key))


def _mapped_gff_annotation(
    gff_path: str | Path,
    feature: str,
    attribute: str,
    selected: set[str] | None,
    *,
    pieces: dict[str, set[tuple[int, int]]] | None = None,
    gene_rows: list[Gene] | None = None,
    require_match: bool = False,
) -> tuple[tuple[Gene, ...], dict[str, str], int]:
    """Collect matched intervals and their parent graph while streaming the annotation."""
    intervals: dict[str, Gene] = {}
    parents: dict[str, tuple[str, ...]] = {}
    candidates: dict[str, set[str]] = defaultdict(set)
    known_loci: set[str] = set()
    explicit_loci: set[str] = set()
    observed_features: set[str] = set()
    observed_attributes: set[str] = set()
    for row in _iter_gff(gff_path):
        row_feature, attrs = row.feature, row.attributes
        if require_match:
            observed_features.add(row_feature)
            observed_attributes.update(attrs)
        gene_ids = attrs.get("gene_id", ())
        known_loci.update(gene_ids)
        explicit_loci.update(gene_ids)
        ancestors = gene_ids or attrs.get("Parent", ())
        if row_feature == "gene":
            row_ids = set(attrs.get("ID", ())) | set(attrs.get("transcript_id", ()))
            known_loci.update(row_ids)
            explicit_loci.update(row_ids)
            if gene_rows is not None:
                gene_rows.extend(
                    Gene(row.seqid, row.start, row.end, locus, row.strand)
                    for locus in _gene_locus_ids(row)
                )
        else:
            if row_feature in {"mRNA", "transcript"}:
                known_loci.update(ancestors)
            if ancestors:
                for identifier in (*attrs.get("ID", ()), *attrs.get("transcript_id", ())):
                    links = ancestors
                    if identifier in links:
                        links = tuple(parent for parent in links if parent != identifier)
                    if links:
                        previous_links = parents.setdefault(identifier, links)
                        if previous_links != links:
                            parents[identifier] = tuple(dict.fromkeys((*previous_links, *links)))
        if row_feature != feature:
            continue
        for gene_id in attrs.get(attribute, ()):
            if selected is not None and gene_id not in selected:
                continue
            validate_gene_identifier(gene_id, "GFF", f"{gff_path}:{row.line_number}")
            if row_feature == "gene":
                candidates[gene_id].update(attrs.get("ID", ()) or gene_ids or (gene_id,))
                known_loci.update(candidates[gene_id])
            elif attribute == "Parent" and not gene_ids:
                # A shared CDS segment may map to each transcript independently.
                candidates[gene_id].add(gene_id)
            elif ancestors:
                candidates[gene_id].update(ancestors)
            if pieces is not None:
                pieces.setdefault(gene_id, set()).add((row.start + 1, row.end))
            previous = intervals.get(gene_id)
            if previous is None:
                intervals[gene_id] = Gene(row.seqid, row.start, row.end, gene_id, row.strand)
                continue
            location = f"{gff_path}:{row.line_number}"
            if previous.seqid != row.seqid:
                raise ValueError(
                    f"GFF identifier {gene_id!r} occurs on multiple sequences at {location}"
                )
            known_strands = {previous.strand, row.strand} - {"."}
            if len(known_strands) > 1:
                raise ValueError(
                    f"GFF identifier {gene_id!r} has conflicting strands at {location}"
                )
            intervals[gene_id] = Gene(
                row.seqid,
                min(previous.start, row.start),
                max(previous.end, row.end),
                gene_id,
                next(iter(known_strands), "."),
            )

    if require_match and not intervals:
        raise _no_annotation_match(observed_features, observed_attributes)

    root_by_parent: dict[str, str] = {}

    def resolve_locus(identifier: str, starts: set[str]) -> str:
        resolved: set[str] = set()
        active: set[str] = set()
        finished: set[str] = set()
        stack: list[tuple[str | None, Iterator[str]]] = [(None, iter(starts))]
        while stack:
            node, links = stack[-1]
            parent = next(links, None)
            if parent is None:
                stack.pop()
                if node is not None:
                    active.remove(node)
                    finished.add(node)
            elif parent in explicit_loci or parent not in parents:
                # GTF gene_id and transcript_id occupy separate namespaces.
                resolved.add(parent)
            elif parent in root_by_parent:
                resolved.add(root_by_parent[parent])
            elif parent in active:
                raise ValueError(f"Cyclic GFF parent relationship for {parent!r} in {gff_path}")
            elif parent not in finished:
                active.add(parent)
                stack.append((parent, iter(parents[parent])))

        if len(resolved) != 1:
            raise ValueError(
                f"GFF identifier {identifier!r} maps to multiple gene loci: {', '.join(sorted(resolved))}"
            )
        # A unique root for the entire walk is also the root of every visited parent.
        locus = resolved.pop()
        for parent_id in finished:
            root_by_parent[parent_id] = locus
        return locus

    loci: dict[str, str] = {}
    unresolved = 0
    for identifier in sorted(intervals, key=natural_key):
        root_candidates = candidates.get(identifier)
        if not root_candidates:
            unresolved += 1
            loci[identifier] = identifier
            continue
        locus = resolve_locus(identifier, root_candidates)
        loci[identifier] = locus
        if locus not in known_loci:
            unresolved += 1
    return _ordered_genes(intervals.values()), loci, unresolved


def annotation_locus_order(
    gff_path: str | Path,
    *,
    feature: str,
    attribute: str,
    intervals_by_locus: dict[str, set[tuple[int, int]]] | None = None,
) -> tuple[Gene, ...]:
    """Order all annotated loci, including loci without supplied sequences."""
    by_locus: dict[str, Gene] = {}

    def add(gene: Gene, locus: str) -> None:
        previous = by_locus.get(locus)
        if previous is not None:
            strands = {previous.strand, gene.strand} - {"."}
            if previous.seqid != gene.seqid or len(strands) > 1:
                raise ValueError(f"Locus {locus!r} has incompatible annotation intervals")
            gene = Gene(
                gene.seqid,
                min(previous.start, gene.start),
                max(previous.end, gene.end),
                locus,
                next(iter(strands), "."),
            )
        by_locus[locus] = replace(gene, gene_id=locus)

    # A gene/ID row already names its physical locus. For other feature/ID
    # combinations, retain the existing parent-resolution path.
    direct = feature == "gene" and attribute == "ID"
    if direct:
        for row in _iter_gff(gff_path):
            if row.feature != "gene":
                continue
            ids = row.attributes.get("ID", ())
            if len(ids) > 1 and len(set(ids)) > 1:
                raise ValueError(
                    f"Gene row names multiple gene loci at {gff_path}:{row.line_number}"
                )
            for identifier in ids:
                validate_gene_identifier(identifier, "GFF", f"{gff_path}:{row.line_number}")
            for locus in _gene_locus_ids(row):
                if intervals_by_locus is not None:
                    intervals_by_locus.setdefault(locus, set()).add((row.start + 1, row.end))
                add(Gene(row.seqid, row.start, row.end, locus, row.strand), locus)
    else:
        pieces: dict[str, set[tuple[int, int]]] | None = (
            {} if intervals_by_locus is not None else None
        )
        selected_loci: set[str] = set()
        gene_rows: list[Gene] = []
        intervals, loci, _unresolved = _mapped_gff_annotation(
            gff_path, feature, attribute, None, pieces=pieces, gene_rows=gene_rows
        )
        for gene in intervals:
            locus = loci[gene.gene_id]
            add(gene, locus)
            if pieces is not None and intervals_by_locus is not None:
                selected_loci.add(locus)
                intervals_by_locus.setdefault(locus, set()).update(pieces[gene.gene_id])
        for gene in gene_rows:
            if intervals_by_locus is not None and gene.gene_id not in selected_loci:
                intervals_by_locus.setdefault(gene.gene_id, set()).add((gene.start + 1, gene.end))
            add(gene, gene.gene_id)
    return _ordered_genes(by_locus.values())


def annotation_to_genes(
    gff_path: str | Path,
    fasta_ids: set[str],
    *,
    feature: str | None = None,
    attribute: str | None = None,
) -> AnnotationMapping:
    if (feature is None) != (attribute is None):
        raise ValueError("GFF feature and attribute must be specified together")

    features = (feature,) if feature else FEATURE_PRIORITY
    attributes = (attribute,) if attribute else ATTRIBUTE_PRIORITY
    fixed_mapping = len(features) == len(attributes) == 1
    if fixed_mapping:
        selected_feature, selected_attribute, selected = features[0], attributes[0], fasta_ids
    else:
        selected_feature, selected_attribute, selected = _select_gff_mapping(
            gff_path, fasta_ids, features, attributes
        )
    genes, loci, unresolved = _mapped_gff_annotation(
        gff_path, selected_feature, selected_attribute, selected, require_match=fixed_mapping
    )
    return AnnotationMapping(
        feature=selected_feature,
        attribute=selected_attribute,
        genes=genes,
        fasta_gene_count=len(fasta_ids),
        matched_gene_count=len(genes),
        locus_by_id=loci,
        unresolved_locus_count=unresolved,
    )


def map_annotation(
    cds_path: str | Path,
    gff_path: str | Path,
    *,
    feature: str | None,
    attribute: str | None,
    minimum_mapping_fraction: float,
    isoform_policy: str,
) -> AnnotationMapping:
    if not 0 < minimum_mapping_fraction <= 1:
        raise ValueError("minimum mapping fraction must be greater than 0 and at most 1")
    lengths = {identifier: len(sequence) for identifier, _header, sequence in iter_fasta(cds_path)}
    fasta_ids = set(lengths)
    mapping = annotation_to_genes(gff_path, fasta_ids, feature=feature, attribute=attribute)
    mapping_fraction = mapping.matched_gene_count / mapping.fasta_gene_count
    if mapping_fraction < minimum_mapping_fraction:
        raise ValueError(
            f"Only {mapping.matched_gene_count}/{mapping.fasta_gene_count} CDS identifiers mapped to {gff_path} "
            f"({mapping_fraction:.1%}); required at least {minimum_mapping_fraction:.1%}"
        )
    return select_isoforms(mapping, lengths, isoform_policy)


def write_bed(genes: Iterable[Gene], path: str | Path) -> None:
    with open_output(Path(path)) as handle:
        handle.writelines(
            f"{gene.seqid}\t{gene.start}\t{gene.end}\t{gene.gene_id}\t0\t{gene.strand}\n"
            for gene in genes
        )


def read_bed(path: str | Path) -> tuple[Gene, ...]:
    genes: list[Gene] = []
    seen: set[str] = set()
    with open_text(path) as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip() or line.startswith("#"):
                continue
            columns = line.rstrip("\n").split("\t")
            if len(columns) < 4:
                raise ValueError(f"Expected at least 4 BED columns at {path}:{line_number}")
            gene_id = columns[3]
            _validate_seqid(columns[0], "BED", f"{path}:{line_number}")
            validate_gene_identifier(gene_id, "BED", f"{path}:{line_number}")
            if gene_id in seen:
                raise ValueError(f"Duplicate BED identifier {gene_id!r} in {path}")
            seen.add(gene_id)
            try:
                start, end = int(columns[1]), int(columns[2])
            except ValueError as exc:
                raise ValueError(f"Invalid BED coordinates at {path}:{line_number}") from exc
            if start < 0 or end <= start:
                raise ValueError(f"Invalid BED interval at {path}:{line_number}")
            strand = _parse_strand(
                columns[5] if len(columns) >= 6 else ".", "BED", f"{path}:{line_number}"
            )
            genes.append(Gene(columns[0], start, end, gene_id, strand))
    if not genes:
        raise ValueError(f"No BED records found in {path}")
    return _ordered_genes(genes)


def _unique_member(candidates: Iterable[str], identifiers: set[str]) -> str | None:
    matches = tuple(
        dict.fromkeys(candidate for candidate in candidates if candidate in identifiers)
    )
    if len(matches) > 1:
        raise ValueError(f"Multiple candidate identifiers match the same BED: {', '.join(matches)}")
    return matches[0] if matches else None


def _parse_jcvi_pairs(
    path: str | Path,
    target_ids: set[str],
    query_ids: set[str],
    *,
    allow_ambiguous_orientation: bool,
) -> SyntenyParseResult:
    pairs: set[tuple[str, str]] = set()
    record_count = 0
    with open_text(path) as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip() or line.startswith("#"):
                continue
            record_count += 1
            columns = line.rstrip("\n").split("\t")
            if len(columns) < 2:
                raise ValueError(f"Expected at least 2 JCVI columns at {path}:{line_number}")
            left, right = columns[0], columns[1]
            forward = left in target_ids and right in query_ids
            reverse = right in target_ids and left in query_ids
            if forward and reverse and not allow_ambiguous_orientation:
                raise ValueError(
                    f"Ambiguous JCVI pair orientation at {path}:{line_number}; "
                    "target and query BED identifiers must not overlap"
                )
            if forward:
                pairs.add((left, right))
            elif reverse:
                pairs.add((right, left))
            else:
                raise ValueError(
                    f"JCVI pair at {path}:{line_number} does not match one target and one query BED identifier: "
                    f"{left!r}, {right!r}"
                )
    if not pairs:
        raise ValueError(f"No JCVI anchor pairs found in {path}")
    ordered_pairs = tuple(sorted(pairs))
    return SyntenyParseResult(
        pairs=ordered_pairs,
        record_count=record_count,
        duplicate_pair_count=record_count - len(ordered_pairs),
    )


def read_jcvi_pairs(
    path: str | Path, target_ids: set[str], query_ids: set[str]
) -> tuple[tuple[str, str], ...]:
    return _parse_jcvi_pairs(
        path,
        target_ids,
        query_ids,
        allow_ambiguous_orientation=False,
    ).pairs


def _parse_synmap_pairs(
    path: str | Path,
    target_ids: set[str],
    query_ids: set[str],
    *,
    allow_ambiguous_orientation: bool,
) -> SyntenyParseResult:
    pairs: set[tuple[str, str]] = set()
    record_count = 0
    with open_text(path) as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip() or line.startswith("#"):
                continue
            record_count += 1
            columns = line.replace("||", "\t").rstrip("\n").split("\t")
            if len(columns) < 20:
                raise ValueError(
                    f"Expected at least 20 expanded SynMap columns at {path}:{line_number}"
                )
            left_candidates = (columns[4], columns[7])
            right_candidates = (columns[16], columns[19])
            try:
                left_target = _unique_member(left_candidates, target_ids)
                right_query = _unique_member(right_candidates, query_ids)
                right_target = _unique_member(right_candidates, target_ids)
                left_query = _unique_member(left_candidates, query_ids)
            except ValueError as exc:
                raise ValueError(
                    f"Ambiguous SynMap identifiers at {path}:{line_number}: {exc}"
                ) from exc
            if (
                left_target is not None
                and right_query is not None
                and right_target is not None
                and left_query is not None
                and not allow_ambiguous_orientation
            ):
                raise ValueError(
                    f"Ambiguous SynMap pair orientation at {path}:{line_number}; "
                    "target and query BED identifiers must not overlap"
                )
            if left_target is not None and right_query is not None:
                pairs.add((left_target, right_query))
            elif right_target is not None and left_query is not None:
                pairs.add((right_target, left_query))
            else:
                raise ValueError(
                    f"SynMap pair at {path}:{line_number} does not match one target and one query BED identifier"
                )
    if not pairs:
        raise ValueError(f"No SynMap pairs found in {path}")
    ordered_pairs = tuple(sorted(pairs))
    return SyntenyParseResult(
        pairs=ordered_pairs,
        record_count=record_count,
        duplicate_pair_count=record_count - len(ordered_pairs),
    )


def read_synmap_pairs(
    path: str | Path, target_ids: set[str], query_ids: set[str]
) -> tuple[tuple[str, str], ...]:
    return _parse_synmap_pairs(
        path,
        target_ids,
        query_ids,
        allow_ambiguous_orientation=False,
    ).pairs


def detect_synteny_format(path: str | Path) -> str:
    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            return "synmap" if "||" in line else "jcvi"
    raise ValueError(f"No synteny records found in {path}")


def read_synteny_pairs(
    path: str | Path,
    format_name: str,
    target_ids: set[str],
    query_ids: set[str],
) -> tuple[tuple[str, str], ...]:
    return parse_synteny_pairs(path, format_name, target_ids, query_ids).pairs


def parse_synteny_pairs(
    path: str | Path,
    format_name: str,
    target_ids: set[str],
    query_ids: set[str],
    *,
    allow_ambiguous_orientation: bool = False,
) -> SyntenyParseResult:
    if format_name == "auto":
        format_name = detect_synteny_format(path)
    if format_name == "jcvi":
        return _parse_jcvi_pairs(
            path,
            target_ids,
            query_ids,
            allow_ambiguous_orientation=allow_ambiguous_orientation,
        )
    if format_name == "synmap":
        return _parse_synmap_pairs(
            path,
            target_ids,
            query_ids,
            allow_ambiguous_orientation=allow_ambiguous_orientation,
        )
    raise ValueError(f"Unsupported synteny format: {format_name}")
