"""FASTA and GFF3 reading/writing.

Deliberately dependency-free (no Biopython) so the package can run in a minimal
environment.  Only what TIGER actually needs is implemented.
"""

from __future__ import annotations

import gzip
import io
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Iterator

_COMPLEMENT = str.maketrans(
    "ACGTacgtRYKMBVDHrykmbvdhNnUu",
    "TGCAtgcaYRMKVBHDyrmkvbhdNnAa",
)


def revcomp(seq: str) -> str:
    """Reverse complement, preserving case and mapping IUPAC ambiguity codes."""
    return seq.translate(_COMPLEMENT)[::-1]


def _open_text(path) -> io.TextIOBase:
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return open(path, "r")


def read_fasta(path) -> dict[str, str]:
    """Read a FASTA file into an insertion-ordered {id: sequence} dict.

    The record id is the first whitespace-delimited token of the header.
    Whitespace and digits inside sequence lines are stripped (some tools emit
    numbered sequence blocks).
    """
    records: dict[str, str] = {}
    chunks: list[str] = []
    name: str | None = None
    with _open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(chunks)
                name = line[1:].split()[0] if len(line) > 1 else ""
                chunks = []
            elif name is not None:
                chunks.append(re.sub(r"[\s0-9]", "", line))
    if name is not None:
        records[name] = "".join(chunks)
    return records


def read_fasta_with_desc(path) -> list[tuple[str, str, str]]:
    """Like :func:`read_fasta` but returns (id, description, sequence) triples."""
    out: list[tuple[str, str, str]] = []
    name = desc = None
    chunks: list[str] = []
    with _open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    out.append((name, desc or "", "".join(chunks)))
                header = line[1:].rstrip("\n")
                parts = header.split(None, 1)
                name = parts[0] if parts else ""
                desc = parts[1] if len(parts) > 1 else ""
                chunks = []
            elif name is not None:
                chunks.append(re.sub(r"[\s0-9]", "", line))
    if name is not None:
        out.append((name, desc or "", "".join(chunks)))
    return out


def write_fasta(path, records: Iterable[tuple[str, str]], width: int = 0) -> None:
    """Write (id, sequence) pairs.  ``width`` 0 means one line per sequence."""
    with open(path, "w") as handle:
        for name, seq in records:
            handle.write(f">{name}\n")
            if width and width > 0:
                for i in range(0, len(seq), width):
                    handle.write(seq[i : i + width] + "\n")
            else:
                handle.write(seq + "\n")


# --------------------------------------------------------------------------
# GFF
# --------------------------------------------------------------------------

# TIGER's GFF dialect is "attribute=value;" repeated, with no URL escaping and
# no guarantee that every attribute has a value.  Keep the original order so
# round-tripped lines stay byte-comparable with the Perl output where possible.
_ATTR_RE = re.compile(r"([^=;]+)=([^;]*);?")


def parse_attributes(text: str) -> dict[str, str]:
    """Parse a GFF3 attribute column into an ordered dict.

    Values are **not** URL-unescaped: TIGER's own writers never escape, and
    Bakta's ``%2C``/``%7C`` escapes are carried through unchanged so that the
    strings keep matching what the Perl pipeline produced.
    """
    attrs: dict[str, str] = {}
    for match in _ATTR_RE.finditer(text.strip()):
        key = match.group(1).strip()
        if key:
            attrs.setdefault(key, match.group(2))
    return attrs


def format_attributes(attrs: dict[str, str]) -> str:
    return "".join(f"{k}={v};" for k, v in attrs.items())


@dataclass
class Feature:
    """One GFF3 feature line."""

    seqid: str
    source: str
    type: str
    start: int
    end: int
    score: str
    strand: str
    phase: str
    attrs: dict[str, str] = field(default_factory=dict)

    @property
    def id(self) -> str:
        return self.attrs.get("ID", "")

    @property
    def midpoint(self) -> float:
        return (self.start + self.end) / 2

    @property
    def direction(self) -> int:
        return -1 if self.strand == "-" else 1

    def to_line(self) -> str:
        return "\t".join(
            (
                self.seqid,
                self.source,
                self.type,
                str(self.start),
                str(self.end),
                str(self.score),
                self.strand,
                str(self.phase),
                format_attributes(self.attrs),
            )
        )


def _clean_coord(value: str) -> int:
    """Strip the ``<``/``>`` partial-feature markers GenBank-derived GFFs carry.

    The nf-core-beav module did this with awk before handing the file to TIGER;
    doing it at parse time means callers never see a non-integer coordinate.
    """
    return int(value.lstrip("<>").strip())


def parse_gff_line(line: str) -> Feature | None:
    fields = line.rstrip("\n").split("\t")
    if len(fields) < 8:
        return None
    attrs = parse_attributes(fields[8]) if len(fields) > 8 else {}
    return Feature(
        seqid=fields[0],
        source=fields[1],
        type=fields[2],
        start=_clean_coord(fields[3]),
        end=_clean_coord(fields[4]),
        score=fields[5],
        strand=fields[6],
        phase=fields[7],
        attrs=attrs,
    )


def read_gff(path, types: set[str] | None = None) -> list[Feature]:
    """Read features from a GFF3 file, stopping at ``##FASTA``.

    ``types`` optionally restricts the result to those feature types.
    """
    features: list[Feature] = []
    with _open_text(path) as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            feature = parse_gff_line(line)
            if feature is None:
                continue
            if types is not None and feature.type not in types:
                continue
            features.append(feature)
    return features


def read_gff_fasta(path) -> dict[str, str]:
    """Read the sequences from the ``##FASTA`` section of a GFF3, if present."""
    records: dict[str, str] = {}
    name: str | None = None
    chunks: list[str] = []
    in_fasta = False
    with _open_text(path) as handle:
        for line in handle:
            if not in_fasta:
                if line.startswith("##FASTA"):
                    in_fasta = True
                continue
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            elif name is not None:
                chunks.append(line.strip())
    if name is not None:
        records[name] = "".join(chunks)
    return records


def write_gff(path, features: Iterable[Feature], header: bool = False) -> None:
    with open(path, "w") as handle:
        if header:
            handle.write("##gff-version 3\n")
        for feature in features:
            handle.write(feature.to_line() + "\n")


def iter_gff_lines(path) -> Iterator[tuple[str, Feature]]:
    """Yield (raw_line, Feature) so callers can keep the untouched text."""
    with _open_text(path) as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            feature = parse_gff_line(line)
            if feature is not None:
                yield line.rstrip("\n"), feature
