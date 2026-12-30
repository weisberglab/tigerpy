"""tRNA detection — port of ``bin/trna.pl``.

Runs tRNAscan-SE 2.x and derives, for each tRNA, the two coordinates TIGER
needs in order to recognise an island end:

``a_site``
    the anticodon position, one of the two points an integrase can split a
    tRNA at;
``j_site``
    the start of the last loop before the acceptor stem (the "J site"), the
    other split point.

It also trims a genomically encoded CCA tail, because an island end that falls
inside the CCA would otherwise be read three bases off.
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass, field
from pathlib import Path

from . import external

log = logging.getLogger(__name__)

ANTICODON_TO_AA = {
    "TGA": "Ser", "GGA": "Ser", "CGA": "Ser", "AGA": "Ser",
    "GAA": "Phe", "AAA": "Phe", "TAA": "Leu", "CAA": "Leu",
    "GTA": "Tyr", "ATA": "Tyr", "GCA": "Cys", "ACA": "Cys",
    "CCA": "Trp", "TAG": "Leu", "GAG": "Leu", "CAG": "Leu",
    "AAG": "Leu", "TGG": "Pro", "GGG": "Pro", "CGG": "Pro",
    "AGG": "Pro", "GTG": "His", "ATG": "His", "TTG": "Gln",
    "CTG": "Gln", "TCG": "Arg", "GCG": "Arg", "CCG": "Arg",
    "ACG": "Arg", "TAT": "Ile", "GAT": "Ile", "AAT": "Ile",
    "CAT": "Met", "TGT": "Thr", "GGT": "Thr", "CGT": "Thr",
    "AGT": "Thr", "GTT": "Asn", "ATT": "Asn", "TTT": "Lys",
    "CTT": "Lys", "GCT": "Ser", "ACT": "Ser", "TCT": "Arg",
    "CCT": "Arg", "TAC": "Val", "GAC": "Val", "CAC": "Val",
    "AAC": "Val", "TGC": "Ala", "GGC": "Ala", "CGC": "Ala",
    "AGC": "Ala", "GTC": "Asp", "ATC": "Asp", "TTC": "Glu",
    "CTC": "Glu", "TCC": "Gly", "GCC": "Gly", "CCC": "Gly",
    "ACC": "Gly",
}

ONE_LETTER = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Glu": "E",
    "Gln": "Q", "Gly": "G", "His": "H", "Ile": "I", "Ile2": "J", "Leu": "L",
    "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T",
    "Trp": "W", "Tyr": "Y", "Val": "V", "Pyl": "O", "SeC": "U", "tmRNA": "Z",
    "iMet": "B", "fMet": "B", "Sup": "X", "Undet": "?",
}


@dataclass
class Trna:
    tid: str = ""
    dna: str = ""
    start: int = 0
    end: int = 0
    strand: str = "+"
    direction: int = 1
    aa: str = ""
    anticodon: str = ""
    score: str = "0"
    iso: str = ""
    iso_score: str = ""
    note: str = ""
    a_site: int = 0
    j_site: int = 0
    disc_fill: int = 0
    disc_end: int = 0
    introns: str = ""
    trunc_start: str = ""
    trunc_end: str = ""
    struct: str = ""
    seq: str = ""
    mature: str = ""
    cca: str = ""
    intron_starts: list[int] = field(default_factory=list)
    intron_ends: list[int] = field(default_factory=list)

    def attributes(self) -> dict[str, str]:
        return {
            "aa": self.aa,
            "ac": self.anticodon,
            "a_site": str(self.a_site) if self.a_site else "",
            "j_site": str(self.j_site) if self.j_site else "",
            "disc_fill": str(self.disc_fill) if self.disc_fill else "",
            "disc_end": str(self.disc_end) if self.disc_end else "",
            "iso": self.iso,
            "iso_score": self.iso_score,
            "introns": self.introns,
            "trunc_start": self.trunc_start,
            "trunc_end": self.trunc_end,
            "note": self.note,
            "struct": self.struct,
            "seq": self.seq,
            "cca": self.cca,
        }


def run_trnascan(
    fasta: Path,
    outdir: Path,
    *,
    tax: str = "B",
    gencode_file: Path | None = None,
    force: bool = False,
) -> tuple[Path, Path]:
    """Run tRNAscan-SE, returning (out_table, struct_file)."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out = outdir / "trna.out"
    struct = outdir / "trna.struct"
    if not force and out.exists() and struct.exists() and out.stat().st_size > 0:
        log.debug("reusing existing tRNAscan-SE output in %s", outdir)
        return out, struct
    for stale in (out, struct):
        if stale.exists():
            stale.unlink()
    args = [
        "tRNAscan-SE",
        "-Q",
        "-q",
        "--thread",
        "1",
        "-f",
        str(struct),
        "-o",
        str(out),
    ]
    if gencode_file is not None:
        args += ["-g", str(gencode_file)]
    args += [f"-{tax}", "--detail", "--brief", str(fasta)]
    external.run(args)
    return out, struct


_STRUCT_ID = re.compile(r"^(\S+\.trna\d*)\s+\(\d+-\d+")
_STRUCT_TYPE = re.compile(r"^Type:\s+\S+\s+Anticodon:\s+\S+ at (\d+)\S*\s+\S+\s+Score:")
_STRUCT_INTRON = re.compile(r"^Possible intron:\s*(\d+)-(\d+)")
_BRACKET = re.compile(r"\[([^\]]*)\]")


def parse_struct(path: Path) -> dict[str, Trna]:
    """Parse the tRNAscan-SE ``-f`` structure file."""
    trnas: dict[str, Trna] = {}
    current: Trna | None = None
    for raw in Path(path).read_text().splitlines():
        if not raw or raw[0].isspace():
            continue
        line = raw.rstrip()
        match = _STRUCT_ID.match(line)
        if match:
            current = Trna(tid=match.group(1))
            trnas[current.tid] = current
            continue
        if current is None:
            continue
        match = _STRUCT_TYPE.match(line)
        if match:
            # trna.pl: a_site is the anticodon start plus one, i.e. the middle
            # base of the anticodon triplet.
            current.a_site = int(match.group(1)) + 1
            continue
        if line.startswith("Pre: "):
            body = line[5:].split()[0] if line[5:].split() else ""
            # Lower-case the bracketed introns, as trna.pl did, so the
            # pre-tRNA sequence keeps a record of where they were.
            current.seq = _BRACKET.sub(lambda m: m.group(1).lower(), body)
            continue
        match = _STRUCT_INTRON.match(line)
        if match:
            current.intron_starts.append(int(match.group(1)))
            current.intron_ends.append(int(match.group(2)))
            continue
        if line.startswith("Possible"):
            continue
        if line.startswith("Seq: "):
            current.mature = line[5:].split()[0].upper()
            continue
        if line.startswith("Str: "):
            current.struct = line[5:].split()[0]
            continue
    return trnas


def parse_out(path: Path, trnas: dict[str, Trna]) -> None:
    """Merge the tRNAscan-SE ``-o`` table into the structures."""
    for raw in Path(path).read_text().splitlines():
        line = raw.rstrip("\n")
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) < 9:
            continue
        dna = fields[0]
        tid = f"{dna}.trna{fields[1]}"
        trna = trnas.get(tid)
        if trna is None:
            trna = Trna(tid=tid)
            trnas[tid] = trna
        begin, finish = int(fields[2]), int(fields[3])
        trna.dna = dna
        trna.aa = fields[4]
        trna.anticodon = fields[5]
        # Kept as the literal tRNAscan-SE token: the Perl wrote it through
        # unchanged, so "74.0" must not become "74".
        trna.score = fields[8] if len(fields) > 8 else "0"
        trna.iso = fields[9] if len(fields) > 9 else ""
        trna.iso_score = fields[10] if len(fields) > 10 else ""
        trna.note = fields[11] if len(fields) > 11 else ""
        if begin > finish:
            trna.direction, trna.strand = -1, "-"
            trna.start, trna.end = finish, begin
        else:
            trna.direction, trna.strand = 1, "+"
            trna.start, trna.end = begin, finish
        if trna.start == 0:
            trna.start = 1
            if not trna.struct.startswith(".>"):
                log.warning("hard-truncated tRNA could not be resolved: %s", tid)
            else:
                trna.struct = trna.struct[1:]


def finalise(trna: Trna, alt_code: dict[str, str] | None = None) -> None:
    """Derive a_site/j_site/discriminator positions and trim the CCA tail.

    This is the fiddliest part of ``trna.pl``.  The structure string uses
    ``>``/``<`` for paired bases and ``.`` for unpaired ones; collapsing stems
    from the 3' end back toward the acceptor stem gives the position of each
    loop, and the last one is the J site.
    """
    if alt_code and trna.anticodon == "CTA" and "CTA" in alt_code:
        trna.aa = alt_code["CTA"]

    if trna.seq:
        spliced = re.sub(r"[a-z]+", "", trna.seq)
        if trna.mature and spliced != trna.mature:
            log.warning("spliced pre-tRNA does not match mature sequence: %s", trna.tid)
    else:
        trna.seq = trna.mature

    note = trna.note or ""
    match = re.search(r",*trunc_start:(\d+)", note)
    if match:
        trna.trunc_start = match.group(1)
        note = note.replace(match.group(0), "")
    match = re.search(r",*trunc_end:(\d+)", note)
    if match:
        trna.trunc_end = match.group(1)
        note = note.replace(match.group(0), "")
    trna.note = note

    struct = trna.struct or ""
    last_close = struct.rfind("<")
    trna.disc_end = (last_close + 1) + 1 if last_close >= 0 else 0

    expected_acceptor = 8 if trna.aa == "SeC" else 7
    toy = struct
    loops: list[int] = []
    # Repeatedly replace the 3'-most hairpin (">...<" followed only by
    # dots/closes/X) with a marker, recording where its last paired base sat.
    while True:
        match = re.search(r">\.+<([\.<X]+)$", toy)
        if not match:
            break
        loops.insert(0, match.start(1))
        toy = toy[: match.start()] + "X" + match.group(1)
        while True:
            inner = re.search(r">\.*X(\.*<)", toy)
            if not inner:
                break
            # trna.pl writes `$loops[0] += length $1`, so the adjustment
            # lands on the loop just unshifted.  introns.pl has the same
            # block but writes `$loops[-1]`, which accumulates onto the
            # first loop found instead; the two scripts really do differ, so
            # introns.py keeps its own copy of this loop.
            loops[0] += len(inner.group(1))
            toy = toy[: inner.start()] + "X" + toy[inner.end() :]
    acceptor_len = toy.count(">")
    trna.j_site = loops[-1] if loops else 0
    trna.disc_fill = trna.disc_end + expected_acceptor - acceptor_len
    if not acceptor_len:
        trna.disc_end = trna.j_site + expected_acceptor + 1

    length = len(trna.mature or "")
    if (
        length > trna.disc_fill
        and trna.seq.endswith("CCA")
        and trna.struct.endswith("...")
    ):
        trna.seq = trna.seq[:-3]
        trna.struct = trna.struct[:-3]
        trna.cca = "disc_fill"
    elif (
        length == trna.disc_end + 3
        and trna.seq.endswith("CCA")
        and trna.struct.endswith("...")
    ):
        trna.seq = trna.seq[:-3]
        trna.struct = trna.struct[:-3]
        trna.cca = "disc_end"
    if trna.cca:
        if trna.direction > 0:
            trna.end -= 3
        else:
            trna.start += 3

    total_intron = 0
    introns = []
    for left, right in zip(trna.intron_starts, trna.intron_ends):
        introns.append(f"{left}..{right}")
        length_i = right - left + 1
        if trna.a_site >= left:
            trna.a_site += length_i
        total_intron += length_i
    trna.introns = ",".join(introns)
    # j_site / discriminators were computed on the mature sequence; shift them
    # back onto the pre-tRNA coordinate system.
    trna.j_site += total_intron
    trna.disc_fill += total_intron
    trna.disc_end += total_intron


def find_trnas(
    fasta: Path,
    outdir: Path,
    *,
    tax: str = "B",
    db_root: Path | None = None,
    force: bool = False,
) -> list[Trna]:
    """Run tRNAscan-SE and return finalised tRNA records, sorted by position."""
    gencode_file = None
    alt_code: dict[str, str] | None = None
    scan_tax = tax
    if tax == "M" and db_root is not None:          # NCBI genetic code 4
        scan_tax, gencode_file, alt_code = "B", db_root / "gencode" / "gcode.othmito", {"CTA": "Trp"}
    elif tax == "G" and db_root is not None:        # NCBI genetic code 25
        scan_tax, gencode_file, alt_code = "B", db_root / "gencode" / "gcode.gracil", {"CTA": "Gly"}

    out, struct = run_trnascan(
        fasta, outdir, tax=scan_tax, gencode_file=gencode_file, force=force
    )
    trnas = parse_struct(struct)
    parse_out(out, trnas)
    for trna in trnas.values():
        if trna.dna:
            finalise(trna, alt_code)
    result = [t for t in trnas.values() if t.dna]
    result.sort(key=lambda t: (t.dna, t.start, -t.end))
    return result


def write_gff(path: Path, trnas: list[Trna]) -> None:
    with open(path, "w") as handle:
        for serial, trna in enumerate(trnas, start=1):
            attrs = {"ID": f"trna.{serial}"}
            attrs.update(trna.attributes())
            handle.write(
                "\t".join(
                    (
                        trna.dna,
                        "tRNAscan-SE2.0",
                        "tRNA",
                        str(trna.start),
                        str(trna.end),
                        trna.score,
                        trna.strand,
                        ".",
                        "".join(f"{k}={v};" for k, v in attrs.items()),
                    )
                )
                + "\n"
            )
