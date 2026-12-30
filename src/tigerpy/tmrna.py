"""tmRNA detection with ARAGORN — port of ``bin/tmrna.pl``.

TIGER 2.1 invoked a binary literally named ``aragorn1.2.40``.  tigerpy calls
whatever ``aragorn`` is on PATH and requires >= 1.2.36, because the output
format this parser expects (the ``N gene found`` block form) is the 1.2-series
format.  The 1.1-series format, which TIGER also parsed in ``introns.pl`` via
a separately compiled ``aragorn1.1`` binary, is not used anywhere in tigerpy.
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass, field
from pathlib import Path

from . import external

log = logging.getLogger(__name__)

GENETIC_CODE = {
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A", "TGT": "C", "TGC": "C",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "TTT": "F", "TTC": "F",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G", "CAT": "H", "CAC": "H",
    "ATT": "I", "ATC": "I", "ATA": "I", "AAA": "K", "AAG": "K", "CTT": "L",
    "CTC": "L", "CTA": "L", "CTG": "L", "TTA": "L", "TTG": "L", "ATG": "M",
    "AAT": "N", "AAC": "N", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAA": "Q", "CAG": "Q", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGA": "R", "AGG": "R", "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "AGT": "S", "AGC": "S", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "TGG": "W", "TAT": "Y",
    "TAC": "Y", "TAA": "Z", "TAG": "Z", "TGA": "Z",
}

ATTRIBUTE_ORDER = (
    "ivs_L", "ivs_R", "trunc_start", "trunc_end",
    "tag", "tag_L", "tag_R", "seq", "cca", "struct",
)


def translate(dna: str, code: dict[str, str]) -> str:
    out = []
    for i in range(0, len(dna) - len(dna) % 3, 3):
        codon = dna[i : i + 3]
        out.append("X" if re.search(r"[^ACGT]", codon) else code.get(codon, "X"))
    return "".join(out)


@dataclass
class Tmrna:
    tid: str = ""
    dna: str = ""
    kind: str = "tmRNA"
    start: int = 0
    end: int = 0
    score: str = "0"
    strand: str = "+"
    direction: int = 1
    tag: str = ""
    tag_L: int = 0
    tag_R: int = 0
    seq: str = ""
    cca: str = ""
    struct: str = ""
    ivs_L: str = ""
    ivs_R: str = ""
    trunc_start: str = ""
    trunc_end: str = ""
    codseq: str = ""
    accseq: str = ""
    codstr: str = ""
    accstr: str = ""
    notes: list[str] = field(default_factory=list)

    def attributes(self) -> dict[str, str]:
        values = {
            "ivs_L": self.ivs_L,
            "ivs_R": self.ivs_R,
            "trunc_start": self.trunc_start,
            "trunc_end": self.trunc_end,
            "tag": self.tag,
            "tag_L": str(self.tag_L),
            "tag_R": str(self.tag_R),
            "seq": self.seq,
            "cca": self.cca,
            "struct": self.struct,
        }
        attrs = {key: values[key] for key in ATTRIBUTE_ORDER}
        if self.notes:
            attrs["notes"] = ",".join(self.notes)
        return attrs


_GENE_RE = re.compile(
    r"^\d+ +tmRNA\S* +c*\[([\d\-]+),(\d+)\]\s+(\S+)\s+(\d+),(\d+)\s+(\S+)"
)


def run_aragorn(fasta: Path, out: Path, force: bool = False) -> Path:
    """Run ARAGORN in tmRNA mode."""
    if not force and out.exists() and out.stat().st_size > 0:
        return out
    external.check_aragorn()
    external.run(
        ["aragorn", "-w", "-br", "-seq", "-e", "-m", "-l", "-o", str(out), str(fasta)]
    )
    return out


def parse_aragorn(path: Path) -> dict[str, Tmrna]:
    """Parse the ARAGORN 1.2 tmRNA report."""
    results: dict[str, Tmrna] = {}
    dna = ""
    current: Tmrna | None = None
    serial = 0
    for raw in Path(path).read_text().splitlines():
        line = raw.rstrip()
        if line.startswith(">"):
            dna = line[1:].split()[0] if len(line) > 1 else ""
            current = None
            continue
        match = _GENE_RE.match(line)
        if match:
            serial += 1
            current = Tmrna(
                tid=f"tmrna.{serial}",
                dna=dna,
                start=int(match.group(1)),
                end=int(match.group(2)),
                score=match.group(3),
                tag_L=int(match.group(4)),
                tag_R=int(match.group(5)),
                tag=match.group(6).rstrip("*"),
                kind="permuted_tmRNA" if line.split()[1].startswith("tmRNA*") else "tmRNA",
            )
            if "c[" in line:
                current.direction, current.strand = -1, "-"
            if current.start < 1:
                overhang = -current.start
                if current.direction == 1:
                    current.trunc_start = str(overhang)
                else:
                    current.trunc_end = str(overhang)
                current.start = 1
            results[current.tid] = current
            continue
        if re.match(r"^\d+", line):
            current = None
            continue
        if current is None:
            continue
        match = re.match(r"^([a-z\.]+)\|([a-z\.]+)", line)
        if match:
            current.codseq, current.accseq = match.group(1), match.group(2)
            continue
        match = re.match(r"^([\(\.].*)\|(\S+)", line)
        if match:
            current.codstr, current.accstr = match.group(1), match.group(2)
            continue
        if re.match(r"^[a-z\.]+$", line):
            current.seq += line
    return results


def finalise(t: Tmrna, code: dict[str, str]) -> None:
    """Derive the mature sequence, structure string and CCA trim."""
    if not t.codseq:
        raise ValueError(f"ARAGORN record {t.tid} has no coding-domain sequence")
    if "." in t.codseq:
        t.notes.append(f"Structure based on gapped codseq {t.codseq}")
    if "." in t.accseq:
        t.notes.append(f"Structure based on gapped accseq {t.accseq}")

    seq = t.seq.upper()
    length = len(seq)
    if t.tag_R > length:
        t.tag_R = length - 6 if t.kind == "permuted_tmRNA" else length - 28
        t.notes.append("Unstopped tag RF truncated to reasonable length")

    tag = translate(seq[t.tag_L - 1 : t.tag_R], code)
    while tag.endswith("Z"):
        tag = tag[:-1]
        t.tag_R -= 3

    seq = (
        seq[: t.tag_L - 1]
        + seq[t.tag_L - 1 : t.tag_R].lower()
        + seq[t.tag_R :]
    )

    for attr in ("codstr", "accstr"):
        value = getattr(t, attr)
        value = re.sub(r"[a-z]", ".", value).replace("(", ">").replace(")", "<")
        setattr(t, attr, value)

    cod_dots = len(re.match(r"^(\.*)", t.codstr).group(1))
    acc_match = re.search(r"(\.+)$", t.accstr)
    acc_dots = len(acc_match.group(1)) if acc_match else 0
    excess = max(0, acc_dots - cod_dots - 1)
    if excess:
        t.accstr = t.accstr[:-excess]
        if len(t.accseq) >= excess:
            t.cca = t.accseq[-excess:]
            t.accseq = t.accseq[:-excess]

    positions: dict[str, int] = {}
    for prefix, needle in (("cod", t.codseq), ("acc", t.accseq)):
        index = t.seq.find(needle) if needle else -1
        positions[f"{prefix}pre"] = index
        positions[f"{prefix}end"] = index + len(needle) if index >= 0 else -1

    if t.kind == "permuted_tmRNA":
        t.ivs_L = str(positions["accend"] + 1)
        t.ivs_R = str(positions["codpre"])
        left, right = int(t.ivs_L), int(t.ivs_R)
        seq = seq[: left - 1] + seq[left - 1 : right].lower() + seq[right:]
        span_l = positions["accpre"]
        span_i = positions["codpre"] - positions["accend"]
        span_r = len(seq) - positions["codend"]
        t.struct = f"[{span_l}]{t.accstr}[{span_i}]{t.codstr}[{span_r}]"
    else:
        if t.cca:
            n = len(t.cca)
            seq = seq[:-n]
            if t.strand == "+":
                t.end -= n
            else:
                t.start += n
        span_i = positions["accpre"] - positions["codend"]
        t.struct = f"{t.codstr}[{span_i}]{t.accstr}"

    seq = seq.strip(".").replace(".", "N")
    t.seq = seq


def find_tmrnas(
    fasta: Path, outdir: Path, *, tax: str = "B", force: bool = False
) -> list[Tmrna]:
    """Run ARAGORN and return non-overlapping tmRNA calls, best score first.

    ``tmrna.pl`` resolved overlaps by shelling out to ``intersectBed``; the
    same all-pairs comparison is done in memory here.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    code = dict(GENETIC_CODE)
    if tax == "M":
        code["TAG"] = "Y"
    elif tax == "G":
        code["TAG"] = "G"

    report = run_aragorn(fasta, outdir / "tmrna.aragorn", force=force)
    records = parse_aragorn(report)
    for t in list(records.values()):
        try:
            finalise(t, code)
        except ValueError as exc:
            log.warning("%s", exc)
            records.pop(t.tid, None)

    ordered = sorted(records.values(), key=lambda t: t.tid)
    omit: set[str] = set()
    for i, a in enumerate(ordered):
        for b in ordered[i + 1 :]:
            if a.dna != b.dna or a.end < b.start or b.end < a.start:
                continue
            try:
                score_a, score_b = float(a.score), float(b.score)
            except ValueError:
                continue
            if score_a < score_b:
                omit.add(a.tid)
            elif score_b < score_a:
                omit.add(b.tid)
            else:
                log.warning(
                    "overlapping tmRNAs %s and %s have equal scores", a.tid, b.tid
                )
                omit.add(min(a.tid, b.tid))
    return [t for t in ordered if t.tid not in omit]


def write_gff(path: Path, tmrnas: list[Tmrna]) -> None:
    with open(path, "w") as handle:
        for serial, t in enumerate(tmrnas, start=1):
            attrs = {"ID": f"aragorn.{serial}"}
            attrs.update(t.attributes())
            handle.write(
                "\t".join(
                    (
                        t.dna,
                        "aragorn",
                        t.kind,
                        str(t.start),
                        str(t.end),
                        t.score,
                        t.strand,
                        ".",
                        "".join(f"{k}={v};" for k, v in attrs.items()),
                    )
                )
                + "\n"
            )
