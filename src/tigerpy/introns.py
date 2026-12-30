"""Port of TIGER 2.1's ``introns.pl``: group I introns inside tRNA genes.

A group I intron sitting in a tRNA makes the gene look split, which matters
to Islander because a split tRNA is exactly the signature it hunts for.  This
stage finds those introns so the tRNA can be spliced in silico and scored as
one gene, and writes ``trna/introns.gff``, whose records ``tfind`` folds into
``ttm.gff`` as ``tRNA_gpIintron`` features.

How it works, following the Perl:

1. ``cmsearch`` with ``db/cm/gpi_bact_trna.cm`` gives candidate intron
   locations (score >= 18, well below the model's trusted cutoff of 40).
2. ARAGORN, run with ``-i``, gives tRNA genes that it believes are
   interrupted.  An intron hit has to sit inside one of those, or at least
   cover its midpoint.
3. "Ghost exon" check: each candidate is re-folded as its 5' part, its 3'
   part and the intron alone, in case ARAGORN put the gene boundary in the
   wrong place.
4. The T-loop is canonicalised to ``TTC`` so tRNAscan-SE will fold the gene,
   and restored afterwards.
5. The acceptor stem is re-estimated from a pre-spliced candidate.
6. All eight splice points around the anticodon loop are folded with
   tRNAscan-SE and the best is chosen: first by splice-site plausibility
   (``U``/``C`` before the junction, ``g`` ending the intron), then by
   isotype score.

**ARAGORN version.** ``introns.pl`` calls a bundled ``aragorn1.1`` binary,
compiled from the ``aragorn1.1.6.c`` in the release, and parses its ``TI``
lines; the rest of TIGER calls ARAGORN 1.2.  This port uses 1.2 only (1.2.36
or newer, as :func:`tigerpy.external.check_aragorn` enforces) and reads the
intron from the 1.2 notation, ``(cct)i(38,237)``, which carries the same two
numbers the ``TI`` line did: where the intron starts in the gene and how long
it is.  Dropping the second binary is the point of the change -- it removes
a C compile from the install and the only place the two formats had to be
kept in step.

Validated against the recorded TIGER 2.1 run on *Agrobacterium* C58: the
eight spliced candidates this module writes are byte-identical to the Perl's
``spliced.fa``, and the surviving record agrees on coordinates, strand,
score, amino acid, anticodon, chosen splice site, splice score, intron
length, sequence, structure and all eight splice labels.  Three informational
attributes differ by one or two bases -- ``gpi_L``, ``gpi_R`` and ``j_site``
-- because ARAGORN 1.1 called this gene ``[688647,688962]`` where 1.2 calls
it ``[688648,688961]``.  The emitted feature coordinates are the same in both
(688648-688958); the Perl derives ``j_site`` from the pre-trim boundaries, so
the value here is the one that agrees with the coordinates it is written
beside.

One other faithful quirk: ``Acc`` in ``introns.pl`` accumulates its stem
corrections onto ``$loops[-1]`` where the otherwise identical block in
``trna.pl`` uses ``$loops[0]``.  The two scripts really do differ here, so
:func:`acceptor_geometry` below is not shared with :mod:`tigerpy.trna`.
"""

from __future__ import annotations

import logging
import re
import shutil
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from . import external, intervals

log = logging.getLogger(__name__)

#: cmsearch score floor for a group I intron candidate.
GPI_MIN_SCORE = 18.0
#: ARAGORN intron calls shorter than this are not group I introns.
MIN_INTRON_LEN = 100
#: ...except in the ghost-exon re-check, which is more permissive.
MIN_GHOST_INTRON_LEN = 50
#: Below this the final call is flagged, not dropped.
SHORT_INTRON_WARN = 150

ISOTYPES = (
    "Ala", "Arg", "Asn", "Asp", "Cys", "Gln", "Glu", "Gly", "His", "Ile",
    "Ile2", "Leu", "Lys", "Met", "Phe", "Pro", "SeC", "Ser", "Thr", "Trp",
    "Tyr", "Val", "fMet",
)

ANTICODON_TO_AA = {
    "TGA": "Ser", "GGA": "Ser", "CGA": "Ser", "AGA": "Ser", "GAA": "Phe",
    "AAA": "Phe", "TAA": "Leu", "CAA": "Leu", "GTA": "Tyr", "ATA": "Tyr",
    "GCA": "Cys", "ACA": "Cys", "CCA": "Trp", "TAG": "Leu", "GAG": "Leu",
    "CAG": "Leu", "AAG": "Leu", "TGG": "Pro", "GGG": "Pro", "CGG": "Pro",
    "AGG": "Pro", "GTG": "His", "ATG": "His", "TTG": "Gln", "CTG": "Gln",
    "TCG": "Arg", "GCG": "Arg", "CCG": "Arg", "ACG": "Arg", "TAT": "Ile",
    "GAT": "Ile", "AAT": "Ile", "CAT": "Met", "TGT": "Thr", "GGT": "Thr",
    "CGT": "Thr", "AGT": "Thr", "GTT": "Asn", "ATT": "Asn", "TTT": "Lys",
    "CTT": "Lys", "GCT": "Ser", "ACT": "Ser", "TCT": "Arg", "CCT": "Arg",
    "TAC": "Val", "GAC": "Val", "CAC": "Val", "AAC": "Val", "TGC": "Ala",
    "GGC": "Ala", "CGC": "Ala", "AGC": "Ala", "GTC": "Asp", "ATC": "Asp",
    "TTC": "Glu", "CTC": "Glu", "TCC": "Gly", "GCC": "Gly", "CCC": "Gly",
    "ACC": "Gly",
}

ONE_LETTER = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Ile2": "I", "Leu": "L",
    "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "SeC": "U", "Ser": "S",
    "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "fMet": "B", "iMet": "B",
    "Sup": "*", "Undet": "X", "None": "X",
}

#: ARAGORN 1.2 gene line, e.g.
#: ``3   tRNA-Arg    [688648,688961]\t35  \t(cct)i(38,237)``
ARAGORN_GENE = re.compile(
    r"^\s*\d+\s+(\S+)\s+(c?)\[(-?\d+),(\d+)\]\s+(\d+)\s+\(([A-Za-z]+)\)"
    r"(?:i\((\d+),(\d+)\))?"
)

OUTPUT_ATTRS = (
    "aa", "ac", "a_site", "j_site", "disc_fill", "disc_end", "iso",
    "iso_score", "introns", "note", "gpi_range", "gpi_L", "gpi_R",
    "gpi_score", "splice_site", "splice_score", "ivs_L", "ivs_R",
    "intron_length", "seq", "cca", "struct",
)


# --------------------------------------------------------------------------

@dataclass
class GpiHit:
    """One ``cmsearch`` group I intron hit, in BED order."""
    dna: str
    start: int   # 0-based
    end: int
    name: str
    score: float
    strand: str
    model_range: str


@dataclass
class Candidate:
    """An ARAGORN split-tRNA call being worked up into a final record."""
    tid: str
    dna: str = ""
    direction: int = 1
    ori: str = "+"
    L: int = 0
    R: int = 0
    a_site: int = 0
    intron_coord: int = 0
    intron_len: int = 0
    start: int = 0
    seq: str = ""
    cca: str = ""
    trunc_start: int = 0
    trunc_end: int = 0
    ttc: str = ""
    torig: str = ""
    ttcold: str = ""
    ghost: str = ""
    presplice_score: float = 0.0
    gpis: list[list[Any]] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    splices: list[str] = field(default_factory=list)
    attrs: dict[str, Any] = field(default_factory=dict)


@dataclass
class Fold:
    """One folding of one splice variant, from tRNAscan-SE or ARAGORN."""
    aa: str = "Undet"
    ac: str = "NNN"
    L: int = 1
    R: int = 0
    score: float = 0.0
    a_site: int = 0
    j_site: int = 0
    disc_fill: int = 0
    disc_end: int = 0
    iso: str = "None"
    iso_score: float = 0.0
    seq: str = ""
    mature: str = ""
    struct: str = ""
    note: str = ""
    cca: str = ""
    introns: str = ""
    splice_score: int = 0
    trunc_start: int = 0
    trunc_end: int = 0
    direction: int = 1
    isos: dict[str, float] = field(default_factory=dict)
    int_ls: list[int] = field(default_factory=list)
    int_rs: list[int] = field(default_factory=list)


# --------------------------------------------------------------------------
# step 1: cmsearch
# --------------------------------------------------------------------------

def find_gpi(fasta: Path, cm: Path, out: Path) -> list[GpiHit]:
    """``Introns``: candidate group I introns from the covariance model."""
    tbl = out / "gpi.tbl"
    if not tbl.exists():
        external.run(["cmsearch", "--cpu", "0", "--tblout", str(tbl),
                      str(Path(cm).resolve()), str(fasta)], cwd=out)
    hits: list[GpiHit] = []
    serial = 0
    for line in tbl.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        if len(f) < 15:
            continue
        try:
            score = float(f[14])
        except ValueError:
            continue
        if score < GPI_MIN_SCORE:
            continue
        trunc = f[10].replace("'", "prime").replace("5prime&3prime", "both")
        model_range = f"{trunc}{f[5]}..{f[6]}"
        a, b = int(f[7]), int(f[8])
        if a > b:
            a, b = b, a
        serial += 1
        hits.append(GpiHit(dna=f[0], start=a - 1, end=b, name=f"gpi{serial}",
                           score=score, strand=f[9], model_range=model_range))
    hits.sort(key=lambda h: (h.dna, h.start))
    return hits


# --------------------------------------------------------------------------
# step 2: ARAGORN
# --------------------------------------------------------------------------

def _parse_aragorn(text: str, names_are_records: bool = True
                   ) -> list[tuple[str, dict[str, Any], str]]:
    """Read ARAGORN 1.2 output into ``(record, call, sequence)`` triples.

    Only genes that carry an ``i(start,length)`` intron notation are
    returned, which is the set ``aragorn1.1 -i`` reported on its ``TI``
    lines.
    """
    out: list[tuple[str, dict[str, Any], str]] = []
    record = ""
    current: dict[str, Any] | None = None
    seq_parts: list[str] = []

    def flush() -> None:
        nonlocal current, seq_parts
        if current is not None:
            out.append((record, current, "".join(seq_parts)))
        current = None
        seq_parts = []

    for line in text.splitlines():
        if line.startswith(">"):
            flush()
            record = line[1:].split()[0]
            continue
        if re.match(r"^\d+ genes? found", line) or "gene found" in line:
            continue
        m = ARAGORN_GENE.match(line)
        if m:
            flush()
            kind, comp, left, right, asite, anticodon, istart, ilen = m.groups()
            if not kind.startswith("tRNA") or istart is None:
                continue
            current = {
                "comp": comp == "c",
                "L": int(left), "R": int(right),
                "a_site_raw": int(asite),
                "anticodon": anticodon.upper(),
                "intron_coord": int(istart),
                "intron_len": int(ilen),
            }
            continue
        if current is not None and re.fullmatch(r"[a-z.]+\s*", line):
            seq_parts.append(line.strip())
    flush()
    return out


def run_aragorn_introns(fasta: Path, out: Path, name: str) -> str:
    """``aragorn -w -t -l -i -seq``: tRNA genes with their introns."""
    dest = out / name
    if not dest.exists():
        external.run(["aragorn", "-w", "-t", "-l", "-i", "-seq",
                      "-o", str(dest), str(fasta)], cwd=out)
    return dest.read_text()


def collect_candidates(text: str) -> dict[str, Candidate]:
    """``Aragorn1``: turn intron-bearing gene calls into candidates."""
    cands: dict[str, Candidate] = {}
    serial = 0
    for record, call, seq in _parse_aragorn(text):
        if call["intron_len"] < MIN_INTRON_LEN:
            log.info("intron too short (%d) in %s", call["intron_len"], record)
            continue
        serial += 1
        tid = f"trna{serial}"
        c = Candidate(tid=tid, dna=record, L=call["L"], R=call["R"],
                      a_site=call["a_site_raw"] + 1,
                      intron_coord=call["intron_coord"],
                      intron_len=call["intron_len"], seq=seq)
        if c.L < 1:
            c.L = 1
        if call["comp"]:
            c.direction, c.ori = -1, "-"
            c.L += 3
        else:
            c.R -= 3
        cands[tid] = c
    for c in cands.values():
        _trim_candidate(c)
    return cands


def _trim_candidate(c: Candidate) -> None:
    """Split the CCA tail off and turn ARAGORN's ``.`` padding into Ns."""
    c.seq = c.seq.upper()
    if len(c.seq) >= 3:
        c.cca = c.seq[-3:].replace(".", "N").rstrip("N")
        c.seq = c.seq[:-3]
    m = re.match(r"^(\.+)", c.seq)
    if m:
        n = len(m.group(1))
        c.seq = c.seq[n:]
        if c.direction > 0:
            c.L += n
            c.trunc_start = n
        else:
            c.R -= n
            c.trunc_end = n
    m = re.search(r"(\.+)$", c.seq)
    if m:
        n = len(m.group(1))
        c.seq = c.seq[:-n]
        if c.direction > 0:
            c.R -= n
            c.trunc_end = n
        else:
            c.L += n
            c.trunc_start = n
    c.seq = c.seq.replace(".", "N")
    if c.trunc_end:
        # Ns at the 3' end improve tRNAscan-SE's calls on truncations
        c.seq += "N" * c.trunc_end


def intersect_gpi(cands: dict[str, Candidate], hits: list[GpiHit]) -> int:
    """Attach intron hits to the split-tRNA calls that contain them.

    The Perl runs two ``bedtools intersect`` passes: first strand-aware with
    ``-f 1`` so the intron must be wholly inside the gene, then a looser one
    that only asks the intron to cover the gene's midpoint.
    """
    count = 0
    genes = [(c.dna, c.L - 1, c.R, c.tid, c.ori) for c in cands.values()]
    for dna, gl, gr, tid, ori in genes:
        for hit in hits:
            if hit.dna != dna or hit.strand != ori:
                continue
            # bedtools -f 1: the intron must be wholly inside the gene.
            # overlap_length takes inclusive coordinates, so the BED hit is
            # converted to 1-based here.
            if intervals.overlap_length(hit.start + 1, hit.end, gl + 1, gr) != \
                    (hit.end - hit.start):
                continue
            cands[tid].gpis.append([hit.start + 1, hit.end, hit.score,
                                    hit.model_range])
            count += 1
    for dna, gl, gr, tid, ori in genes:
        if cands[tid].gpis:
            continue
        mid = int((cands[tid].L + cands[tid].R) / 2)
        for hit in hits:
            if hit.dna != dna:
                continue
            if intervals.overlap_length(hit.start + 1, hit.end, mid, mid) <= 0:
                continue
            cands[tid].gpis.append([hit.start + 1, hit.end, hit.score,
                                    hit.model_range])
            count += 1
    return count


# --------------------------------------------------------------------------
# step 3: ghost exons
# --------------------------------------------------------------------------

def ghost(cands: dict[str, Candidate], out: Path) -> None:
    """``Ghost``: re-fold each candidate's halves in case the ends are wrong."""
    seqs: dict[str, str] = {}
    starts: dict[str, int] = {}
    lines: list[str] = []
    for tid in sorted(cands):
        c = cands[tid]
        if not c.gpis:
            log.info("%s: no group I intron hit, dropped", tid)
            continue
        seq, inc, ln = c.seq, c.intron_coord, c.intron_len
        starts[f"{tid}.5prime"] = starts[f"{tid}.1prime"] = inc - 1
        starts[f"{tid}.3prime"] = 0
        seqs[f"{tid}.5prime"] = seq[inc - 1:] + c.cca
        seqs[f"{tid}.3prime"] = seq[:inc + ln - 1]
        seqs[f"{tid}.1prime"] = seq[inc - 1:inc - 1 + ln]
        for suffix in ("5prime", "3prime", "1prime"):
            lines.append(f">{tid}.{suffix}\n{seqs[f'{tid}.{suffix}']}\n")
    for tid in [t for t in cands if not cands[t].gpis]:
        del cands[tid]
    if not lines:
        return
    fa = out / "ghost.fa"
    fa.write_text("".join(lines))
    text = run_aragorn_introns(fa, out, "ghost.aragorn")
    for record, call, _seq in _parse_aragorn(text):
        if record not in seqs:
            continue
        if call["comp"] or call["intron_len"] < MIN_GHOST_INTRON_LEN:
            continue  # wrong orientation, or intron too short
        tid = record.rsplit(".", 1)[0]
        c = cands.get(tid)
        if c is None:
            continue
        ghost_c = Candidate(tid=record, dna=c.dna, direction=c.direction,
                            ori=c.ori, L=c.L, R=c.R)
        ghost_c.start = starts[record] + call["L"] - 1
        ghost_c.a_site = call["a_site_raw"] + 1
        ghost_c.intron_coord = call["intron_coord"]
        ghost_c.intron_len = call["intron_len"]
        ghost_c.seq = seqs[record][call["L"] - 1:call["R"]].upper()
        _trim_candidate_ghost(ghost_c)
        cands[record] = ghost_c


def _trim_candidate_ghost(c: Candidate) -> None:
    if len(c.seq) >= 3:
        c.cca = c.seq[-3:].replace(".", "N").rstrip("N")
        c.seq = c.seq[:-3]
    m = re.match(r"^(\.+)", c.seq)
    if m:
        n = len(m.group(1))
        c.seq = c.seq[n:]
        if c.direction > 0:
            c.L += n
            c.trunc_start = n
        else:
            c.R -= n
            c.trunc_end = n
    m = re.search(r"(\.+)$", c.seq)
    if m:
        n = len(m.group(1))
        c.seq = c.seq[:-n]
        if c.direction > 0:
            c.R -= n
            c.trunc_end = n
        else:
            c.L += n
            c.trunc_start = n
    c.seq = c.seq.replace(".", "N")
    if c.trunc_end:
        c.seq += "N" * c.trunc_end


# --------------------------------------------------------------------------
# step 4: T-loop
# --------------------------------------------------------------------------

def tloop(cands: dict[str, Candidate], out: Path) -> None:
    """``Tloop``: note the real T-loop and swap in ``TTC`` so tSE will fold it."""
    lines = []
    for tid in sorted(cands):
        c = cands[tid]
        lines.append(f">{tid}\n{_presplice_seq(c)}{c.cca}\n")
    if not lines:
        return
    fa = out / "preT.fa"
    fa.write_text("".join(lines))
    dest = out / "preT.aragorn"
    if not dest.exists():
        external.run(["aragorn", "-w", "-br", "-t", "-l", "-i", "-e",
                      "-o", str(dest), str(fa)], cwd=out)
    tid = ""
    seq = ""
    for line in dest.read_text().splitlines():
        if "found" in line:
            continue
        if line.startswith(">"):
            tid = line[1:].split()[0]
            continue
        if tid and line[:1].islower():
            seq = line.upper()
            continue
        if not tid or "((" not in line:
            continue
        seq = seq.replace(".", "N")
        m = re.match(r"(.*[^(])(\(+t+\)+)", line)
        if not m:
            continue
        struct = m.group(2)
        torig = ttc = seq[len(m.group(1)):len(m.group(1)) + len(struct)]
        inner = re.match(r"([^t]+)", struct)
        offset = len(inner.group(1)) if inner else 0
        ttcold = ttc[offset:offset + 3]
        ttc = ttc[:offset] + "TTC" + ttc[offset + 3:]
        c = cands.get(tid)
        if c is not None:
            c.ttcold, c.torig, c.ttc = ttcold, torig, ttc


def _presplice_seq(c: Candidate) -> str:
    """The gene with all but 12 bp of the intron removed from each end."""
    pos = c.a_site
    if c.a_site > c.intron_coord:
        pos -= c.intron_len
    out = c.seq[:pos] + c.seq[pos:pos + 12].lower()
    pos += c.intron_len
    out += c.seq[pos - 12:pos].lower() + c.seq[pos:]
    return out


# --------------------------------------------------------------------------
# step 5: acceptor stem
# --------------------------------------------------------------------------

def presplice(cands: dict[str, Candidate], out: Path, tax: str,
              gencode: list[str]) -> None:
    """``Presplice``: re-estimate the anticodon stem, and adopt a ghost if better."""
    lines = []
    for tid in sorted(cands):
        c = cands[tid]
        pre = _presplice_seq(c)
        if c.torig:
            pre = pre.replace(c.torig, c.ttc)
        lines.append(f">{tid}.cca={c.cca}.cut=0\n{pre}CCA\n")
        cca2 = (pre[-1] + c.cca)[:-1] if pre else c.cca
        lines.append(f">{tid}.cca={cca2}.cut=1\n{pre[:-1]}CCA\n")
    if not lines:
        return
    fa = out / "prespliced.fa"
    fa.write_text("".join(lines))
    struct = out / "prespliced.struct"
    if not struct.exists():
        external.run(["tRNAscan-SE", "-Q", "-q", "--thread", "1",
                      "-f", str(struct), *gencode, f"-{tax}",
                      "--detail", "--brief", str(fa)], cwd=out)

    picks: dict[str, dict[str, Any]] = {}
    tid = cca = ""
    cut = start = stop = 0
    score = 0.0
    for line in struct.read_text().splitlines():
        if not line or line[:1].isspace():
            continue
        m = re.match(r"^(\S+)\.cca=(\S*)\.cut=(\d+)\.trna\d* \((\d*)-(\d*)", line)
        if m:
            tid, cca, cut = m.group(1), m.group(2), int(m.group(3))
            start, stop = int(m.group(4)) - 1, int(m.group(5))
            continue
        m = re.search(r"Score: ([\d.]+)", line)
        if m:
            score = float(m.group(1))
        m = re.match(r"^Str: (\S+)", line)
        if not m:
            continue
        s = m.group(1)
        closure = re.match(r"^(([^<]+<[^>]+[^<]+>)\.+<)", s)
        if not closure:
            continue
        prev = picks.get(tid)
        if prev and score <= prev["presplice_score"]:
            continue
        ac_l, ac_r = len(closure.group(2)), len(closure.group(1))
        if re.search(r"<\.[.>]{4}\.{20}", line):
            ac_l += 1
            ac_r -= 1
        c = cands[tid]
        picks[tid] = {
            "intron_len": c.intron_len + ac_r - ac_l - 32,
            "a_site": ac_l + 4,
            "presplice_score": score, "start": start, "cca": cca, "cut": cut,
        }

    for tid in sorted(picks):
        p = picks[tid]
        c = cands[tid]
        c.intron_len = p["intron_len"]
        c.a_site = p["a_site"]
        c.presplice_score = p["presplice_score"]
        c.start = p["start"]
        c.cca = p["cca"]
        if p["cut"]:
            c.seq = c.seq[:-1]
        if p["start"]:
            c.seq = c.seq[p["start"]:]
            c.intron_coord -= p["start"]
        m = re.match(r"(.*)\.(\dprime)", tid)
        if not m:
            continue
        orig_id, which = m.group(1), m.group(2)
        if which == "1prime":
            which = "both"
        orig = cands.get(orig_id)
        if orig is None:
            continue
        orig.notes.append(
            f"ghost {which} presplice score {p['presplice_score']} "
            f"(current {orig.presplice_score})")
        if p["presplice_score"] <= orig.presplice_score or orig.ghost:
            continue
        orig.notes.append(f"correct to {which}")
        orig.ghost = which
        for attr in ("start", "a_site", "intron_coord", "intron_len", "seq", "cca"):
            setattr(orig, attr, getattr(c, attr))
        orig.presplice_score = p["presplice_score"]

    for tid in [t for t in cands if re.search(r"prime|both", t)]:
        del cands[tid]


# --------------------------------------------------------------------------
# step 6: splice-site choice
# --------------------------------------------------------------------------

def acceptor_geometry(fold: Fold) -> None:
    """``Acc``: J site, discriminator positions and the CCA trim.

    The ``loops[-1]`` accumulation is introns.pl's, and differs from the
    otherwise identical block in trna.pl (see the module docstring).
    """
    struct = fold.struct or ""
    last = struct.rfind("<")
    fold.disc_end = (last + 1) + 1 if last >= 0 else 1

    expected = 8 if fold.aa == "SeC" else 7
    toy = struct
    loops: list[int] = []
    while True:
        m = re.search(r">\.+<([.<X]+)$", toy)
        if not m:
            break
        loops.insert(0, m.start(1))
        toy = toy[:m.start()] + "X" + m.group(1)
        while True:
            inner = re.search(r">\.*X(\.*<)", toy)
            if not inner:
                break
            loops[-1] += len(inner.group(1))
            toy = toy[:inner.start()] + "X" + toy[inner.end():]
    acc_len = toy.count(">")
    fold.j_site = loops[-1] if loops else 0
    fold.disc_fill = fold.disc_end + expected - acc_len
    if not acc_len:
        fold.disc_end = fold.j_site + expected + 1

    length = len(fold.mature or "")
    if (length > fold.disc_fill and fold.seq.endswith("CCA")
            and fold.struct.endswith("...")):
        fold.seq = fold.seq[:-3]
        fold.struct = fold.struct[:-3]
        fold.cca = "disc_fill"
    elif (length == fold.disc_end + 3 and fold.seq.endswith("CCA")
            and fold.struct.endswith("...")):
        fold.seq = fold.seq[:-3]
        fold.struct = fold.struct[:-3]
        fold.cca = "disc_end"
    if fold.cca:
        if fold.direction > 0:
            fold.R -= 3
        else:
            fold.L += 3


def build_splicings(cands: dict[str, Candidate], out: Path
                    ) -> tuple[dict[str, dict[str, str]], dict[str, int]]:
    """Write the eight anticodon-loop splicings of every candidate."""
    seqs: dict[str, dict[str, str]] = {}
    lengths: dict[str, int] = {}
    lines: list[str] = []
    for tid in sorted(cands):
        c = cands[tid]
        seq = c.seq
        if c.torig:
            seq = seq.replace(c.torig, c.ttc)
        pos = c.a_site - 4
        for i in range(8):
            exon1 = seq[:pos]
            intron = seq[pos:pos + c.intron_len].lower()
            exon2 = seq[pos + c.intron_len:]
            key = (f"{i}{exon1[-1:]}{intron[-1:]}").replace("t", "u").replace("T", "U")
            lines.append(f">{tid}.{key}\n{exon1}{exon2}\n")
            lengths[tid] = len(exon1) + len(exon2)
            seqs.setdefault(tid, {})[key] = f"{exon1}{intron}{exon2}"
            pos += 1
    (out / "spliced.fa").write_text("".join(lines))
    return seqs, lengths


def scan(out: Path, tax: str, gencode: list[str]) -> dict[str, dict[str, Fold]]:
    """``Scan``: fold every splicing with tRNAscan-SE."""
    fa = out / "spliced.fa"
    iso = out / "spliced.iso"
    struct = out / "spliced.struct"
    tab = out / "spliced.out"
    if not iso.exists():
        external.run(["tRNAscan-SE", "-Q", "-q", "--thread", "1",
                      "-s", str(iso), "-f", str(struct), "-o", str(tab),
                      *gencode, f"-{tax}", "--detail", "--brief", str(fa)],
                     cwd=out)

    folds: dict[str, dict[str, Fold]] = {}

    def get(tid: str, splice: str) -> Fold:
        return folds.setdefault(tid, {}).setdefault(splice, Fold())

    tid = splice = ""
    for line in struct.read_text().splitlines():
        if not line or line[:1].isspace():
            continue
        m = re.match(r"^(\S+)\.trna\d* \(\d*-\d*", line)
        if m:
            name = m.group(1)
            tid, splice = name.rsplit(".", 1)
            get(tid, splice)
            continue
        m = re.match(r"^Type: \S+\s+Anticodon: \S+ at (\d+)\S* \S+\s+Score: \S+", line)
        if m:
            get(tid, splice).a_site = int(m.group(1)) + 1
            continue
        m = re.match(r"^Possible intron: (\d+)-(\d+)", line)
        if m:
            f = get(tid, splice)
            f.int_ls.append(int(m.group(1)))
            f.int_rs.append(int(m.group(2)))
            continue
        if line.startswith("Possible"):
            continue
        m = re.match(r"^Pre: (\S+)", line)
        if m:
            text = m.group(1)
            while True:
                new = re.sub(r"\[([^\]]*)\]", lambda g: g.group(1).lower(), text, count=1)
                if new == text:
                    break
                text = new
            get(tid, splice).seq = text
            continue
        m = re.match(r"^Seq: (\S+)", line)
        if m:
            get(tid, splice).mature = m.group(1)
            continue
        m = re.match(r"^Str: (\S+)", line)
        if m:
            get(tid, splice).struct = m.group(1)
            continue
        log.warning("cannot parse tRNAscan-SE line %r", line)

    if iso.exists():
        for line in iso.read_text().splitlines():
            if not line.strip():
                continue
            f = line.split("\t")
            name = f[0].rsplit(".trna", 1)[0]
            tid, splice = name.rsplit(".", 1)
            fold = get(tid, splice)
            for i, isotype in enumerate(ISOTYPES):
                try:
                    value = float(f[2 + i])
                except (IndexError, ValueError):
                    value = 0.0
                fold.isos[isotype] = max(value, 0.0)

    for line in tab.read_text().splitlines():
        if not line.strip():
            continue
        trimmed = re.sub(r"\s+\d+", "", line, count=1)
        f = trimmed.split("\t")
        name = f[0]
        tid, splice = name.rsplit(".", 1)
        fold = get(tid, splice)
        fold.direction = 1
        fold.L, fold.R = int(f[1]), int(f[2])
        fold.aa, fold.ac = f[3], f[4]
        fold.score = float(f[7]) if f[7] else 0.0
        fold.iso = f[8]
        fold.iso_score = float(f[9]) if f[9] else 0.0
        fold.note = f[10] if len(f) > 10 else ""
        if fold.L == 0:
            fold.L = 1
            if fold.struct.startswith(".>"):
                fold.struct = fold.struct[1:]
            else:
                log.warning("hard truncation unresolved: %s", line)
        m = re.search(r"IPD:([0-9.\-]+)", fold.note or "")
        if m:
            fold.iso_score += float(m.group(1))
        original = fold.aa
        if (fold.isos.get("fMet", 0) > fold.isos.get("Met", 0)
                and original == "Met"):
            fold.aa, fold.iso_score = "fMet", fold.isos["fMet"]
        if (fold.isos.get("Ile2", 0) > fold.isos.get("Met", 0)
                and fold.isos.get("Ile2", 0) > fold.isos.get("fMet", 0)
                and original == "Met"):
            fold.aa, fold.iso_score = "Ile2", fold.isos["Ile2"]
        if original == "Met" and fold.aa != "Met":
            fold.note += ",original call Met"
        if fold.seq:
            test = re.sub(r"[a-z]+", "", fold.seq)
            if test != fold.mature:
                log.warning("spliced pre != mature for %s", tid)
        else:
            fold.seq = fold.mature
        acceptor_geometry(fold)
        total = 0
        spans = []
        for i, left in enumerate(fold.int_ls):
            right = fold.int_rs[i]
            spans.append(f"{left}..{right}")
            length = right - left + 1
            if fold.a_site >= left:
                fold.a_site += length
            total += length
        fold.introns = ",".join(spans)
        fold.j_site += total
        fold.disc_fill += total
        fold.disc_end += total
    return folds


# --------------------------------------------------------------------------
# driver
# --------------------------------------------------------------------------

def search(
    fasta: Path | str,
    dbdir: Path | str,
    workdir: Path | str,
    tax: str = "B",
    gencode: list[str] | None = None,
) -> Path | None:
    """Find group I introns in tRNAs and write ``trna/introns.gff``.

    Returns the path to the GFF, or ``None`` when no intron-bearing tRNA
    survives.
    """
    fasta = Path(fasta).resolve()
    dbdir = Path(dbdir)
    workdir = Path(workdir)
    trna_dir = workdir / "trna"
    out = trna_dir / "introns"
    out.mkdir(parents=True, exist_ok=True)
    gencode = gencode or []
    alt_cta: str | None = None
    if tax == "M":
        tax, alt_cta = "B", "Trp"
        gencode = ["-g", str(dbdir / "gencode" / "gcode.othmito")]
    elif tax == "G":
        tax, alt_cta = "B", "Gly"
        gencode = ["-g", str(dbdir / "gencode" / "gcode.gracil")]
    elif tax == "A":
        # archaeal mode ruins bacterial tRNAs that were miscalled as archaeal
        tax = "B"

    log.info("examining group I introns in %s", fasta)
    hits = find_gpi(fasta, dbdir / "cm" / "gpi_bact_trna.cm", out)
    if not hits:
        log.info("no group I introns detected")
        return None

    cands = collect_candidates(run_aragorn_introns(fasta, out, "introns.aragorn"))
    if not cands:
        log.info("no split tRNA calls")
        return None
    log.info("%d original split tRNA calls", len(cands))

    if not intersect_gpi(cands, hits):
        log.info("no group I intron within a split tRNA call")
        return None

    ghost(cands, out)
    tloop(cands, out)
    presplice(cands, out, tax, gencode)
    seqs, lengths = build_splicings(cands, out)
    folds = scan(out, tax, gencode)

    final = _choose(cands, folds, seqs, lengths, alt_cta)
    path = trna_dir / "introns.gff"
    _write(path, cands, final)
    log.info("%d group I intron-containing tRNAs survive", len(final))
    return path


def _choose(cands: dict[str, Candidate], folds: dict[str, dict[str, Fold]],
            seqs: dict[str, dict[str, str]], lengths: dict[str, int],
            alt_cta: str | None) -> list[str]:
    """Score each splice site, pick the best, and finish the record."""
    for tid in sorted(folds):
        for key in sorted(folds[tid]):
            fold = folds[tid][key]
            m = re.match(r"^(\d)([A-Za-z])([A-Za-z])", key)
            if not m:
                log.warning("cannot parse splice %s %s", key, tid)
                continue
            _pos, pre, omega = m.groups()
            label = (f"{ONE_LETTER.get(fold.aa, 'X')}{key}"
                     f"{round(10 * fold.iso_score):.0f}"
                     f"{ONE_LETTER.get(fold.iso, 'X')}")
            cands[tid].splices.append(label)
            # Ug is the canonical group I splice junction: 5 is the best score
            fold.splice_score = (3 if omega == "g" else 0) + \
                                (2 if pre == "U" else 1 if pre == "C" else 0)

    final: list[str] = []
    for tid in sorted(cands):
        options = folds.get(tid) or {}
        if not options:
            log.info("%s: no tRNAscan-SE hits", tid)
            continue
        pick = sorted(options,
                      key=lambda k: (-options[k].splice_score,
                                     -options[k].iso_score))[0]
        fold = options[pick]
        c = cands[tid]
        c.attrs["splice_site"] = pick
        c.seq = seqs[tid][pick]

        if fold.L != 1:
            diff = fold.L - 1
            if c.direction == 1:
                c.L += diff
            else:
                c.R -= diff
            c.seq = c.seq[diff:]
        if fold.R < lengths[tid]:
            for _ in range(lengths[tid] - fold.R):
                if not c.seq:
                    break
                last, c.seq = c.seq[-1], c.seq[:-1]
                if last == "N":
                    continue
                c.cca = last + c.cca
                if c.direction == 1:
                    c.R -= 1
                else:
                    c.L += 1
            c.cca = c.cca[:3]
        c.seq = c.seq.rstrip("N")

        trimmed = re.sub(r"[A-Z]+$", "", c.seq)
        ivs_r = len(trimmed)
        ivs_l = len(re.sub(r"[a-z]+$", "", trimmed))
        c.attrs["ivs_L"] = ivs_l
        c.attrs["ivs_R"] = ivs_r
        c.attrs["intron_length"] = ivs_r - ivs_l
        if ivs_r - ivs_l < SHORT_INTRON_WARN:
            log.warning("%s: intron short (%d)", tid, ivs_r - ivs_l)
        if fold.introns:
            log.warning("%s: tRNAscan-SE called a post-splicing intron", tid)
            continue
        if fold.note:
            c.notes.append(fold.note)

        c.attrs.update({
            "struct": fold.struct, "ac": fold.ac, "aa": fold.aa,
            "a_site": fold.a_site, "score": fold.score, "iso": fold.iso,
            "iso_score": fold.iso_score, "disc_fill": fold.disc_fill,
            "disc_end": fold.disc_end, "introns": fold.introns,
            "splice_score": fold.splice_score, "cca": c.cca,
        })
        if c.attrs["a_site"] > ivs_l:
            c.attrs["a_site"] += ivs_r - ivs_l
        if fold.ac == "CTA" and alt_cta:
            c.attrs["aa"] = alt_cta
        c.attrs["j_site"] = c.R - c.L - 6
        if c.attrs["aa"] == "SeC":
            c.attrs["j_site"] -= 1

        best = sorted(c.gpis, key=lambda g: -g[2])[0]
        left, right, gpi_score, gpi_range = best
        if c.ori == "+":
            left, right = left - c.L + 1, right - c.L + 1
        else:
            left, right = c.R - left + 1, c.R - right + 1
            left, right = right, left
        c.attrs["gpi_L"] = left - 1
        c.attrs["gpi_R"] = right
        c.attrs["gpi_score"] = gpi_score
        c.attrs["gpi_range"] = gpi_range
        final.append(tid)
    return final


def _write(path: Path, cands: dict[str, Candidate], final: list[str]) -> None:
    lines = []
    for tid in sorted(final):
        c = cands[tid]
        if c.notes:
            c.attrs["note"] = ",".join(c.notes)
        if c.ttc and c.torig:
            c.seq = c.seq.replace(c.ttc, c.torig)
        if c.direction == 1:
            c.L += c.start
            c.R = c.L + len(c.seq) - 1
        else:
            c.R -= c.start
            c.L = c.R - len(c.seq) + 1
        if c.L < 1:
            c.L = 1
        c.attrs["seq"] = c.seq
        ident = f"{c.attrs.get('aa', '')}.{c.attrs.get('splice_site', '')}"
        row = "\t".join([c.dna, "tfind", "tRNA_gpIintron", str(c.L), str(c.R),
                         str(c.attrs.get("score", "")), c.ori, "."])
        row += f"\tID={ident};"
        for key in OUTPUT_ATTRS:
            value = c.attrs.get(key)
            row += f"{key}={'' if value is None else value};"
        row += f"ttc={c.ttcold};splices={','.join(c.splices)};"
        lines.append(row)
    path.write_text("".join(line + "\n" for line in lines))
