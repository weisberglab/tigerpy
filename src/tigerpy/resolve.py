"""Port of TIGER 2.1's ``resolve.pl``.

``resolve.pl`` is the last stage of the pipeline.  It takes the two
independent call sets -- ``islander.gff`` from the split-tRNA search and
``genome.island.merge.gff`` from the comparative search -- and reconciles
them into a single non-redundant set of island calls, ``resolve3.gff``.

The reconciliation works on *ends* rather than on islands.  Two calls that
place a boundary inside the same overlap window share an end; a connected
set of ends is a *tandem*, a nest of elements that have integrated into
one another.  A tandem is then cut into *spans* at the points that give
the best total score, spans without an integrase are dropped, and
overlapping spans are resolved in favour of the best supported one.

Deviations from the Perl, all deliberate:

* ``resolve.pl`` has a leftover debug ``die if scalar @cuts > 5`` in
  ``TandemSplit`` that aborts the whole run on any tandem cut into more
  than five pieces.  Here that is a warning, not a fatal error.
* Perl's hash iteration order is pseudo-random, so several loops in the
  original visit islands, tandems and ends in an arbitrary order.  This
  port uses insertion order throughout, which makes a run reproducible.
  Where the original explicitly picks "one at random" the first in
  insertion order is taken.
* ``resolve.pl`` shells out to ``relAbun.pl`` through a scratch
  ``test.fa``; this computes the same relative abundances in process.

The scoring itself, the cut search, the rejection rules and the output
formatting are faithful, including the quirks noted in the docstrings
below.
"""

from __future__ import annotations

import logging
import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Iterable

from . import stats as stats_mod

log = logging.getLogger(__name__)

CUTOFF = 0.51
MAX_ISLE = 200000
CRITERION = "bestSupp"

#: ``minIsle`` depends on the logic mode: strict discards anything under
#: 5 kb, lenient keeps down to 2 kb.
MIN_ISLE_STRICT = 5000
MIN_ISLE_LENIENT = 2000

AA_LOOKUP = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Glu": "E",
    "Gln": "Q", "Gly": "G", "His": "H", "Ile": "I", "Ile2": "J", "Leu": "L",
    "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T",
    "Trp": "W", "Tyr": "Y", "Val": "V", "Pyl": "O", "SeC": "U", "SeC(p)": "U",
    "tmRNA": "Z", "iMet": "B", "fMet": "B", "Sup": "X", "Undet": "?",
}

SCORE_FIELDS = (
    "len", "deltaint", "deltaside", "ints", "foreign", "housekeep",
    "hypoth", "delta_GC", "dinuc", "overall", "logscore",
)


# --------------------------------------------------------------------------
# number formatting
# --------------------------------------------------------------------------

def perl_num(value: Any) -> str:
    """Render a number the way Perl stringifies it (``%.15g``).

    Perl's default numeric stringification keeps fifteen significant
    digits and drops trailing zeros, so ``0.000273595840276885`` rather
    than Python's ``0.00027359584027688503``.  The attribute strings this
    module writes have to match the Perl byte for byte, so every number
    that lands in a GFF attribute goes through here.
    """
    if isinstance(value, str):
        return value
    if isinstance(value, bool):  # pragma: no cover - defensive
        return "1" if value else ""
    if isinstance(value, int):
        return str(value)
    if value is None:
        return ""
    if isinstance(value, float):
        if value != value or math.isinf(value):  # pragma: no cover
            return repr(value)
        if value == int(value) and abs(value) < 1e15:
            return str(int(value))
        return f"{value:.15g}"
    return str(value)


def log10(x: float) -> float:
    return math.log(x) / math.log(10)


def _num(text: Any) -> float:
    """Perl-style numeric coercion of a possibly-stringy field."""
    if isinstance(text, (int, float)):
        return float(text)
    if text is None or text == "":
        return 0.0
    m = re.match(r"\s*[-+]?(\d+\.?\d*([eE][-+]?\d+)?|\.\d+([eE][-+]?\d+)?)", str(text))
    return float(m.group(0)) if m else 0.0


def read_file(path: Path | str) -> list[str]:
    """``resolve.pl``'s ``ReadFile``: comment lines dropped, missing file ok."""
    p = Path(path)
    if not p.exists():
        return []
    out = []
    for line in p.read_text().splitlines():
        if line.startswith("#"):
            continue
        out.append(line)
    return out


def parse_attrs(field9: str) -> dict[str, str]:
    """Split a GFF attribute column the way ``resolve.pl`` does.

    Only ``key=value`` pairs with a *non-empty* value are kept, which is
    why ``questionable=;`` never produces a key.
    """
    attrs: dict[str, str] = {}
    for part in field9.split(";"):
        m = re.match(r"^([^=]+)=([^;]+)", part)
        if m:
            attrs[m.group(1)] = m.group(2)
    return attrs


# --------------------------------------------------------------------------
# scoring
# --------------------------------------------------------------------------

def score(
    length: float,
    delta_int: float,
    foreign: float,
    housekeep: float,
    hypoth: float,
    delta_gc: float,
    dinuc: float,
) -> tuple[float, float]:
    """The logistic false-positive score, ``resolve.pl``'s ``Score``.

    Returns ``(overall, logscore)``; ``logscore`` is the log of the score
    relative to the 0.51 cutoff, so a positive value means the call looks
    like a false positive and the GFF score column carries its negation.
    """
    length = _num(length)
    delta_int = _num(delta_int)
    sco = math.exp(
        30.6077118
        + -8.2975315 * log10(length)
        + -0.3310587 * log10(delta_int)
        + -3.2087991 * _num(foreign)
        + -1.7145020 * _num(housekeep)
        + -22.2829392 * _num(hypoth)
        + -16.0497881 * log10(abs(_num(delta_gc)) + 0.01)
        + -149.2433560 * _num(dinuc)
    )
    return sco, log10(sco) - log10(CUTOFF)


# --------------------------------------------------------------------------
# genome context
# --------------------------------------------------------------------------

@dataclass
class ReplStats:
    name: str
    length: int = 0
    circ: str = ""
    replicon: str = ""
    cds: int = 0
    pfam: int = 0
    hypoth: float = 0.0
    hskp: float = 0.0
    forn: float = 0.0
    dna_ra: list[float] = field(default_factory=list)
    annots: list[dict] = field(default_factory=list)
    seq: str = ""


class Genome:
    """``genome.stats`` + ``genome.gff`` + ``genome.fa``, as ``Load_dna`` reads them."""

    def __init__(self, workdir: Path, strict: bool = False):
        self.dir = Path(workdir)
        self.strict = strict
        self.stats: dict[str, ReplStats] = {}
        self.rrna: dict[str, list[tuple[int, int, str]]] = {}
        self.int_list: dict[str, dict[str, tuple[int, int, int]]] = {}
        self._load_stats()
        self._load_gff()
        self._load_fasta()

    def _load_stats(self) -> None:
        for line in read_file(self.dir / "genome.stats"):
            f = line.split("\t")
            if len(f) < 2:
                continue
            name = f[0]
            if name == "all":
                continue
            s = ReplStats(name=name)
            s.length = int(_num(f[1]))
            s.circ = f[2]
            s.replicon = f[3]
            s.cds = int(_num(f[4]))
            s.pfam = int(_num(f[5]))
            s.hypoth = _num(f[6])
            s.hskp = _num(f[7])
            s.forn = _num(f[8])
            s.dna_ra = [_num(x) for x in f[9:]]
            self.stats[name] = s

    def _load_gff(self) -> None:
        """Read ``genome.gff`` into per-replicon feature lists.

        This also builds the integrase list and the rRNA list, which
        ``resolve.pl`` builds in ``IntList`` from a second pass over the
        same file.  In strict logic only Y-Int, S-Int and Tnp annotations
        count as integrases; in lenient logic every ``annot=`` does.
        """
        for line in read_file(self.dir / "genome.gff"):
            f = line.split("\t")
            if len(f) < 9:
                continue
            entry = {
                "dna": f[0], "source": f[1], "type": f[2],
                "L": int(_num(f[3])), "R": int(_num(f[4])),
                "supp": f[5], "orient": f[6], "line": line,
            }
            entry.update(parse_attrs(f[8]))
            self.stats.setdefault(f[0], ReplStats(name=f[0])).annots.append(entry)

            m = re.search(r"\trRNA\t.*product=(23S|16S) ribosomal RNA", line)
            if m:
                self.rrna.setdefault(f[0], []).append(
                    (int(_num(f[3])), int(_num(f[4])), m.group(1))
                )

            if self.strict:
                am = re.search(r"annot=(Y-Int[^;]*|S-Int[^;]*|Tnp[^;]*);", f[8])
            else:
                am = re.search(r"annot=([^;]+)", f[8])
            if not am:
                continue
            annot = am.group(1)
            self.int_list.setdefault(f[0], {})[annot] = (
                int(_num(f[3])), int(_num(f[4])),
                int((int(_num(f[3])) + int(_num(f[4]))) / 2),
            )

    def _load_fasta(self) -> None:
        name = ""
        chunks: dict[str, list[str]] = {}
        for line in read_file(self.dir / "genome.fa"):
            if line.startswith(">"):
                name = line[1:].split()[0]
                chunks.setdefault(name, [])
                continue
            chunks.setdefault(name, []).append(line.strip())
        for key, parts in chunks.items():
            self.stats.setdefault(key, ReplStats(name=key)).seq = "".join(parts)

    # -- the three scoring ingredients -------------------------------------

    def length_of(self, dna: str, left: int, right: int) -> int:
        if right < left:
            return right + self.stats[dna].length - left + 1
        return right - left + 1

    def int_overlap(self, dna: str, left: int, right: int) -> tuple[str, str, Any]:
        """``IntOverlap``: integrases in the interval and the distance to the nearest end.

        An integrase whose midpoint falls outside the interval is held in
        reserve; if nothing else is found the closest reserve is returned
        in place of the integrase list, with a distance of 1.  That is how
        the Perl behaves and the downstream code depends on it.
        """
        ints: list[str] = []
        reserves: dict[str, int] = {}
        d = {"L": 200000, "R": 200000}
        side = ""
        for name, (lint, rint, mid) in self.int_list.get(dna, {}).items():
            if rint < left or lint > right:
                continue
            delta = {"L": lint - left, "R": right - rint}
            if mid < left:
                reserves[f"L{name}:{lint}-{rint}"] = delta["L"]
                continue
            if mid > right:
                reserves[f"R{name}:{lint}-{rint}"] = delta["R"]
                continue
            for key in ("L", "R"):
                if delta[key] < 1:
                    delta[key] = 1
                if delta[key] < d[key]:
                    d[key] = delta[key]
            ints.append(f"{name}:{lint}-{rint}")
        best: Any = d["L"]
        if d["L"] < d["R"]:
            side = "L"
        elif d["L"] > d["R"]:
            side = "R"
            best = d["R"]
        elif ints:
            side = "LR"
        if ints or not reserves:
            return ",".join(ints), side, best
        pick = min(reserves, key=lambda k: reserves[k])
        return pick[1:], pick[0], 1

    def foreign(self, dna: str, left: int, right: int, origin: int) -> tuple[float, float, float]:
        """``Foreign``: Pfam-enrichment deltas for the interval against the replicon.

        Proteins annotated as mobility genes (``annot`` starting P or R)
        count if they merely overlap; every other CDS has to be wholly
        inside the interval.
        """
        cds = hypoth = pfam = 0
        forn = hskp = 0.0
        s = self.stats[dna]
        for prot in s.annots:
            if prot.get("type") != "CDS":
                continue
            annot = prot.get("annot")
            if annot and annot[:1] in ("P", "R"):
                if prot["R"] < left or prot["L"] > right:
                    continue
            else:
                if origin == 1:
                    if prot["L"] <= left and prot["R"] >= right:
                        continue
                else:
                    if not (prot["L"] >= left and prot["R"] <= right):
                        if prot["L"] > right:
                            break
                        continue
                    if prot["L"] > right:
                        break
            cds += 1
            pf = prot.get("pfam1")
            if pf:
                pfam += 1
                forn += self.forn_enrich.get(pf, 0.0)
                hskp += self.hskp_enrich.get(pf, 0.0)
            else:
                hypoth += 1
        cds = cds or 1
        pfam = pfam or 1
        return (
            hypoth / cds - s.hypoth,
            forn / pfam - s.forn,
            hskp / pfam - s.hskp,
        )

    def bias(self, dna: str, left: int, right: int) -> tuple[float, float]:
        """``Bias``: composition skew of the interval against the replicon.

        Note the sequence ``resolve.pl`` actually measures.  The
        around-the-origin branch is commented out in the Perl and the
        remaining line always builds ``seq[L-1:] + seq[:R]`` -- the
        *complement* of the island plus both flanks, not the island.  The
        resulting ``delta_GC`` and ``dinuc`` are therefore much smaller
        than the ones ``tiger.pl`` records for the same call.  Changing it
        would change every score, so it is kept.
        """
        seq = self.stats[dna].seq
        test = seq[left - 1:] + seq[:right]
        return stats_mod.composition_bias(test, self.stats[dna].dna_ra, circular=True)

    def scores(self, dna: str, left: int, right: int, origin: int = -1) -> list[Any]:
        length = self.length_of(dna, left, right)
        ints, deltaside, delta_int = self.int_overlap(dna, left, right)
        delta_gc, dinuc = self.bias(dna, left, right)
        hypoth, forn, hskp = self.foreign(dna, left, right, origin)
        overall, logscore = score(length, delta_int, forn, hskp, hypoth, delta_gc, dinuc)
        return [length, delta_int, deltaside, ints, forn, hskp, hypoth,
                delta_gc, dinuc, overall, logscore]


# --------------------------------------------------------------------------
# the resolver
# --------------------------------------------------------------------------

@dataclass
class End:
    coord: int
    L: int
    R: int
    order: int
    nominal: int
    founder: str
    members: dict[str, int] = field(default_factory=dict)
    supp: float = 0.0
    center: int | None = None
    trna: dict[str, int] = field(default_factory=dict)


class Resolver:
    """Combine Islander and TIGER calls into a single island set."""

    def __init__(
        self,
        workdir: Path | str,
        dbdir: Path | str,
        mode: str = "mixed",
        logic: str = "lenient",
    ):
        self.dir = Path(workdir)
        self.db = Path(dbdir)
        self.mode = {"tiger": mode in ("tiger", "mixed"),
                     "islander": mode in ("islander", "mixed")}
        self.strict = logic == "strict"
        self.min_isle = MIN_ISLE_STRICT if self.strict else MIN_ISLE_LENIENT

        self.genome = Genome(self.dir, strict=self.strict)
        self.genome.hskp_enrich = self._load_pairs(self.db / "housekeep_enrich.txt")
        self.genome.forn_enrich = self._load_pairs(self.db / "foreign_enrich.txt")
        self.contexts = self._load_pairs(self.db / "contextnames.txt", numeric=False)
        self.tand_cur = self._load_tandem_curate()
        self.supconfl = self._load_sup_conflict()

        self.isl: dict[str, dict[int, dict]] = {}
        self.ends: dict[str, dict[int, End]] = {}
        self.tandems: dict[str, dict[str, dict]] = {}
        self.prev_scores: dict[str, dict[int, dict[int, dict]]] = {}
        self.trnas: dict[str, list[dict]] = {}
        self.uniq_isles: dict[str, int] = {}
        self.serials: dict[str, int] = {}
        self.gnm: dict[str, float] = {}
        self.endorder = 0
        self.islct = 0
        self.nick = "No_Nick"
        self.org = ""

    # -- loaders -----------------------------------------------------------

    @staticmethod
    def _load_pairs(path: Path, numeric: bool = True) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for line in read_file(path):
            m = re.match(r"(\S+)\t(\S+)", line)
            if m:
                out[m.group(1)] = float(m.group(2)) if numeric else m.group(2)
        return out

    def _load_tandem_curate(self) -> dict[str, str]:
        out = {}
        for line in read_file(self.db / "tandems.curate"):
            f = line.split("\t")
            if len(f) >= 2:
                out[f[0]] = f[1]
        return out

    def _load_sup_conflict(self) -> dict[str, int]:
        """``db/raw.sup.conflict`` is absent from the TIGER 2.1 release.

        ``ReadFile`` returns nothing for a missing file, so the Perl runs
        with an empty conflict table rather than failing; this does the
        same.
        """
        out: dict[str, int] = {}
        for i, line in enumerate(read_file(self.db / "raw.sup.conflict"), start=1):
            for token in line.split():
                out[token] = i
        return out

    def load_prev_scores(self) -> None:
        for line in read_file(self.dir / "prevScores.gff"):
            f = line.split("\t")
            if len(f) < 9:
                continue
            p: dict[str, Any] = {}
            rest = f[8]
            for cat in ("ints", "deltaside", "len", "deltaint", "foreign",
                        "housekeep", "hypoth", "delta_GC", "dinuc",
                        "overall", "logscore"):
                m = re.search(rf";{re.escape(cat)}=([^;]*)", rest)
                if not m:
                    raise ValueError(f"prevScores.gff: missing {cat} in {f[8]}")
                rest = rest[:m.start()] + rest[m.end():]
                p[cat] = m.group(1)
            p["overall"], p["logscore"] = score(
                p["len"], p["deltaint"], p["foreign"], p["housekeep"],
                p["hypoth"], p["delta_GC"], p["dinuc"])
            for cat in ("len", "ints", "deltaside", "deltaint", "foreign",
                        "housekeep", "hypoth", "delta_GC", "dinuc",
                        "overall", "logscore"):
                rest += f"{cat}={perl_num(p[cat])};"
            f[8] = rest
            p["line"] = "\t".join(f)
            self.prev_scores.setdefault(f[0], {}).setdefault(
                int(_num(f[3])), {})[int(_num(f[4]))] = p

    def load_trna(self) -> None:
        for line in read_file(self.dir / "trna" / "ttm.gff"):
            f = line.split("\t")
            if len(f) < 9:
                continue
            ident = "Z"
            m = re.search(r"aa=([^;]+)", line)
            if m:
                ident = AA_LOOKUP.get(m.group(1), "Z")
            if re.search(r"questionable=[^;]", line):
                ident = "?"
            lst = self.trnas.setdefault(f[0], [])
            lst.append({"L": int(_num(f[3])), "R": int(_num(f[4])),
                        "id": f"{1 + len(lst)}{ident}"})

    def load_tax(self) -> None:
        taxa = ["?"] * 8
        self.nick = "No_Nick"
        for line in read_file(self.dir / "genome.tax"):
            f = line.split("\t")
            taxa = f[2].split(";") + [f[1]]
            self.nick = f[4]
        self.org = ""
        for key in ("division", "phylum", "order", "class", "family",
                    "genus", "species", "org"):
            self.org += f"{key}={taxa.pop(0) if taxa else '?'};"

    # -- end graph ---------------------------------------------------------

    def _ends(self, dna: str, ident: int, supp: float, left: int, right: int,
              ll: int, lr: int, rl: int, rr: int, center: int | None) -> tuple[int, int]:
        """``Ends``: place an island's two boundaries into the end graph.

        Each boundary carries an overlap window (``LL..LR`` for the left
        end, ``RL..RR`` for the right).  A boundary joins every existing
        end whose window it touches, widening that window; when widening
        makes two ends touch, the younger is folded into the older and the
        islands that referenced it are repointed.
        """
        pos = {"L": left, "R": right}
        win = {"L": (ll, lr), "R": (rl, rr)}
        ends = self.ends.setdefault(dna, {})
        for side in ("L", "R"):
            wl, wr = win[side]
            if pos[side] < wl:
                pos[side] = wl
            if pos[side] > wr:
                pos[side] = wr
            expand = None
            done = 0
            for coord in sorted(ends):
                j = ends.get(coord)
                if j is None:
                    continue
                if wl > j.R:
                    continue
                if wr < j.L:
                    break
                if wl < j.L:
                    j.L = wl
                    expand = coord
                if wr > j.R:
                    j.R = wr
                    expand = coord
                j.members[f"{ident}{side}"] = j.members.get(f"{ident}{side}", 0) + 1
                j.supp += supp
                pos[side] = j.coord
                done += 1
            if not done:
                self.endorder += 1
                node = End(coord=pos[side], L=wl, R=wr, order=self.endorder,
                           nominal=pos[side], founder=f"{ident}{side}",
                           members={f"{ident}{side}": 1}, supp=supp)
                if center is not None and pos[side] == center:
                    node.center = center
                ends[pos[side]] = node
            if expand is None:
                continue
            to = ends[expand]
            for coord in sorted(ends):
                frm = ends.get(coord)
                if frm is None:
                    continue
                if to.L > frm.R:
                    continue
                if to.R < frm.L:
                    break
                if frm.coord == expand:
                    continue
                if frm.order < to.order:
                    frm, to = to, frm
                    expand = to.coord
                    pos[side] = to.coord
                for member in list(frm.members):
                    to.members[member] = to.members.get(member, 0) + 1
                    m = re.match(r"(.*)([LR])$", member)
                    if not m:
                        raise ValueError(f"{dna} {member} parse")
                    self.isl[dna][int(m.group(1))]["end" + m.group(2)] = to.coord
                if frm.L < to.L:
                    to.L = frm.L
                if frm.R > to.R:
                    to.R = frm.R
                ends.pop(frm.coord, None)
        return pos["L"], pos["R"]

    def end_count(self) -> int:
        total = sum(len(v) for v in self.ends.values())
        log.info("%d ends", total)
        return total

    def end_trna(self) -> None:
        for dna, ends in self.ends.items():
            for end, node in ends.items():
                for t in self.trnas.get(dna, []):
                    if t["R"] < end:
                        continue
                    if t["L"] > end:
                        break
                    node.trna[t["id"]] = 1

    # -- input readers -----------------------------------------------------

    def _rrna_operon(self, dna: str, left: int, right: int) -> bool:
        flag: dict[str, int] = {}
        for a, b, kind in self.genome.rrna.get(dna, []):
            if a > right:
                break
            if b < left:
                continue
            flag[kind] = flag.get(kind, 0) + 1
        return bool(flag.get("23S") and flag.get("16S"))

    def read_islander(self, path: Path | str) -> None:
        """Read ``islander.gff``, the split-tRNA call set."""
        for line in read_file(path):
            if "replicon=Plm" in line:
                continue
            f = line.split("\t")
            if len(f) < 9:
                continue
            entry: dict[str, Any] = {
                "dna": f[0], "source": "Islander", "L": int(_num(f[3])),
                "R": int(_num(f[4])), "score": f[5], "orient": f[6],
                "trnaSide": "L", "line": line, "f8": f[8],
                "reject_type": "final", "supp": 0, "rRNA": "",
            }
            for key, value in parse_attrs(f[8]).items():
                entry.setdefault(key, value)
            if self._rrna_operon(f[0], entry["L"], entry["R"]):
                log.info("Rejecting %s:%d-%d, rRNA operon", f[0], entry["L"], entry["R"])
                continue
            if _num(entry.get("origin")) == 1:
                continue
            entry["brief"] = (
                f"{(entry['R'] - entry['L'] + 1) / 1000:.0f}.{entry.get('tRNA_aa', '')}"
            )
            entry["target"] = entry.get("tRNA_aa", "")

            coord, direction = entry["L"], 1
            hit_start = _num(entry.get("hitStart"))
            if abs(hit_start - entry["L"]) < abs(hit_start - entry["R"]):
                coord = entry["R"]
                entry["trnaSide"] = "R"
            if f[6] == "-":
                direction = -1
            int_site = _num(entry.get("int_site"))
            boundaries = sorted([
                coord + direction * (_num(entry.get("qEnd")) - int_site),
                coord + direction * (_num(entry.get("qStart")) - int_site),
                hit_start,
                _num(entry.get("hitEnd")),
            ])
            entry["OLL"], entry["OLR"], entry["ORL"], entry["ORR"] = (
                int(x) for x in boundaries
            )
            self.islct += 1
            entry["reject"] = ""
            lo, hi = sorted((entry["L"], entry["R"]))
            self.isl.setdefault(f[0], {})[self.islct] = entry
            entry["endL"], entry["endR"] = self._ends(
                f[0], self.islct, entry["supp"], lo, hi,
                entry["OLL"], entry["OLR"], entry["ORL"], entry["ORR"],
                entry.get("center"),
            )

    def read_tiger(self, path: Path | str) -> None:
        """Read ``genome.island.merge.gff``, the comparative call set.

        A ``compose=cross`` or ``circeJxn`` call spans two contigs and is
        stored as two island records that point at each other through
        ``other``; the centre of each half is the contig edge.
        """
        for line in read_file(path):
            if "replicon=Plm" in line:
                continue
            f = line.split("\t")
            if len(f) < 9:
                continue
            m = re.search(r"coord=([^;]+);", line)
            coord = m.group(1) if m else f"{f[0]}/{f[3]}-{f[4]}"
            attrs8 = f[8]
            if not re.search(r"compose=[^;]+", attrs8):
                attrs8 += "compose=simple;"
            other: list[Any] = []
            contigs = coord.split("+")
            for idx, contig in enumerate(contigs):
                cm = re.match(r"([^/]+)/(\d+)-(\d+)", contig)
                if not cm:
                    continue
                dna = cm.group(1)
                a, b = int(cm.group(2)), int(cm.group(3))
                lo, hi = sorted((a, b))
                orient = "+" if b > a else "-"
                if self._rrna_operon(dna, lo, hi):
                    log.info("Rejecting %s:%d-%d, rRNA operon", dna, lo, hi)
                    continue
                entry: dict[str, Any] = {
                    "dna": dna, "source": "TIGER", "L": lo, "R": hi,
                    "supp": _num(f[5]), "orient": orient, "line": line,
                    "f8": attrs8, "rRNA": "", "trnaSide": "",
                }
                entry.update(parse_attrs(attrs8))
                entry["L"], entry["R"] = lo, hi
                entry["supp"] = _num(f[5])
                entry["orient"] = orient
                brief = entry.get("brief")
                if not brief:
                    raise ValueError(f"no brief in {line}")
                self.serials[brief] = self.serials.get(brief, 0) + 1
                if self.nick == "No_Nick":
                    self.nick = entry["ID"]
                self.nick = self.nick.split(".")[0]
                entry["ID"] = f"{self.nick}.{brief}.{self.serials[brief]}"
                entry["target"] = re.sub(r"^[^.]+\.", "", brief)
                supp = _num(f[5])
                if not self.gnm.get("bestSupp") or self.gnm["bestSupp"] <= supp:
                    if not self.gnm.get("bestSupp") or self.gnm["bestSupp"] < supp:
                        self.gnm["bestSupp"] = supp
                self.gnm.setdefault("bestSupp", supp)

                om = re.search(r"OL=(\d+)-(\d+);OR=(\d+)-(\d+);", attrs8)
                if not om:
                    log.info("no OL or OR for %s", line)
                    continue
                ll, lr, rl, rr = (int(x) for x in om.groups())
                if entry.get("compose") == "simple":
                    entry["OLL"], entry["OLR"], entry["ORL"], entry["ORR"] = sorted(
                        (ll, lr, rl, rr))
                else:
                    side1, side2 = ("L", "R") if orient == "+" else ("R", "L")
                    if idx:  # second contig of the pair
                        entry["O" + side2 + "L"], entry["O" + side2 + "R"] = sorted((rl, rr))
                        entry["O" + side1 + "L"] = entry[side1]
                        entry["O" + side1 + "R"] = entry[side1]
                        entry["center"] = entry[side1]
                    else:
                        entry["O" + side1 + "L"], entry["O" + side1 + "R"] = sorted((rl, rr))
                        entry["O" + side2 + "L"] = entry[side2]
                        entry["O" + side2 + "R"] = entry[side2]
                        entry["center"] = entry[side2]
                self.islct += 1
                self.isl.setdefault(dna, {})[self.islct] = entry
                entry["endL"], entry["endR"] = self._ends(
                    dna, self.islct, entry["supp"], entry["L"], entry["R"],
                    entry["OLL"], entry["OLR"], entry["ORL"], entry["ORR"],
                    entry.get("center"),
                )
                other.extend([dna, self.islct])
            if "compose=simple" in attrs8:
                continue
            if len(other) >= 4:
                a = self.isl[other[0]][other[1]]
                b = self.isl[other[2]][other[3]]
                a["other"] = b
                b["other"] = a

    # -- tandem construction ----------------------------------------------

    def span_scores(self, dna: str, left: int, right: int) -> list[Any]:
        """``Span``: fetch or compute the cached score record for an interval."""
        p = self.prev_scores.setdefault(dna, {}).setdefault(left, {}).setdefault(right, {})
        if not p.get("logscore"):
            values = self.genome.scores(dna, left, right, -1)
            for key, value in zip(SCORE_FIELDS, values):
                p[key] = value
        line = "\t".join([dna, "TIGER", "island", str(left), str(right),
                          ".", ".", ".", "ID=;"])
        out = []
        for key in SCORE_FIELDS:
            out.append(p[key])
            line += f"{key}={perl_num(p[key])};"
        p["line"] = line
        return out

    def fresh_tandem(self) -> None:
        """One tandem per Islander ``group``, seeded with that call's ends."""
        for dna in list(self.isl):
            for isle in list(self.isl[dna]):
                i = self.isl[dna][isle]
                if i.get("source") != "Islander":
                    continue
                values = self.span_scores(dna, i["endL"], i["endR"])
                for key, value in zip(SCORE_FIELDS, values):
                    i[key] = value
                t = self.tandems.setdefault(dna, {}).setdefault(i.get("group", ""), {})
                t.setdefault("sources", {})["Islander"] = 1
                t.setdefault("members", {})[isle] = 1
                t.setdefault("ends", {})[i["endL"]] = 1
                t["ends"][i["endR"]] = 1
                t["questionable"] = 1 if i.get("questionable") else 0
                t["bestSupp"] = 0
                t["trnaSide"] = i["trnaSide"]
                t["id"] = "I" + i.get("group", "")
                t["target"] = i.get("tRNA_aa", "")
                t["orient"] = i["orient"]
                t["trnaStepoverTest"] = self._stepover(i)
                if not t.get("bestScore") or t["bestScore"] >= i["logscore"]:
                    if not t.get("bestScore") or t["bestScore"] < i["logscore"]:
                        t["bestScore"] = i["logscore"]
                t.setdefault("bestScore", i["logscore"])
                t["project"] = i.get("project")
                t["dna"] = dna
                log.info("Making %s: %s %s", t["id"], dna, i.get("group"))
            for t in self.tandems.get(dna, {}).values():
                t["power"] = len(t.get("ends", {}))

    @staticmethod
    def _stepover(i: dict) -> Callable[[Any], bool]:
        """The tRNA-stepover guard: a new end may not cross the anchoring tRNA."""
        if i.get("trnaSide") == "R":
            return lambda other: other is not None and _num(other) > i["endR"]
        return lambda other: other is not None and _num(other) < i["endL"]

    def tandem_build_trna(self) -> int:
        """Pull calls that share an end into the tandem that owns that end."""
        change = 0
        other_map: dict[str, dict] = {}
        for dna in list(self.ends):
            for tand in list(self.tandems.get(dna, {})):
                t = self.tandems[dna][tand]
                for end in list(t.get("ends", {})):
                    j = self.ends[dna].get(end)
                    if j is None:
                        continue
                    for member in list(j.members):
                        m = re.match(r"(.*)([LR])$", member)
                        if not m:
                            raise ValueError(f"{dna} {member}")
                        isle, side = int(m.group(1)), m.group(2)
                        flip = "R" if side == "L" else "L"
                        otherside = self.isl[dna][isle].get("end" + flip)
                        test = t.get("trnaStepoverTest")
                        if test and test(otherside):
                            continue
                        if isle in t.get("members", {}):
                            continue
                        group = self.isl[dna][isle].get("group")
                        if group and group != tand:
                            continue
                        change += 1
                        self.isl[dna][isle]["end" + side] = end
                        if t.get("bestSupp", 0) < self.isl[dna][isle]["supp"]:
                            t["bestSupp"] = self.isl[dna][isle]["supp"]
                        t["totSupp"] = t.get("totSupp", 0) + self.isl[dna][isle]["supp"]
                        t.setdefault("ends", {})[otherside] = 1
                        t.setdefault("sources", {})[self.isl[dna][isle]["source"]] = 1
                        t.setdefault("members", {})[isle] = 1
                        t["dna"] = dna
                        if self.isl[dna][isle].get("center"):
                            t["center"] = self.isl[dna][isle]["center"]
                        t["orient"] = self.isl[dna][isle]["orient"]
                        if self.isl[dna][isle].get("other"):
                            other_map[self.isl[dna][isle]["other"]["ID"]] = t
            for t in self.tandems.get(dna, {}).values():
                t["power"] = len(t.get("ends", {}))
        self._link_others(other_map)
        log.info("TandemBuildTrna, %d changes", change)
        return change

    def _link_others(self, other_map: dict[str, dict]) -> None:
        for dna in self.tandems:
            for t in self.tandems[dna].values():
                bestsupp = 0
                for isle in t.get("members", {}):
                    ident = self.isl[dna][isle].get("ID")
                    cand = other_map.get(ident)
                    if cand is None or bestsupp >= cand.get("bestSupp", 0):
                        continue
                    t["other"] = cand
                    bestsupp = cand.get("bestSupp", 0)

    def tandem_build_comp_only(self) -> None:
        """Build tandems for comparative calls that no Islander tandem claimed."""
        other_map: dict[str, dict] = {}
        for dna in list(self.ends):
            islands: dict[int, str] = {}
            for end in list(self.ends[dna]):
                j = self.ends[dna][end]
                for t in self.trnas.get(dna, []):
                    if t["R"] < j.L:
                        continue
                    if t["L"] > j.R:
                        break
                    j.trna[t["id"]] = 1
                jmembers: dict[int, int] = {}
                jtands: dict[str, int] = {}
                best_supp, tot_supp, orient = 0.0, 0.0, None
                for member in list(j.members):
                    m = re.match(r"(.*)([LR])$", member)
                    if not m:
                        raise ValueError(
                            f"ERROR parsing island name {member} for end {end}")
                    isle, side = int(m.group(1)), m.group(2)
                    rec = self.isl[dna][isle]
                    if rec.get("rejected_by") or rec.get("tandem"):
                        continue
                    jmembers[isle] = jmembers.get(isle, 0) + 1
                    if islands.get(isle):
                        jtands[islands[isle]] = jtands.get(islands[isle], 0) + 1
                    rec["end" + side] = j.coord
                    if best_supp < rec["supp"]:
                        best_supp = rec["supp"]
                        orient = rec["orient"]
                    tot_supp += rec["supp"]
                if not jmembers:
                    continue
                if not jtands:
                    m = re.match(r"(.*)([LR])$", j.founder)
                    tand = m.group(1) if m else j.founder
                else:
                    tand = next(iter(jtands))
                if len(jtands) > 1:
                    for old in list(jtands):
                        tot_supp += self.tandems[dna][old].get("totSupp", 0)
                        if best_supp < self.tandems[dna][old].get("bestSupp", 0):
                            best_supp = self.tandems[dna][old]["bestSupp"]
                            orient = self.tandems[dna][old].get("orient")
                        if old == tand:
                            continue
                        for member in list(self.tandems[dna][old].get("members", {})):
                            self.tandems[dna].setdefault(tand, {}).setdefault(
                                "members", {})[member] = 1
                            islands[member] = tand
                            if (self.isl[dna][member].get("other")
                                    and self.tandems[dna][old].get("other")):
                                other_map[self.isl[dna][member]["ID"]] = \
                                    self.tandems[dna][old]["other"]
                        for e in self.tandems[dna][old].get("ends", {}):
                            self.tandems[dna].setdefault(tand, {}).setdefault(
                                "ends", {})[e] = 1
                        del self.tandems[dna][old]
                t = self.tandems.setdefault(dna, {}).setdefault(tand, {})
                t.setdefault("ends", {})[j.coord] = t.get("ends", {}).get(j.coord, 0) + 1
                if t.get("bestSupp") is None or best_supp > t["bestSupp"]:
                    t["bestSupp"] = best_supp
                    t["orient"] = orient
                t["totSupp"] = t.get("totSupp", 0) + tot_supp
                t["dna"] = dna
                for isle in jmembers:
                    rec = self.isl[dna][isle]
                    t.setdefault("sources", {})[rec["source"]] = 1
                    t["project"] = rec.get("project")
                    t.setdefault("members", {})[isle] = 1
                    islands[isle] = tand
                    if rec.get("other"):
                        other_map[rec["other"]["ID"]] = t
                    if rec.get("center"):
                        t["center"] = rec["center"]
            for t in self.tandems.get(dna, {}).values():
                ends = sorted(t.get("ends", {}))
                if not t.get("id"):
                    t["id"] = f"C{ends[0]}-{ends[-1]}({t.get('bestSupp')})"
                if t.get("sources", {}).get("TIGER") and t["id"].startswith("I"):
                    t["id"] = "C" + t["id"]
                t["questionable"] = 0
                t["power"] = len(ends)
        self._link_others(other_map)

    def reint(self) -> None:
        """Recompute integrase distances after every end has settled."""
        for dna in self.isl:
            for isle in self.isl[dna]:
                end_l = self.isl[dna][isle]["endL"]
                end_r = self.isl[dna][isle]["endR"]
                p = self.prev_scores.setdefault(dna, {}).setdefault(
                    end_l, {}).setdefault(end_r, {})
                if not p.get("logscore"):
                    for key, value in zip(SCORE_FIELDS,
                                          self.genome.scores(dna, end_l, end_r, -1)):
                        p[key] = value
                ints, deltaside, deltaint = self.genome.int_overlap(dna, end_l, end_r)
                p["ints"], p["deltaside"], p["deltaint"] = ints, deltaside, deltaint
                p["overall"], p["logscore"] = score(
                    p["len"], p["deltaint"], p["foreign"], p["housekeep"],
                    p["hypoth"], p["delta_GC"], p["dinuc"])

    # -- splitting ---------------------------------------------------------

    def _process_round(self, dna: str, last_cut: Any,
                       round_splits: list[list[Any]]) -> Iterable[Any]:
        """``ProcessRound``: pick the set of cuts with the best summed score.

        The Perl keeps the *last* split whose summed logscore is not
        beaten, which is replicated here: the comparison is ``>=``, not
        ``>``.
        """
        splits: list[dict[Any, int]] = [dict() for _ in round_splits]
        best: dict[str, Any] = {}
        for s, split in enumerate(round_splits):
            total = 0.0
            split.append(last_cut)
            for i in range(1, len(split)):
                left, right = split[i - 1], split[i]
                if left == "Lend" or right == "Rend":
                    continue
                splits[s][left] = splits[s].get(left, 0) + 1
                splits[s][right] = splits[s].get(right, 0) + 1
                total += _num(self.span_scores(dna, left, right)[-1])
            if not best.get("sco") or best["sco"] >= total:
                best = {"sco": total, "split": s}
        if not best:
            return []
        return list(splits[best["split"]])

    def tandem_split(self) -> None:
        """``TandemSplit``: cut each tandem into spans and score every span."""
        for dna in sorted(self.tandems):
            for tand in list(self.tandems[dna]):
                t = self.tandems[dna][tand]
                coords: list[int] = []
                coordpos: dict[int, int] = {}
                supps: dict[int, float] = {}
                for end in sorted(t.get("ends", {})):
                    if end not in self.ends.get(dna, {}):
                        log.warning("No end %s for %s %s", end, tand, dna)
                        continue
                    coords.append(end)
                    coordpos[end] = len(coords) - 1
                    supps[len(coords) - 1] = self.ends[dna][end].supp
                othercoords: list[int] = []
                if t.get("other"):
                    othercoords = sorted(t["other"].get("ends", {}))
                if not t.get("id"):
                    t["id"] = f"C{coords[0]}-{coords[-1]}({t.get(CRITERION)})"
                    if t.get("sources", {}).get("Islander"):
                        raise ValueError(f"compOnly contains islander {dna} {t['id']}")
                log.info("%s", t["id"])
                if t.get("spans"):
                    continue
                t["rejected_by"] = ""
                t["rejectees"] = {}

                members: dict[int, dict[int, list[int]]] = {}
                for isle in sorted(t.get("members", {})):
                    m = self.isl[dna][isle]
                    for key, value in zip(SCORE_FIELDS,
                                          self.span_scores(dna, m["endL"], m["endR"])):
                        m[key] = value
                    if m["endL"] not in coordpos or m["endR"] not in coordpos:
                        raise ValueError(
                            f"{tand} {t['id']} {dna} {m['endL']} {m['endR']}")
                    members.setdefault(coordpos[m["endL"]], {}).setdefault(
                        coordpos[m["endR"]], []).append(isle)

                segments, no_ints, cuts = self._survey(
                    dna, t, coords, coordpos, othercoords)
                self._place_spans(dna, t, tand, coords, coordpos, members,
                                  supps, no_ints, cuts)
                for left in members:
                    for right in members[left]:
                        for isle in members[left][right]:
                            if not self.isl[dna][isle].get("tandem"):
                                self.isl[dna][isle]["rejected_by"] = (
                                    self.isl[dna][isle].get("rejected_by", "")
                                    + f"split({tand}),")
                t["segments"] = segments
                t["coords"] = coords
                t["coordpos"] = coordpos
                t["calls"] = members

    def _survey(self, dna: str, t: dict, coords: list[int],
                coordpos: dict[int, int],
                othercoords: list[int]) -> tuple[list[dict], list[list[int]], dict[int, int]]:
        """Walk the tandem's segments, noting size, integrases and runs without one."""
        segments: list[dict] = []
        no_ints: list[list[int]] = []
        cuts: dict[int, int] = {}
        used_trna: dict[str, int] = {}
        no_int_flag = 0
        left: int | None = None
        for right in coords:
            node = self.ends[dna].get(right)
            if node is not None and node.trna:
                for key in node.trna:
                    used_trna[key] = used_trna.get(key, 0) + 1
            if left is None:
                left = coords[0]
                continue
            reject = ""
            length = right - left + 1
            ints, deltaside, delta = self.genome.int_overlap(dna, left, right)
            if length < self.min_isle and not t.get("other"):
                reject = "short"
            if ints:
                if not no_int_flag:
                    cuts[coordpos[left]] = cuts.get(coordpos[left], 0) + 1
                no_int_flag = 0
            else:
                otherints = ""
                if t.get("other") and othercoords:
                    otherints = self.genome.int_overlap(
                        t["other"]["dna"], othercoords[0], othercoords[-1])[0]
                if otherints:
                    if not no_int_flag:
                        cuts[coordpos[left]] = cuts.get(coordpos[left], 0) + 1
                    no_int_flag = 0
                else:
                    reject = "noInt"
                    if not no_int_flag:
                        no_ints.append([coordpos[left]])
                    no_ints[-1].append(coordpos[right])
                    no_int_flag += 1
            segments.append({"L": left, "R": right, "len": length, "ints": ints,
                             "deltaside": deltaside, "delta": delta,
                             "reject": reject})
            left = right
        for s in segments:
            for t_rna in self.trnas.get(dna, []):
                if s["L"] > t_rna["R"]:
                    continue
                if s["R"] < t_rna["L"]:
                    break
                if used_trna.get(t_rna["id"]):
                    continue
                s.setdefault("trna", {})[t_rna["id"]] = 1
        last = len(coords) - 1
        if not (no_ints and no_ints[-1][-1] == last):
            cuts[last] = cuts.get(last, 0) + 1
        return segments, no_ints, cuts

    def _place_spans(self, dna: str, t: dict, tand: str, coords: list[int],
                     coordpos: dict[int, int], members: dict,
                     supps: dict[int, float], no_ints: list[list[int]],
                     cuts: dict[int, int]) -> None:
        """Choose the cut points, then emit every span between them."""
        priorities: list[int] = []
        if t.get("trnaSide") == "L":
            priorities.append(0)
        if t.get("trnaSide") == "R":
            priorities.append(len(coords) - 1)
        for group in no_ints:
            for node in sorted(group, key=lambda n: -supps.get(n, 0)):
                if supps.get(node, 0) > 0:
                    priorities.append(node)

        rounds: list[list[list[Any]]] = [[["Lend"]]]
        last_break = -1
        if no_ints and no_ints[0][0] != 0:
            last_break = no_ints[0][0] - 1
            rounds[-1][-1][-1] = coords[last_break]
        for group in no_ints:
            if group[0] > last_break + 1:
                for c in self._process_round(dna, coords[last_break + 1], rounds[-1]):
                    cuts[coordpos[c]] = cuts.get(coordpos[c], 0) + 1
                last_break = group[0] - 1
                rounds = [[[coords[last_break]]]]
            rounds.append([])
            priority = None
            for p in priorities:
                found = False
                for new_r in group:
                    if new_r == p:
                        priority = p
                        found = True
                        break
                if found:
                    break
            for new_r in group:
                if priority is not None and new_r != priority:
                    continue
                for prev in rounds[-2]:
                    rounds[-1].append(list(prev) + [coords[new_r]])
            last_break = group[-1]
        coord: Any = "Rend"
        if last_break + 1 <= len(coords) - 1:
            coord = coords[last_break + 1]
        if last_break != -1:
            for c in self._process_round(dna, coord, rounds[-1]):
                cuts[coordpos[c]] = cuts.get(coordpos[c], 0) + 1

        cut_list = sorted(cuts)
        if len(cut_list) > 5:
            # resolve.pl has a leftover `die if scalar @cuts > 5` here.
            log.warning("%s: %d cuts (resolve.pl would abort here)",
                        t["id"], len(cut_list))
        counts = 0
        t.setdefault("spans", [])
        for i in range(len(cut_list)):
            left = coords[cut_list[i]]
            for j in range(i + 1, len(cut_list)):
                counts += 1
                right = coords[cut_list[j]]
                span: dict[str, Any] = {
                    "id": f"{tand}.{counts}", "L": left, "R": right,
                    "posL": cut_list[i], "posR": cut_list[j],
                    "len": right - left + 1,
                }
                t["spans"].append(span)
                source: dict[str, int] = {}
                hits = members.get(coordpos[left], {}).get(coordpos[right])
                if hits:
                    for isle in hits:
                        src = self.isl[dna][isle]["source"]
                        source[src] = source.get(src, 0) + 1
                        span.setdefault(src, []).append(isle)
                        span.setdefault("members", []).append(isle)
                        self.isl[dna][isle]["tandem"] = tand
                else:
                    source["Inferred"] = 1
                span["source"] = ",".join(sorted(source))
                if not self.prev_scores.get(dna, {}).get(left, {}).get(right):
                    self.span_scores(dna, left, right)
                for key, value in self.prev_scores[dna][left][right].items():
                    span[key] = value
                if not t.get("bestScore") or t["bestScore"] >= span["logscore"]:
                    if not t.get("bestScore") or t["bestScore"] < span["logscore"]:
                        t["bestScore"] = span["logscore"]
                t.setdefault("bestScore", span["logscore"])
        t["cuts"] = cut_list

    # -- de-overlapping ----------------------------------------------------

    def tandem_deoverlap(self) -> None:
        """Reject any tandem that overlaps a better-supported one."""
        for dna in sorted(self.tandems):
            d = self.tandems[dna]
            order = sorted(
                d,
                key=lambda k: (
                    -_num(d[k].get("bestSupp", 0)),
                    _num(d[k].get("bestScore", 0)),
                    _num(d[k].get("questionable", 0)),
                    -_num(d[k].get("power", 0)),
                ),
            )
            for i, tand in enumerate(order):
                t = d[tand]
                if t.get("rejected_by"):
                    continue
                if t.get("bestSupp") is None:
                    raise ValueError(f"{t['id']} no bestSupport")
                coords = (t["spans"][0]["L"], t["spans"][-1]["R"])
                for j in range(i + 1, len(order)):
                    t2 = d[order[j]]
                    if t.get("rejected_by"):
                        continue
                    coords2 = (t2["spans"][0]["L"], t2["spans"][-1]["R"])
                    if (coords[0] > coords2[1] or coords[1] < coords2[0]
                            or t2.get("rejected_by")):
                        continue
                    if not (self.gnm.get("bestRejected")
                            and self.gnm["bestRejected"] > t2["bestSupp"]
                            and t2["bestSupp"] > 0):
                        self.gnm["bestRejected"] = t2["bestSupp"]
                    t2["rejected_by"] = t["id"]
                    if t2.get("other"):
                        t2["other"]["rejected_by"] = t2["id"]
                    for isle in t2.get("members", {}):
                        self.isl[dna][isle]["rejected_by"] = (
                            self.isl[dna][isle].get("rejected_by", "") + f",{t['id']}")
                    if t2.get("other"):
                        for isle in t2["other"].get("members", {}):
                            self.isl[dna][isle]["rejected_by"] = (
                                self.isl[dna][isle].get("rejected_by", "")
                                + f",{t['id']}")
                    t.setdefault("rejectees", {})[t2["id"]] = 1
                    if t2.get("other"):
                        t["rejectees"][t2["other"]["id"]] = 1
        for dna in self.tandems:
            for t in self.tandems[dna].values():
                if not t.get("other"):
                    continue
                if t["id"] != t["other"].get("other", {}).get("id"):
                    log.warning("Bad Tandem Half: %s", t["id"])
                    t["rejected_by"] = t["other"]["id"]
                    for isle in t.get("members", {}):
                        self.isl[dna][isle]["rejected_by"] = (
                            self.isl[dna][isle].get("rejected_by", "")
                            + f",{t['other']['id']}")
                    t["other"].setdefault("rejectees", {})[t["id"]] = 1

    def span_deoverlap(self) -> None:
        """Score each span, drop the ones without an integrase, then de-overlap."""
        log.info("Span Deoverlap")
        for dna in sorted(self.tandems):
            for tand in sorted(self.tandems[dna]):
                t = self.tandems[dna][tand]
                if t.get("rejected_by"):
                    continue
                t["spans"] = sorted(t["spans"], key=lambda s: (s["L"], -s["len"]))
                for span in t["spans"]:
                    span["supp"] = 0.0
                    span["score"] = 0.0
                    for src in ("TIGER", "Islander"):
                        for isle in span.get(src, []) or []:
                            span["supp"] += _num(self.isl[dna][isle]["supp"])
                            span["score"] += _num(self.isl[dna][isle]["logscore"])
                    ints, tnps = [], []
                    for name in str(span.get("ints", "")).split(","):
                        if not name:
                            continue
                        (tnps if "Tnp" in name else ints).append(name)
                    span["ints"] = ",".join(ints)
                    span["tnps"] = ",".join(tnps)
                    if span["ints"]:
                        continue
                    if t.get("other") and (span["L"] == t.get("center")
                                           or span["R"] == t.get("center")):
                        continue
                    span["reject"] = 1
                    log.info("Rejected Span %s - no int", span["id"])

                prev_span = None
                for s1 in t["spans"]:
                    if s1.get("reject"):
                        continue
                    s1["used1"] = 1
                    for s2 in t["spans"]:
                        if s2.get("reject") or s2.get("used1"):
                            continue
                        if not prev_span or s1["L"] != prev_span["L"]:
                            continue
                        if not (s1["R"] == s2["L"] and s2["R"] == prev_span["R"]):
                            continue
                        prev_span["reject"] = 1
                        log.info("Rejected Span %s - split into pieces by %s and %s",
                                 prev_span["id"], s1["id"], s2["id"])
                        break
                    prev_span = s1

                t["spans"] = sorted(
                    t["spans"],
                    key=lambda s: (-s["supp"], -s["score"], -s["len"]))
                for span1 in t["spans"]:
                    if span1.get("reject"):
                        continue
                    log.info("Highest Supp: %s: %s - %s with %s",
                             span1["id"], span1["L"], span1["R"], span1["supp"])
                    span1["used2"] = 1
                    for span2 in t["spans"]:
                        if span2.get("used2") or span2.get("reject"):
                            continue
                        if not (span1["L"] < span2["R"] and span1["R"] > span2["L"]):
                            continue
                        span2["reject"] = 1
                        log.info("Rejected Span %s: %s - %s with %s",
                                 span2["id"], span2["L"], span2["R"], span2["supp"])

        self._span_deoverlap_pairs()

    def _span_deoverlap_pairs(self) -> None:
        """Keep the two halves of a contig-crossing call consistent."""
        for dna in self.tandems:
            for t in self.tandems[dna].values():
                if t.get("rejected_by") or not t.get("other"):
                    continue
                check = False
                for span in t["other"].get("spans", []):
                    if span.get("reject"):
                        continue
                    if span["L"] == t["other"].get("center") or \
                            span["R"] == t["other"].get("center"):
                        check = True
                if not check:
                    for span in t["spans"]:
                        if span["L"] != t.get("center") and span["R"] != t.get("center"):
                            continue
                        span["reject"] = 1
                        log.info("Rejected Span %s - other span reject", span["id"])

        for dna in self.tandems:
            for t in self.tandems[dna].values():
                if t.get("rejected_by") or not t.get("other"):
                    continue
                for span1 in t["spans"]:
                    if span1["L"] != t.get("center") and span1["R"] != t.get("center"):
                        continue
                    if span1.get("reject") or span1.get("ints"):
                        continue
                    t["other"]["spans"] = sorted(
                        t["other"].get("spans", []), key=lambda s: s["len"])
                    for span2 in t["other"]["spans"]:
                        if span2["L"] != t["other"].get("center") and \
                                span2["R"] != t["other"].get("center"):
                            continue
                        if span2.get("reject") or span2.get("ints"):
                            continue
                        center_side = "L" if span2["L"] == t["other"]["center"] else "R"
                        other_side = "R" if center_side == "L" else "L"
                        for span3 in t["other"]["spans"]:
                            if span3[center_side] != t["other"]["center"] or \
                                    not span3.get("ints"):
                                continue
                            if span3["supp"] < span2["supp"]:
                                continue
                            for span4 in t["other"]["spans"]:
                                if span2[other_side] != span4[center_side] or \
                                        span3[other_side] != span4[other_side]:
                                    continue
                                if span4.get("reject"):
                                    continue
                                span4["reject"] = 1
                                span2["reject"] = 1
                                span3["reject"] = 0
                                log.info("Restoring %s for int -> rejecting %s and %s",
                                         span3["id"], span4["id"], span2["id"])

        for dna in self.tandems:
            for t in self.tandems[dna].values():
                if t.get("rejected_by") or not t.get("other"):
                    continue
                for span in t["spans"]:
                    if span.get("reject") or span.get("ints"):
                        continue
                    if span["L"] != t.get("center") and span["R"] != t.get("center"):
                        continue
                    for otherspan in t["other"].get("spans", []):
                        if otherspan["L"] != t["other"].get("center") and \
                                otherspan["R"] != t["other"].get("center"):
                            continue
                        if otherspan.get("ints") or otherspan.get("reject"):
                            continue
                        otherspan["reject"] = 1
                        span["reject"] = 1
                        log.info("Rejected Span %s and %s - no int",
                                 span["id"], otherspan["id"])

    # -- output ------------------------------------------------------------

    def write(self) -> None:
        """``Write``: emit ``resolve3.gff`` and the refreshed ``prevScores.gff``."""
        log.info("Write")
        out_isles: dict[str, dict[str, dict]] = {}
        split_isles: dict[str, list[dict]] = {}
        species = ""
        m = re.search(r"(species=[^;]*;)", self.org)
        if m:
            species = m.group(1)

        for dna in sorted(self.tandems):
            tand_order = sorted(
                self.tandems[dna],
                key=lambda k: self.tandems[dna][k]["spans"][0]["L"])
            for tand in tand_order:
                t = self.tandems[dna][tand]
                final_ct = len(t["spans"])
                if t.get("rejected_by"):
                    log.info("%s: rejected by %s", t["id"], t["rejected_by"])
                    continue
                t["spans"] = sorted(t["spans"], key=lambda s: s["L"])
                ct = 0
                for span in t["spans"]:
                    if span.get("reject"):
                        continue
                    target = self._target_for(dna, t, span)
                    context = self.contexts.get(target, target)
                    if context == "X":
                        context = "Z"
                    ct += 1
                    trunc_len = f"{span['len'] / 1000:.0f}"
                    overlap = ""
                    for side in ("L", "R"):
                        node = self.ends[dna].get(span[side])
                        if node is not None and node.center:
                            overlap += f"IslCenter={node.center};"
                    orig = ""
                    if span.get("Islander"):
                        src = span["Islander"][0]
                        orig += f"int_site_type={self.isl[dna][src].get('int_site_type', '')};"
                    if span.get("TIGER"):
                        best = None
                        src = None
                        for isle in span["TIGER"]:
                            if best is None or best <= self.isl[dna][isle]["supp"]:
                                if best is None or best < self.isl[dna][isle]["supp"]:
                                    best = self.isl[dna][isle]["supp"]
                                    src = isle
                        if src is None:
                            src = span["TIGER"][0]
                        for key in ("isleLseq", "unintSeq", "isleRseq", "gnm",
                                    "OL", "OU", "OR", "crossover"):
                            orig += f"{key}={self.isl[dna][src].get(key, '')};"

                    ident = f"{self.nick}.{trunc_len}.{context}"
                    self.uniq_isles[ident] = self.uniq_isles.get(ident, 0) + 1
                    if self.uniq_isles[ident] > 1:
                        if self.uniq_isles[ident] == 2:
                            for dna2 in out_isles:
                                if ident not in out_isles[dna2]:
                                    continue
                                out_isles[dna2][ident]["line"] = \
                                    out_isles[dna2][ident]["line"].replace(
                                        f"\tID={ident}", f"\tID={ident}.1")
                        ident += f".{self.uniq_isles[ident]}"

                    normsupp: Any = 0
                    if span["supp"]:
                        normsupp = f"{100 * span['supp'] / self.gnm['bestSupp']:.2f}"
                    line = "\t".join([
                        dna, span["source"], "island", str(span["L"]), str(span["R"]),
                        f"{-1 * _num(span['logscore']):.3f}", t.get("orient", "+"),
                        str(normsupp), "",
                    ])
                    coord = (f"{dna}/{span['L']}-{span['R']}"
                             if t.get("orient") == "+"
                             else f"{dna}/{span['R']}-{span['L']}")
                    line += (f"ID={ident};target={target};coord=;compose=simple;"
                             f"{orig}{overlap}{species}")
                    for cat in ("ints", "tnps", "deltaside", "len", "deltaint"):
                        line += f"{cat}={perl_num(span.get(cat, ''))};"
                    line += f"tandem={final_ct},{ct}"

                    if not split_isles.get(span["id"]):
                        out_isles.setdefault(dna, {})[ident] = {
                            "L": span["L"], "line": line,
                            "len": span["R"] - span["L"] + 1,
                            "coord": coord, "dna": dna,
                        }
                    log.info("Wrote Span %s", span["id"])
                    if split_isles.get(span["id"]):
                        for otherspan in split_isles[span["id"]]:
                            rec = out_isles[otherspan["dna"]][otherspan["id"]]
                            rec["line"] += f"\t{line}"
                            rec["len"] += span["R"] - span["L"] + 1
                            rec["coord"] += f"+{coord}"
                            replacement = ("compose=circeJxn;" if dna == rec["dna"]
                                           else "compose=cross;")
                            rec["line"] = rec["line"].replace(
                                "compose=simple;", replacement)
                    if "IslCenter=" in overlap and t.get("other"):
                        for otherspan in t["other"].get("spans", []):
                            if otherspan.get("reject"):
                                continue
                            if otherspan["L"] == t["other"].get("center") or \
                                    otherspan["R"] == t["other"].get("center"):
                                split_isles.setdefault(otherspan["id"], []).append(
                                    {"dna": dna, "id": ident})
                                break

        with open(self.dir / "resolve3.gff", "w") as fh:
            for dna in sorted(out_isles):
                for ident in sorted(out_isles[dna],
                                    key=lambda k: out_isles[dna][k]["L"]):
                    rec = out_isles[dna][ident]
                    if rec["len"] < self.min_isle:
                        log.info("%s:%s too short!", dna, ident)
                        continue
                    rec["line"] = rec["line"].replace("coord=;", f"coord={rec['coord']};")
                    fh.write(rec["line"] + "\n")

        with open(self.dir / "prevScores.gff", "w") as fh:
            for dna in sorted(self.prev_scores):
                for left in sorted(self.prev_scores[dna]):
                    for right in sorted(self.prev_scores[dna][left], reverse=True):
                        rec = self.prev_scores[dna][left][right]
                        if rec.get("line"):
                            fh.write(rec["line"] + "\n")

    def _target_for(self, dna: str, t: dict, span: dict) -> str:
        if t.get("target"):
            return t["target"]
        if (t.get("sources", {}).get("TIGER")
                and not t.get("sources", {}).get("Islander")
                and span.get("source") != "Inferred"):
            brief = self.isl[dna][span["TIGER"][0]].get("brief", "")
            m = re.match(r"^\d+\.(.*)", brief)
            return m.group(1) if m else "?"
        target_isl: dict[str, int] = {}
        for isle in t.get("members", {}):
            rec = self.isl[dna][isle]
            if rec["R"] < span["L"]:
                continue
            if rec["L"] > span["R"]:
                break
            target_isl[rec.get("target", "")] = 1
        return ",".join(sorted(target_isl)) if target_isl else "?"

    # -- driver ------------------------------------------------------------

    def run(self) -> Path:
        self.load_prev_scores()
        self.load_trna()
        self.load_tax()
        if self.mode["islander"]:
            self.read_islander(self.dir / "islander.gff")
            self.end_count()
            self.fresh_tandem()
        if self.mode["tiger"]:
            self.read_tiger(self.dir / "genome.island.merge.gff")
            self.end_count()
        if self.mode["tiger"] and self.mode["islander"]:
            while self.tandem_build_trna():
                pass
        self.reint()
        if self.mode["tiger"] and self.mode["islander"]:
            self.end_trna()
            self.tandem_split()
            self.tandem_deoverlap()
        if self.mode["tiger"]:
            self.tandem_build_comp_only()
        self.tandem_split()
        self.tandem_deoverlap()
        self.span_deoverlap()
        self.write()
        return self.dir / "resolve3.gff"


def resolve(workdir: Path | str, dbdir: Path | str, mode: str = "mixed",
            logic: str = "lenient") -> Path:
    """Run the resolve stage in ``workdir`` and return the path to ``resolve3.gff``."""
    return Resolver(workdir, dbdir, mode=mode, logic=logic).run()
