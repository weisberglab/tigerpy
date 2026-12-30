"""Genome composition statistics — port of ``relAbun.pl`` and ``dnaStats.pl``.

Relative abundance of mono- and dinucleotides, after Karlin, Mrazek & Campbell
(J Bacteriol 179:3899).  TIGER compares an island's signature against its host
replicon's; a large difference is evidence of recent horizontal transfer.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

MONOS = ("A", "C", "G", "T")
DINUCS = tuple(a + b for a in MONOS for b in MONOS)
# The 10 dinucleotides that are not redundant under reverse complement.
KEY_DINUCS = ("AA", "AC", "AG", "AT", "CA", "CC", "CG", "GA", "GC", "TA")

# Column order written by relAbun.pl: C, then the key dinucleotides.
RA_COLUMNS = ("C",) + KEY_DINUCS

_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _revcomp(text: str) -> str:
    return text.translate(_COMPLEMENT)[::-1]


def count_nucleotides(dna: str, circular: bool = True) -> dict[str, int]:
    """Count mono- and dinucleotides, folding reverse-complement pairs."""
    dna = dna.upper()
    if circular and dna:
        dna = dna + dna[0]
    counts = {k: 0 for k in MONOS}
    counts.update({k: 0 for k in DINUCS})
    for i in range(len(dna) - 1):
        pair = dna[i : i + 2]
        if pair in counts:
            counts[pair] += 1
    total = 0
    for di in DINUCS:
        total += 2 * counts[di]
        counts[di[0]] += counts[di]
    counts["tot"] = total
    for base in ("A", "C"):
        counts[_revcomp(base)] += counts[base]
        counts[base] = counts[_revcomp(base)]
    for di in KEY_DINUCS:
        counts[di] += counts[_revcomp(di)]
    return counts


def relative_abundances(counts: dict[str, int]) -> dict[str, float]:
    """Frequencies with the lower-order composition bias divided out."""
    total = counts.get("tot", 0)
    if not total:
        return {k: 0.0 for k in (*MONOS, *KEY_DINUCS)}
    abundances = {k: counts.get(k, 0) / total for k in (*MONOS, *KEY_DINUCS)}
    for di in KEY_DINUCS:
        first, second = di[0], di[1]
        if abundances[first] and abundances[second]:
            abundances[di] /= abundances[first] * abundances[second]
    for base in MONOS:
        abundances[base] /= 0.25
    return {k: float(f"{v:.4f}") for k, v in abundances.items()}


def rel_abun(dna: str, circular: bool = True) -> list[float]:
    """The relAbun.pl row for one sequence: [C, *KEY_DINUCS]."""
    abundances = relative_abundances(count_nucleotides(dna, circular))
    return [abundances[k] for k in RA_COLUMNS]


def rel_abun_many(seqs: dict[str, str], circular: bool = True) -> dict[str, list[float]]:
    """Per-entry rows plus an ``all`` row pooled over every entry."""
    pooled: dict[str, int] = {}
    rows: dict[str, list[float]] = {}
    for name, seq in seqs.items():
        counts = count_nucleotides(seq, circular)
        for key, value in counts.items():
            pooled[key] = pooled.get(key, 0) + value
        abundances = relative_abundances(counts)
        rows[name] = [abundances[k] for k in RA_COLUMNS]
    pooled_abundances = relative_abundances(pooled)
    rows["all"] = [pooled_abundances[k] for k in RA_COLUMNS]
    return rows


# --------------------------------------------------------------------------
# Per-replicon statistics (dnaStats.pl)
# --------------------------------------------------------------------------

PLASMID_MAX = 278_000
CHROMOSOME_MIN = 2_580_000


@dataclass
class DnaStats:
    name: str
    length: int = 0
    circular: str = "Cir"
    replicon: str = "Scf"
    cds: int = 0
    pfam: int = 0
    hypoth: float = 0.0
    housekeep: float = 0.0
    foreign: float = 0.0
    ra: list[float] = field(default_factory=list)

    def to_line(self) -> str:
        values = [
            self.name,
            str(self.length),
            self.circular,
            self.replicon,
            str(self.cds),
            str(self.pfam),
            _fmt(self.hypoth),
            _fmt(self.housekeep),
            _fmt(self.foreign),
        ]
        values += [f"{v:.4f}" for v in self.ra]
        return "\t".join(values)


def _fmt(value: float) -> str:
    if value == int(value):
        return str(int(value))
    return repr(value)


def classify_replicon(
    name: str,
    length: int,
    *,
    n_entries: int,
    complete: bool,
    tax: str = "B",
    viruses: set[str] | None = None,
) -> str:
    if tax == "V" or (viruses and name in viruses):
        return "Vir"
    if not complete:
        return "Scf"
    if n_entries == 1:
        return "Chr"
    if length <= PLASMID_MAX:
        return "Plm"
    if length >= CHROMOSOME_MIN:
        return "Chr"
    return "Int"


def compute(
    seqs: dict[str, str],
    gff_features,
    *,
    housekeep_enrich: dict[str, float],
    foreign_enrich: dict[str, float],
    circular: str = "C",
    complete: bool = False,
    tax: str = "B",
    viruses: set[str] | None = None,
) -> dict[str, DnaStats]:
    """Build the per-entry statistics table, including the pooled ``all`` row."""
    ra_rows = rel_abun_many(seqs, circular=(circular.upper() != "L"))
    stats: dict[str, DnaStats] = {}
    for name, seq in seqs.items():
        stats[name] = DnaStats(
            name=name,
            length=len(seq),
            circular="Lin" if circular.upper() == "L" else "Cir",
            ra=ra_rows.get(name, []),
        )
    stats["all"] = DnaStats(name="all", replicon="NA", ra=ra_rows.get("all", []))

    for name, entry in stats.items():
        if name == "all":
            continue
        entry.replicon = classify_replicon(
            name,
            entry.length,
            n_entries=len(seqs),
            complete=complete,
            tax=tax,
            viruses=viruses,
        )

    # Raw sums first; the per-entry densities are derived afterwards.
    sums: dict[str, dict[str, float]] = {
        name: {"cds": 0, "pfam": 0, "hskp": 0.0, "forn": 0.0} for name in stats
    }
    for feature in gff_features:
        if feature.type != "CDS":
            continue
        bucket = sums.get(feature.seqid)
        if bucket is None:
            continue
        bucket["cds"] += 1
        family = feature.attrs.get("pfam1")
        if not family:
            continue
        bucket["pfam"] += 1
        bucket["hskp"] += housekeep_enrich.get(family, 0.0)
        bucket["forn"] += foreign_enrich.get(family, 0.0)

    total = sums["all"]
    for name, bucket in sums.items():
        if name == "all":
            continue
        for key in ("cds", "pfam", "hskp", "forn"):
            total[key] += bucket[key]
    stats["all"].length = sum(len(s) for s in seqs.values())

    for name, entry in stats.items():
        bucket = sums[name]
        entry.cds = int(bucket["cds"])
        entry.pfam = int(bucket["pfam"])
        entry.hypoth = (
            (bucket["cds"] - bucket["pfam"]) / bucket["cds"] if bucket["cds"] else 0.0
        )
        entry.housekeep = bucket["hskp"] / bucket["pfam"] if bucket["pfam"] else 0.0
        entry.foreign = bucket["forn"] / bucket["pfam"] if bucket["pfam"] else 0.0
    return stats


def write_stats(path: Path, stats: dict[str, DnaStats]) -> None:
    """Write ``<prefix>.stats``, longest entry first (dnaStats.pl's order)."""
    with open(path, "w") as handle:
        for entry in sorted(stats.values(), key=lambda s: -s.length):
            handle.write(entry.to_line() + "\n")


def read_stats(path: Path) -> dict[str, DnaStats]:
    stats: dict[str, DnaStats] = {}
    for line in Path(path).read_text().splitlines():
        if not line.strip():
            continue
        f = line.split("\t")
        entry = DnaStats(
            name=f[0],
            length=int(f[1]),
            circular=f[2],
            replicon=f[3],
            cds=int(f[4]),
            pfam=int(f[5]),
            hypoth=float(f[6]),
            housekeep=float(f[7]),
            foreign=float(f[8]),
            ra=[float(x) for x in f[9:]],
        )
        stats[entry.name] = entry
    return stats


def composition_bias(
    seq: str, reference_ra: list[float], circular: bool = True
) -> tuple[float, float]:
    """Return ``(delta_GC, dinucleotide_bias)`` for a sequence vs a reference.

    Mirrors the ``Bias`` subroutine shared by ``tiger.pl`` and
    ``island_finder.pl``: the six asymmetric key dinucleotides are counted
    twice to stand in for their complements, the four symmetric ones once.
    """
    test = rel_abun(seq, circular=circular)
    delta_gc = (test[0] - reference_ra[0]) / 2
    bias = sum(abs(test[i] - reference_ra[i]) for i in (1, 2, 3, 5, 6, 8))
    bias *= 2
    bias += sum(abs(test[i] - reference_ra[i]) for i in (4, 7, 9, 10))
    return delta_gc, bias / 16
