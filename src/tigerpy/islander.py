"""Islander: find islands from split tRNA/tmRNA genes.

Port of ``bin/island_finder.pl`` (driven by ``bin/islander.pl``).

The idea: an integrase that inserts into a tRNA gene duplicates part of it, so
a genomic island shows up as a BLAST hit of a tRNA against a fragment of
itself elsewhere on the same replicon.  The precise island boundary is the
integration site inside the tRNA — either the anticodon (A site) or the
T-loop (J site) — projected onto both copies.
"""

from __future__ import annotations

import logging
import math
import random
from dataclasses import dataclass, field
from pathlib import Path

from . import external
from .seqio import Feature, read_fasta, read_gff
from .stats import DnaStats, composition_bias
from .trna import ONE_LETTER

log = logging.getLogger(__name__)

MAX_SIZE = 200_000
MIN_SIZE = 2_000

RNA_TYPES = {"tRNA", "tmRNA", "tRNA_gpIintron"}


@dataclass
class RnaGene:
    rid: str
    dna: str
    L: int
    R: int
    orient: str
    attrs: dict[str, str]
    product: str = ""
    seq: str = ""
    length: int = 0
    one_letter: str = "?"

    @property
    def direction(self) -> int:
        return -1 if self.orient == "-" else 1

    @property
    def questionable(self) -> str:
        return self.attrs.get("questionable", "")

    def site(self, name: str) -> int:
        value = self.attrs.get(name)
        try:
            return int(value) if value else 0
        except ValueError:
            return 0


@dataclass
class Integrase:
    iid: str
    L: int
    R: int
    annot: str


@dataclass
class DomainHit:
    did: str
    L: int
    R: int
    family: str


@dataclass
class Isle:
    idx: int
    trna: str = ""
    group: str = ""
    direction: int = 1
    strand: str = "+"
    L: int = 0
    R: int = 0
    proximal: int = 0
    distal: int = 0
    size: int = 0
    int_site: int = 0
    int_site_type: str = ""
    trna_dupe: int = 0
    tRNA_L: int = 0
    tRNA_R: int = 0
    tRNA_len: int = 0
    tRNA_aaa: str = ""
    tRNA_aa: str = ""
    A_site: int = 0
    J_site: int = 0
    mismatches: int = 0
    origin: int = -1
    qStart: int = 0
    qEnd: int = 0
    hitStart: int = 0
    hitEnd: int = 0
    ints: dict[str, Integrase] = field(default_factory=dict)
    percent_id: str = ""
    bit_score: str = ""
    questionable: str = ""
    overall: float = 0.0
    delta_int: float = 0.0
    foreign: float = 0.0
    housekeep: float = 0.0
    hypoth: float = 0.0
    delta_GC: float = 0.0
    dinuc: float = 0.0
    reject: str = ""
    better: list[int] = field(default_factory=list)
    on: int | None = None
    segment: str = ""
    segments: str = ""
    tiling_order: str = ""
    dist_isle: int | None = None


class IslandFinder:
    """One replicon's worth of island finding."""

    def __init__(
        self,
        *,
        accession: str,
        sequence: str,
        stats: DnaStats,
        rnas: dict[str, RnaGene],
        proteins: list[tuple[str, int, int, str]],
        integrases: list[Integrase],
        domains: list[DomainHit],
        int_pfams: set[str],
        housekeep_enrich: dict[str, float],
        foreign_enrich: dict[str, float],
        criterion: str = "score",
        nickname: str = "",
        max_size: int = MAX_SIZE,
        min_size: int = MIN_SIZE,
        seed: int | None = None,
    ):
        self.accession = accession
        self.sequence = sequence
        self.stats = stats
        self.rnas = rnas
        self.proteins = proteins  # (id, L, R, pfam_or_'hypothetical')
        self.integrases = integrases
        self.domains = domains
        self.int_pfams = int_pfams
        self.housekeep_enrich = housekeep_enrich
        self.foreign_enrich = foreign_enrich
        self.criterion = criterion
        self.nickname = nickname
        self.max_size = max_size
        self.min_size = min_size
        self.isles: list[Isle] = []
        self.tandem_groups: dict[str, dict] = {}
        self.reasons: dict[str, int] = {}
        self._rng = random.Random(seed)

    # ------------------------------------------------------------------
    def _reason(self, text: str) -> None:
        self.reasons[text] = self.reasons.get(text, 0) + 1

    def ints_within(self, L: int, R: int, origin: int) -> dict[str, Integrase]:
        """Integrases more than half inside the island.

        With ``origin == 1`` the island wraps the circular origin, so L and R
        are swapped and "inside" means outside the [L, R] span.
        """
        L, R = sorted((L, R))
        if origin == 1:
            L, R = R, L
        found: dict[str, Integrase] = {}
        for integrase in self.integrases:
            mid = (integrase.L + integrase.R) / 2
            inside = (L < mid < R) if origin < 0 else (mid > L or mid < R)
            if inside:
                found[integrase.iid] = integrase
        return found

    # ------------------------------------------------------------------
    def check_intervals(self, blast_path: Path) -> None:
        """Turn self-BLAST hits of the RNA set into candidate islands."""
        count = 0
        for line in Path(blast_path).read_text().splitlines():
            if not line.strip():
                continue
            count += 1
            f = line.split("\t")
            name = f[0]
            q_start, q_end = int(f[6]), int(f[7])
            hit_start, hit_end = int(f[8]), int(f[9])
            rna = self.rnas.get(name)
            if rna is None:
                raise KeyError(
                    f"tRNA identifier {name!r} in the BLAST results is not in "
                    "ttm.fa — the RNA set and the BLAST query are out of step"
                )
            if hit_end == hit_start:
                continue
            hit_dir = 1 if hit_end > hit_start else -1
            direction = rna.direction
            anchor = rna.L if direction > 0 else rna.R
            q_start_genomic = anchor + direction * (q_start - 1)

            # The hit must come from one end of the tRNA: a 5' duplication
            # (dupe=+1) or a 3' one (dupe=-1).
            if q_start == 1:
                dupe = -1
            elif q_end >= rna.length - 7:
                dupe = 1
            else:
                self._reason("0. not from tRNA terminus")
                continue

            clash = False
            for other in self.rnas.values():
                if hit_start == q_start_genomic:
                    self._reason("1. hit same or already-known tRNA")
                    clash = True
                    break
                inside = (
                    other.L <= hit_start <= other.R or other.L <= hit_end <= other.R
                )
                if inside:
                    if other.questionable:
                        continue
                    self._reason("1. hit same or already-known tRNA")
                    clash = True
                    break
            if clash:
                continue

            a_site = rna.site("a_site")
            j_site = rna.site("j_site")
            if a_site and q_start < a_site:
                int_type = "a_site"
            elif q_start < j_site:
                int_type = "j_site"
            else:
                self._reason("2. covers neither A nor J site")
                continue
            int_site = a_site if int_type == "a_site" else j_site

            shift = int_site - q_start
            proximal = q_start_genomic + direction * shift
            distal = hit_start + direction * shift
            isle_start, isle_end = proximal, distal
            if dupe == -1:
                isle_start, isle_end = distal, proximal
            if isle_end == isle_start:
                continue
            end_hi = 1 if isle_end > isle_start else -1

            # Two ways round a circle; only one is compatible with which end
            # of the tRNA was duplicated.
            origin = 0
            for candidate in (-1, 1):
                if candidate != direction * end_hi:
                    origin = candidate
                if self.stats.circular != "Cir":
                    break
                if origin:
                    break
            if not origin:
                self._reason("3. tRNA duplication on wrong side of linear DNA")
                continue

            size = abs(isle_start - isle_end)
            if origin == 1:
                size = self.stats.length - size
            island = sorted((isle_start, isle_end))
            if origin == 1:
                island = list(reversed(island))

            if size <= self.min_size:
                self._reason("4. too short")
                continue

            ints = self.ints_within(island[0], island[1], origin)
            if not ints:
                self._reason("5. contains no integrase gene")
                continue

            overlap = False
            for dom in self.domains:
                if dom.did in ints or dom.family in self.int_pfams:
                    continue
                if any(dom.L <= pos <= dom.R for pos in (hit_start, hit_end)):
                    overlap = True
                    break
            if overlap:
                self._reason("6. non-integrase protein gene core overlap")
                continue

            group = f"{4 - dupe}prime.{name}"
            if hit_dir == direction:
                isle = Isle(
                    idx=len(self.isles),
                    trna=name,
                    group=group,
                    direction=direction,
                    strand=("-" if direction < 0 else "+"),
                    L=island[0],
                    R=island[1],
                    proximal=proximal,
                    distal=distal,
                    size=size,
                    int_site=int_site,
                    int_site_type=int_type,
                    trna_dupe=dupe,
                    tRNA_L=rna.L,
                    tRNA_R=rna.R,
                    tRNA_len=rna.R - rna.L + 1,
                    tRNA_aaa=rna.attrs.get("aa", ""),
                    tRNA_aa=rna.one_letter,
                    A_site=a_site,
                    J_site=j_site,
                    mismatches=int(f[4]),
                    origin=origin,
                    qStart=q_start,
                    qEnd=q_end,
                    hitStart=hit_start,
                    hitEnd=hit_end,
                    ints=ints,
                    percent_id=f[2],
                    bit_score=f[11],
                    questionable=rna.questionable,
                )
                self.isles.append(isle)
                self.tandem_groups.setdefault(group, {"orig": [], "frag": [], "ints": []})
                self.tandem_groups[group]["orig"].append(isle.idx)

            if size >= self.max_size:
                self._reason("7. too long (either way around circle)")
                continue
            if hit_dir != direction:
                self._reason("8. opposite tRNA and hit orientations")
                continue
            self._reason("9. Accepted after initial interval check")
            self.score_isle(self.isles[-1])

        log.info("%d candidate islands (BLAST hits) initially", count)
        for reason in sorted(self.reasons):
            log.info("  %d got %s", self.reasons[reason], reason)
        log.info("%d candidate islands retained", len(self.isles))
        self.reasons = {}

    # ------------------------------------------------------------------
    # Scoring
    # ------------------------------------------------------------------

    def score_isle(self, isle: Isle) -> None:
        (
            isle.delta_int,
            isle.foreign,
            isle.housekeep,
            isle.hypoth,
            isle.delta_GC,
            isle.dinuc,
            isle.overall,
        ) = self.scores(isle.ints, isle.L, isle.R, isle.origin, isle.size)

    def scores(
        self, ints: dict[str, Integrase], L: int, R: int, origin: int, length: int
    ) -> tuple[float, float, float, float, float, float, float]:
        delta_int = self.delta_int(ints, L, R, origin)
        hypoth, foreign, housekeep = self.foreign(ints, L, R, origin)
        delta_gc, dinuc = self.bias(L, R, origin)
        overall = math.exp(
            -48.9464877
            + 8.8456270 * _log10(length)
            + 1.1003517 * _log10(delta_int)
            + -0.6153832 * foreign
            + -0.1563892 * housekeep
            + -5.2095476 * hypoth
            + -1.0500543 * _log10(abs(delta_gc) + 0.01)
            + -31.9852781 * dinuc
        )
        return delta_int, foreign, housekeep, hypoth, delta_gc, dinuc, overall

    def delta_int(
        self, ints: dict[str, Integrase], L: int, R: int, origin: int
    ) -> float:
        """Shortest distance from an island end to an integrase gene end."""
        best = float(self.stats.length)
        if origin == 1:
            R += self.stats.length
        for integrase in ints.values():
            int_l, int_r = integrase.L, integrase.R
            if origin == 1 and int_l < R:
                int_l += self.stats.length
                int_r += self.stats.length
            best = min(best, int_l - L, R - int_r)
        return max(1.0, best)

    def foreign(
        self, ints: dict[str, Integrase], L: int, R: int, origin: int
    ) -> tuple[float, float, float]:
        """Hypothetical-protein, foreign-domain and housekeeping densities."""
        cds = pfam = 0
        hypoth = 0
        foreign = housekeep = 0.0
        for pid, p_l, p_r, call in self.proteins:
            if pid not in ints:
                if origin == 1:
                    if p_l <= L and p_r >= R:
                        continue
                else:
                    if not (p_l >= L and p_r <= R):
                        if p_l > R:
                            break
                        continue
            cds += 1
            if call == "hypothetical":
                hypoth += 1
            else:
                pfam += 1
                foreign += self.foreign_enrich.get(call, 0.0)
                housekeep += self.housekeep_enrich.get(call, 0.0)
        hypoth_density = (hypoth / cds if cds else 0.0) - self.stats.hypoth
        foreign_density = (foreign / pfam if pfam else 0.0) - self.stats.foreign
        housekeep_density = (housekeep / pfam if pfam else 0.0) - self.stats.housekeep
        return hypoth_density, foreign_density, housekeep_density

    def bias(self, L: int, R: int, origin: int) -> tuple[float, float]:
        if origin == -1:
            seq = self.sequence[L - 1 : R]
        else:
            seq = self.sequence[L - 1 :] + self.sequence[:R]
        if not seq:
            return 0.0, 0.0
        return composition_bias(seq, self.stats.ra, circular=True)

    # ------------------------------------------------------------------
    # Tandem tiling
    # ------------------------------------------------------------------

    def tandem_tile(self) -> None:
        """Split a tandem array of islands at the same tRNA into segments.

        A tRNA can be the target of several successive integrations; each
        leaves its own duplicated fragment.  Working from the shortest
        candidate outward, consecutive fragments are chained into segments
        until a too-long, integrase-free gap breaks the chain.
        """
        for group, data in self.tandem_groups.items():
            origin = 0
            last = 0
            segments: list[dict] = []
            broken = False
            segment_no = 0
            summary = data.setdefault("sum", "")
            order = sorted(data["orig"], key=lambda i: self.isles[i].size)
            for idx in order:
                isle = self.isles[idx]
                segment_no += 1
                if broken:
                    isle.reject = "11. Broken chain"
                    data["sum"] = data.get("sum", "") + f",{segment_no}"
                    continue
                if not origin:
                    last = isle.proximal
                    origin = isle.origin
                elif isle.origin == 1:
                    if origin == -1:
                        origin = 1
                    else:
                        origin = -2
                        isle.origin = -1
                prox = last
                last = isle.distal
                size = abs(last - prox)
                if origin == 1:
                    size = self.stats.length - size
                if size >= self.max_size:
                    isle.reject = "10. Too long"
                    broken = True
                    data["sum"] = data.get("sum", "") + f",B{segment_no}"

                int_test = ""
                final_test = False
                if broken:
                    if segments and segments[-1]["ints"]:
                        int_test = "i"
                    final_test = True
                else:
                    ints = self.ints_within(prox, last, origin)
                    if ints:
                        int_test = "i"
                    isle.size = size
                    isle.segment = f"{segment_no}{int_test}"
                    isle.ints = ints
                    isle.proximal = prox
                    snapshot = {
                        "proximal": isle.proximal,
                        "distal": isle.distal,
                        "origin": isle.origin,
                        "ints": ints,
                        "segment": isle.segment + ("o" if origin == 1 else ""),
                        "isle": isle,
                    }
                    segments.append(snapshot)
                    data["frag"].append(f"{isle.hitStart}-{isle.hitEnd}")
                    for key in sorted(ints):
                        data["ints"].append(ints[key].annot)
                    final_test = segment_no == len(data["orig"])

                if not (int_test or final_test):
                    continue
                self._emit_tiles(group, data, segments, last, int_test, final_test)
            for idx in data["orig"]:
                if not self.isles[idx].reject:
                    self.isles[idx].reject = "Retiled"

    def _emit_tiles(
        self, group: str, data: dict, segments: list[dict], last: int,
        int_test: str, final_test: bool,
    ) -> None:
        best: list = []
        best_prox: list = []
        for s in range(len(segments)):
            if s == len(segments) - 1 and not final_test:
                break
            score = 0.0
            pair = [
                {
                    "proximal": segments[0]["proximal"],
                    "distal": segments[s]["distal"],
                    "origin": segments[0]["origin"],
                },
                {
                    "proximal": segments[s]["distal"],
                    "distal": last,
                    "origin": segments[-1]["origin"],
                },
            ]
            for s2, snapshot in enumerate(segments):
                if snapshot["origin"] == 1:
                    pair[0 if s2 <= s else 1]["origin"] = 1
            skip = False
            for j in (0, 1):
                prox, dist = pair[j]["proximal"], pair[j]["distal"]
                size = abs(prox - dist)
                L, R = sorted((prox, dist))
                if pair[j]["origin"] == 1:
                    L, R, size = R, L, self.stats.length - size
                ints = self.ints_within(L, R, pair[j]["origin"])
                if size >= self.max_size or size <= self.min_size or not ints:
                    skip = True
                    break
                scored = self.scores(ints, L, R, pair[j]["origin"], size)
                pair[j].update(
                    {
                        "L": L,
                        "R": R,
                        "size": size,
                        "ints": ints,
                        "delta_int": scored[0],
                        "foreign": scored[1],
                        "housekeep": scored[2],
                        "hypoth": scored[3],
                        "delta_GC": scored[4],
                        "dinuc": scored[5],
                        "overall": scored[6],
                    }
                )
                score += pair[j]["overall"]
                if j == 0 and final_test and (not best_prox or best_prox[0] > score):
                    best_prox = [score, s, pair]
                if j == 0 and (s == len(segments) - 1 or not int_test):
                    break
            if skip:
                continue
            if s == len(segments) - 1 and final_test and int_test and best:
                break
            if not best or best[0] > score:
                best = [score, s, pair]
        if not best:
            best = best_prox
        if not best:
            return
        for j in (0, 1):
            if not best[2][j].get("size"):
                continue
            idx = len(self.isles)
            data.setdefault("tiled", []).append(idx)
            source = segments[best[1]]
            new = Isle(idx=idx)
            template = source["isle"]
            for name in (
                "trna", "group", "direction", "strand", "int_site",
                "int_site_type", "trna_dupe", "tRNA_L", "tRNA_R", "tRNA_len",
                "tRNA_aaa", "tRNA_aa", "A_site", "J_site", "mismatches",
                "qStart", "qEnd", "hitStart", "hitEnd", "percent_id",
                "bit_score", "questionable",
            ):
                setattr(new, name, getattr(template, name))
            new.segment = source["segment"]
            new.proximal = source["proximal"]
            new.distal = source["distal"]
            new.origin = source["origin"]
            entry = best[2][j]
            for name in (
                "L", "R", "size", "ints", "delta_int", "foreign", "housekeep",
                "hypoth", "delta_GC", "dinuc", "overall", "origin",
                "proximal", "distal",
            ):
                if name in entry:
                    setattr(new, name, entry[name])
            # A tiled island is not itself anchored on the tRNA; remember
            # which candidate supplied the tRNA metadata.
            new.trna = template.trna if j == 0 else ""
            new.dist_isle = template.idx
            self.isles.append(new)
            parts = []
            for _ in range(best[1] + 1):
                if not segments:
                    break
                parts.append(segments[0]["segment"])
                segments.pop(0)
            new.segments = "[" + ",".join(parts) + "]"
            data["sum"] = data.get("sum", "") + new.segments
            new.tiling_order = str(len(data.get("tiled", [])))
            best[1] = len(segments) - 1

    # ------------------------------------------------------------------
    # Overlap resolution
    # ------------------------------------------------------------------

    def resolve_overlaps(self) -> None:
        """Decide which of two overlapping islands survives.

        Faithful to ``island_finder.pl``.  Note the convention there: although
        the sort comment calls a *lower* score a better island, both branches
        of the comparison and the tiling winner treat a *higher* ``overall``
        as better, and the array is sorted ascending so the later element
        wins a tie.  Changing this would change every call, so it is kept.
        """
        order = list(self.isles)
        if self.criterion == "score":
            order.sort(key=lambda i: i.overall)
        elif self.criterion == "deltaGC":
            order.sort(key=lambda i: -i.delta_GC)
        elif self.criterion == "random":
            self._rng.shuffle(order)

        for i in range(len(order) - 1):
            a = order[i]
            if a.reject:
                continue
            for j in range(i + 1, len(order)):
                b = order[j]
                if b.reject or a.group == b.group:
                    continue
                if a.origin == -1 and b.origin == -1:
                    if a.L > b.R or b.L > a.R:
                        continue
                elif (a.origin == -1) != (b.origin == -1):
                    if a.L > b.R and b.L > a.R:
                        continue
                if b.questionable and not a.questionable:
                    b.better.append(a.idx)
                elif a.questionable and not b.questionable:
                    a.better.append(b.idx)
                elif a.overall > b.overall:
                    b.better.append(a.idx)
                else:
                    a.better.append(b.idx)

        for isle in self.isles:
            if not isle.better and not isle.reject:
                isle.on = 1
        for isle in self.isles:
            isle.tiling_order = isle.tiling_order or ""
            if isle.on is not None or isle.reject:
                continue
            self._integrate(isle.idx, isle.better)

        self._pick_tilings()

    def _integrate(self, index: int, betters: list[int], _depth: int = 0) -> None:
        if _depth > 10_000:
            log.warning("overlap hierarchy too deep at island %d", index)
            self.isles[index].on = 0
            return
        signal = 1
        overlapper = None
        for better_idx in betters:
            better = self.isles[better_idx]
            if better.on is None:
                self._integrate(better_idx, better.better, _depth + 1)
            signal *= 1 - (better.on or 0)
            if signal == 0 and overlapper is None:
                overlapper = better_idx
        isle = self.isles[index]
        isle.on = signal
        if signal:
            return
        other = self.isles[overlapper]
        same = "same" if other.group == isle.group else "different"
        isle.reject = (
            f"12. Better-scoring ON {other.strand} {other.L}-{other.R} island "
            f"in {same} {other.group} at {other.tRNA_R} overlaps"
        )

    def _pick_tilings(self) -> None:
        """Choose the tiling of each tandem group: most segments, then score."""
        for group, data in self.tandem_groups.items():
            tilings: list[dict] = []
            win: list = []
            for idx in data["orig"]:
                isle = self.isles[idx]
                if isle.reject or not isle.trna:
                    continue
                tilings.append(
                    {"isles": {idx: 1}, "distal": isle.distal, "ct": 1,
                     "score": isle.overall}
                )
                if not win or win[1] < isle.overall:
                    win = [1, isle.overall, len(tilings) - 1]
            for idx in data["orig"]:
                isle = self.isles[idx]
                if isle.reject or isle.trna:
                    continue
                for old in list(tilings):
                    if old["distal"] != isle.proximal:
                        continue
                    members = {}
                    for serial, member in enumerate(
                        list(old["isles"].keys()) + [idx], start=1
                    ):
                        members[member] = serial
                    tilings.append(
                        {
                            "isles": members,
                            "distal": isle.distal,
                            "ct": old["ct"] + 1,
                            "score": old["score"] + isle.overall,
                        }
                    )
                    newest = tilings[-1]
                    if not win or win[0] < newest["ct"] or win[1] < newest["score"]:
                        win = [newest["ct"], newest["score"], len(tilings) - 1]
            if not win:
                continue
            winner = tilings[win[2]]
            for idx in data["orig"]:
                isle = self.isles[idx]
                if isle.reject:
                    continue
                if idx not in winner["isles"]:
                    isle.reject = "13. Not part of best tiling"
                    continue
                isle.tiling_order = str(winner["isles"][idx])

    # ------------------------------------------------------------------
    def write(self, gff_path: Path, overlapped_path: Path) -> int:
        """Write ``in.island.gff`` and ``in.islandOverlapped.gff``."""
        serial = 0
        accepted: list[str] = []
        rejected: list[str] = []
        for isle in sorted(self.isles, key=lambda i: (i.L, i.R)):
            overlapped = False
            if isle.reject:
                overlapped = True
                if not isle.reject.startswith(("12.", "13.")):
                    continue
            if isle.L == isle.distal:
                isle.L += 1
            if isle.R == isle.distal:
                isle.R -= 1
            donor = isle if isle.trna else self.isles[isle.dist_isle or isle.idx]
            name = f"{self.nickname}.{round(isle.size / 1000)}{donor.tRNA_aa}"
            group_data = self.tandem_groups.get(isle.group, {})
            serial += 1
            int_coords = "".join(
                f"{v.L}..{v.R}," for v in isle.ints.values()
            )
            int_list = "".join(f"{v.annot}," for v in isle.ints.values())
            attrs = [f"ID={self.accession}.{serial};"]
            for key in (
                "trna", "int_site", "int_site_type", "trna_dupe", "tRNA_L",
                "tRNA_R", "tRNA_len", "tRNA_aaa", "tRNA_aa", "A_site",
                "J_site", "questionable", "qStart", "qEnd", "hitStart",
                "hitEnd", "percent_id", "bit_score",
            ):
                attrs.append(f"{key}={_text(getattr(donor, key))};")
            values = {
                "size": isle.size,
                "group": isle.group + group_data.get("sum", ""),
                "segment": isle.segment,
                "origin": isle.origin,
                "proximal": isle.proximal,
                "distal": isle.distal,
                "delta_int": isle.delta_int,
                "foreign": isle.foreign,
                "housekeep": isle.housekeep,
                "hypoth": isle.hypoth,
                "delta_GC": isle.delta_GC,
                "dinuc": isle.dinuc,
                "intList": int_list,
                "intCoords": int_coords,
                "pot_ints": ",".join(group_data.get("ints", [])),
                "pot_frags": ",".join(group_data.get("frag", [])),
                "name": name,
            }
            for key, value in values.items():
                attrs.append(f"{key}={_text(value)};")
            line = (
                "\t".join(
                    (
                        self.accession,
                        "island_finder",
                        "genomic_island",
                        str(isle.L),
                        str(isle.R),
                        _text(isle.overall),
                        isle.strand,
                        ".",
                        "".join(attrs),
                    )
                )
                + f"project={self.nickname};"
            )
            if overlapped:
                rejected.append(line + f"reject={isle.reject};")
            else:
                accepted.append(line)
        Path(gff_path).write_text("".join(l + "\n" for l in accepted))
        Path(overlapped_path).write_text("".join(l + "\n" for l in rejected))
        log.info("%d final islands on %s", len(accepted), self.accession)
        return len(accepted)


def _log10(value: float) -> float:
    return math.log10(value) if value > 0 else 0.0


def _text(value) -> str:
    if isinstance(value, bool):
        return str(int(value))
    if isinstance(value, float):
        # Perl stringifies floats with up to 15 significant digits and no
        # trailing zeros; repr() in Python 3 is the shortest round-trip form,
        # which matches for every value these formulas produce.
        if value == int(value):
            return str(int(value))
        return repr(value)
    return "" if value is None else str(value)


# --------------------------------------------------------------------------
# Loading one replicon's inputs
# --------------------------------------------------------------------------


def load_rnas(gff_path: Path) -> dict[str, RnaGene]:
    rnas: dict[str, RnaGene] = {}
    for feature in read_gff(gff_path):
        if feature.type not in RNA_TYPES:
            continue
        attrs = dict(feature.attrs)
        rid = attrs.get("ID", "")
        rna = RnaGene(
            rid=rid,
            dna=feature.seqid,
            L=feature.start,
            R=feature.end,
            orient=feature.strand,
            attrs=attrs,
        )
        if feature.type == "tmRNA":
            rna.product = f"tmRNA_{attrs.get('form', '')}"
            attrs["aa"] = "tmRNA"
        else:
            rna.product = f"{feature.type}_{attrs.get('aa','')}({attrs.get('ac','')})"
        rna.seq = attrs.get("seq", "")
        if attrs.get("form") != "prm":
            rna.seq += attrs.get("cca", "")
        rna.length = len(rna.seq)
        rna.one_letter = ONE_LETTER.get(attrs.get("aa", ""), "?")
        rnas[rid] = rna
    return rnas


def run_replicon(
    workdir: Path,
    *,
    accession: str,
    stats: DnaStats,
    int_pfams: set[str],
    housekeep_enrich: dict[str, float],
    foreign_enrich: dict[str, float],
    criterion: str = "score",
    nickname: str = "",
    force: bool = False,
) -> int:
    """Run the islander search in a prepared per-replicon directory.

    Expects ``in.fa``, ``in.gff``, ``in.domains.gff`` and ``in.trna.fa``, as
    laid out by :func:`tigerpy.pipeline.split_replicons`.
    """
    workdir = Path(workdir)
    external.makeblastdb(workdir / "in.fa", workdir / "in", force=force)
    blast_out = workdir / "in.trnablast"
    if force or not blast_out.exists():
        external.blastn(
            db=workdir / "in",
            query=workdir / "in.trna.fa",
            out=blast_out,
            dust="no",
            task="blastn",
        )

    seqs = read_fasta(workdir / "in.fa")
    sequence = next(iter(seqs.values()), "")
    rnas = load_rnas(workdir / "in.gff")

    proteins: list[tuple[str, int, int, str]] = []
    integrases: list[Integrase] = []
    for feature in read_gff(workdir / "in.gff"):
        if feature.type != "CDS":
            continue
        pid = feature.attrs.get("ID", "")
        call = feature.attrs.get("pfam1", "hypothetical")
        annot = feature.attrs.get("annot", "")
        if annot.startswith("Y-Int"):
            integrases.append(Integrase(pid, feature.start, feature.end, annot))
        proteins.append((pid, feature.start, feature.end, call))

    domains = [
        DomainHit(
            f.attrs.get("ID", ""), f.start, f.end, f.attrs.get("pfam", "")
        )
        for f in read_gff(workdir / "in.domains.gff")
    ]

    finder = IslandFinder(
        accession=accession,
        sequence=sequence,
        stats=stats,
        rnas=rnas,
        proteins=proteins,
        integrases=integrases,
        domains=domains,
        int_pfams=int_pfams,
        housekeep_enrich=housekeep_enrich,
        foreign_enrich=foreign_enrich,
        criterion=criterion,
        nickname=nickname,
    )
    finder.check_intervals(blast_out)
    finder.tandem_tile()
    finder.resolve_overlaps()
    return finder.write(workdir / "in.island.gff", workdir / "in.islandOverlapped.gff")
