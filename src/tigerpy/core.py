"""The comparative boundary search — port of ``bin/tigercore.pl``.

For one candidate mobility gene, this asks: can a reference genome be found
that has the same two flanks but *not* the element between them?  If so, the
point where the reference's uninterrupted sequence diverges from the query
gives the precise integration site, and the short identical stretch shared by
both ends is the crossover (att site).

The search runs twice per gene, once from each side of the gene's midpoint:

1. take ``qlen1`` bases of query genome ending just past the midpoint (q1);
2. BLAST q1 against the reference database.  A reference whose hit runs all
   the way to the midpoint has the same element and is discarded; one whose
   hit stops short has the uninterrupted version;
3. take ``qlen2`` bases of that reference starting where the hit stopped (q2);
4. BLAST q2 back against the query genome.  Where it lands is the element's
   other end.
"""

from __future__ import annotations

import logging
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from . import external
from .external import BlastHit, SequenceStore

log = logging.getLogger(__name__)

MIN_HIT = 500
MAX_TARGET_SEQS = 1_000_000


@dataclass
class CoreParams:
    min_isle: int
    max_isle: int
    max_cross: int
    qlen1: int
    qlen2: int = 3000
    mobtype: str = "island"
    mode: str = "intact"


ISLAND_PARAMS = CoreParams(min_isle=2000, max_isle=200_000, max_cross=250, qlen1=15000)
IS_PARAMS = CoreParams(min_isle=500, max_isle=15_000, max_cross=30, qlen1=3000, mobtype="IS")


@dataclass
class Uninterrupted:
    """One accepted island call, as written to ``uninterrupteds.txt``."""

    isle_sum: str
    bitsum: float
    bits_q1: float
    bits_q2: float
    length: int
    crossover: int
    compose: str
    entry: str
    hitsum1: str
    hitsum2: str
    ref_name: str
    hit_entry: str
    prox_range: tuple[int, int]
    ref_range: tuple[int, int]
    dist_range: tuple[int, int]
    seq_prox: str
    seq_ref: str
    seq_dist: str
    side: str

    def header(self) -> str:
        return (
            f">{self.isle_sum}; bitsum={_num(self.bitsum)}"
            f"({_num(self.bits_q1)}+{_num(self.bits_q2)}); length={self.length}; "
            f"crossover={self.crossover}; compose={self.compose}"
        )

    def detail(self) -> str:
        return (
            f"proximal:{self.entry},{self.hitsum1},"
            f"{self.prox_range[0]}-{self.prox_range[1]} "
            f"reference:{self.ref_name},{self.ref_range[0]}-{self.ref_range[1]} "
            f"distal:{self.hit_entry},{self.hitsum2},"
            f"{self.dist_range[0]}-{self.dist_range[1]}"
        )

    def block(self) -> str:
        return "\n".join(
            (self.header(), self.detail(), self.seq_prox, self.seq_ref, self.seq_dist)
        ) + "\n"


def _num(value: float) -> str:
    return str(int(value)) if float(value) == int(value) else f"{value:g}"


def mark_sequence(seq: str, crossover: int) -> str:
    """Upper-case the flanks, lower-case the crossover between them.

    Reproduces ``tigercore.pl``'s ``getSeq``: 50 bases of flank in upper case,
    the crossover in lower case, then up to 50 more bases in upper case.
    """
    seq = seq.upper()
    for ambiguous in "YRSWKMBDHV":
        seq = seq.replace(ambiguous, "N")
    length = len(seq)
    begin = seq[:50] if length >= 50 else seq
    middle = ""
    end = ""
    if crossover and length >= 50:
        middle = seq[50:].lower()
    if crossover and length >= 50 + crossover:
        middle = seq[50 : 50 + crossover].lower()
    if length >= 50 + crossover:
        end = seq[50 + crossover :]
    if length >= 100 + crossover:
        end = seq[50 + crossover : 100 + crossover]
    return begin + middle + end


class TigerCore:
    def __init__(
        self,
        *,
        genome_fasta: Path,
        genome_db: Path,
        reference_db: Path,
        store: SequenceStore,
        params: CoreParams,
        workdir: Path,
    ):
        self.genome_fasta = genome_fasta
        self.genome_db = genome_db
        self.reference_db = reference_db
        self.store = store
        self.params = params
        self.workdir = Path(workdir)
        self.lengths = store.lengths
        self.fates: Counter[str] = Counter()

    # ------------------------------------------------------------------
    def run(self, entry: str, coord: int) -> list[Uninterrupted]:
        """Search both sides of ``coord`` on ``entry``."""
        p = self.params
        outdir = self.workdir / f"{entry}.{coord}.{p.mobtype}"
        outdir.mkdir(parents=True, exist_ok=True)
        results: list[Uninterrupted] = []
        for side in ("L", "R"):
            results.extend(self._one_side(entry, coord, side, outdir))
        self._write(outdir, results)
        return results

    # ------------------------------------------------------------------
    def _q1_length(self, entry: str, coord: int, side: str) -> int:
        p = self.params
        length = p.qlen1
        total = self.lengths.get(entry, 0)
        if side == "L" and coord - p.qlen1 + 1 < 1:
            length -= 1 - (coord - p.qlen1 + 1)
        if side == "R" and coord + p.qlen1 - 1 > total:
            length -= coord + p.qlen1 - 1 - total
        return length

    def _q1_query(self, entry: str, coord: int, side: str, qlen: int) -> str:
        total = self.lengths.get(entry, 0)
        if side == "L":
            left = max(1, coord - qlen + 1)
            right = min(total, coord + 50)
            strand = "plus"
        else:
            left = max(1, coord - 50)
            right = coord + qlen - 1
            strand = "minus"
        seq = self.store.fetch(entry, left, right, strand)
        return f">q1{side} query:{entry}:{left}-{right},{strand}\n{seq}\n"

    def _one_side(
        self, entry: str, coord: int, side: str, outdir: Path
    ) -> list[Uninterrupted]:
        p = self.params
        self.fates.clear()
        qlen = self._q1_length(entry, coord, side)
        if qlen <= 0:
            return []
        query = self._q1_query(entry, coord, side, qlen)
        (outdir / f"q1{side}.fa").write_text(query)

        qcov = min(100, int(100 * MIN_HIT / qlen))
        q1_hits = external.blastn(
            db=self.reference_db,
            query=outdir / f"q1{side}.fa",
            dust=None,
            extra_args=[
                "-max_target_seqs",
                str(MAX_TARGET_SEQS),
                "-qcov_hsp_perc",
                str(qcov),
            ],
        )
        # One hit per reference accession: the rightmost (highest qend).
        q1_hits.sort(key=lambda h: (h.sseqid, -h.qend, h.qstart))
        if not q1_hits:
            return []

        genome_direction = 1 if side == "L" else -1
        genome_strand = "plus" if side == "L" else "minus"

        seen: set[str] = set()
        candidates: dict[str, BlastHit] = {}
        batch: list[str] = []
        for hit in q1_hits:
            if hit.sseqid in seen:
                continue
            seen.add(hit.sseqid)
            # A reference whose hit reaches the midpoint carries the same
            # element, so it cannot show the uninterrupted target.
            if hit.qend > qlen - 10:
                self.fates["same island"] += 1
                continue
            if hit.length < MIN_HIT:
                self.fates["q1 hit too short"] += 1
                continue
            ref_direction = 1 if hit.send >= hit.sstart else -1
            ref_strand = "plus" if ref_direction > 0 else "minus"
            start = hit.send - ref_direction * p.max_cross
            stop = hit.send + ref_direction * (p.qlen2 - p.max_cross - 1)
            left, right = (start, stop) if ref_strand == "plus" else (stop, start)
            if left < 1:
                self.fates["incomplete q2"] += 1
                continue
            batch.append(f"{hit.sseqid} {left}-{right} {ref_strand}\n")
            candidates[hit.sseqid] = hit

        if not batch:
            return []
        batch_path = outdir / f"q2{side}.batch"
        batch_path.write_text("".join(batch))

        q2_fa = self._fetch_q2(batch_path, outdir / f"q2{side}.fa", p.qlen2)
        if q2_fa is None:
            return []

        q2_hits = external.blastn(db=self.genome_db, query=q2_fa, dust=None)
        if self.params.mode != "cross":
            q2_hits = [h for h in q2_hits if h.sseqid == entry]
        q2_hits = [
            h
            for h in q2_hits
            if h.length >= MIN_HIT and h.qstart < p.max_cross + 3
        ]
        q2_hits.sort(key=lambda h: (h.qseqid, -h.bitscore))
        top: dict[str, BlastHit] = {}
        for hit in q2_hits:
            key = hit.qseqid.split(":")[0]
            top.setdefault(key, hit)

        present = {
            line[1:].split(":")[0].split()[0]
            for line in Path(q2_fa).read_text().splitlines()
            if line.startswith(">")
        }

        out: list[Uninterrupted] = []
        for ref_name in sorted(candidates):
            hit1 = candidates[ref_name]
            if ref_name not in present:
                self.fates["incomplete q2"] += 1
                continue
            hit2 = top.get(ref_name)
            if hit2 is None:
                self.fates["no 1st-pass q2 hits"] += 1
                continue
            record = self._assemble(
                entry, coord, side, qlen, hit1, hit2, genome_direction, genome_strand
            )
            if record is not None:
                out.append(record)
        return out

    def _fetch_q2(self, batch: Path, out: Path, qlen2: int) -> Path | None:
        """Pull the reference flanks, dropping any that ran off a contig end."""
        result = external.run(
            [
                "blastdbcmd",
                "-db",
                str(self.reference_db),
                "-dbtype",
                "nucl",
                "-entry_batch",
                str(batch),
            ],
            check=False,
        )
        if result.returncode != 0:
            log.debug("blastdbcmd batch failed: %s", result.stderr.strip()[:300])
            return None
        records: list[tuple[str, str]] = []
        header = None
        chunks: list[str] = []
        for line in result.stdout.splitlines():
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks)))
                header, chunks = line[1:], []
            elif header is not None:
                chunks.append(line.strip())
        if header is not None:
            records.append((header, "".join(chunks)))
        kept = [(h, s) for h, s in records if len(s) == qlen2]
        if not kept:
            return None
        out.write_text("".join(f">{h}\n{s}\n" for h, s in kept))
        return out

    def _assemble(
        self,
        entry: str,
        coord: int,
        side: str,
        qlen: int,
        hit1: BlastHit,
        hit2: BlastHit,
        genome_direction: int,
        genome_strand: str,
    ) -> Uninterrupted | None:
        p = self.params
        hit_direction = 1 if hit2.send >= hit2.sstart else -1
        hit_strand = "plus" if hit_direction > 0 else "minus"
        hit_entry = hit2.sseqid
        ref_direction = 1 if hit1.send >= hit1.sstart else -1
        ref_strand = "plus" if ref_direction > 0 else "minus"

        if p.mode == "intact" and genome_direction * (hit2.sstart - coord) < 0:
            self.fates["q2 same side as q1"] += 1
            return None
        if hit_entry == entry and hit_direction != genome_direction:
            self.fates["flanks oppositely oriented"] += 1
            return None

        compose = "simple"
        if hit_entry != entry:
            compose = "cross"
        elif genome_direction * (hit2.sstart - coord) < 0:
            compose = "circlejxn"

        crossover = p.max_cross - hit2.qstart + 2
        prox = coord - genome_direction * (qlen - hit1.qend + crossover // 2)
        distal = hit2.sstart + hit_direction * (crossover // 2)

        halves: list[int] = []
        if compose == "simple":
            isle_len = abs(distal - prox)
        else:
            halves = [
                self._end(entry, genome_direction),
                self._end(hit_entry, -hit_direction),
            ]
            isle_len = abs(prox - halves[0]) + abs(distal - halves[1])

        if isle_len > p.max_isle:
            self.fates["isle too long"] += 1
            return None
        if isle_len < p.min_isle:
            self.fates["isle too short"] += 1
            return None
        if crossover >= p.max_cross:
            self.fates["crossover too long"] += 1
            return None

        entry_len = self.lengths.get(entry, 0)
        prox_l = coord - genome_direction * (qlen - hit1.qend + crossover + 49)
        prox_r = coord - genome_direction * (qlen - hit1.qend - 50)
        ref_l = hit1.send - ref_direction * (crossover + 49)
        ref_r = hit1.send + ref_direction * 50
        dist_l = hit2.sstart - hit_direction * 50
        dist_r = hit2.sstart + hit_direction * (crossover + 49)
        prox_l = max(1, prox_l)
        prox_r = min(entry_len, prox_r)
        # tigercore.pl clamps the reference coordinates to the *query* contig
        # length, which is almost certainly a copy-paste slip, but the clamp
        # only ever widens a window that blastdbcmd then validates.
        ref_l = max(1, ref_l)
        ref_r = min(entry_len, ref_r)
        dist_l = max(1, dist_l)
        dist_r = min(entry_len, dist_r)

        coords = {
            "proximal": [prox_l, prox_r, genome_strand],
            "ref": [ref_l, ref_r, ref_strand],
            "distal": [dist_l, dist_r, hit_strand],
        }
        for values in coords.values():
            if values[2] == "minus":
                values[0], values[1] = values[1], values[0]

        isle_sum = f"{isle_len}:{entry}/{prox}-{distal}"
        if halves:
            isle_sum = (
                f"{isle_len}:{entry}/{prox}-{halves[0]}+{hit_entry}/{halves[1]}-{distal}"
            )
        self.fates["good"] += 1

        return Uninterrupted(
            isle_sum=isle_sum,
            bitsum=hit1.bitscore + hit2.bitscore,
            bits_q1=hit1.bitscore,
            bits_q2=hit2.bitscore,
            length=isle_len,
            crossover=crossover,
            compose=compose,
            entry=entry,
            hitsum1="/".join(
                (
                    hit1.fields[2] if hit1.fields else f"{hit1.pident:g}",
                    str(hit1.qstart),
                    str(hit1.qend),
                    str(hit1.sstart),
                    str(hit1.send),
                )
            ),
            hitsum2="/".join(
                (
                    hit2.fields[2] if hit2.fields else f"{hit2.pident:g}",
                    str(hit2.qstart),
                    str(hit2.qend),
                    str(hit2.sstart),
                    str(hit2.send),
                )
            ),
            ref_name=hit1.sseqid,
            hit_entry=hit_entry,
            prox_range=(coords["proximal"][0], coords["proximal"][1]),
            ref_range=(coords["ref"][0], coords["ref"][1]),
            dist_range=(coords["distal"][0], coords["distal"][1]),
            seq_prox=mark_sequence(
                self.store.fetch(entry, prox_l, prox_r, genome_strand), crossover
            ),
            seq_ref=mark_sequence(
                external.blastdbcmd_seq(
                    self.reference_db, hit1.sseqid, ref_l, ref_r, ref_strand
                ),
                crossover,
            ),
            seq_dist=mark_sequence(
                self.store.fetch(hit_entry, dist_l, dist_r, hit_strand), crossover
            ),
            side=side,
        )

    def _end(self, entry: str, direction: int) -> int:
        return 1 if direction == -1 else self.lengths.get(entry, 0)

    def _write(self, outdir: Path, results: list[Uninterrupted]) -> None:
        """Write ``uninterrupteds.txt``, grouped by island and best bitsum first."""
        grouped: dict[str, list[Uninterrupted]] = {}
        for record in results:
            grouped.setdefault(record.isle_sum, []).append(record)
        lines: list[str] = []
        for side in ("L", "R"):
            count = sum(1 for r in results if r.side == side)
            lines.append(
                f"# {side} side of coordinate: {count or 'no'} accessions hit; "
                "hit filtering fates:\n"
            )
        blocks: list[str] = []
        for isle_sum in sorted(grouped, key=lambda k: -len(grouped[k])):
            for record in sorted(grouped[isle_sum], key=lambda r: -r.bitsum):
                blocks.append(record.block())
        (outdir / "uninterrupteds.txt").write_text("".join(lines) + "".join(blocks))
