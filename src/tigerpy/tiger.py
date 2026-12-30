"""The TIGER driver — port of ``bin/tiger.pl``.

Runs the comparative boundary search (:mod:`tigerpy.core`) once per mobility
gene, annotates each resulting island with its genomic context, scores it, and
screens out insertion-sequence artefacts.
"""

from __future__ import annotations

import logging
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

from . import external
from .core import IS_PARAMS, ISLAND_PARAMS, TigerCore, Uninterrupted
from .external import SequenceStore
from .mobility import MobilityDb
from .seqio import Feature, read_gff, revcomp
from .stats import DnaStats, composition_bias
from .trna import ONE_LETTER

log = logging.getLogger(__name__)

# Gene-type ranking used when choosing which neighbouring gene names an
# island's context; lower wins.
GENE_TYPE_RANK = {
    name: i
    for i, name in enumerate(
        ("tmRNA", "tRNA", "gene", "annot", "pfam", "product", "rpt", "HYP",
         "unknown", "empty"),
        start=1,
    )
}

INTEGRASE_PATTERN = re.compile(r"Y-Int|S-Int|S-Core")

# IS607-family elements that must not veto an island call.
IS607_NAMES = set(
    """IS1535 IS1536 IS1537 IS1538 IS1539 IS1602 IS1921 IS607 ISAfe10 ISAfe11
    ISArma1 ISBce17 ISBlo12 ISC1904 ISC1913 ISC1926 ISCaje1 ISCaje3 ISCARN1
    ISCARN56 ISCbe1 ISCbo10 ISCbo6 ISCbo9 ISCbt3 ISCbt4 ISCfe1 ISChh1 ISDka1
    ISLhe60 ISLhe9 ISMae17 ISMae20 ISNma20 ISPfu4 ISSis5 ISSis7 ISSoc2
    ISSto11 ISSto12 ISSto13 ISTko1 ISTko2 ISTsi1 ISTvo1 ISvAR158_1 ISvMimi_1
    ISvMimi_2 ISvNY2A_1 ISvNY2A_2 ISvPBCV_1""".split()
)

MAX_CROSSOVER = 2000


@dataclass
class Gene:
    type: str
    L: int
    R: int
    gid: str
    info: str
    orient: str
    line: str
    pfam: str = "hypothetical"
    annot: str = ""
    questionable: bool = False
    product: str = ""


@dataclass
class Mob:
    dna: str
    L: int
    R: int
    orient: str
    mid: int
    mid_id: str
    is_tag: str = ""


@dataclass
class Final:
    """One island call, keyed by integrase plus island span."""

    key: str
    length: int
    L: int
    R: int
    orient: str
    count: int
    genome: str
    compose: str
    coord: str
    bitsum: float
    bitlist: list[float]
    crossover: int
    integrase: str
    flip: int
    mid: int
    dna: str
    side: str
    OL: str
    OR: str
    OU: str
    isleLseq: str
    unintSeq: str
    isleRseq: str
    mobQ1: str
    mobQ2: str
    type: str
    ints: dict[str, dict]
    q1: str
    q2: str
    ends: list[dict]
    flanks: str
    context: str
    q1convert: str
    q1identity: str
    q2identity: str
    IS: str = ""
    ISoverlap: str = ""
    ISidentical: str = ""
    transposon: str = ""
    brief: str = ""


class Tiger:
    def __init__(
        self,
        *,
        outdir: Path,
        prefix: str,
        genome_fasta: Path,
        gff_path: Path,
        reference_db: Path,
        stats: dict[str, DnaStats],
        db: MobilityDb,
        nickname: str = "NoNick",
        qlen_island: int = 15000,
        cross: str = "intact",
        taxonomy: str = "",
        gencode: int = 11,
    ):
        self.outdir = Path(outdir)
        self.prefix = prefix
        self.genome_fasta = Path(genome_fasta)
        self.reference_db = Path(reference_db)
        self.stats = stats
        self.db = db
        self.nickname = nickname
        self.qlen_island = qlen_island
        self.cross = cross
        self.taxonomy = taxonomy or (
            "division=;phylum=;order=;class=;family=;genus=;species=;org=;"
            f"taxid=gencode={gencode};"
        )
        self.genes: dict[str, list[Gene]] = {}
        self.mobs: dict[str, list[Mob]] = {}
        self.finals: dict[str, Final] = {}
        self.store = SequenceStore(self.genome_fasta)
        self.genome_db = self.outdir / "genome"
        self._read_gff(gff_path)

    # ------------------------------------------------------------------
    def _read_gff(self, path: Path) -> None:
        count = 0
        for feature in read_gff(path):
            info = "".join(f"{k}={v};" for k, v in feature.attrs.items())
            orient = feature.strand if feature.strand in "+-" else "+"
            gid = feature.attrs.get("ID", "")
            if "annot" in feature.attrs:
                gid = feature.attrs["annot"]
            gene = Gene(
                type=feature.type,
                L=feature.start,
                R=feature.end,
                gid=gid,
                info=info,
                orient=orient,
                line=feature.to_line(),
                questionable=bool(feature.attrs.get("questionable")),
            )
            if feature.type == "tmRNA":
                gene.product = "tmRNA"
            elif feature.type.startswith("tRNA"):
                aa = feature.attrs.get("aa", "")
                ac = feature.attrs.get("ac", "")
                if aa and ac:
                    gene.product = f"{feature.type}-{aa}({ac})"
            self.genes.setdefault(feature.seqid, []).append(gene)
            if feature.type != "CDS":
                continue
            gene.pfam = feature.attrs.get("pfam1", "hypothetical")
            annot = feature.attrs.get("annot")
            if not annot:
                continue
            count += 1
            gene.annot = annot
            self.mobs.setdefault(feature.seqid, []).append(
                Mob(
                    dna=feature.seqid,
                    L=feature.start,
                    R=feature.end,
                    orient=orient,
                    mid=(feature.start + feature.end) // 2,
                    mid_id=annot,
                )
            )
        log.info("%d mobility genes", count)

    # ------------------------------------------------------------------
    def run(self) -> Path:
        """Island search, then IS-artefact screening; writes the island GFF."""
        external.makeblastdb(
            self.genome_fasta, self.genome_db, parse_seqids=True
        )
        tried = 0
        for dna, mobs in self.mobs.items():
            for mob in mobs:
                if not INTEGRASE_PATTERN.search(mob.mid_id):
                    continue
                tried += 1
                self._run_comp(ISLAND_PARAMS, mob, dna)
        if not tried:
            log.warning("no integrases found in genome; nothing for TIGER to do")
            self.write_gff("island")
            return self.outdir / f"{self.prefix}.island.gff"
        log.info("%d calls after island mode", len(self.finals))

        # Second pass: anything whose flank blasted into a transposase is
        # re-searched with IS parameters, so genuine IS elements can be told
        # apart from islands whose ends happen to sit in one.
        for dna, mobs in self.mobs.items():
            for mob in mobs:
                if mob.is_tag:
                    self._run_comp(IS_PARAMS, mob, dna)
        log.info("%d calls after IS-artifact mode", len(self.finals))

        self.write_gff("ISartifact")
        from .merge import merge_file

        is_nonoverlap = merge_file(
            self.outdir / f"{self.prefix}.ISartifact.gff",
            "ISartifact",
            self.outdir / self.prefix,
            self.nickname,
        )
        self._cross_reference_is(is_nonoverlap)
        self._blast_isfinder()
        return self.write_gff("island")

    # ------------------------------------------------------------------
    def _run_comp(self, params, mob: Mob, dna: str) -> None:
        mid_id = mob.mid_id
        if mob.orient == "+":
            mid_id += f":{mob.L}-{mob.R}"
        else:
            mid_id += f":{mob.R}-{mob.L}"
        core = TigerCore(
            genome_fasta=self.genome_fasta,
            genome_db=self.genome_db,
            reference_db=self.reference_db,
            store=self.store,
            params=params,
            workdir=self.outdir,
        )
        for record in core.run(dna, mob.mid):
            self._ingest(record, mob, mid_id, params.mobtype, dna)

    def _ingest(
        self,
        rec: Uninterrupted,
        mob: Mob,
        mid_id: str,
        mobtype: str,
        dna: str,
    ) -> None:
        key = f"{mid_id};{rec.isle_sum}"
        existing = self.finals.get(key)
        if existing and existing.bitsum >= rec.bitsum:
            existing.count += 1
            existing.bitlist.append(rec.bitsum)
            return
        count = 1 + (existing.count if existing else 0)
        bitlist = [rec.bitsum] + (existing.bitlist if existing else [])

        pct1, qs1, qe1, ss1, se1 = rec.hitsum1.split("/")
        pct2, qs2, qe2, ss2, se2 = rec.hitsum2.split("/")
        qs1, qe1, ss1, se1 = int(qs1), int(qe1), int(ss1), int(se1)
        qs2, qe2, ss2, se2 = int(qs2), int(qe2), int(ss2), int(se2)

        qlen = ISLAND_PARAMS.qlen1 if mobtype == "island" else IS_PARAMS.qlen1
        gS, gE = self._convert_ends(
            qs1, qe1, mob.mid, rec.side, qlen, self.stats[dna].length
        )
        q1out = f"{pct1}:{qs1}-{qe1}({dna}:{gS}-{gE})>{ss1}-{se1}"
        q2out = f"{pct2}:{qs2}-{qe2}>{rec.hit_entry}:{ss2}-{se2}"

        match = re.match(r"^(\d+):([^/]+)/(\d+)-(\d+)", rec.isle_sum)
        if match is None:
            log.warning("cannot parse island summary %r", rec.isle_sum)
            return
        length = int(match.group(1))
        ends = [
            {"dna": match.group(2), "S": int(match.group(3)), "E": int(match.group(4)),
             "dir": 1, "OS": gE, "seq": rec.seq_prox, "compos": rec.compose},
            {"dna": match.group(2), "E": int(match.group(3)), "S": int(match.group(4)),
             "dir": 1, "OS": ss2, "seq": rec.seq_dist},
        ]
        cross = re.search(r"\+([^/]+)/(\d+)-(\d+)$", rec.isle_sum)
        if cross:
            ends[1]["dna"] = cross.group(1)
            ends[1]["E"] = int(cross.group(2))
            ends[1]["S"] = int(cross.group(3))
        for end in ends:
            if end["S"] > end["E"]:
                end["dir"] *= -1
            end["OE"] = end["OS"] - end["dir"] * (rec.crossover - 1)
            end["L"], end["R"] = sorted((end["S"], end["E"]))
            end["OL"], end["OR"] = sorted((end["OS"], end["OE"]))

        mob_q1 = self._mob_genes(ends[0]["dna"], gS, gE, mobtype)
        mob_q2 = self._mob_genes(ends[1]["dna"], ss2, se2, mobtype)
        ints = self._ints_within(mobtype, ends)

        ref = {
            "seq": rec.seq_ref,
            "dna": rec.ref_name,
            "E": se1,
            "dir": -1 if ss1 > se1 else 1,
        }
        ref["S"] = se1 - (1 + ref["dir"] * rec.crossover)

        ends, flanksum, overlap, flip = self._annotate(rec.crossover, ends, ints)
        if flip:
            ref["dir"] *= -1
            ref["seq"] = revcomp(ref["seq"])
            ref["S"], ref["E"] = ref["E"], ref["S"]

        coord = f"{ends[0]['dna']}/{ends[0]['S']}-{ends[0]['E']}"
        if rec.compose != "simple":
            coord += f"+{ends[1]['dna']}/{ends[1]['E']}-{ends[1]['S']}"

        self.finals[key] = Final(
            key=key,
            length=length,
            L=ends[0]["L"],
            R=ends[0]["R"],
            orient="-" if ends[0]["dir"] < 0 else "+",
            count=count,
            genome=rec.ref_name,
            compose=rec.compose,
            coord=coord,
            bitsum=rec.bitsum,
            bitlist=bitlist,
            crossover=rec.crossover,
            integrase=mid_id,
            flip=flip,
            mid=mob.mid,
            dna=ends[0]["dna"],
            side=rec.side + "1",
            OL=f"{ends[0]['OL']}-{ends[0]['OR']}",
            OR=f"{ends[1]['OL']}-{ends[1]['OR']}",
            OU=f"{ref['S']}-{ref['E']}",
            isleLseq=ends[0]["seq"],
            unintSeq=ref["seq"],
            isleRseq=ends[1]["seq"],
            mobQ1=mob_q1,
            mobQ2=mob_q2,
            type=mobtype,
            ints=ints,
            q1=q1out,
            q2=q2out,
            ends=ends,
            flanks=flanksum,
            context=overlap,
            q1convert=f"{gS}-{gE}",
            q1identity=pct1,
            q2identity=pct2,
        )

    # ------------------------------------------------------------------
    def _convert_ends(
        self, start: int, end: int, mid: int, side: str, qlen: int, dna_len: int
    ) -> tuple[int, int]:
        """Map q1 query coordinates back onto the genome."""
        actual = qlen
        if side == "L":
            actual = min(actual, mid)
            return mid + start - actual, mid + end - actual
        if mid + actual > dna_len:
            actual = dna_len - mid
        return mid + actual - start, mid + actual - end

    def _mob_genes(self, dna: str, L: int, R: int, mobtype: str) -> str:
        if L > R:
            L, R = R, L
        names = ""
        for mob in self.mobs.get(dna, ()):
            if mob.L > R or mob.R < L:
                continue
            names += f"{mob.mid_id},"
            if mobtype == "island" and mob.mid_id.startswith("Tnp_"):
                mob.is_tag = mob.mid_id
        return names

    def _ints_within(self, mobtype: str, ends: list[dict]) -> dict[str, dict]:
        found: dict[str, dict] = {}
        for end in ends:
            dna = end["dna"]
            for mob in self.mobs.get(dna, ()):
                if mobtype == "IS" and not mob.mid_id.startswith("Tnp_"):
                    continue
                if mobtype == "island" and not INTEGRASE_PATTERN.search(mob.mid_id):
                    continue
                if end["L"] < mob.mid < end["R"]:
                    found[mob.mid_id] = {"dna": dna, "L": mob.L, "R": mob.R}
            if end.get("compos") == "simple":
                break
        return found

    # ------------------------------------------------------------------
    def _annotate(
        self, crossover: int, ends: list[dict], ints: dict
    ) -> tuple[list[dict], str, str, int]:
        """Name the island by the genes at its ends, and orient it.

        An island is reported in the orientation of the gene its left end
        overlaps (or, failing that, of its nearest flanking gene), so that the
        same element in two genomes gets the same context string.
        """
        flanks: list[dict] = []
        olaps: list[dict] = []
        for j in (0, 1):
            flank, olap = self._gene_edge(
                ends[j]["dna"], ends[j]["OL"], ends[j]["OR"], ends[j]["dir"], ints
            )
            flanks.append(flank)
            olaps.append(olap)
        olaps[1]["dir"] *= -1
        flanks[1]["dir"] *= -1
        ends[1]["dir"] *= -1

        olaps_sorted = sorted(olaps, key=lambda o: (o["rank"], str(o["name"])))
        name = olaps_sorted[0]["name"]
        flip = 0
        if name:
            if olaps_sorted[0]["dir"] < 0:
                flip += 1
        else:
            pref = min(
                (0, 1), key=lambda i: (flanks[i]["rank"], str(flanks[i]["name"]))
            )
            if flanks[pref]["dir"] < 1:
                flip += 1

        if flip:
            ends = list(reversed(ends))
            for end in ends:
                end["dir"] *= -1
                end["seq"] = revcomp(end["seq"])
            flanks = list(reversed(flanks))
            for flank in flanks:
                flank["dir"] *= -1

        name = str(name).replace("|", "") if name else ""
        for flank in flanks:
            flank["name"] = str(flank["name"] or "").replace("|", "")
            flank["arrow"] = ">" if flank["dir"] > 0 else ("<" if flank["dir"] < 0 else 0)
        if not name:
            name = f"{flanks[0]['name']}|{flanks[1]['name']}"
        flanksum = (
            f"{flanks[0]['name']}{flanks[0]['arrow']}"
            f"{flanks[1]['arrow']}{flanks[1]['name']}"
        )
        return ends, flanksum, name, flip

    def _gene_edge(
        self, dna: str, L: int, R: int, direction: int, ints: dict
    ) -> tuple[dict, dict]:
        genes = self.genes.get(dna, [])
        highest = -1
        left_idx = right_idx = -1
        overlaps: list[dict] = []
        for i, gene in enumerate(genes):
            if gene.questionable:
                continue
            if gene.annot and gene.annot in ints:
                continue
            if gene.R < L and gene.R > highest:
                highest, left_idx = gene.R, i
            if not (gene.L >= R or gene.R <= L):
                overlaps.append(self._gene_name(dna, direction, i))
            if gene.L > R:
                right_idx = i
                break
        chosen = left_idx if direction == 1 else right_idx
        if not overlaps:
            overlaps.append(self._gene_name(dna, direction, -1))
        pick = sorted(overlaps, key=lambda o: (o["rank"], str(o["name"])))[0]
        return self._gene_name(dna, direction, chosen), pick

    def _gene_name(self, dna: str, direction: int, index: int) -> dict:
        if index is None or index < 0:
            return {"name": 0, "dir": 0, "rank": GENE_TYPE_RANK["empty"]}
        gene = self.genes[dna][index]
        if gene.orient == "-":
            direction *= -1
        info = gene.info
        name = ""
        kind = "unknown"
        match = re.search(r"annot=([^;]+)", info)
        if match:
            name, kind = re.sub(r"\.[0-9]+$", "", match.group(1)), "annot"
        elif re.search(r"product=tRNA.*-(.+)\(...\)", info):
            aa = re.search(r"product=tRNA.*-(.+)\(...\)", info).group(1)
            name, kind = ONE_LETTER.get(aa, "?"), "tRNA"
        elif "product=tmRNA;" in info:
            name, kind = "Z", "tRNA"
        elif re.search(r"gene=([^;]+)", info):
            name = re.sub(r"_\d+$", "", re.search(r"gene=([^;]+)", info).group(1))
            kind = "gene"
        elif re.search(r"pfam1=([^;]+)", info):
            name, kind = re.search(r"pfam1=([^;]+)", info).group(1), "pfam"
        elif re.search(r"product=([^;]+)", info):
            name, kind = re.search(r"product=([^;]+)", info).group(1), "product"
        elif re.search(r"rpt_family=([^;]+)", info):
            name, kind = re.search(r"rpt_family=([^;]+)", info).group(1), "rpt"
        else:
            name, kind = "unknown", "unknown"
        if name == "hypothetical protein":
            name, kind = "HYP", "HYP"
        name = re.sub(r"\s+", "_", str(name))
        name = re.sub(r"[^a-zA-Z0-9_\-.()]", "", name)
        return {"name": name, "dir": direction, "rank": GENE_TYPE_RANK[kind]}

    # ------------------------------------------------------------------
    # Scoring
    # ------------------------------------------------------------------

    def scores(self, ints: dict, coord: str, length: int) -> tuple[float, ...]:
        coords: list[dict] = []
        match = re.match(r"([^/]+)/(\d+)-(\d+)", coord)
        if match is None:
            raise ValueError(f"cannot parse island coordinate {coord!r}")
        s, e = int(match.group(2)), int(match.group(3))
        first = {"dna": match.group(1), "S": s, "E": e, "Ecorr": e, "dir": 1}
        if s == e:
            first["dir"] = -1 if s > 1 else 1
        else:
            first["dir"] = 1 if e > s else -1
        other_len = abs(e - s) + 1
        coords.append(first)
        rest = coord[match.end():]
        match2 = re.match(r"\+([^/]+)/(\d+)-(\d+)", rest)
        if match2:
            s2, e2 = int(match2.group(2)), int(match2.group(3))
            second = {"dna": match2.group(1), "E": s2, "S": e2, "Ecorr": s2, "dir": 1}
            if s2 != e2:
                first["dir"] = 1 if e2 > s2 else -1
            second["Ecorr"] -= second["dir"] * other_len
            first["Ecorr"] += first["dir"] * abs(e2 - s2) + 1
            coords.append(second)
        for entry in coords:
            entry["L"], entry["R"] = sorted((entry["S"], entry["E"]))

        delta_int = self._delta_int(ints, coords)
        hypoth, foreign, housekeep = self._foreign(ints, coords)
        delta_gc, dinuc = self._bias(coords)
        overall = math.exp(
            -35.2
            + 6.4 * _log10(length)
            + 1.2 * _log10(delta_int)
            + 0.006 * foreign
            + -0.39 * housekeep
            + -5.3 * hypoth
            + 7.0 * abs(delta_gc)
            + -25.7 * dinuc
        )
        return delta_int, foreign, housekeep, hypoth, delta_gc, dinuc, overall

    def _delta_int(self, ints: dict, coords: list[dict]) -> float:
        best = -1.0
        for entry in coords:
            L, R = sorted((entry["S"], entry["Ecorr"]))
            for value in ints.values():
                if value["dna"] != entry["dna"]:
                    continue
                best = min(best, value["L"] - L) if best != -1 else value["L"] - L
                best = min(best, R - value["R"])
        return max(1.0, best)

    def _foreign(self, ints: dict, coords: list[dict]) -> tuple[float, float, float]:
        cds = pfam = hypoth = 0
        foreign = housekeep = 0.0
        for entry in coords:
            L, R = sorted((entry["S"], entry["E"]))
            for gene in self.genes.get(entry["dna"], ()):
                if gene.type != "CDS":
                    continue
                if gene.gid not in ints:
                    if not (gene.L >= L and gene.R <= R):
                        if gene.L > R:
                            break
                        continue
                cds += 1
                if gene.pfam == "hypothetical":
                    hypoth += 1
                else:
                    pfam += 1
                    foreign += self.db.foreign_enrich.get(gene.pfam, 0.0)
                    housekeep += self.db.housekeep_enrich.get(gene.pfam, 0.0)
        baseline = self.stats["all"]
        return (
            (hypoth / cds if cds else 0.0) - baseline.hypoth,
            (foreign / pfam if pfam else 0.0) - baseline.foreign,
            (housekeep / pfam if pfam else 0.0) - baseline.housekeep,
        )

    def _bias(self, coords: list[dict]) -> tuple[float, float]:
        seq = ""
        for entry in coords:
            seq += self.store.fetch(entry["dna"], entry["L"], entry["R"])
        if not seq:
            return 0.0, 0.0
        return composition_bias(seq, self.stats["all"].ra, circular=True)

    # ------------------------------------------------------------------
    # IS artefact screening
    # ------------------------------------------------------------------

    def _cross_reference_is(self, nonoverlap: Path) -> None:
        """Mark islands whose ends coincide with a TIGER-called IS element."""
        if not Path(nonoverlap).exists():
            return
        for line in Path(nonoverlap).read_text().splitlines():
            fields = line.split("\t")
            if len(fields) < 9:
                continue
            coord_m = re.search(r"coord=([^;]+)", fields[8])
            int_m = re.search(r";int=([^:;]+)", fields[8])
            if not coord_m or not int_m:
                continue
            coord, is_name = coord_m.group(1), int_m.group(1)
            ends = _parse_coord_ends(coord)
            self._apply_is(ends, is_name, fields[5])

    def _blast_isfinder(self) -> None:
        """Same screening against the bundled ISFinder nucleotide database."""
        is_db = self.db.is_blastdb
        if not Path(f"{is_db}.nin").exists() and not Path(f"{is_db}.nsq").exists():
            log.warning("ISFinder BLAST database missing at %s; skipping", is_db)
            return
        out = self.outdir / f"{self.prefix}.IS.blast"
        hits = external.blastn(
            db=is_db,
            query=self.genome_fasta,
            out=out,
            dust=None,
            outfmt=(
                "6 qseqid sseqid pident length mismatch gapopen qstart qend "
                "sstart send evalue bitscore qlen slen"
            ),
        )
        for hit in hits:
            if hit.sseqid in IS607_NAMES:
                continue
            for final in self.finals.values():
                self._apply_blast_is(final, hit)

    def _apply_is(self, ends: list[tuple[str, int, int]], is_name: str, score: str) -> None:
        for final in self.finals.values():
            for dna, L, R in ends:
                match = re.search(r"\(([^:]+):(\d+)-(\d+)\)", final.q1)
                if is_name in final.mobQ1 and match:
                    qdna, qL, qR = match.group(1), *sorted(
                        (int(match.group(2)), int(match.group(3)))
                    )
                    if dna == qdna and L - 20 < qL and R + 20 > qR:
                        final.IS += f"q1:{L}-{R}.score:{score}.name:{is_name},"
                match2 = re.search(r"\S+>([^:]+):(\d+)-(\d+)", final.q2)
                if is_name in final.mobQ2 and match2:
                    qdna, qL, qR = match2.group(1), *sorted(
                        (int(match2.group(2)), int(match2.group(3)))
                    )
                    if dna == qdna and L - 20 < qL and R + 20 > qR:
                        final.IS += f"q2:{L}-{R}.score:{score}.name:{is_name},"
                for end in final.ends:
                    if dna != end["dna"]:
                        continue
                    if L < end["L"] < R or L < end["R"] < R:
                        if is_name in final.ISoverlap:
                            final.transposon = is_name
                        final.ISoverlap += f"{dna}:{L}-{R}.score:{score}.name:{is_name},"
                    if abs(L - end["L"]) < 20 and abs(R - end["R"]) < 20:
                        final.ISidentical += (
                            f"{dna}:{L}-{R}.score:{score}.name:{is_name},"
                        )
                    if final.compose == "simple":
                        break

    def _apply_blast_is(self, final: Final, hit) -> None:
        match = re.search(r"\(([^:]+):(\d+)-(\d+)\)", final.q1)
        if match:
            qdna, qL, qR = match.group(1), *sorted(
                (int(match.group(2)), int(match.group(3)))
            )
            if qdna == hit.qseqid and hit.qstart - 20 < qL and hit.qend + 20 > qR:
                final.IS += f"q1:{hit.qstart}-{hit.qend}.score:{hit.bitscore:g}.name:{hit.sseqid},"
        match2 = re.search(r"\S+>([^:]+):(\d+)-(\d+)", final.q2)
        if match2:
            qdna, qL, qR = match2.group(1), *sorted(
                (int(match2.group(2)), int(match2.group(3)))
            )
            if qdna == hit.qseqid and hit.qstart - 20 < qL and hit.qend + 20 > qR:
                final.IS += f"q2:{hit.qstart}-{hit.qend}.score:{hit.bitscore:g}.name:{hit.sseqid},"
        for end in final.ends:
            if hit.qseqid != end["dna"] or hit.length <= 100:
                continue
            sstart, send = sorted((hit.sstart, hit.send))
            if (
                hit.qstart < end["L"] < hit.qend
                or hit.qstart < end["R"] < hit.qend
            ):
                if hit.sseqid in final.ISoverlap:
                    final.transposon = hit.sseqid
                    prev = re.search(r"score:(\d+)-(\d+)", final.ISoverlap)
                    if prev and not (
                        int(prev.group(1)) > send - 20
                        or sstart > int(prev.group(2)) - 20
                    ):
                        final.transposon += ".match"
                final.ISoverlap += (
                    f"{hit.qstart}-{hit.qend}.score:{sstart}-{send}.name:{hit.sseqid},"
                )
            if abs(hit.qstart - end["L"]) < 20 and abs(hit.qend - end["R"]) < 20:
                final.ISidentical += (
                    f"{hit.qstart}-{hit.qend}.score:{hit.bitscore:g}.name:{hit.sseqid},"
                )
            if final.compose == "simple":
                break

    # ------------------------------------------------------------------
    def write_gff(self, mobtype: str) -> Path:
        out = self.outdir / f"{self.prefix}.{mobtype}.gff"
        rejects = self.outdir / f"{self.prefix}.{mobtype}.rejects.gff"
        wanted = "IS" if mobtype == "ISartifact" else mobtype
        accepted: list[str] = []
        refused: list[str] = []
        for final in sorted(
            self.finals.values(), key=lambda f: (f.dna, f.L, f.R)
        ):
            if final.type != wanted:
                continue
            mean, sd = _mean_sd(final.bitlist)
            d_int, forn, hskp, hypoth, d_gc, dinuc, overall = self.scores(
                final.ints, final.coord, final.length
            )
            brief = f"{round(final.length / 1000)}.{final.context}"
            brief = re.sub(r"\|.{2,3}\|", "|", brief)
            final.brief = brief
            attrs = {
                "brief": brief,
                "coord": final.coord,
                "compose": final.compose,
                "len": final.length,
                "context": final.context,
                "flanks": final.flanks,
                "flip": final.flip,
                "bitsum": _num(final.bitsum),
                "gnm": final.genome,
                "crossover": final.crossover,
                "int": final.integrase,
                "mid": final.mid,
                "side": final.side,
                "OL": final.OL,
                "OR": final.OR,
                "OU": final.OU,
                "mobQ1": final.mobQ1,
                "mobQ2": final.mobQ2,
                "IS": final.IS,
                "ISoverlap": final.ISoverlap,
                "transposon": final.transposon,
                "ISidentical": final.ISidentical,
                "q1": final.q1,
                "q2": final.q2,
                "q1identity": final.q1identity,
                "q2identity": final.q2identity,
                "isleLseq": final.isleLseq,
                "unintSeq": final.unintSeq,
                "isleRseq": final.isleRseq,
            }
            body = "".join(f"{k}={v};" for k, v in attrs.items())
            body += (
                f"mean={_num(mean)};SD={_num(sd)};deltaint={_num(d_int)};"
                f"foreign={_num(forn)};housekeep={_num(hskp)};hypoth={_num(hypoth)};"
                f"delta_GC={_num(d_gc)};dinuc={_num(dinuc)};FPscore={_num(overall)};"
                f"project={self.prefix};{self.taxonomy}"
                f"replicon={self.stats[final.dna].replicon};qlen={self.qlen_island};"
                f"refannot=;ints={','.join(final.ints)}"
            )
            line = (
                "\t".join(
                    (
                        final.dna,
                        "TIGER",
                        final.type,
                        str(final.L),
                        str(final.R),
                        str(final.count),
                        final.orient,
                        ".",
                        "",
                    )
                )
                + body
            )
            if re.search(r".+name:IS", final.ISidentical):
                refused.append(line + ";reject=identical;")
            elif final.IS:
                refused.append(line + ";reject=IS;")
            elif final.crossover > MAX_CROSSOVER:
                refused.append(line + ";reject=crossover;")
            elif "match" in final.transposon:
                refused.append(line + ";reject=transposon;")
            else:
                accepted.append(line + ";reject=;")
        out.write_text("".join(l + "\n" for l in accepted))
        rejects.write_text("".join(l + "\n" for l in refused))
        log.info("%d %s calls written to %s", len(accepted), mobtype, out)
        return out


def _parse_coord_ends(coord: str) -> list[tuple[str, int, int]]:
    ends: list[tuple[str, int, int]] = []
    match = re.match(r"^([^/]+)/(\d+)-(\d+)", coord)
    if match:
        lo, hi = sorted((int(match.group(2)), int(match.group(3))))
        ends.append((match.group(1), lo, hi))
    match2 = re.search(r"\+([^/]+)/(\d+)-(\d+)", coord)
    if match2:
        lo, hi = sorted((int(match2.group(2)), int(match2.group(3))))
        ends.append((match2.group(1), lo, hi))
    return ends


def _mean_sd(values: list[float]) -> tuple[float, float]:
    if not values:
        return 0.0, 0.0
    mean = sum(values) / len(values)
    variance = sum((mean - v) ** 2 for v in values) / len(values)
    return mean, variance ** 0.5


def _log10(value: float) -> float:
    return math.log10(value) if value > 0 else 0.0


def _num(value) -> str:
    if isinstance(value, int):
        return str(value)
    if float(value) == int(value):
        return str(int(value))
    return repr(float(value))
