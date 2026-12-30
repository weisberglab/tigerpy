"""BLAST-based tmRNA search — port of ``bin/rfind.pl``.

Blasts the genome against a curated tmRNA sequence set, masks each accepted
hit, and repeats up to ten times so that tandem or degenerate copies are not
hidden by a single best hit.  Each region is then reported with its flanks and
with the tag-peptide reading frame translated.
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass, field
from pathlib import Path

from . import external
from .seqio import revcomp
from .tmrna import GENETIC_CODE, translate

log = logging.getLogger(__name__)

MAX_ROUNDS = 10
MAX_REGIONS = 10
FLANK = 250

# rfind.pl translates with stops as '*', unlike tmrna.pl which uses 'Z'.
_RFIND_CODE = dict(GENETIC_CODE)
for _stop in ("TAA", "TAG", "TGA"):
    _RFIND_CODE[_stop] = "*"


@dataclass
class ModelMeta:
    """A reference tmRNA with the sub-feature coordinates encoded by its case.

    ``db/tmrna/tmrna.fa`` marks the tag-peptide ORF, the intervening sequence
    of permuted tmRNAs, and the intron of intron-bearing ones by lower-casing
    them.  The header carries ``key=value;`` metadata including ``form=``.
    """

    mid: str
    attrs: dict[str, str] = field(default_factory=dict)
    seq: str = ""
    length: int = 0
    tagL: int | None = None
    tagR: int | None = None
    ivsL: int | None = None
    ivsR: int | None = None
    intL: int | None = None
    intR: int | None = None

    @property
    def form(self) -> str:
        return self.attrs.get("form", "")


_HEADER_ATTR = re.compile(r"\s*([^=\s]+)=([^;]*);")


def load_models(path: Path) -> dict[str, ModelMeta]:
    """Parse ``tmrna.fa`` into per-model metadata."""
    models: dict[str, ModelMeta] = {}
    current: ModelMeta | None = None
    for raw in Path(path).read_text().splitlines():
        line = raw.rstrip("\n")
        if line.startswith(">"):
            rest = line[1:]
            mid = rest.split()[0] if rest.split() else ""
            attrs = {m.group(1): m.group(2) for m in _HEADER_ATTR.finditer(rest[len(mid):])}
            current = ModelMeta(mid=mid, attrs=attrs)
            models[mid] = current
            continue
        if current is None or not line:
            continue
        current.seq = line
        current.length = len(line)
        _locate_features(current)
    return models


def _locate_features(model: ModelMeta) -> None:
    """Record the 0-based spans of the lower-cased sub-features."""
    seq, form, tag = model.seq, model.form, model.attrs.get("tag", "")
    if form == "std" and not re.search(r"[a-z]", tag):
        match = re.match(r"^[A-Z]+([a-z]+)[A-Z]+[a-z]{3}$", seq)
        if match:
            model.tagL, model.tagR = match.start(1), match.end(1)
    elif form == "prm":
        if re.search(r"[a-z]", tag):
            match = re.match(r"^[A-Z]+([a-z]+)[A-Z]+$", seq)
            if match:
                model.ivsL, model.ivsR = match.start(1), match.end(1)
        else:
            match = re.match(r"^[A-Z]+([a-z]+)[A-Z]+([a-z]+)[A-Z]+$", seq)
            if match:
                model.ivsL, model.ivsR = match.start(1), match.end(1)
                model.tagL, model.tagR = match.start(2), match.end(2)
    elif form == "int":
        match = re.match(r"^[A-Z]+([a-z]+)[A-Z]+([a-z]+)[A-Z]+[a-z]{3}$", seq)
        if match:
            model.tagL, model.tagR = match.start(1), match.end(1)
            model.intL, model.intR = match.start(2), match.end(2)


@dataclass
class Region:
    dna: str
    L: int
    R: int
    mL: int
    mR: int
    orient: str
    model: str
    score: float
    hitsum: str


def _merge_bed(rows: list[tuple[str, int, int, str, str, str]]) -> list[list[str]]:
    """Strand-aware interval merge, collapsing the name column.

    Equivalent to ``bedtools merge -s -c 4,6 -o collapse``; done in memory so
    the pipeline does not need bedtools for this step.
    """
    merged: list[list] = []
    for chrom, start, end, name, _blank, strand in sorted(
        rows, key=lambda r: (r[0], r[5], r[1], r[2])
    ):
        if (
            merged
            and merged[-1][0] == chrom
            and merged[-1][3] == strand
            and start <= merged[-1][2]
        ):
            merged[-1][2] = max(merged[-1][2], end)
            merged[-1][4].append(name)
        else:
            merged.append([chrom, start, end, strand, [name]])
    return [
        [m[0], str(m[1]), str(m[2]), ",".join(m[4]), m[3]] for m in merged
    ]


def search(
    fasta: Path,
    outdir: Path,
    db_root: Path,
    *,
    db: str = "tmrna",
    force: bool = False,
) -> Path:
    """Run the iterative blast search and write ``rfind.gff``."""
    from .seqio import read_fasta

    outdir = Path(outdir)
    (outdir / "rfind").mkdir(parents=True, exist_ok=True)
    dbfiles = Path(db_root) / db / db
    if not Path(f"{dbfiles}.nin").exists():
        raise FileNotFoundError(
            f"no BLAST nucleotide database for {db} at {dbfiles}.nin"
        )
    models = load_models(Path(f"{dbfiles}.fa"))

    inseqs = {k: v.upper() for k, v in read_fasta(fasta).items()}
    insizes = {k: len(v) for k, v in inseqs.items()}

    regions: list[Region] = []
    seen: set[str] = set()

    for rnd in range(1, MAX_ROUNDS + 1):
        query = "".join(f">{k}\n{v}\n" for k, v in inseqs.items())
        if not query:
            break
        hits = external.blastn(
            db=dbfiles,
            query_text=query,
            dust="no",
            extra_args=["-soft_masking", "false", "-lcase_masking"],
        )
        log.debug("%d hits in rfind round %d", len(hits), rnd)
        if not hits:
            break

        beds: list[tuple[str, int, int, str, str, str]] = []
        for hit in hits:
            sstart, send, orient = hit.sstart, hit.send, "+"
            if sstart > send:
                sstart, send, orient = send, sstart, "-"
            qstart = hit.qstart - 1
            sstart -= 1
            model = models.get(hit.sseqid)
            if model is None or not model.length:
                log.warning("no model length for %s", hit.sseqid)
                continue
            score = f"{hit.pident * (send - sstart) / model.length:.2f}"
            pident_text = hit.fields[2] if hit.fields else f"{hit.pident:g}"
            name = ":".join(
                (
                    hit.sseqid,
                    str(qstart),
                    str(hit.qend),
                    str(sstart),
                    str(send),
                    pident_text,
                    f"{hit.bitscore:g}",
                    score,
                    str(model.length),
                    model.form,
                )
            )
            beds.append((hit.qseqid, qstart, hit.qend, name, "", orient))
        if not beds:
            break

        new_count = 0
        for chrom, start, end, names, strand in _merge_bed(beds):
            parts = [p.split(":") for p in names.split(",")]
            model_name = None
            # An intron-bearing tmRNA can score lower against its own model
            # than against the standard one; prefer it when it is near-full.
            for hit in sorted(parts, key=lambda h: -float(h[6])):
                if hit[9] == "int" and float(hit[4]) > 0.9 * float(hit[8]):
                    model_name = hit[0]
                    break
            model_parts: list[list] = []
            score = 0.0
            for hit in sorted(parts, key=lambda h: (-float(h[6]), -float(h[7]))):
                if model_name is None:
                    model_name = hit[0]
                if hit[0] != model_name:
                    continue
                mL, mR = int(hit[3]), int(hit[4])
                for prev in model_parts:
                    if mL < prev[0]:
                        mR = min(mR, prev[0]) if mR > prev[0] else mR
                    elif mR > prev[1]:
                        mL = max(mL, prev[1]) if mL < prev[1] else mL
                    else:
                        mR = 0
                if not mR:
                    continue
                model_parts.append([mL, mR, int(hit[1]), int(hit[2]), hit[5], hit[6]])
                score += (mR - mL) * float(hit[5])
            if not model_parts:
                continue
            meta = models.get(model_name)
            if meta is None or not meta.length:
                continue
            score = round(score / meta.length, 2)
            gL = min(p[2] for p in model_parts)
            gR = max(p[3] for p in model_parts)
            mL = min(p[0] for p in model_parts)
            mR = max(p[1] for p in model_parts)
            hitsum = ",".join(f"{p[0]}-{p[1]}:{p[4]}:{p[5]}" for p in model_parts)
            key = f"{chrom}.{gL}.{gR}"
            if key not in seen:
                regions.append(
                    Region(chrom, gL, gR, mL, mR, strand[0], model_name, score, hitsum)
                )
                seen.add(key)
            new_count += 1
            # Mask the accepted hit so the next round can find weaker copies.
            seq = inseqs[chrom]
            length = gR - gL
            inseqs[chrom] = seq[:gL] + seq[gL : gL + length].lower() + seq[gL + length :]

        log.debug("%d new regions after rfind round %d", new_count, rnd)
        if len(regions) >= MAX_REGIONS:
            regions.sort(key=lambda r: -r.score)
            del regions[MAX_REGIONS:]
            break
        if not new_count:
            break

    regions.sort(key=lambda r: (r.dna, r.L))
    gff = outdir / "rfind.gff"
    _write(gff, regions, models, inseqs, insizes)
    return gff


def _write(
    path: Path,
    regions: list[Region],
    models: dict[str, ModelMeta],
    inseqs: dict[str, str],
    insizes: dict[str, int],
) -> None:
    serial = 0
    with open(path, "w") as handle:
        for region in regions:
            meta = models.get(region.model)
            if meta is None:
                continue
            # Skip hits that fall entirely inside a model's intervening
            # sequence (repeated extragenic palindromes and the like).
            if (
                meta.ivsL is not None
                and region.mL >= meta.ivsL - 5
                and region.mR <= (meta.ivsR or 0) + 5
            ):
                continue
            seq_all = inseqs[region.dna]
            core = seq_all[region.L : region.R].upper()
            posC = region.L - region.mL
            lenC = region.R + meta.length - region.mR - region.L + region.mL
            if region.orient == "-":
                posC = region.L - meta.length + region.mR
            over_l = over_r = 0
            left = right = ""
            posL, lenL = posC - FLANK, FLANK
            if posC < 0:
                over_l = -posC
                lenC += posC
                posC = 0
            else:
                if posL < 0:
                    lenL += posL
                    posL = 0
                left = seq_all[posL : posL + lenL].lower()
            posR, lenR = posC + lenC, FLANK
            if posC + lenC > insizes[region.dna]:
                over_r = posC + lenC - insizes[region.dna]
                lenC -= over_r
            else:
                if posR + lenR > insizes[region.dna]:
                    lenR -= posR + lenR - insizes[region.dna]
                right = seq_all[posR : posR + lenR].lower()
            seq = seq_all[posC : posC + lenC].upper()
            trunc_up, trunc_dn = over_l, over_r
            if region.orient == "-":
                left, seq, right, core = (
                    revcomp(left),
                    revcomp(seq),
                    revcomp(right),
                    revcomp(core),
                )
                left, right = right, left
                trunc_up, trunc_dn = over_r, over_l

            tag = ""
            if (
                meta.tagR is not None
                and meta.tagR <= region.mR + 3
                and (meta.tagL or 0) >= region.mL
            ):
                start = (meta.tagL or 0) - trunc_up
                length = meta.tagR - (meta.tagL or 0) + 3
                if len(seq) >= start + length and start >= 0:
                    tag = translate(seq[start : start + length], _RFIND_CODE)

            serial += 1
            attrs = [
                f"ID=rfind.{serial};",
                f"model={region.model};modelL={region.mL};modelR={region.mR};",
                f"modelLen={meta.length};gnmTruncUp={trunc_up};gnmTruncDn={trunc_dn};",
                f"hitsum={region.hitsum};tag={tag};",
            ]
            for name in ("tag", "ivs", "int"):
                right_pos = getattr(meta, f"{name}R")
                if not right_pos:
                    continue
                left_pos = getattr(meta, f"{name}L") - trunc_up
                right_pos = right_pos - trunc_up
                if left_pos < 0 or right_pos > len(seq):
                    continue
                attrs.append(f"{name}L={left_pos};{name}R={right_pos};")
                seq = (
                    seq[:left_pos]
                    + seq[left_pos:right_pos].lower()
                    + seq[right_pos:]
                )
            match = re.search(re.escape(core), seq, re.IGNORECASE)
            if match:
                seq = (
                    seq[: match.start()]
                    + ","
                    + seq[match.start() : match.end()]
                    + ","
                    + seq[match.end() :]
                )
            for name in ("cca", "form"):
                attrs.append(f"{name}={meta.attrs.get(name, '')};")
            attrs.append(f"seq={left},{seq},{right};")
            handle.write(
                "\t".join(
                    (
                        region.dna,
                        "rfind",
                        "tmRNA",
                        str(region.L + 1),
                        str(region.R),
                        f"{region.score:.2f}",
                        region.orient,
                        ".",
                        "".join(attrs),
                    )
                )
                + "\n"
            )
