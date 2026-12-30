"""Combine the RNA searches into ttm.gff / ttm.fa — port of ``bin/tfind.pl``.

Takes the four independent RNA predictions (tRNAscan-SE tRNAs, ARAGORN tmRNAs,
Rfam covariance-model tmRNAs, BLAST-based tmRNAs) plus the group I intron
calls, resolves the conflicts between them, and writes the single annotated RNA
set that ``island_finder.pl`` searches for island ends.
"""

from __future__ import annotations

import logging
import re
from pathlib import Path

from . import intervals
from .seqio import Feature, read_fasta, read_gff, revcomp

log = logging.getLogger(__name__)

# tfind.pl maps the GFF source column onto a support-attribute name.
SUPPORT_TYPE = {"cmscan": "rfam", "aragorn": "aragorn"}

# Below this tRNAscan-SE score, a tRNA overlapping a confident tmRNA is
# treated as a mis-call of that tmRNA.
TRNA_VS_TMRNA_SCORE = 55.0

# Below this, a tRNA is flagged questionable rather than rejected.
LOW_COVE_SCORE = 50.0


def _score(feature: Feature) -> float:
    try:
        return float(feature.score)
    except (TypeError, ValueError):
        return 0.0


def _read(path: Path) -> list[Feature]:
    path = Path(path)
    return read_gff(path) if path.exists() else []


def _key(feature: Feature) -> tuple[str, int, int]:
    return (feature.seqid, feature.start, -feature.end)


def combine(
    outdir: Path,
    genome_fasta: Path,
    *,
    rfind_gff: Path | None = None,
    rfam_gff: Path | None = None,
    tmrna_gff: Path | None = None,
    trna_gff: Path | None = None,
    introns_gff: Path | None = None,
) -> tuple[Path, Path]:
    """Write ``ttm.gff`` and ``ttm.fa``; returns their paths."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    anal = outdir / "anal"
    anal.mkdir(exist_ok=True)

    rfind = _read(rfind_gff or outdir / "rfind.gff")
    rfam = _read(rfam_gff or outdir / "rfam.gff")
    tmrna = _read(tmrna_gff or outdir / "tmrna.gff")
    trna = _read(trna_gff or outdir / "trna.gff")
    introns = _read(introns_gff or outdir / "introns.gff")

    seqs = read_fasta(genome_fasta)
    lengths = {k: len(v) for k, v in seqs.items()}

    # A tmRNA whose BLAST hit covers the whole model is taken as certain.
    tm_pure = [f for f in rfind if _score(f) == 100.0]

    support: dict[str, dict[str, object]] = {}
    struct: dict[str, str] = {}
    for a, b, _length in intervals.intersect(
        tm_pure,
        rfam + tmrna,
        chrom=lambda f: f.seqid,
        start=lambda f: f.start,
        end=lambda f: f.end,
        strand=lambda f: f.strand,
        same_strand=True,
        f=0.1,
        F=0.1,
        either=True,
    ):
        ident = f"{a.seqid}.{a.start}"
        entry = support.setdefault(ident, {})
        # Note: tfind.pl guarded this assignment with a key it never set, so
        # the last overlap always won. Kept, so results match.
        kind = SUPPORT_TYPE.get(b.source, b.source)
        # The recorded value is the supporting call's own score, not the
        # overlap length (tfind.pl read column 15 of the -wo output).
        entry[kind] = b.score
        if b.source == "cmscan" and "model" in b.attrs:
            entry["rfam_best"] = b.attrs["model"]
        if "struct" in b.attrs:
            struct[ident] = b.attrs["struct"]

    false_tm = {
        id(a)
        for a, _b, _n in intervals.intersect(
            trna,
            tm_pure,
            chrom=lambda f: f.seqid,
            start=lambda f: f.start,
            end=lambda f: f.end,
        )
        if _score(a) < TRNA_VS_TMRNA_SCORE
    }
    false_gpi = {
        id(a)
        for a, _b, _n in intervals.intersect(
            trna,
            introns,
            chrom=lambda f: f.seqid,
            start=lambda f: f.start,
            end=lambda f: f.end,
        )
    }
    remain = [f for f in trna if id(f) not in false_tm and id(f) not in false_gpi]

    # Two tRNA calls on the same strand overlapping by >=10% of either: the
    # lower-scoring one loses.
    self_overlap: set[int] = set()
    for a, b, _n in intervals.intersect(
        remain,
        remain,
        chrom=lambda f: f.seqid,
        start=lambda f: f.start,
        end=lambda f: f.end,
        strand=lambda f: f.strand,
        same_strand=True,
        f=0.1,
        F=0.1,
        either=True,
    ):
        if a is b or a.attrs == b.attrs:
            continue
        if _score(a) <= _score(b):
            self_overlap.add(id(a))

    kept = [f for f in remain if id(f) not in self_overlap]
    final = sorted(kept + tm_pure + introns, key=_key)

    gff_path = outdir / "ttm.gff"
    fa_path = outdir / "ttm.fa"
    with open(gff_path, "w") as gff, open(fa_path, "w") as fa:
        for feature in final:
            line, record_id, seq, cca, is_permuted = _transform(
                feature, seqs, lengths, support, struct
            )
            gff.write(line + "\n")
            payload = seq if is_permuted else seq + cca
            fa.write(f">{record_id}\n{payload}\n")

    _write_rejects(outdir, rfind, tmrna, rfam, tm_pure, trna, false_tm, false_gpi,
                   self_overlap, seqs, lengths)
    return gff_path, fa_path


def _shift(attrs: dict[str, str], keys, delta: int = 1) -> None:
    for key in keys:
        value = attrs.get(key)
        if value:
            try:
                attrs[key] = str(int(value) + delta)
            except ValueError:
                pass


def _transform(
    feature: Feature,
    seqs: dict[str, str],
    lengths: dict[str, int],
    support: dict[str, dict[str, object]],
    struct: dict[str, str],
) -> tuple[str, str, str, str, bool]:
    attrs = dict(feature.attrs)
    direction = -1 if feature.strand == "-" else 1
    start, end = feature.start, feature.end
    ends = (end, start) if feature.strand == "-" else (start, end)
    seq = attrs.get("seq", "")
    note = attrs.get("note", "")
    genome = seqs.get(feature.seqid, "")
    length = lengths.get(feature.seqid, 0)

    # tRNA-His carries an extra G at position -1 that is not part of the
    # tRNAscan-SE call but is part of the mature RNA, so the island end sits
    # one base further out.
    if attrs.get("aa") == "His" and not attrs.get("trunc_start"):
        minus_one = ends[0] - direction
        if 1 <= minus_one <= length:
            bases = [genome[minus_one - 1].upper(), genome[ends[1] - 1].upper()]
            if direction < 0:
                bases = [revcomp(b) for b in bases]
            if bases[0] == "G":
                if direction < 0:
                    end += 1
                else:
                    start -= 1
                _shift(
                    attrs,
                    ("a_site", "j_site", "disc_fill", "disc_end",
                     "gpi_L", "gpi_R", "ivs_L", "ivs_R"),
                )
                note = ",".join(x for x in (note, "G-1 included") if x)
                seq = "G" + seq
                structure = attrs.get("struct", "")
                if attrs.get("trunc_end") or bases[1] not in ("C", "T"):
                    attrs["struct"] = "." + structure
                elif structure:
                    attrs["struct"] = ">" + structure[:-1] + "<"
            else:
                note = ",".join(x for x in (note, "no G-1") if x)
    if note:
        note = note.strip(",")
    # Only write the note back when the input carried one: tfind.pl printed
    # attributes in input order and never introduced a new key here.
    if "note" in attrs:
        attrs["note"] = note

    product = "tmRNA"
    questionable = ""
    cca = attrs.get("cca", "")
    is_permuted = feature.type == "tmRNA" and attrs.get("form") == "prm"

    if is_permuted:
        ivs_l = attrs.get("ivsL") or attrs.get("ivs_L")
        if ivs_l:
            match = re.match(r"^[^,]*,[^,]*,.{%d}(...)" % int(ivs_l), seq)
            if match:
                cca = match.group(1)
    elif feature.type == "tmRNA":
        match = re.match(r"^([^,]*,[^,]*,[^,]*)([^,]{3}),", seq)
        if match:
            seq = match.group(1) + "," + seq[match.end() :]
            cca = match.group(2).lower()
        if direction == 1:
            end -= 3
        else:
            start += 3
    else:
        aa = attrs.get("aa", "")
        ac = attrs.get("ac", "")
        product = f"{feature.type}-{aa}({ac})"
        if _score(feature) < LOW_COVE_SCORE:
            questionable = "lowCoveScore"
        if note:
            questionable = note
        if aa == "Undet":
            questionable = "Undet"
        tail = ends[1]
        if direction < 0:
            tail -= 4
        elif tail + 3 > length:
            tail = -1
        if tail >= 0:
            cca = genome[tail : tail + 3].lower()
            if direction < 0:
                cca = revcomp(cca.upper()).lower()
        else:
            cca = ""

    attrs["seq"] = re.sub(r"^[^,]*,[^,]*,([^,]+),.*$", r"\1", seq)
    attrs["cca"] = cca
    attrs["product"] = product
    attrs["questionable"] = questionable

    pieces = [
        feature.seqid,
        feature.source,
        feature.type,
        str(start),
        str(end),
        feature.score,
        feature.strand,
        ".",
        "".join(f"{k}={v};" for k, v in attrs.items()),
    ]
    tail_attrs = ""
    if feature.type == "tmRNA":
        ivs_l = attrs.get("ivsL") or attrs.get("ivs_L")
        if ivs_l and is_permuted:
            j_site = int(ivs_l) - 8
        else:
            j_site = len(attrs["seq"]) - 8
        tail_attrs += f"j_site={j_site};"
        ident = f"{feature.seqid}.{feature.start}"
        if ident in struct:
            tail_attrs += f"struct={struct[ident]};"
        entry = support.get(ident, {})
        if "aragorn" in entry:
            tail_attrs += f"aragorn={entry['aragorn']};"
        if "rfam" in entry:
            tail_attrs += f"rfam={entry['rfam']};rfam_best={entry.get('rfam_best','')};"
    line = "\t".join(pieces) + tail_attrs
    return line, attrs.get("ID", ""), attrs["seq"], cca, is_permuted


def _write_rejects(
    outdir: Path,
    rfind,
    tmrna,
    rfam,
    tm_pure,
    trna,
    false_tm,
    false_gpi,
    self_overlap,
    seqs,
    lengths,
) -> None:
    """Write ``rejects.gff``: everything considered and discarded, with context."""
    pure_ids = {id(f) for f in tm_pure}
    discarded = intervals.subtract_overlapping(
        [f for f in rfind + tmrna + rfam if id(f) not in pure_ids],
        tm_pure,
        chrom=lambda f: f.seqid,
        start=lambda f: f.start,
        end=lambda f: f.end,
    )
    rows: list[tuple[Feature, str]] = [(f, "") for f in discarded]
    for feature in trna:
        if id(feature) in false_tm:
            rows.append((feature, "reject=tmrna;"))
        if id(feature) in false_gpi:
            rows.append((feature, "reject=gpi;"))
        if id(feature) in self_overlap:
            rows.append((feature, "reject=better trna;"))
    rows.sort(key=lambda r: _key(r[0]))

    with open(outdir / "rejects.gff", "w") as handle:
        for feature, suffix in rows:
            line = feature.to_line() + suffix
            if feature.source != "cmscan":
                handle.write(line + "\n")
                continue
            # For covariance-model calls, append 300 bp of flanking sequence
            # with the hit itself marked off by double commas.
            genome = seqs.get(feature.seqid, "")
            total = lengths.get(feature.seqid, 0)
            left, right = feature.start - 301, feature.end + 300
            trunc_l = trunc_r = 0
            if left < 0:
                trunc_l, left = -left, 0
            if right > total:
                trunc_r, right = right - total, total
            seq = genome[left:right].upper()
            cut_r = len(seq) - (300 - trunc_r)
            seq = seq[:cut_r] + ",," + seq[cut_r:]
            cut_l = 300 - trunc_l
            seq = seq[:cut_l] + ",," + seq[cut_l:]
            if feature.strand == "-":
                seq = revcomp(seq)
            handle.write(f"{line}seq={seq};\n")
