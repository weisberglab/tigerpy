"""The final BEAV table, ``<prefix>_TIGER2_final.table.out``.

In nf-core-beav this table is produced by a ~60-line bash loop at the end of
the TIGER module (the same loop as ``scripts/run_TIGER2.sh`` in the original
BEAV), which walks ``resolve3.gff`` and, per island, shells out to ``grep``,
``sed``, ``cut`` and ``bedtools intersect``.  This module does the same work
in process.

The output format is reproduced exactly, including the run-of-spaces column
separator the bash ``echo`` emits -- BEAV's next step collapses whitespace
with ``sed 's/\\s\\+/\\t/g'``, so the spacing is harmless, but keeping it
means the file is byte-comparable with the current pipeline's.  Pass
``tabs=True`` for a properly tab-separated file.

One quirk is preserved on purpose: the bash feeds 1-based GFF coordinates to
``bedtools intersect`` as if they were BED, so an integrase interval is
effectively shifted one base left when it is matched against the annotation.
``_locus_tags_for`` reproduces that, because changing it would silently
change which locus tags are reported.
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass
from pathlib import Path

log = logging.getLogger(__name__)

AA_TABLE = {
    "C": "Cys", "D": "Asp", "S": "Ser", "Q": "Gln", "K": "Lys", "I": "Ile",
    "P": "Pro", "T": "Thr", "F": "Phe", "N": "Asn", "G": "Gly", "H": "His",
    "L": "Leu", "R": "Arg", "W": "Trp", "A": "Ala", "V": "Val", "E": "Glu",
    "Y": "Tyr", "M": "Met",
}

#: ``echo -e "$replicon      $startpos       $endpos $MGEtype;..."``
SEP1 = " " * 6
SEP2 = " " * 7
SEP3 = " "

#: ``bedtools intersect -f 0.90``
MIN_FRACTION = 0.90

WITH_ATT = ("TIGER", "Islander,TIGER")


@dataclass
class AnnotFeature:
    dna: str
    left: int
    right: int
    locus_tag: str


def load_annotation(path: Path | str) -> dict[str, list[AnnotFeature]]:
    """Read the CDS features the bash loop keeps in ``<prefix>.nofasta.gff3``.

    The awk filter is: stop at ``##FASTA``, drop ``region`` lines and
    ``remark`` lines, keep anything mentioning CDS, and strip the ``<``/``>``
    partial-feature markers from the coordinate columns.
    """
    out: dict[str, list[AnnotFeature]] = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith("##FASTA"):
            break
        if line.startswith("#") or not line.strip():
            continue
        if re.search(r"region\t[0-9]", line):
            continue
        if "CDS" not in line or "remark" in line:
            continue
        f = line.split("\t")
        if len(f) < 9:
            continue
        try:
            left = int(f[3].strip("<>"))
            right = int(f[4].strip("<>"))
        except ValueError:
            continue
        m = re.search(r"locus_tag=([^;]*)", f[8])
        # the sed is greedy, so the LAST locus_tag on the line wins
        tag = ""
        if m:
            tag = f[8].rsplit("locus_tag=", 1)[1].split(";")[0]
        out.setdefault(f[0], []).append(
            AnnotFeature(dna=f[0], left=left, right=right, locus_tag=tag))
    for lst in out.values():
        lst.sort(key=lambda a: (a.left, a.right))
    return out


def _attr(field9: str, key: str) -> str:
    """Value of ``key=`` in an attribute column, the way the bash seds read it.

    ``sed 's/^.*KEY=//g;s/;.*//g'`` is greedy on the left, so the *last*
    occurrence of the key wins.
    """
    if f"{key}=" not in field9:
        return ""
    return field9.rsplit(f"{key}=", 1)[1].split(";")[0]


def _lowercase_only(text: str) -> str:
    """``sed 's/[A-Z]//g'``: the crossover is the lower-case part of the flank."""
    return re.sub(r"[A-Z]", "", text)


def _tandem(value: str) -> str:
    """``1,1`` becomes ``no``; anything else becomes ``count=N,pos=M``."""
    out = value.replace("1,1", "no")
    out = re.sub(r"([0-9]),", r"count=\1,", out)
    out = out.replace(",", ",pos=")
    return out


def _locus_tags_for(dna: str, start: int, end: int,
                    annot: dict[str, list[AnnotFeature]]) -> str:
    """``bedtools intersect -wb -f 0.90`` of one integrase against the CDS set.

    The query interval arrives as 1-based GFF coordinates but is handed to
    bedtools on stdin, where it is read as BED, so its start is one base to
    the left of where the caller meant it.  That is reproduced here.
    """
    if start > end:
        start, end = end, start
    a_start = start          # BED start, 0-based half-open
    a_end = end
    span = a_end - a_start
    if span <= 0:
        return ""
    tags: list[str] = []
    for feat in annot.get(dna, []):
        b_start = feat.left - 1   # GFF is 1-based, bedtools converts
        b_end = feat.right
        overlap = min(a_end, b_end) - max(a_start, b_start)
        if overlap <= 0:
            continue
        if overlap / span < MIN_FRACTION:
            continue
        tags.append(feat.locus_tag)
    return ",".join(tags)


def _integrase_loci(dna: str, ints: str,
                    annot: dict[str, list[AnnotFeature]]) -> str:
    """Resolve every integrase in ``ints=`` to its locus tags, ordered by start."""
    items = []
    for raw in ints.split(","):
        raw = raw.strip()
        if not raw:
            continue
        name = raw.split(".")[0]
        coords = raw.rsplit(":", 1)[-1] if ":" in raw else ""
        m = re.match(r"(\d+)-(\d+)$", coords)
        if not m:
            items.append((0.0, name, ""))
            continue
        start, end = int(m.group(1)), int(m.group(2))
        items.append((float(start), name, _locus_tags_for(dna, start, end, annot)))
    # `sort -k2,2g -t :` orders by the number after the colon
    items.sort(key=lambda t: t[0])
    return ",".join(f"{name}:{tags}" for _, name, tags in items)


def _mge_type(prefix_fields: list[str], isles_final: list[str]) -> str:
    """``type=`` from ``islesFinal.gff``, with the trailing variant digit dropped."""
    needle = "\t".join(prefix_fields[:5])
    for line in isles_final:
        if needle not in line:
            continue
        f = line.split("\t")
        if len(f) < 9:
            continue
        value = _attr(f[8], ";type")
        value = re.sub(r"[0-9]+$", "", value)
        return "IME" if value == "other" else value
    return ""


def _phage_loci(workdir: Path, tiger_id: str) -> str:
    path = workdir / "Isles" / tiger_id / "phage.txt"
    if not path.exists():
        return ""
    parts: list[str] = []
    for line in path.read_text().splitlines():
        if line.startswith("#nick"):
            continue
        parts.extend(line.split("\t")[4:])
    joined = ",".join(parts)
    return joined.strip(",")


def write_table(
    workdir: Path | str,
    annotation_gff: Path | str,
    out_path: Path | str,
    resolve_gff: Path | str | None = None,
    isles_final: Path | str | None = None,
    tabs: bool = False,
) -> Path:
    """Write ``<prefix>_TIGER2_final.table.out`` for one genome."""
    workdir = Path(workdir)
    resolve_gff = Path(resolve_gff) if resolve_gff else workdir / "resolve3.gff"
    isles_path = Path(isles_final) if isles_final else workdir / "islesFinal.gff"
    out_path = Path(out_path)

    annot = load_annotation(annotation_gff)
    isles_lines = isles_path.read_text().splitlines() if isles_path.exists() else []
    sep1, sep2, sep3 = ("\t", "\t", "\t") if tabs else (SEP1, SEP2, SEP3)

    rows: list[str] = []
    for line in resolve_gff.read_text().splitlines():
        if not line.strip():
            continue
        f = line.split("\t")
        if len(f) < 9:
            continue
        replicon, island_type, startpos, endpos = f[0], f[1], f[3], f[4]
        attrs = f[8]
        tiger_id = _attr(attrs, "ID")

        target = attrs.rsplit("target=", 1)[-1].split(";coord=")[0] \
            if "target=" in attrs else ""
        if len(target) == 1:
            target = f"tRNA_{AA_TABLE.get(target, '')}"

        ice_length = _attr(attrs, ";len") or _attr(attrs, "len")
        tandem = _tandem(_attr(attrs, ";tandem") or _attr(attrs, "tandem"))
        mge_type = _mge_type(f, isles_lines)
        phage = ""
        if "Phage" in mge_type:
            phage = f"phage_loci={_phage_loci(workdir, tiger_id)};"
        loci = _integrase_loci(replicon, _attr(attrs, ";ints"), annot)

        body = f"{mge_type};target={target};"
        if island_type in WITH_ATT:
            body += (f"attL={_lowercase_only(_attr(attrs, 'isleLseq'))};"
                     f"attR={_lowercase_only(_attr(attrs, 'isleRseq'))};"
                     f"attB={_lowercase_only(_attr(attrs, 'unintSeq'))};")
        body += (f"length={ice_length};integrase={loci};tandem={tandem};"
                 f"{phage}pred_model={island_type}")
        rows.append(f"{replicon}{sep1}{startpos}{sep2}{endpos}{sep3}{body}")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("".join(r + "\n" for r in rows))
    log.info("wrote %d island rows to %s", len(rows), out_path)
    return out_path
