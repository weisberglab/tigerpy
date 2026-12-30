"""Port of TIGER 2.1's ``typing.pl`` (with ``ice.pl``, ``phage.pl``, ``gff2fa.pl``).

The typing stage decides what *kind* of element each island call is: an ICE,
a prophage, a filamentous phage, a hybrid, or none of those ("other", which
BEAV reports as an IME).  It writes ``islesFinal.gff`` plus, per island, an
``Isles/<id>/ICE.txt`` and ``Isles/<id>/phage.txt``.

The Perl does this by cutting each island out of the genome, running
``tater.pl`` on the fragment -- which runs **prokka** to call genes afresh --
and counting Pfam families in the result.  That re-annotation is the single
largest cost of the stage and the reason the pipeline needs prokka at all.

This port drops it.  The genome has already been annotated, once, with the
user's own annotation (Bakta in nf-core-beav) and every CDS already carries
its ranked Pfam domains, so an island's gene content is just the CDS features
that fall inside its coordinates.  The only extra search the Perl does per
island is ``hmmsearch`` against ``db/ICE.hmm``, which is run here once over
the whole proteome and merged into the per-protein domain ranking exactly the
way ``tater.pl -extraDoms`` merges it.

Consequences of the change, both intended:

* Gene calls at an island boundary come from the genome annotation rather
  than from a fresh call on the truncated fragment, so a gene that straddles
  a boundary is excluded rather than re-called as a short ORF.
* Pfam scores are the genome-wide ones, which is what every other stage of
  the pipeline already uses.

The call thresholds, the ``%ICE`` arithmetic, the Zot/filamentous rule and
the twelve-way type table are faithful to the Perl.
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable

from . import annotate, external

log = logging.getLogger(__name__)

#: ``ice.pl`` switches thresholds at 10 kb and ``phage.pl`` calls a
#: filamentous phage only below 13 kb.
ICE_SHORT_MAX = 10000
PHAGE_FILAMENTOUS_MAX = 13000

TYPING_ATTRS = (
    "supp", "intLongest", "compose", "coord", "crossover", "type", "phage",
    "ice", "source", "OLL", "OLR", "ORL", "ORR", "splice_site",
    "splice_site_type", "trna_dupe", "tRNA_len", "qStart", "qEnd",
    "bit_score", "context", "contextsum", "isleLseq", "unintSeq", "isleRseq",
    "gnm", "dirOnU", "OL", "OU", "OR", "division", "phylum", "order",
    "class", "family", "genus", "species", "org", "ints", "deltaside",
    "len", "deltaint", "foreign", "housekeep", "hypoth", "delta_GC", "dinuc",
)


def sanitise_id(ident: str) -> str:
    """``gff2fa.pl``'s island-name munging, used for the ``Isles/`` directory.

    The substitutions are applied in the Perl's order; note that ``s/fa//``
    removes the first literal ``fa`` anywhere in the name, which is what the
    original does.
    """
    out = ident.replace("|", "").replace("'", "")
    out = out.replace("fa", "", 1)
    out = out.replace("?", "trna")
    out = re.sub(r"\s+", "", out)
    for ch in (",", "(", ")"):
        out = out.replace(ch, "x")
    return out


def _attrs(field9: str) -> dict[str, str]:
    """Attribute parsing in ``typing.pl``'s style: leading ``key=value;`` pairs.

    The Perl consumes pairs off the front of the string with
    ``s/^([^=;]+)=([^;]*);//``, so it stops at the first token that is not a
    complete ``key=value;``.  Empty values are kept, unlike elsewhere.
    """
    attrs: dict[str, str] = {}
    rest = field9
    while True:
        m = re.match(r"^([^=;]+)=([^;]*);", rest)
        if not m:
            break
        attrs[m.group(1)] = m.group(2)
        rest = rest[m.end():]
    return attrs


@dataclass
class Gene:
    ident: str
    dna: str
    left: int
    right: int
    strand: str
    product: str = ""
    rpt_family: str = ""
    pfams: list[tuple[str, float]] = field(default_factory=list)

    @property
    def pfam1(self) -> str:
        return self.pfams[0][0] if self.pfams else ""


@dataclass
class Island:
    ident: str
    key: str
    dna: str
    fields: list[str]
    attrs: dict[str, str]
    segments: list[tuple[str, int, int]]

    @property
    def length(self) -> int:
        return sum(b - a + 1 for _, a, b in self.segments)


def load_genes(gff: Path | str) -> dict[str, list[Gene]]:
    """Read annotated CDS features, keeping their ranked Pfam domains."""
    genes: dict[str, list[Gene]] = {}
    for line in Path(gff).read_text().splitlines():
        if line.startswith("##FASTA"):
            break
        if line.startswith("#") or not line.strip():
            continue
        f = line.split("\t")
        if len(f) < 9 or f[2] != "CDS":
            continue
        attrs = _attrs(f[8])
        pfams: list[tuple[str, float]] = []
        i = 1
        while f"pfam{i}" in attrs:
            try:
                sco = float(attrs.get(f"score{i}", "0") or 0)
            except ValueError:
                sco = 0.0
            pfams.append((attrs[f"pfam{i}"], sco))
            i += 1
        genes.setdefault(f[0], []).append(Gene(
            ident=attrs.get("ID", ""), dna=f[0],
            left=int(f[3]), right=int(f[4]), strand=f[6],
            product=attrs.get("product", ""),
            rpt_family=attrs.get("rpt_family", ""),
            pfams=pfams,
        ))
    for lst in genes.values():
        lst.sort(key=lambda g: (g.left, g.right))
    return genes


def merge_ice_domains(
    genes: dict[str, list[Gene]],
    faa: Path | str,
    ice_hmm: Path | str,
    workdir: Path | str,
    cpu: int = 1,
) -> None:
    """Add ``db/ICE.hmm`` hits to each protein's domain ranking, in place.

    ``ice.pl`` runs this search per island with no score cutoff and hands the
    table to ``tater.pl -extraDoms``, which re-sorts every protein's domains
    by bit score so ``pfam1`` may become an ICE family.  Running it once over
    the whole proteome gives the same per-protein result.
    """
    out = Path(workdir) / "protein" / "ICE.domtbl"
    out.parent.mkdir(parents=True, exist_ok=True)
    if not out.exists():
        external.run([
            "hmmsearch", "--domtblout", str(out), "--cpu", str(cpu),
            str(ice_hmm), str(faa),
        ])
    extra: dict[str, list[tuple[str, float]]] = {}
    # parse_domtbl yields plain tuples:
    # (target, query_hmm, domain_score, hmm_from, hmm_to, ali_from, ali_to)
    for target, family, score, *_ in annotate.parse_domtbl(out):
        extra.setdefault(target, []).append((family, score))
    if not extra:
        return
    for lst in genes.values():
        for gene in lst:
            hits = extra.get(gene.ident)
            if not hits:
                continue
            gene.pfams = sorted(gene.pfams + hits, key=lambda p: -p[1])


def read_islands(path: Path | str) -> list[Island]:
    """Read an island GFF (``resolve3.gff`` or ``genome.island.nonoverlap.gff``)."""
    islands: list[Island] = []
    seen: dict[str, int] = {}
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) < 9:
            continue
        attrs = _attrs(f[8])
        ident = attrs.get("ID", "")
        if not ident:
            continue
        key = sanitise_id(ident)
        seen[key] = seen.get(key, 0) + 1
        if seen[key] > 1:
            key = f"{key}.{seen[key]}"

        left, right = int(f[3]), int(f[4])
        if "endL" in attrs and "endR" in attrs:
            left, right = int(attrs["endL"]), int(attrs["endR"])
        segments: list[tuple[str, int, int]] = []
        if attrs.get("compose", "simple") == "simple":
            segments.append((f[0], min(left, right), max(left, right)))
        else:
            for part in attrs.get("coord", "").split("+"):
                m = re.match(r"([^/]+)/(\d+)-(\d+)", part)
                if m:
                    a, b = int(m.group(2)), int(m.group(3))
                    segments.append((m.group(1), min(a, b), max(a, b)))
            if not segments:
                segments.append((f[0], min(left, right), max(left, right)))
        islands.append(Island(ident=ident, key=key, dna=f[0], fields=f,
                              attrs=attrs, segments=segments))
    return islands


def genes_in(island: Island, genes: dict[str, list[Gene]]) -> list[Gene]:
    """CDS features wholly inside the island, in coordinate order."""
    out: list[Gene] = []
    for dna, left, right in island.segments:
        for gene in genes.get(dna, []):
            if gene.left > right:
                break
            if gene.left >= left and gene.right <= right:
                out.append(gene)
    return out


def ice_call(members: Iterable[Gene], ice_families: set[str],
             length: int) -> dict[str, Any]:
    """``ice.pl``: count ICE-associated Pfam families and apply the thresholds."""
    ice: list[str] = []
    hyp: list[str] = []
    other: list[str] = []
    for gene in members:
        if gene.pfam1 and gene.pfam1 in ice_families:
            ice.append(gene.pfam1)
        elif gene.rpt_family:
            other.append(gene.rpt_family)
        elif gene.product == "hypothetical protein":
            hyp.append(gene.ident)
        else:
            other.append(gene.ident)
    ice_tot, hyp_tot, other_tot = len(ice), len(hyp), len(other)
    total = ice_tot + hyp_tot + other_tot
    if total == 0:
        # ice.pl divides by $tot unguarded; an island with no genes cannot
        # be an ICE, so report zeroes rather than dividing by zero.
        return {"perICE": 0, "perHYP": 0, "perOther": 0, "ICEtot": 0,
                "HYPtot": 0, "otherTot": 0, "tot": 0, "pfams": [], "call": 0}
    per_ice = round(100 * ice_tot / total)
    per_other = round(100 * other_tot / total)
    per_hyp = round(100 * hyp_tot / total)
    call = 0
    if length <= ICE_SHORT_MAX:
        if ice_tot >= 7 or per_ice >= 15:
            call = 1
        elif ice_tot > 2 or per_ice >= 12:
            call = 2
    else:
        if ice_tot >= 7 or per_ice >= 15:
            call = 1
        elif ice_tot > 2:
            call = 2
        elif per_ice > 7:
            call = 2
    return {"perICE": per_ice, "perHYP": per_hyp, "perOther": per_other,
            "ICEtot": ice_tot, "HYPtot": hyp_tot, "otherTot": other_tot,
            "tot": total, "pfams": ice, "call": call}


def phage_call(members: Iterable[Gene], structural: set[str],
               functional: set[str], length: int) -> dict[str, Any]:
    """``phage.pl``: split phage Pfams into structural and non-structural."""
    struct: list[str] = []
    funct: list[str] = []
    for gene in members:
        pf = gene.pfam1
        if not pf:
            continue
        if pf in structural:
            struct.append(pf)
        elif pf in functional:
            funct.append(pf)
    s_tot, f_tot = len(struct), len(funct)
    call = 0
    if "Zot" in funct and length < PHAGE_FILAMENTOUS_MAX:
        call = 4
    elif s_tot >= 1 and f_tot >= 1:
        call = 1
    elif s_tot >= 1:
        call = 2
    elif f_tot >= 1:
        call = 3
    return {"structTot": s_tot, "nonStructTot": f_tot, "call": call,
            "structural": struct, "nonStruct": funct}


def _read_list(path: Path, column: int = 0) -> set[str]:
    out: set[str] = set()
    if not Path(path).exists():
        return out
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        out.add(line.split("\t")[column].strip())
    return out


def element_type(phage: int, ice: int) -> str:
    """The Perl's type table, kept in its original order."""
    if phage == 1 and ice in (1, 2):
        return "PhageICE"
    if phage in (2, 3, 4) and ice == 1:
        return "ICE1"
    if phage in (2, 3, 4) and ice == 2:
        return "ICE2"
    if phage == 1:
        return "Phage1"
    if phage in (2, 3):
        return "Phage2"
    if phage == 4:
        return "PhageFil"
    if ice == 1:
        return "ICE1"
    if ice == 2:
        return "ICE2"
    return "other"


def run(
    workdir: Path | str,
    dbdir: Path | str,
    island_gff: Path | str,
    genome_gff: Path | str | None = None,
    faa: Path | str | None = None,
    cpu: int = 1,
) -> Path:
    """Type every island in ``island_gff`` and write ``islesFinal.gff``."""
    workdir = Path(workdir)
    dbdir = Path(dbdir)
    genome_gff = Path(genome_gff) if genome_gff else workdir / "genome.gff"
    faa = Path(faa) if faa else workdir / "protein" / "protein.faa"

    genes = load_genes(genome_gff)
    if (dbdir / "ICE.hmm").exists() and faa.exists():
        merge_ice_domains(genes, faa, dbdir / "ICE.hmm", workdir, cpu=cpu)

    ice_families = _read_list(dbdir / "ICEhmm.txt")
    structural = _read_list(dbdir / "PhageStructure.txt")
    functional = _read_list(dbdir / "OtherPhage.txt")

    islands = read_islands(island_gff)
    isles_dir = workdir / "Isles"
    isles_dir.mkdir(exist_ok=True)

    phage_rows: list[str] = []
    ice_rows: list[str] = []
    out_lines: list[str] = []
    seen_out: dict[str, int] = {}

    for island in islands:
        members = genes_in(island, genes)
        length = island.length
        ice = ice_call(members, ice_families, length)
        phage = phage_call(members, structural, functional, length)

        home = isles_dir / island.key
        home.mkdir(parents=True, exist_ok=True)
        phage_line = (f"{island.key}\t{phage['structTot']}\t{phage['nonStructTot']}"
                      f"\t{phage['call']}\t{','.join(phage['structural'])}"
                      f"\t{','.join(phage['nonStruct'])}")
        (home / "phage.txt").write_text(
            "#nick\tstructTot\tnonStructTot\tphagecall\tstructural\tnonStruct\n"
            + phage_line + "\n")
        ice_line = (f"{island.key}\t{ice['perICE']}\t{ice['perHYP']}"
                    f"\t{ice['perOther']}\t{ice['ICEtot']}\t{ice['HYPtot']}"
                    f"\t{ice['otherTot']}\t{ice['tot']}"
                    f"\t{','.join(ice['pfams'])}\t{ice['call']}")
        (home / "ICE.txt").write_text(
            "#nick\t%ICE\t%HYP\t%other\tICEtot\tHYPtot\totherTot\ttot"
            "\tICEpfams\tICEcall\n" + ice_line + "\n")
        phage_rows.append(phage_line)
        ice_rows.append(ice_line)

        attrs = dict(island.attrs)
        attrs["source"] = island.fields[1]
        attrs["phage"] = str(phage["call"])
        attrs["ice"] = str(ice["call"])
        attrs["type"] = element_type(phage["call"], ice["call"])
        attrs["intLongest"] = _longest_integrase(attrs.get("ints", "")
                                                 or attrs.get("int", ""))

        out_id = re.sub(r"\([^)]*\)", "", island.ident)
        seen_out[out_id] = seen_out.get(out_id, 0) + 1
        if seen_out[out_id] == 2:
            for i, prev in enumerate(out_lines):
                replaced = prev.replace(f"\tID={out_id};", f"\tID={out_id}.1;", 1)
                if replaced != prev:
                    out_lines[i] = replaced
                    break
        if seen_out[out_id] > 1:
            out_id = f"{out_id}.{seen_out[out_id]}"

        line = "\t".join(island.fields[0:8]) + f"\tID={out_id};"
        for key in TYPING_ATTRS:
            line += f"{key}={attrs.get(key, '')};"
        out_lines.append(line)

    (workdir / "phage.txt").write_text(
        "".join(r + "\n" for r in phage_rows))
    (workdir / "ICE.txt").write_text("".join(r + "\n" for r in ice_rows))
    out = workdir / "islesFinal.gff"
    out.write_text("".join(line + "\n" for line in out_lines))
    log.info("typed %d islands into %s", len(islands), out)
    return out


def _longest_integrase(ints: str) -> str:
    """Length in codons of the longest integrase listed in ``ints``/``int``."""
    longest = None
    for item in ints.split(","):
        m = re.search(r":(\d+)-(\d+)$", item.strip())
        if not m:
            continue
        length = (abs(int(m.group(1)) - int(m.group(2))) + 1) / 3
        if longest is None or length > longest:
            longest = length
    if longest is None:
        return ""
    return str(int(longest)) if longest == int(longest) else f"{longest:.15g}"
