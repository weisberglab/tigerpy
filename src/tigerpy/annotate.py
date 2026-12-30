"""Protein annotation: the replacement for prokka + tater.pl + dom_to_gff.pl +
integrase_finder.pl.

TIGER 2.1 ran prokka to annotate the genome, then relied on prokka's convention
that the FASTA header of each protein in ``protein.faa`` is byte-identical to
the ``ID=`` attribute of its CDS line in ``protein.gff``.  ``dom_to_gff.pl``
depends on that silently::

    next unless /\\tCDS\\t.*ID=([^;]+)/;     # key = GFF ID attribute
    ...
    my ($id, ...) = (split /\\s+/)[0, ...];  # key = HMMER target = FASTA header
    my ($L, $R) = ($prots{$id}{L} + 3*$aStart - 3, ...)

When the annotation comes from anything other than prokka the two keys diverge
and every lookup silently autovivifies an empty hash: the domain GFF gets blank
coordinates, ``island_finder.pl`` finds no integrases, and the final table is
empty.  Bakta, for instance, writes ``ID=<contig>_<n>`` on the GFF line but
``>LOCUSTAG product`` in the .faa; a GFF3 written from a GenBank file by
``BCBio.GFF`` carries no ``ID=`` on CDS lines at all.

This module makes the join explicit.  It picks whichever GFF attribute actually
matches the protein FASTA, reports the evidence, and refuses to continue when
the two files cannot be reconciled — rather than producing an empty answer.
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass, field
from pathlib import Path

from . import external
from .seqio import Feature, read_fasta_with_desc, read_gff

log = logging.getLogger(__name__)

# Attribute keys worth trying as the join column, best candidates first.  The
# order only breaks ties: the key that matches the most protein IDs wins.
JOIN_KEYS = (
    "ID",
    "locus_tag",
    "protein_id",
    "Name",
    "old_locus_tag",
    "transcript_id",
    "gene_id",
)

_GNL_PREFIX = re.compile(r"^(?:gnl\|[^|]*\||gnl%7C[^%]*%7C)", re.IGNORECASE)


def _normalise_candidate(value: str) -> str:
    """Strip database prefixes so ``gnl%7CBakta%7CX_00001`` matches ``X_00001``."""
    return _GNL_PREFIX.sub("", value.strip())


@dataclass
class Protein:
    """A CDS reconciled between the annotation GFF and the protein FASTA."""

    pid: str
    seqid: str
    start: int
    end: int
    strand: str
    product: str = ""
    gene: str = ""
    sequence: str = ""
    feature: Feature | None = None
    domains: list["Domain"] = field(default_factory=list)
    annot: str = ""

    @property
    def direction(self) -> int:
        return -1 if self.strand == "-" else 1

    @property
    def midpoint(self) -> float:
        return (self.start + self.end) / 2


@dataclass
class Domain:
    """One HMMER domain hit, projected onto genome coordinates."""

    family: str
    score: float
    ali_start: int
    ali_end: int
    hmm_start: int
    hmm_end: int
    start: int = 0
    end: int = 0


class AnnotationMismatch(RuntimeError):
    """The GFF and the protein FASTA could not be joined."""


# --------------------------------------------------------------------------
# Reconciling the GFF with the protein FASTA
# --------------------------------------------------------------------------


def choose_join_key(
    cds: list[Feature], protein_ids: set[str], min_fraction: float = 0.8
) -> tuple[str, dict[str, Feature]]:
    """Find the GFF attribute whose values match the protein FASTA headers.

    Returns ``(key, {protein_id: feature})``.  ``key`` is ``"__order__"`` when
    no attribute matched but the counts are equal and a positional join was
    used as a last resort.
    """
    best_key = ""
    best_map: dict[str, Feature] = {}
    scores: dict[str, int] = {}

    for key in JOIN_KEYS:
        mapping: dict[str, Feature] = {}
        for feature in cds:
            raw = feature.attrs.get(key)
            if not raw:
                continue
            for candidate in (raw, _normalise_candidate(raw)):
                if candidate in protein_ids and candidate not in mapping:
                    mapping[candidate] = feature
                    break
        scores[key] = len(mapping)
        if len(mapping) > len(best_map):
            best_key, best_map = key, mapping

    coverage = len(best_map) / len(protein_ids) if protein_ids else 0.0
    if coverage >= min_fraction:
        log.info(
            "joined %d/%d proteins to GFF CDS features on attribute %r (%.1f%%)",
            len(best_map),
            len(protein_ids),
            best_key,
            100 * coverage,
        )
        return best_key, best_map

    # Last resort: identical counts means the two files almost certainly list
    # the same features in the same order.  Say so loudly -- a silent
    # positional join is how wrong coordinates get into a published table.
    if len(cds) == len(protein_ids):
        log.warning(
            "no GFF attribute matches the protein FASTA headers "
            "(best was %r with %d/%d); falling back to a POSITIONAL join "
            "because both files list %d records. Verify the output.",
            best_key or "none",
            len(best_map),
            len(protein_ids),
            len(cds),
        )
        return "__order__", {}

    detail = ", ".join(f"{k}={v}" for k, v in sorted(scores.items()) if v)
    sample_gff = [f.attrs.get("ID") or f.attrs.get("locus_tag") or "?" for f in cds[:3]]
    sample_faa = sorted(protein_ids)[:3]
    raise AnnotationMismatch(
        "cannot join the annotation GFF to the protein FASTA.\n"
        f"  GFF CDS features: {len(cds)}\n"
        f"  protein FASTA records: {len(protein_ids)}\n"
        f"  attribute match counts: {detail or 'none matched'}\n"
        f"  example GFF identifiers: {sample_gff}\n"
        f"  example FASTA identifiers: {sample_faa}\n"
        "TIGER needs the protein FASTA header to correspond to a GFF CDS "
        "attribute. Re-export the annotation so that the .faa headers match "
        "the GFF 'ID=' or 'locus_tag=' values."
    )


def load_proteins(gff_path: Path, faa_path: Path) -> list[Protein]:
    """Load CDS features and protein sequences into a single reconciled list."""
    features = read_gff(gff_path)
    cds = [f for f in features if f.type == "CDS"]
    if not cds:
        raise AnnotationMismatch(f"no CDS features found in {gff_path}")

    records = read_fasta_with_desc(faa_path)
    if not records:
        raise AnnotationMismatch(f"no sequences found in {faa_path}")
    protein_ids = {pid for pid, _, _ in records}

    key, mapping = choose_join_key(cds, protein_ids)

    proteins: list[Protein] = []
    if key == "__order__":
        ordered_cds = sorted(cds, key=lambda f: (f.seqid, f.start, f.end))
        for feature, (pid, desc, seq) in zip(ordered_cds, records):
            proteins.append(_make_protein(pid, feature, desc, seq))
    else:
        unmatched = []
        for pid, desc, seq in records:
            feature = mapping.get(pid)
            if feature is None:
                unmatched.append(pid)
                continue
            proteins.append(_make_protein(pid, feature, desc, seq))
        if unmatched:
            log.warning(
                "%d protein(s) in the FASTA had no matching CDS feature "
                "and were dropped (first few: %s)",
                len(unmatched),
                unmatched[:5],
            )
    proteins.sort(key=lambda p: (p.seqid, p.start, p.end))
    return proteins


def _make_protein(pid: str, feature: Feature, desc: str, seq: str) -> Protein:
    return Protein(
        pid=pid,
        seqid=feature.seqid,
        start=feature.start,
        end=feature.end,
        strand=feature.strand if feature.strand in "+-" else "+",
        product=feature.attrs.get("product", desc),
        gene=feature.attrs.get("gene", ""),
        sequence=seq,
        feature=feature,
    )


# --------------------------------------------------------------------------
# HMMER
# --------------------------------------------------------------------------


def parse_domtbl(path: Path) -> list[tuple[str, str, float, int, int, int, int]]:
    """Parse ``hmmsearch --domtblout`` rows.

    Yields ``(target, query_hmm, domain_score, hmm_from, hmm_to, ali_from,
    ali_to)`` — the same seven columns ``dom_to_gff.pl`` pulled out, by index
    rather than by splitting on whitespace and hoping.
    """
    rows = []
    with open(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            f = line.split()
            if len(f) < 19:
                continue
            try:
                rows.append(
                    (f[0], f[3], float(f[13]), int(f[15]), int(f[16]), int(f[17]), int(f[18]))
                )
            except ValueError:
                continue
    return rows


def parse_tblout(path: Path) -> list[tuple[str, str, float, float]]:
    """Parse ``hmmsearch --tblout`` rows as ``(target, query, evalue, score)``."""
    rows = []
    with open(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            f = line.split()
            if len(f) < 6:
                continue
            try:
                rows.append((f[0], f[2], float(f[4]), float(f[5])))
            except ValueError:
                continue
    return rows


def hmmsearch(
    hmm: Path,
    faa: Path,
    *,
    domtblout: Path | None = None,
    tblout: Path | None = None,
    cpu: int = 1,
    cut: str | None = "--cut_tc",
    extra: list[str] | None = None,
    force: bool = False,
) -> None:
    """Run hmmsearch, reusing an existing table unless ``force``."""
    out = domtblout or tblout
    assert out is not None
    if external.cached(out, force) and Path(out).stat().st_size > 0:
        log.debug("reusing existing %s", out)
        return
    args = ["hmmsearch", "--noali", "--cpu", str(cpu)]
    if domtblout is not None:
        args += ["--domtblout", str(domtblout)]
    if tblout is not None:
        args += ["--tblout", str(tblout)]
    if cut:
        args.append(cut)
    if extra:
        args += extra
    args += [str(hmm), str(faa)]
    external.run(args, stdout_path=Path("/dev/null"))


def assign_domains(proteins: list[Protein], domtbls: list[Path]) -> None:
    """Attach HMMER domains to proteins and project them onto the genome.

    This is ``dom_to_gff.pl`` lines 25-31, with the lookup failure turned into
    an explicit count instead of ``Use of uninitialized value in addition``.
    """
    by_id = {p.pid: p for p in proteins}
    missing: set[str] = set()
    for domtbl in domtbls:
        if not Path(domtbl).exists():
            continue
        for target, family, score, hmm_from, hmm_to, ali_from, ali_to in parse_domtbl(domtbl):
            protein = by_id.get(target)
            if protein is None:
                missing.add(target)
                continue
            if protein.strand == "-":
                start = protein.end - 3 * ali_to + 1
                end = protein.end - 3 * ali_from + 3
            else:
                start = protein.start + 3 * ali_from - 3
                end = protein.start + 3 * ali_to - 1
            protein.domains.append(
                Domain(
                    family=family,
                    score=score,
                    ali_start=ali_from,
                    ali_end=ali_to,
                    hmm_start=hmm_from,
                    hmm_end=hmm_to,
                    start=start,
                    end=end,
                )
            )
    if missing:
        log.warning(
            "%d HMMER target(s) had no matching protein record and were "
            "ignored (first few: %s)",
            len(missing),
            sorted(missing)[:5],
        )
    for protein in proteins:
        # pfam1 is the highest-scoring domain, as dom_to_gff.pl sorted them.
        protein.domains.sort(key=lambda d: -d.score)


def pfam_attributes(protein: Protein) -> dict[str, str]:
    """Build the ``pfam1=..;score1=..;hmmRange1=..;range1=..`` attribute block."""
    attrs: dict[str, str] = {}
    for i, dom in enumerate(protein.domains, start=1):
        attrs[f"pfam{i}"] = dom.family
        attrs[f"score{i}"] = _fmt_score(dom.score)
        attrs[f"hmmRange{i}"] = f"{dom.hmm_start}..{dom.hmm_end}"
        attrs[f"range{i}"] = f"{dom.ali_start}..{dom.ali_end}"
    return attrs


def _fmt_score(value: float) -> str:
    # HMMER prints one decimal place; keep the same text so downstream
    # string comparisons against the Perl output still line up.
    text = f"{value:.1f}"
    return text


def top_pfam(protein: Protein) -> str:
    return protein.domains[0].family if protein.domains else "hypothetical"


def write_domain_gff(path: Path, proteins: list[Protein]) -> None:
    """Write the per-domain GFF (``*.domains.gff``) island_finder.pl reads."""
    rows = []
    for protein in proteins:
        for i, dom in enumerate(protein.domains, start=1):
            rows.append((protein.seqid, dom.start, dom.end, protein, dom, i))
    rows.sort(key=lambda r: (r[0], r[1]))
    with open(path, "w") as handle:
        for seqid, start, end, protein, dom, i in rows:
            handle.write(
                "\t".join(
                    (
                        seqid,
                        "pfamA",
                        "CDS",
                        str(start),
                        str(end),
                        _fmt_score(dom.score),
                        protein.strand,
                        ".",
                        f"ID={protein.pid}_dom{i};pfam={dom.family};",
                    )
                )
                + "\n"
            )


def write_protein_pfam_gff(path: Path, proteins: list[Protein]) -> None:
    """Write the per-protein pfam GFF (``*.pfam.gff``)."""
    with open(path, "w") as handle:
        for protein in sorted(proteins, key=lambda p: p.pid):
            attrs = {"ID": protein.pid}
            attrs.update(pfam_attributes(protein))
            handle.write(
                "\t".join(
                    (
                        protein.seqid,
                        "pfamA",
                        "CDS",
                        str(protein.start),
                        str(protein.end),
                        ".",
                        protein.strand,
                        ".",
                        "".join(f"{k}={v};" for k, v in attrs.items()),
                    )
                )
                + "\n"
            )
