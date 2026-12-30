"""Classification of mobility genes: integrases, transposases, recombinases.

Port of ``integrase_finder.pl`` plus the ``CollectGff`` half of ``tater.pl``.

The classification labels (``Y-Int``, ``S-Int``, ``S-Core``, ``Xer``,
``Integron-Int``, ``Tnp_*``) are what ``tiger.pl`` and ``island_finder.pl``
select on, so the strings and the ``.N`` serial-number suffixes are kept
exactly as the Perl produced them.
"""

from __future__ import annotations

import logging
import shutil
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from . import external
from .annotate import Protein, hmmsearch, parse_domtbl, parse_tblout, top_pfam

log = logging.getLogger(__name__)

PHAGE_INTEGRASE_DOMAIN = "Phage_integrase"

# integrase_finder.pl rejects an integron call above this e-value.  The Perl
# compared sprintf('%G', ...) strings, which happens to work for these
# magnitudes but is a string comparison; here it is numeric.
INTEGRON_MAX_EVALUE = 1e-3

# tater.pl: an is607 domain score over this marks the protein as IS607-family.
IS607_MIN_SCORE = 64.0


@dataclass
class MobilityDb:
    """The reference tables under ``TIGER-TIGER2.1/db``."""

    root: Path
    tnp_cutoffs: dict[str, float]
    tnp_names: dict[str, str]
    other_mobility: dict[str, str]
    int_assoc: set[str]
    housekeep_enrich: dict[str, float]
    foreign_enrich: dict[str, float]

    @property
    def pfam_default(self) -> Path:
        return self.root / "Pfam-A.hmm"

    @property
    def intI_cterm(self) -> Path:
        return self.root / "intI_Cterm.hmm"

    @property
    def xers(self) -> Path:
        return self.root / "xers.prf"

    @property
    def is607(self) -> Path:
        return self.root / "is607.hmm"

    @property
    def tnp_pred(self) -> Path:
        return self.root / "TnpPred_HMM_Profiles.hmm"

    @property
    def is_blastdb(self) -> Path:
        return self.root / "is"


def _read_two_columns(path: Path, cast=str) -> dict:
    out: dict = {}
    if not path.exists():
        log.warning("reference table missing: %s", path)
        return out
    with open(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                fields = line.split()
            if len(fields) < 2:
                continue
            try:
                out[fields[0]] = cast(fields[1])
            except ValueError:
                continue
    return out


def load_db(root: Path) -> MobilityDb:
    root = Path(root)
    int_assoc: set[str] = set()
    pfam_file = root / "integrase_domain_pfams.txt"
    if pfam_file.exists():
        for line in pfam_file.read_text().splitlines():
            if line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) >= 2:
                int_assoc.add(fields[1])
    return MobilityDb(
        root=root,
        tnp_cutoffs=_read_two_columns(root / "TnpPredCutoffs.txt", float),
        tnp_names=_read_two_columns(root / "TnpRename.txt"),
        other_mobility=_read_two_columns(root / "other_mobility.txt"),
        int_assoc=int_assoc,
        housekeep_enrich=_read_two_columns(root / "housekeep_enrich.txt", float),
        foreign_enrich=_read_two_columns(root / "foreign_enrich.txt", float),
    )


# --------------------------------------------------------------------------
# Integrases
# --------------------------------------------------------------------------


def find_integrases(
    proteins: list[Protein],
    db: MobilityDb,
    workdir: Path,
    *,
    cpu: int = 1,
    force: bool = False,
    use_pfscan: bool = True,
) -> dict[str, str]:
    """Classify tyrosine-recombinase-family proteins.

    Returns ``{protein_id: 'phage' | 'xer' | 'integron'}``.  Proteins whose
    best Pfam hit outscores their Phage_integrase hit and is not itself an
    integrase-associated domain are dropped, as in ``integrase_finder.pl``.
    """
    by_id = {p.pid: p for p in proteins}
    candidates: dict[str, tuple[float, str, float]] = {}
    for protein in proteins:
        phage_score = None
        for dom in protein.domains:
            if dom.family == PHAGE_INTEGRASE_DOMAIN:
                phage_score = dom.score
                break
        if phage_score is None:
            continue
        best = protein.domains[0]
        candidates[protein.pid] = (phage_score, best.family, best.score)

    log.info("%d tyrosine recombinase family members", len(candidates))

    xers = _find_xers(candidates, by_id, db, workdir, use_pfscan=use_pfscan)
    for pid in xers:
        candidates.pop(pid, None)
    log.info("%d integrases after removal of %d xers", len(candidates), len(xers))

    integron_scores = _find_integrons(
        candidates, proteins, db, workdir, cpu=cpu, force=force
    )

    calls: dict[str, str] = {pid: "xer" for pid in xers}
    phage_ct = integron_ct = top_ct = 0
    for pid, (phage_score, top_family, top_score) in candidates.items():
        integron = integron_scores.get(pid, 0.0)
        if (
            top_family not in db.int_assoc
            and top_score > phage_score
            and top_score > integron
        ):
            top_ct += 1
            continue
        if integron:
            calls[pid] = "integron"
            integron_ct += 1
        else:
            calls[pid] = "phage"
            phage_ct += 1
    log.info(
        "%d phage integrases after removal of %d integrons and %d with "
        "better non-integrase Pfam calls",
        phage_ct,
        integron_ct,
        top_ct,
    )
    return calls


def _find_xers(
    candidates: dict,
    by_id: dict[str, Protein],
    db: MobilityDb,
    workdir: Path,
    *,
    use_pfscan: bool,
) -> set[str]:
    """Remove Xer site-specific recombinases using the pftools profile.

    ``integrase_finder.pl`` ran one ``pfscan`` process per candidate protein.
    Here the candidates go in as a single FASTA, which is one process instead
    of hundreds and gives the same set of matches.
    """
    if not use_pfscan or not db.xers.exists():
        return set()
    if shutil.which("pfscan") is None:
        log.warning(
            "pfscan not found; skipping Xer recombinase removal. Xer proteins "
            "will be reported as integrases. Install bioconda::pftools to "
            "reproduce the Perl behaviour."
        )
        return set()

    query = workdir / "xer_candidates.faa"
    with open(query, "w") as handle:
        for pid in candidates:
            protein = by_id.get(pid)
            if protein and protein.sequence:
                handle.write(f">{pid}\n{protein.sequence}\n")
    if query.stat().st_size == 0:
        return set()

    result = external.run(
        ["pfscan", "-f", str(query), str(db.xers)], check=False
    )
    if result.returncode != 0:
        log.warning("pfscan failed, skipping Xer removal: %s", result.stderr.strip()[:400])
        return set()

    hits: set[str] = set()
    for line in result.stdout.splitlines():
        for pid in candidates:
            if pid in line:
                hits.add(pid)
                break
    (workdir / "protein.xer").write_text("".join(f"{pid}\n" for pid in sorted(hits)))
    return hits


def _find_integrons(
    candidates: dict,
    proteins: list[Protein],
    db: MobilityDb,
    workdir: Path,
    *,
    cpu: int,
    force: bool,
) -> dict[str, float]:
    """Score candidates against the integron-integrase C-terminal HMM."""
    if not db.intI_cterm.exists():
        log.warning("intI_Cterm.hmm missing; no integron integrase calls")
        return {}
    faa = workdir / "protein.faa"
    tbl = workdir / "protein.integron.tbl"
    hmmsearch(
        db.intI_cterm,
        faa,
        tblout=tbl,
        cpu=cpu,
        cut=None,
        extra=["--acc"],
        force=force,
    )
    scores: dict[str, float] = {}
    for target, _query, evalue, score in parse_tblout(tbl):
        if target not in candidates:
            continue
        if evalue > INTEGRON_MAX_EVALUE:
            continue
        scores[target] = score
    return scores


# --------------------------------------------------------------------------
# Transposases and serine recombinases
# --------------------------------------------------------------------------


def find_transposases(
    proteins: list[Protein], db: MobilityDb, workdir: Path, *, cpu: int = 1, force: bool = False
) -> dict[str, tuple[str, float]]:
    """Call transposases from TnpPred, keeping the best hit per protein.

    Returns ``{protein_id: (short_name, evalue)}``.
    """
    if not db.tnp_pred.exists():
        log.warning("TnpPred_HMM_Profiles.hmm missing; no transposase calls")
        return {}
    faa = workdir / "protein.faa"
    tbl = workdir / "tnp.tbl"
    # Note: the upstream patch dropped --cut_tc here because the TnpPred
    # profiles carry no TC cutoffs; the per-profile e-value cutoffs in
    # TnpPredCutoffs.txt do that job instead.
    hmmsearch(db.tnp_pred, faa, tblout=tbl, cpu=cpu, cut=None, force=force)

    valid = {p.pid for p in proteins}
    best: dict[str, tuple[str, float]] = {}
    for target, query, evalue, _score in parse_tblout(tbl):
        if target not in valid:
            continue
        cutoff = db.tnp_cutoffs.get(query)
        if cutoff is None or evalue > cutoff:
            continue
        current = best.get(target)
        if current is None or evalue < current[1]:
            best[target] = (query, evalue)
    return {
        pid: (db.tnp_names.get(query, query), evalue)
        for pid, (query, evalue) in best.items()
    }


def find_is607(
    proteins: list[Protein], db: MobilityDb, workdir: Path, *, cpu: int = 1, force: bool = False
) -> set[str]:
    if not db.is607.exists():
        return set()
    faa = workdir / "protein.faa"
    domtbl = workdir / "is607.domtbl"
    hmmsearch(db.is607, faa, domtblout=domtbl, cpu=cpu, cut="--cut_ga", force=force)
    valid = {p.pid for p in proteins}
    hits = set()
    for target, _query, score, *_rest in parse_domtbl(domtbl):
        if target in valid and score > IS607_MIN_SCORE:
            hits.add(target)
    return hits


# --------------------------------------------------------------------------
# Putting the labels together
# --------------------------------------------------------------------------


def assign_annotations(
    proteins: list[Protein],
    db: MobilityDb,
    integrase_calls: dict[str, str],
    transposases: dict[str, tuple[str, float]],
    is607: set[str],
) -> None:
    """Write the ``annot=`` label onto each protein, in tater.pl's order.

    Precedence matters: an integrase call wins over a transposase call, which
    wins over a generic ``other_mobility`` Pfam call.  Serial numbers are
    assigned per label in protein order, as the Perl did.
    """
    serials: dict[str, int] = defaultdict(int)

    def label(protein: Protein, name: str) -> None:
        serials[name] += 1
        protein.annot = f"{name}.{serials[name]}"

    by_id = {p.pid: p for p in proteins}

    label_for_call = {"phage": "Y-Int", "xer": "Xer", "integron": "Integron-Int"}
    for kind in ("phage", "xer", "integron"):
        name = label_for_call[kind]
        for protein in proteins:
            if integrase_calls.get(protein.pid) == kind:
                label(protein, name)

    for pid, (short, evalue) in transposases.items():
        protein = by_id.get(pid)
        if protein is None or protein.annot:
            continue
        serials[short] += 1
        protein.annot = f"Tnp_{short}.{serials[short]}"
        # tater.pl overwrites the GFF score column with the transposase e-value.
        if protein.feature is not None:
            protein.feature.score = f"{evalue:g}"

    for protein in proteins:
        if protein.annot:
            continue
        family = top_pfam(protein)
        category = db.other_mobility.get(family)
        if not category:
            continue
        families = {d.family for d in protein.domains}
        if category == "Tnp":
            label(protein, f"Tnp_{family}")
            continue
        name = family
        if family == "Resolvase":
            name = "S-Int" if "Recombinase" in families else "S-Core"
        elif family == "Recombinase":
            name = "S-Int"
        if protein.pid in is607:
            name = "S-Core_IS607"
        label(protein, name)
