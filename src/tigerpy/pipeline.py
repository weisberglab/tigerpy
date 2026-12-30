"""The annotation + islander half of the pipeline.

Replaces ``islander.pl`` (which orchestrated ``tater.pl``, ``dnaStats.pl`` and
``island_finder.pl``) and the annotation half of ``tiger.pl``.

Prokka is gone.  The protein annotation comes from the GFF3 and .faa the caller
supplies — which in nf-core-beav is Bakta's output, already computed earlier in
the workflow — so TIGER no longer re-annotates a genome that has just been
annotated, and no longer depends on a tool that has not had a release since
2021.
"""

from __future__ import annotations

import logging
import shutil
from dataclasses import dataclass, field
from pathlib import Path

from . import annotate, mobility, rfam, rfind, stats as stats_mod, tfind, tmrna, trna
from .annotate import Protein
from .islander import run_replicon
from .seqio import Feature, read_fasta, read_gff, write_fasta

log = logging.getLogger(__name__)


@dataclass
class Config:
    fna: Path
    gff: Path
    faa: Path
    outdir: Path
    db_root: Path
    pfam: Path | None = None
    prefix: str = "genome"
    nickname: str = "NoNick"
    tax: str = "B"
    gencode: int = 11
    circular: str = "C"
    complete: bool = False
    criterion: str = "score"
    cpu: int = 1
    force: bool = False
    skip_rna: bool = False
    use_pfscan: bool = True
    extra_domtbls: list[Path] = field(default_factory=list)


def annotation_stage(cfg: Config) -> tuple[list[Protein], mobility.MobilityDb]:
    """Reconcile the input annotation, run the HMM searches, label mobility genes."""
    work = cfg.outdir / "protein"
    work.mkdir(parents=True, exist_ok=True)
    faa_copy = work / "protein.faa"
    if not faa_copy.exists() or cfg.force:
        shutil.copyfile(cfg.faa, faa_copy)

    proteins = annotate.load_proteins(cfg.gff, cfg.faa)
    log.info("%d CDS features reconciled with the protein FASTA", len(proteins))

    db = mobility.load_db(cfg.db_root)
    pfam = cfg.pfam or db.pfam_default
    domtbl = work / "protein.domtbl"
    if pfam.exists():
        annotate.hmmsearch(
            pfam, faa_copy, domtblout=domtbl, cpu=cfg.cpu, cut="--cut_tc",
            force=cfg.force,
        )
    elif not domtbl.exists():
        raise FileNotFoundError(
            f"Pfam HMM database not found at {pfam}. Pass --pfam, or place "
            "Pfam-A.hmm in the TIGER db directory."
        )
    else:
        log.warning("Pfam database %s missing; reusing existing %s", pfam, domtbl)

    annotate.assign_domains(proteins, [domtbl, *cfg.extra_domtbls])
    annotate.write_protein_pfam_gff(work / "protein.pfam.gff", proteins)
    annotate.write_domain_gff(work / "protein.domains.gff", proteins)

    integrases = mobility.find_integrases(
        proteins, db, work, cpu=cfg.cpu, force=cfg.force, use_pfscan=cfg.use_pfscan
    )
    transposases = mobility.find_transposases(
        proteins, db, work, cpu=cfg.cpu, force=cfg.force
    )
    is607 = mobility.find_is607(proteins, db, work, cpu=cfg.cpu, force=cfg.force)
    mobility.assign_annotations(proteins, db, integrases, transposases, is607)

    counts: dict[str, int] = {}
    for protein in proteins:
        if protein.annot:
            kind = protein.annot.rsplit(".", 1)[0]
            counts[kind] = counts.get(kind, 0) + 1
    log.info("mobility gene calls: %s", counts or "none")
    return proteins, db


def rna_stage(cfg: Config) -> Path:
    """Find tRNAs, tmRNAs and introns; return the path to ttm.gff."""
    rna_dir = cfg.outdir / "trna"
    rna_dir.mkdir(parents=True, exist_ok=True)
    ttm = rna_dir / "ttm.gff"
    if ttm.exists() and not cfg.force:
        log.info("reusing existing %s", ttm)
        return ttm

    rfind.search(cfg.fna, rna_dir, cfg.db_root, force=cfg.force)
    rfam.search(cfg.fna, rna_dir, cfg.db_root, force=cfg.force)
    tmrnas = tmrna.find_tmrnas(cfg.fna, rna_dir / "tmrna", tax=cfg.tax, force=cfg.force)
    tmrna.write_gff(rna_dir / "tmrna.gff", tmrnas)
    trnas = trna.find_trnas(
        cfg.fna, rna_dir / "trna", tax=cfg.tax, db_root=cfg.db_root, force=cfg.force
    )
    trna.write_gff(rna_dir / "trna.gff", trnas)
    # introns.gff is optional: without it, tRNAs that are actually split by a
    # group I intron are not filtered out.
    introns = rna_dir / "introns.gff"
    if not introns.exists():
        introns.write_text("")
    tfind.combine(rna_dir, cfg.fna)
    return ttm


def build_gff(cfg: Config, proteins: list[Protein], ttm_gff: Path) -> Path:
    """Write the combined ``<prefix>.gff`` that every later stage reads.

    This is ``tater.pl``'s ``CollectGff``: one GFF holding the CDS features
    with their Pfam and mobility annotations, plus the RNA features, sorted by
    position.
    """
    rows: list[tuple[str, int, int, str]] = []
    for protein in proteins:
        feature = protein.feature
        attrs = dict(feature.attrs) if feature else {}
        for drop in ("inference", "eC_number", "locus_tag", "translation"):
            attrs.pop(drop, None)
        attrs["ID"] = protein.pid
        ordered = {"ID": protein.pid}
        ordered.update({k: v for k, v in attrs.items() if k != "ID"})
        if protein.annot:
            ordered["annot"] = protein.annot
        ordered.update(annotate.pfam_attributes(protein))
        line = "\t".join(
            (
                protein.seqid,
                feature.source if feature else "tigerpy",
                "CDS",
                str(protein.start),
                str(protein.end),
                feature.score if feature else ".",
                protein.strand,
                feature.phase if feature else ".",
                "".join(f"{k}={v};" for k, v in ordered.items()),
            )
        )
        rows.append((protein.seqid, protein.start, protein.end, line))

    for feature in read_gff(ttm_gff):
        rows.append((feature.seqid, feature.start, feature.end, feature.to_line()))

    rows.sort(key=lambda r: (r[0], r[1], r[2]))
    path = cfg.outdir / f"{cfg.prefix}.gff"
    path.write_text("".join(r[3] + "\n" for r in rows))
    log.info("%d gff lines written to %s", len(rows), path)
    return path


def split_replicons(
    cfg: Config, gff_path: Path, db: mobility.MobilityDb
) -> dict[str, stats_mod.DnaStats]:
    """Compute per-replicon statistics and lay out one directory per entry."""
    seqs = read_fasta(cfg.fna)
    features = read_gff(gff_path)
    table = stats_mod.compute(
        seqs,
        features,
        housekeep_enrich=db.housekeep_enrich,
        foreign_enrich=db.foreign_enrich,
        circular=cfg.circular,
        complete=cfg.complete,
        tax=cfg.tax,
    )
    stats_mod.write_stats(cfg.outdir / f"{cfg.prefix}.stats", table)

    by_entry: dict[str, list[Feature]] = {name: [] for name in seqs}
    for feature in features:
        by_entry.setdefault(feature.seqid, []).append(feature)

    domains_by_entry: dict[str, list[str]] = {name: [] for name in seqs}
    dom_path = cfg.outdir / "protein" / "protein.domains.gff"
    if dom_path.exists():
        for line in dom_path.read_text().splitlines():
            if line.strip():
                domains_by_entry.setdefault(line.split("\t", 1)[0], []).append(line)

    rna_ids: dict[str, str] = {}
    for feature in features:
        if feature.type in ("tRNA", "tmRNA", "tRNA_gpIintron"):
            rna_ids[feature.attrs.get("ID", "")] = feature.seqid

    trna_fa: dict[str, list[str]] = {name: [] for name in seqs}
    ttm_fa = cfg.outdir / "trna" / "ttm.fa"
    if ttm_fa.exists():
        current = None
        for line in ttm_fa.read_text().splitlines():
            if line.startswith(">"):
                current = rna_ids.get(line[1:].split()[0])
            if current:
                trna_fa.setdefault(current, []).append(line)

    for name in seqs:
        entry_dir = cfg.outdir / name
        entry_dir.mkdir(exist_ok=True)
        write_fasta(entry_dir / "in.fa", [(name, seqs[name])])
        (entry_dir / "in.stats").write_text(table[name].to_line())
        (entry_dir / "in.gff").write_text(
            "".join(f.to_line() + "\n" for f in by_entry.get(name, []))
        )
        (entry_dir / "in.domains.gff").write_text(
            "".join(line + "\n" for line in domains_by_entry.get(name, []))
        )
        (entry_dir / "in.trna.fa").write_text(
            "".join(line + "\n" for line in trna_fa.get(name, []))
        )
    return table


def islander_stage(
    cfg: Config, table: dict[str, stats_mod.DnaStats], db: mobility.MobilityDb
) -> Path:
    """Run the islander search on every replicon and merge the results."""
    int_pfams = set(db.int_assoc)
    total = 0
    for name, entry in table.items():
        if name == "all":
            continue
        total += run_replicon(
            cfg.outdir / name,
            accession=name,
            stats=entry,
            int_pfams=int_pfams,
            housekeep_enrich=db.housekeep_enrich,
            foreign_enrich=db.foreign_enrich,
            criterion=cfg.criterion,
            nickname=cfg.nickname,
            force=cfg.force,
        )

    taxonomy = (
        "division=;phylum=;order=;class=;family=;genus=;species=;org=;"
        f"taxid=gencode={cfg.gencode};"
    )
    serials: dict[str, int] = {}
    out = cfg.outdir / "islander.gff"
    with open(out, "w") as handle:
        for name in sorted(table):
            path = cfg.outdir / name / "in.island.gff"
            if not path.exists():
                continue
            for line in path.read_text().splitlines():
                if ";name=" not in line:
                    continue
                island_name = line.split(";name=", 1)[1].split(";", 1)[0]
                serials[island_name] = serials.get(island_name, 0) + 1
                label = island_name
                if serials[island_name] > 1:
                    label += str(serials[island_name])
                line = _replace_attr(line, "ID", label)
                line = line.replace(f";name={island_name}", "", 1)
                handle.write(line + taxonomy + "\n")
    log.info("%d islander calls written to %s", total, out)
    return out


def _replace_attr(line: str, key: str, value: str) -> str:
    import re

    return re.sub(rf"{key}=[^;]+", f"{key}={value}", line, count=1)


def run_islander(cfg: Config) -> Path:
    """Annotation + RNA + statistics + islander, in order."""
    cfg.outdir.mkdir(parents=True, exist_ok=True)
    proteins, db = annotation_stage(cfg)
    ttm = rna_stage(cfg) if not cfg.skip_rna else cfg.outdir / "trna" / "ttm.gff"
    gff_path = build_gff(cfg, proteins, ttm)
    table = split_replicons(cfg, gff_path, db)
    return islander_stage(cfg, table, db)
