"""Command line entry point: ``tigerpy``.

``tigerpy run`` replaces the whole chain the nf-core-beav module currently
drives with four ``perl`` calls and a bash loop:

    islander.pl -> tiger.pl -> typing.pl -> resolve.pl -> typing.pl -> bash

Sub-commands for the individual stages are there so a stage can be re-run
without repeating the expensive ones; each stage skips work whose output is
already present unless ``--force`` is given.
"""

from __future__ import annotations

import argparse
import gzip
import logging
import os
import sys
from pathlib import Path

from . import (
    external, introns as introns_mod, merge, mobility, pipeline, report,
    resolve as resolve_mod, stats as stats_mod, typing_stage,
)
from . import __version__
from .seqio import read_fasta, read_gff
from .tiger import Tiger

log = logging.getLogger("tigerpy")


def _config(args: argparse.Namespace) -> pipeline.Config:
    return pipeline.Config(
        fna=Path(args.fna).resolve(),
        gff=Path(args.gff).resolve(),
        faa=Path(args.faa).resolve(),
        outdir=Path(args.outdir).resolve(),
        db_root=Path(args.db).resolve(),
        pfam=Path(args.pfam).resolve() if args.pfam else None,
        prefix=args.prefix,
        nickname=args.nickname or args.prefix,
        tax=args.tax,
        gencode=args.gencode,
        cpu=args.cpu,
        force=args.force,
    )


def cmd_introns(args: argparse.Namespace) -> int:
    out = introns_mod.search(Path(args.fna).resolve(), Path(args.db).resolve(),
                             Path(args.outdir).resolve(), tax=args.tax)
    print(out or "no group I introns found")
    return 0


def cmd_islander(args: argparse.Namespace) -> int:
    cfg = _config(args)
    print(pipeline.run_islander(cfg))
    return 0


def cmd_tiger(args: argparse.Namespace) -> int:
    """The comparative half: needs the reference BLAST database."""
    cfg = _config(args)
    db = mobility.load_db(cfg.db_root)
    stats = stats_mod.read_stats(cfg.outdir / "genome.stats")
    tiger = Tiger(
        outdir=cfg.outdir,
        prefix=cfg.prefix,
        genome_fasta=cfg.outdir / "genome.fa",
        gff_path=cfg.outdir / "genome.gff",
        reference_db=external.ensure_nucl_db(
            Path(args.blastdb).resolve(),
            allow_build=not args.no_makeblastdb),
        stats=stats,
        db=db,
        nickname=cfg.nickname,
        gencode=cfg.gencode,
    )
    island_gff = tiger.run()
    nonoverlap = merge.merge_file(island_gff, "island",
                                  cfg.outdir / cfg.prefix, cfg.nickname)
    print(nonoverlap)
    return 0


def cmd_resolve(args: argparse.Namespace) -> int:
    print(resolve_mod.resolve(Path(args.outdir).resolve(),
                              Path(args.db).resolve(),
                              mode=args.mode, logic=args.logic))
    return 0


def cmd_typing(args: argparse.Namespace) -> int:
    print(typing_stage.run(Path(args.outdir).resolve(),
                           Path(args.db).resolve(),
                           Path(args.islands).resolve(), cpu=args.cpu))
    return 0


def cmd_table(args: argparse.Namespace) -> int:
    print(report.write_table(Path(args.outdir).resolve(),
                             Path(args.gff).resolve(),
                             Path(args.out).resolve(), tabs=args.tabs))
    return 0


NUCL_CHARS = set("ACGTUNRYSWKMBDHVacgtunryswkmbdhv-.*")


def _first_sequence(path: Path, max_lines: int = 200) -> str:
    """The first record's residues, enough of them to tell DNA from protein."""
    seq: list[str] = []
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        seen_header = False
        for n, line in enumerate(handle):
            if n > max_lines:
                break
            if line.startswith(">"):
                if seen_header:
                    break
                seen_header = True
                continue
            seq.append(line.strip())
    return "".join(seq)


def check_input_types(fna: Path, faa: Path) -> None:
    """Fail early when --fna and --faa have been handed over the wrong way.

    A swapped pair otherwise runs for several minutes before dying somewhere
    unhelpful, and in a Nextflow module the channel order is easy to get
    wrong.  The test is crude on purpose: a nucleotide FASTA is almost
    entirely ACGTUN, a protein FASTA is not.
    """
    for label, path, want_nucl in (("--fna", fna, True), ("--faa", faa, False)):
        seq = _first_sequence(Path(path))
        if not seq:
            raise SystemExit(f"{label} {path}: no sequence found in the first record")
        frac = sum(c in NUCL_CHARS for c in seq) / len(seq)
        is_nucl = frac > 0.9
        if is_nucl != want_nucl:
            found, expected = ("protein", "nucleotide") if want_nucl else ("nucleotide", "protein")
            raise SystemExit(
                f"{label} {path} looks like {found}, not {expected} "
                f"({frac:.0%} nucleotide characters in the first record). "
                "Check the order of the --fna/--gff/--faa arguments."
            )


def cmd_run(args: argparse.Namespace) -> int:
    """Everything, in the order the nf-core-beav module runs it."""
    cfg = _config(args)
    # Inside the working directory the Perl always calls the genome
    # "genome.fa" and its derived files "genome.*"; resolve.pl in particular
    # opens those names literally.  --prefix names the final table only.
    table_prefix = cfg.prefix
    cfg.prefix = "genome"
    cfg.outdir.mkdir(parents=True, exist_ok=True)
    external.check_tools()
    external.check_aragorn()
    check_input_types(Path(cfg.fna), Path(cfg.faa))

    # Tools such as tRNAscan-SE drop scratch files in the current directory;
    # on a network mount that can make its isotype scan fail silently, so
    # every stage runs with the output directory as its working directory.
    # Resolve the reference database against the directory tigerpy was
    # started in.  Everything below runs with cfg.outdir as the working
    # directory, so a relative --blastdb would otherwise be looked up inside
    # the output directory.
    blastdb = Path(args.blastdb).resolve() if args.blastdb else None

    previous = Path.cwd()
    os.chdir(cfg.outdir)
    try:
        genome_copy = cfg.outdir / "genome.fa"
        if not genome_copy.exists() or cfg.force:
            genome_copy.write_bytes(Path(cfg.fna).read_bytes())

        log.info("stage 1/6: group I introns")
        introns_mod.search(genome_copy, cfg.db_root, cfg.outdir, tax=cfg.tax)

        log.info("stage 2/6: annotation, RNA genes, statistics, islander")
        pipeline.run_islander(cfg)

        nonoverlap = cfg.outdir / f"{cfg.prefix}.island.nonoverlap.gff"
        if args.blastdb:
            log.info("stage 3/6: comparative island search")
            db = mobility.load_db(cfg.db_root)
            stats = stats_mod.read_stats(cfg.outdir / "genome.stats")
            tiger = Tiger(
                outdir=cfg.outdir, prefix=cfg.prefix,
                genome_fasta=genome_copy,
                gff_path=cfg.outdir / "genome.gff",
                reference_db=external.ensure_nucl_db(
                    blastdb,
                    build_dir=cfg.outdir,
                    allow_build=not args.no_makeblastdb),
                stats=stats, db=db, nickname=cfg.nickname,
                gencode=cfg.gencode,
            )
            island_gff = tiger.run()
            nonoverlap = merge.merge_file(island_gff, "island",
                                          cfg.outdir / cfg.prefix, cfg.nickname)
            mode = "mixed"
        else:
            log.warning("no --blastdb given: running islander-only")
            (cfg.outdir / f"{cfg.prefix}.island.merge.gff").write_text("")
            nonoverlap.write_text("")
            mode = "islander"

        log.info("stage 4/6: typing the comparative calls")
        typing_stage.run(cfg.outdir, cfg.db_root, nonoverlap,
                         genome_gff=cfg.outdir / "genome.gff", cpu=cfg.cpu)

        log.info("stage 5/6: resolve")
        merged = cfg.outdir / f"{cfg.prefix}.island.merge.gff"
        target = cfg.outdir / "genome.island.merge.gff"
        if merged.exists() and merged != target:
            target.write_text(merged.read_text())
        resolve3 = resolve_mod.resolve(cfg.outdir, cfg.db_root,
                                       mode=mode, logic=args.logic)

        log.info("stage 6/6: typing the resolved calls and writing the table")
        typing_stage.run(cfg.outdir, cfg.db_root, resolve3,
                         genome_gff=cfg.outdir / "genome.gff", cpu=cfg.cpu)
        out = Path(args.table) if args.table else \
            previous / f"{table_prefix}_TIGER2_final.table.out"
        report.write_table(cfg.outdir, cfg.gff, out, tabs=args.tabs)
    finally:
        os.chdir(previous)
    print(out)
    return 0


def _add_common(p: argparse.ArgumentParser) -> None:
    p.add_argument("--fna", required=True, help="genome FASTA")
    p.add_argument("--gff", required=True, help="annotation GFF3 (Bakta, Prokka, ...)")
    p.add_argument("--faa", required=True, help="protein FASTA matching the GFF3")
    p.add_argument("--outdir", default="TIGER2", help="working directory")
    p.add_argument("--db", required=True, help="TIGER db directory")
    p.add_argument("--pfam", help="Pfam-A.hmm (default: <db>/Pfam-A.hmm)")
    p.add_argument("--prefix", default="genome")
    p.add_argument("--nickname", default="")
    p.add_argument("--tax", default="B", choices=["B", "A", "M", "G"])
    p.add_argument("--gencode", type=int, default=11)
    p.add_argument("--cpu", type=int, default=1)
    p.add_argument("--force", action="store_true", help="redo completed stages")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="tigerpy",
        description="Find integrative and conjugative elements in bacterial "
                    "genomes (a Python rewrite of TIGER 2.1).",
    )
    parser.add_argument("-v", "--verbose", action="store_true")
    parser.add_argument("--version", action="version",
                        version=f"tigerpy {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    run = sub.add_parser("run", help="the whole pipeline")
    _add_common(run)
    run.add_argument("--blastdb", help="reference nucleotide BLAST database; "
                                       "without it only the islander half runs")
    run.add_argument("--no-makeblastdb", action="store_true",
                     help="fail instead of formatting an unformatted "
                          "--blastdb FASTA")
    run.add_argument("--logic", default="lenient", choices=["lenient", "strict"])
    run.add_argument("--table", help="path for the final table")
    run.add_argument("--tabs", action="store_true",
                     help="tab-separate the final table instead of reproducing "
                          "the original's run-of-spaces layout")
    run.set_defaults(func=cmd_run)

    isl = sub.add_parser("islander", help="split-tRNA island search only")
    _add_common(isl)
    isl.set_defaults(func=cmd_islander)

    tig = sub.add_parser("tiger", help="comparative island search only")
    _add_common(tig)
    tig.add_argument("--blastdb", required=True)
    tig.add_argument("--no-makeblastdb", action="store_true")
    tig.set_defaults(func=cmd_tiger)

    intr = sub.add_parser("introns", help="group I introns in tRNA genes")
    intr.add_argument("--fna", required=True)
    intr.add_argument("--db", required=True)
    intr.add_argument("--outdir", default="TIGER2")
    intr.add_argument("--tax", default="B", choices=["B", "A", "M", "G"])
    intr.set_defaults(func=cmd_introns)

    res = sub.add_parser("resolve", help="reconcile the two call sets")
    res.add_argument("--outdir", default="TIGER2")
    res.add_argument("--db", required=True)
    res.add_argument("--mode", default="mixed",
                     choices=["mixed", "tiger", "islander"])
    res.add_argument("--logic", default="lenient", choices=["lenient", "strict"])
    res.set_defaults(func=cmd_resolve)

    typ = sub.add_parser("typing", help="classify islands as ICE / phage / IME")
    typ.add_argument("--outdir", default="TIGER2")
    typ.add_argument("--db", required=True)
    typ.add_argument("--islands", required=True)
    typ.add_argument("--cpu", type=int, default=1)
    typ.set_defaults(func=cmd_typing)

    tab = sub.add_parser("table", help="write the BEAV final table")
    tab.add_argument("--outdir", default="TIGER2")
    tab.add_argument("--gff", required=True, help="annotation GFF3")
    tab.add_argument("--out", required=True)
    tab.add_argument("--tabs", action="store_true")
    tab.set_defaults(func=cmd_table)

    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(levelname)s %(name)s: %(message)s",
        stream=sys.stderr,
    )
    try:
        return args.func(args)
    except external.MissingToolError as exc:
        log.error("%s", exc)
        return 127
    except external.ToolError as exc:
        log.error("%s", exc)
        return 1


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
