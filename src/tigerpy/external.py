"""Wrappers for the external binaries TIGER depends on.

Every external call in the pipeline goes through here, so that:

* failures raise with the full command line and captured stderr, instead of the
  Perl behaviour of printing "Command ... failed" and carrying on with an empty
  output file;
* the "skip if the output already exists" caching the Perl scripts implement
  ad hoc is in one place;
* tool versions are checked once up front rather than discovered through a
  parse error 40 minutes into a run.
"""

from __future__ import annotations

import logging
import os
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

from .seqio import read_fasta, revcomp

log = logging.getLogger(__name__)


class ToolError(RuntimeError):
    """An external tool exited non-zero or produced unusable output."""


class MissingToolError(ToolError):
    pass


# ARAGORN's output format changed between the 1.1 and 1.2 series.  TIGER 2.1
# shipped a copy of the 1.1.6 C source and also called a 1.2.40 binary, parsing
# two incompatible formats.  tigerpy targets the 1.2 series only and parses
# intron calls out of the 1.2 "(ac)i(pos,len)" notation.
ARAGORN_MIN = (1, 2, 36)

REQUIRED_TOOLS = {
    "aragorn": "ARAGORN >= 1.2.36 (tRNA/tmRNA/intron detection)",
    "tRNAscan-SE": "tRNAscan-SE 2.x (tRNA detection)",
    "cmsearch": "Infernal 1.1.x (group I intron detection)",
    "cmscan": "Infernal 1.1.x (Rfam tmRNA models)",
    "hmmsearch": "HMMER 3.x (Pfam / TnpPred / IS607 / integron domains)",
    "blastn": "BLAST+ 2.6 or newer",
    "makeblastdb": "BLAST+ 2.6 or newer",
    "blastdbcmd": "BLAST+ 2.6 or newer",
}

OPTIONAL_TOOLS = {
    "pfscan": "pftools (Xer recombinase removal; skipped if absent)",
}


@dataclass
class RunResult:
    args: list[str]
    returncode: int
    stdout: str
    stderr: str


def which(name: str) -> str | None:
    return shutil.which(name)


def require(name: str) -> str:
    path = shutil.which(name)
    if path is None:
        hint = REQUIRED_TOOLS.get(name) or OPTIONAL_TOOLS.get(name) or ""
        raise MissingToolError(
            f"required executable {name!r} not found on PATH"
            + (f" — needs {hint}" if hint else "")
        )
    return path


def check_tools(need_pfscan: bool = False) -> dict[str, str]:
    """Verify every required tool is present and version-compatible.

    Returns a {tool: version string} map for the run log.  Raises
    :class:`MissingToolError` listing *everything* that is missing, rather than
    failing on the first one, so a user fixes their environment in one pass.
    """
    missing = [n for n in REQUIRED_TOOLS if shutil.which(n) is None]
    if need_pfscan and shutil.which("pfscan") is None:
        missing.append("pfscan")
    if missing:
        lines = [
            f"  {name}: {REQUIRED_TOOLS.get(name) or OPTIONAL_TOOLS.get(name, '')}"
            for name in missing
        ]
        raise MissingToolError(
            "missing required executables:\n" + "\n".join(lines)
        )

    versions = {
        "aragorn": aragorn_version_string(),
        "tRNAscan-SE": _first_version(["tRNAscan-SE", "-h"], r"tRNAscan-SE\s+(\S+)"),
        "infernal": _first_version(["cmsearch", "-h"], r"INFERNAL\s+(\S+)"),
        "hmmer": _first_version(["hmmsearch", "-h"], r"HMMER\s+(\S+)"),
        "blast": _first_version(["blastn", "-version"], r"blastn:\s*(\S+)"),
    }
    if shutil.which("pfscan"):
        versions["pfscan"] = _first_version(["pfscan", "-h"], r"pfscan\s+(\S+)") or "present"
    return versions


def _first_version(args: list[str], pattern: str) -> str:
    try:
        proc = subprocess.run(args, capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.SubprocessError):
        return "unknown"
    match = re.search(pattern, (proc.stdout or "") + (proc.stderr or ""))
    return match.group(1) if match else "unknown"


def aragorn_version() -> tuple[int, ...]:
    text = aragorn_version_string()
    match = re.search(r"(\d+)\.(\d+)\.?(\d*)", text)
    if not match:
        return (0, 0, 0)
    major, minor, patch = match.group(1), match.group(2), match.group(3) or "0"
    return (int(major), int(minor), int(patch))


def aragorn_version_string() -> str:
    try:
        proc = subprocess.run(
            ["aragorn", "-h"], capture_output=True, text=True, timeout=60
        )
    except (OSError, subprocess.SubprocessError):
        return "unknown"
    match = re.search(r"ARAGORN\s+v(\S+)", (proc.stdout or "") + (proc.stderr or ""))
    return match.group(1) if match else "unknown"


def check_aragorn() -> tuple[int, ...]:
    version = aragorn_version()
    if version < ARAGORN_MIN:
        raise ToolError(
            f"ARAGORN {'.'.join(map(str, version))} is too old; tigerpy parses the "
            f"1.2-series output format and needs >= {'.'.join(map(str, ARAGORN_MIN))}. "
            "Install bioconda::aragorn=1.2.41."
        )
    return version


def run(
    args: list[str],
    *,
    cwd: Path | None = None,
    stdin: str | None = None,
    stdout_path: Path | None = None,
    check: bool = True,
    env: dict[str, str] | None = None,
    allow_empty: bool = True,
) -> RunResult:
    """Run a command, capturing output.

    Unlike the Perl ``RunCommand``, a non-zero exit raises by default and the
    captured stderr is included in the message.
    """
    require(args[0])
    full_env = dict(os.environ)
    if env:
        full_env.update(env)
    handle = open(stdout_path, "w") if stdout_path is not None else subprocess.PIPE
    try:
        proc = subprocess.run(
            args,
            cwd=str(cwd) if cwd else None,
            input=stdin,
            stdout=handle,
            stderr=subprocess.PIPE,
            text=True,
            env=full_env,
        )
    finally:
        if stdout_path is not None:
            handle.close()
    result = RunResult(
        args=args,
        returncode=proc.returncode,
        stdout=proc.stdout if stdout_path is None else "",
        stderr=proc.stderr or "",
    )
    if check and proc.returncode != 0:
        raise ToolError(
            "command failed with exit code "
            f"{proc.returncode}:\n  {' '.join(args)}\n"
            + (result.stderr.strip()[-4000:] or "(no stderr)")
        )
    if not allow_empty and stdout_path is not None and not Path(stdout_path).exists():
        raise ToolError(f"command produced no output file {stdout_path}: {' '.join(args)}")
    return result


def cached(path: Path, force: bool = False) -> bool:
    """True when ``path`` already exists and may be reused."""
    return (not force) and Path(path).exists() and Path(path).stat().st_size >= 0


# --------------------------------------------------------------------------
# BLAST
# --------------------------------------------------------------------------


def makeblastdb(fasta: Path, out: Path, parse_seqids: bool = False, force: bool = False) -> Path:
    marker = Path(f"{out}.nsq")
    if cached(marker, force) and marker.stat().st_size > 0:
        return out
    args = [
        "makeblastdb",
        "-in",
        str(fasta),
        "-out",
        str(out),
        "-dbtype",
        "nucl",
    ]
    if parse_seqids:
        args.append("-parse_seqids")
    run(args)
    return out


def blast_db_ready(db: Path | str) -> bool:
    """True when ``db`` names a formatted nucleotide BLAST database.

    ``blastdbcmd -info`` is the authoritative test: it follows ``.nal`` alias
    files and multi-volume databases, which guessing at suffixes does not.
    """
    result = run(["blastdbcmd", "-db", str(db), "-info"], check=False)
    return result.returncode == 0


DB_INDEX_SUFFIXES = (".nal", ".ndb", ".nin")
FASTA_SUFFIXES = (".fna", ".fa", ".fasta", ".fsa", ".ffn")


def resolve_db_in_dir(directory: Path) -> Path | None:
    """Find the BLAST database, or a FASTA to format, inside a directory.

    Nextflow stages a database directory as a directory, so ``--blastdb`` is
    quite often a folder rather than the database's path prefix.  Prefer a
    formatted database; fall back to a lone FASTA.
    """
    directory = Path(directory)
    for suffix in DB_INDEX_SUFFIXES:
        for hit in sorted(directory.glob(f"*{suffix}")):
            stem = hit.with_suffix("")
            # Multi-volume databases are named db.00.nin, db.01.nin, ...
            if stem.suffix[1:].isdigit():
                stem = stem.with_suffix("")
            if blast_db_ready(stem):
                return stem
    for suffix in FASTA_SUFFIXES:
        candidates = sorted(directory.glob(f"*{suffix}"))
        if len(candidates) == 1:
            return candidates[0]
    return None


def ensure_nucl_db(
    db: Path | str,
    *,
    build_dir: Path | None = None,
    allow_build: bool = True,
    force: bool = False,
) -> Path:
    """Return a usable nucleotide BLAST database, formatting a FASTA if needed.

    TIGER's reference ``-db`` has to be a *formatted* database; neither
    ``tiger.pl`` nor this port ever formatted it.  A common way to end up
    without one is to stage only the FASTA and leave its ``.nhr``/``.nin``/
    ``.nsq`` siblings behind -- which is what a Nextflow ``path(blastdb)``
    input does unless the glob picks them up too.  Rather than fail deep
    inside the search, format the FASTA once and say so.
    """
    db = Path(db)
    if blast_db_ready(db):
        return db
    if db.is_dir():
        found = resolve_db_in_dir(db)
        if found is None:
            listing = ", ".join(sorted(p.name for p in db.iterdir())) or "(empty)"
            raise ToolError(
                f"BLAST database {db} is a directory with no usable database "
                f"in it. Looked for a formatted database (.nal/.ndb/.nin) and "
                f"for a single FASTA. It holds: {listing}"
            )
        log.info("resolved reference database inside %s to %s", db, found)
        if blast_db_ready(found):
            return found
        db = found
    if not db.is_file():
        raise ToolError(
            f"BLAST database {db} is not formatted and is not a file that "
            "could be formatted. If this is a Nextflow work directory, the "
            "database's index files (.nhr/.nin/.nsq, or the .nal alias and "
            "its volumes) were probably not staged alongside the FASTA."
        )
    if not allow_build:
        raise ToolError(
            f"BLAST database {db} is not formatted. Run "
            f"`makeblastdb -in {db} -dbtype nucl -out {db}`, or drop "
            "--no-makeblastdb to let tigerpy do it."
        )
    target = Path(build_dir) / db.name if build_dir else db
    log.warning(
        "%s is not a formatted BLAST database; running makeblastdb into %s "
        "(once, this can take a few minutes for a large reference)", db, target
    )
    Path(target).parent.mkdir(parents=True, exist_ok=True)
    makeblastdb(db, target, force=force)
    return target


BLAST_TAB_FIELDS = (
    "qseqid sseqid pident length mismatch gapopen "
    "qstart qend sstart send evalue bitscore"
).split()


@dataclass
class BlastHit:
    qseqid: str
    sseqid: str
    pident: float
    length: int
    mismatch: int
    gapopen: int
    qstart: int
    qend: int
    sstart: int
    send: int
    evalue: float
    bitscore: float
    extra: tuple[str, ...] = ()
    fields: tuple[str, ...] = ()

    @classmethod
    def from_line(cls, line: str) -> "BlastHit":
        fields = line.rstrip("\n").split("\t")
        return cls(
            qseqid=fields[0],
            sseqid=fields[1],
            pident=float(fields[2]),
            length=int(fields[3]),
            mismatch=int(fields[4]),
            gapopen=int(fields[5]),
            qstart=int(fields[6]),
            qend=int(fields[7]),
            sstart=int(fields[8]),
            send=int(fields[9]),
            evalue=float(fields[10]),
            bitscore=float(fields[11]),
            extra=tuple(fields[12:]),
            # Keep the untouched columns: several downstream formats echo
            # BLAST's own number formatting back into their output.
            fields=tuple(fields),
        )

    @property
    def subject_direction(self) -> int:
        return 1 if self.send >= self.sstart else -1


def parse_blast_tab(text: str) -> list[BlastHit]:
    return [
        BlastHit.from_line(line)
        for line in text.splitlines()
        if line.strip() and not line.startswith("#")
    ]


def blastn(
    *,
    db: Path | str,
    query: Path | None = None,
    query_text: str | None = None,
    out: Path | None = None,
    extra_args: list[str] | None = None,
    dust: str = "no",
    task: str | None = None,
    outfmt: str = "6",
) -> list[BlastHit]:
    args = ["blastn", "-db", str(db), "-outfmt", outfmt]
    if dust:
        args += ["-dust", dust]
    if task:
        args += ["-task", task]
    if query is not None:
        args += ["-query", str(query)]
    if extra_args:
        args += extra_args
    result = run(args, stdin=query_text, stdout_path=out)
    if out is not None:
        text = Path(out).read_text()
    else:
        text = result.stdout
    return parse_blast_tab(text)


def blastdbcmd_lengths(db: Path | str) -> dict[str, int]:
    """Map accession -> length for every entry in a BLAST nucleotide DB."""
    result = run(
        [
            "blastdbcmd",
            "-db",
            str(db),
            "-dbtype",
            "nucl",
            "-entry",
            "all",
            "-outfmt",
            "%a %l",
        ]
    )
    lengths: dict[str, int] = {}
    for line in result.stdout.splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[1].isdigit():
            lengths[parts[0]] = int(parts[1])
    return lengths


def blastdbcmd_seq(
    db: Path | str, entry: str, start: int, end: int, strand: str = "plus"
) -> str:
    """Fetch a subsequence.  Always returns upper case, like the Perl version."""
    if start > end:
        start, end = end, start
    result = run(
        [
            "blastdbcmd",
            "-db",
            str(db),
            "-dbtype",
            "nucl",
            "-entry",
            entry,
            "-range",
            f"{start}-{end}",
            "-strand",
            strand,
            "-outfmt",
            "%s",
        ],
        check=False,
    )
    if result.returncode != 0:
        return ""
    return result.stdout.strip().upper()


class SequenceStore:
    """In-memory replacement for repeated ``blastdbcmd`` subsequence fetches.

    ``tigercore.pl`` shells out to ``blastdbcmd`` for every flank of every
    candidate island — in the agroC58 run that is tens of thousands of
    processes.  For the query genome (which is small and already on disk) we
    serve the same slices from memory.  The reference database still goes
    through ``blastdbcmd`` because it can be hundreds of gigabytes.
    """

    def __init__(self, fasta: Path):
        self.seqs = read_fasta(fasta)
        self.lengths = {k: len(v) for k, v in self.seqs.items()}

    def fetch(self, entry: str, start: int, end: int, strand: str = "plus") -> str:
        if start > end:
            start, end = end, start
        seq = self.seqs.get(entry)
        if seq is None:
            return ""
        start = max(1, start)
        end = min(len(seq), end)
        if end < start:
            return ""
        sub = seq[start - 1 : end].upper()
        return revcomp(sub) if strand == "minus" else sub
