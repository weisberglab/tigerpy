"""Rfam covariance-model tmRNA search — port of ``bin/rfam.pl``."""

from __future__ import annotations

from pathlib import Path

from . import external

MODEL_NAMES = {
    "RF00023": "tmRNA",
    "RF01849": "alpha_tmRNA",
    "RF01850": "beta_tmRNA",
    "RF01851": "cyano_tmRNA",
}

MODEL_LENGTHS = {
    "RF00023": 354,
    "RF01849": 338,
    "RF01850": 331,
    "RF01851": 288,
}


def run_cmscan(fasta: Path, cm: Path, out: Path, force: bool = False) -> Path:
    if not force and out.exists() and out.stat().st_size > 0:
        return out
    out.parent.mkdir(parents=True, exist_ok=True)
    external.run(
        [
            "cmscan",
            "-o",
            "/dev/null",
            "--cpu",
            "0",
            "--tblout",
            str(out),
            "--oskip",
            "--fmt",
            "2",
            str(cm),
            str(fasta),
        ]
    )
    return out


def parse_tblout(path: Path) -> list[list[str]]:
    """Turn ``cmscan --fmt 2 --tblout`` rows into GFF field lists."""
    rows = []
    for line in Path(path).read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        if len(f) < 18:
            continue
        accession = f[2]
        trunc = f[12].replace("'", "prime").replace("5prime&3prime", "both")
        form = "prm;" if "_" in MODEL_NAMES.get(accession, "") else "std;"
        tail = (
            f"model={MODEL_NAMES.get(accession, accession)};"
            f"modelL={f[7]};modelR={f[8]};"
            f"modelLen={MODEL_LENGTHS.get(accession, 0)};trunc={trunc};form="
        )
        start, end = int(f[9]), int(f[10])
        if start > end:
            start, end = end, start
        rows.append(
            [f[3], "cmscan", "tmRNA", str(start), str(end), f[16], f[11], ".", tail + form]
        )
    rows.sort(key=lambda r: (r[0], int(r[3]), -float(r[5])))
    return rows


def write_gff(path: Path, rows: list[list[str]]) -> None:
    with open(path, "w") as handle:
        for serial, row in enumerate(rows, start=1):
            row = list(row)
            row[8] = f"ID=rfam.{serial};" + row[8]
            handle.write("\t".join(row) + "\n")


def search(fasta: Path, outdir: Path, db_root: Path, force: bool = False) -> Path:
    outdir = Path(outdir)
    (outdir / "rfam").mkdir(parents=True, exist_ok=True)
    tbl = run_cmscan(
        fasta, Path(db_root) / "cm" / "tmrna.cm", outdir / "rfam" / "tmrna.tbl", force
    )
    gff = outdir / "rfam.gff"
    write_gff(gff, parse_tblout(tbl))
    return gff
