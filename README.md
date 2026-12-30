# tigerpy

## AI Disclaimer: This rewrite was entirely written by Claude using Opus 5 and verified by humans.

A Python rewrite of [TIGER 2.1](https://github.com/sandialabs/TIGER), the tool
BEAV uses to find integrative and conjugative elements (ICEs), prophages and
IMEs in bacterial genomes.

It replaces about 25 Perl scripts and the bash loop at the end of
nf-core-beav's TIGER module with one installable package and one command.

```
tigerpy run \
  --fna genome.fna --gff bakta.gff3 --faa bakta.faa \
  --db  /path/to/TIGER-TIGER2.1/db \
  --blastdb /path/to/reference_db \
  --prefix mystrain --cpu 8
```

That writes `mystrain_TIGER2_final.table.out` in the same format BEAV already
consumes, plus the intermediate GFFs under `TIGER2/`.

`--db` is the upstream TIGER 2.1 database directory. Nothing in it is written
to, so `Pfam-A.hmm` can simply live there as `<db>/Pfam-A.hmm` and be read in
place; `--pfam` is only needed if you keep it somewhere else.

## What changed, and why

### prokka is gone

This was the cause of the empty output. `tater.pl` runs prokka to annotate the
genome, then `dom_to_gff.pl` joins HMMER's results back to the GFF by matching
HMMER target names against `/\tCDS\t.*ID=([^;]+)/`. Those two names only agree
if the `.faa` headers are the GFF's `ID=` values. They are not:

* in the isolated run in `tiger.zip`, `TIGER2/protein/protein.gff` is **0
  bytes** — `run_tiger.sh` never creates it — so the lookup table is empty;
* in nf-core-beav the file is created, but it is Bakta's GFF3, whose CDS lines
  carry `locus_tag=GKPCFL_00001` and `ID=...` values that do not match the
  `.faa` headers.

Either way Perl autovivifies the missing entries, `tater.log` fills with
`Use of uninitialized value in addition (+) at dom_to_gff.pl line 27`,
`protein.pfam.gff` comes out with empty contig/start/end columns, and the
island search has nothing to work with. The final table ends up empty.

`tigerpy.annotate` replaces that join. It chooses the attribute that actually
matches the FASTA headers — trying `ID`, `locus_tag`, `protein_id`, `Name`,
`old_locus_tag`, `transcript_id`, `gene_id`, and stripping Bakta's
`gnl|Bakta|` prefixes — and requires 80% of proteins to match before it will
use a key. If nothing matches it says so and stops, instead of producing an
empty table. On the C58 test data it reports:

```
joined 5276/5276 proteins to GFF CDS features on attribute 'locus_tag' (100.0%)
```

The genome is annotated once, by whatever the pipeline already ran, and TIGER
uses that annotation everywhere — including inside `typing`, which used to run
prokka again on every island.

### One ARAGORN

TIGER 2.1 needs two incompatible ARAGORN versions: `introns.pl` calls a
bundled `aragorn1.1`, compiled from `aragorn1.1.6.c` at install time, and
parses its `TI` lines; everything else calls `aragorn1.2.40`. tigerpy uses
**1.2.41 only** (any 1.2.36 or newer; `external.check_aragorn` enforces it)
and reads intron calls from the 1.2 `(cct)i(38,237)` notation, which carries
the same two numbers the `TI` line did.

The tmRNA output is byte-identical to the recorded Perl run, so nothing is
lost there. The one visible consequence is in `introns.gff`: 1.1 called the
C58 intron-bearing tRNA `[688647,688962]` and 1.2 calls it `[688648,688961]`,
which moves `gpi_L`, `gpi_R` and `j_site` by a base or two. The emitted
feature coordinates are the same in both.

### No chdir, no copying

The Perl scripts `chdir` into the TIGER tree and write into it, which is why
the module copies the whole tree per task and shuttles the 1 GB `Pfam-A.hmm`
in and out of the shared directory under `maxForks 1`. tigerpy only reads from
the database directory, so neither is needed.

### No bedtools, no bash

`tigerpy.intervals` does the interval algebra (`intersect -wo`, `-v`, `-f`,
`-F`, `-e`, `merge -s -c -o collapse`) in memory, and `tigerpy.report` writes
the final table directly instead of shelling out to grep/sed/cut/bedtools once
per island per integrase.

## How it was checked

Each stage was run against the recorded TIGER 2.1 outputs in `tiger.zip` for
*Agrobacterium fabrum* C58 and diffed. These came out **byte-identical**:

| File | Stage | Records |
|---|---|---|
| `trna/trna.gff` | `trna.py` | 55 |
| `trna/tmrna/tmrna.raw.gff` | `tmrna.py` | 2 |
| `trna/rfam/rfam.gff` | `rfam.py` | 20 |
| `trna/rfind.gff` | `rfind.py` | 1 region, full re-search |
| `trna/ttm.gff`, `trna/ttm.fa` | `tfind.py` | 56 |
| `genome.dnaRA` | `stats.py` | 5 rows, 55 numbers |
| `resolve3.gff` | `resolve.py` | 3 |
| `prevScores.gff` | `resolve.py` | 3 |
| `<prefix>_TIGER2_final.table.out` | `report.py` | 3 |

`introns.gff` matches on every field except the three noted above, and the
eight spliced candidates it feeds to tRNAscan-SE are byte-identical to the
Perl's `spliced.fa`.

The comparative half (`core.py`, `tiger.py`, `merge.py`) was exercised against
a synthetic reference genome — C58 contig_1 with the 30 kb island excised —
and recovered the planted element at the same length and crossover the
islander half found. It still needs a run against the real 8 GB reference
database.

`pytest` covers the pure-Python logic: Perl-compatible number formatting, both
scoring formulas, the interval algebra, the typing thresholds and type table,
and the final table's layout.

```
pip install -e .
pytest
```

## Faithful quirks

Several oddities in the Perl change every call if you fix them, so they are
kept and documented where they live:

* `island_finder.pl` sorts islands commenting that a lower score is better,
  but both branches of the comparison and the tiling winner treat a higher
  `overall` as better (`islander.resolve_overlaps`).
* `resolve.pl`'s `Bias` measures `seq[L-1:] + seq[:R]` — the complement of the
  island plus both flanks, not the island — because the around-the-origin
  branch is commented out (`resolve.Genome.bias`).
* `introns.pl`'s `Acc` accumulates stem corrections onto `$loops[-1]` where
  the otherwise identical block in `trna.pl` uses `$loops[0]`
  (`introns.acceptor_geometry`).
* `IntOverlap` returns a reserve integrase's *name* in the slot that normally
  holds the integrase list (`resolve.Genome.int_overlap`).
* The final table's columns are separated by runs of spaces, not tabs, because
  that is what BEAV's `echo -e` emits and what its `sed 's/\s\+/\t/g'` expects.
  Pass `--tabs` for a real TSV.

Two things were deliberately not kept:

* `resolve.pl` has a leftover `die if scalar @cuts > 5` that aborts the run on
  any tandem cut into more than five pieces; here that is a warning.
* Perl hash iteration is pseudo-random, so several loops in `resolve.pl` visit
  islands and tandems in an arbitrary order. This port uses insertion order
  throughout, which makes a run reproducible.

## The nf-core-beav module

`nf/tiger/` and `nf/clonetiger/` replace `modules/local/tiger/tiger/` and
`modules/local/tiger/clonetiger/`. Copy this package to
`modules/local/tiger/tiger/tigerpy/` (the module calls it with
`PYTHONPATH=${moduleDir}`), or install it into the environment and call
`tigerpy` directly.

`nf/CALLSITE-CHANGES.md` has the two small diffs that go with them, in
`precheckinstall.nf` and `annotatebacterialassembly.nf`. Both follow from the
same change: `Pfam-A.hmm` now lives in the TIGER `db/` directory and is read
in place, so the module no longer takes it as an input, nothing is moved per
task, and `maxForks 1` can go. clonetiger keeps only its two downloads — the
`gcc ... aragorn1.1.6.c` compile, the `tiger.patch2` application and the
`sed` pass over `bin/*.pl` are all gone, since no Perl is run.

## Layout

| Module | Replaces |
|---|---|
| `seqio` | FASTA/GFF IO |
| `external` | every external binary call |
| `intervals` | bedtools |
| `annotate` | prokka + `tater.pl` + `dom_to_gff.pl` |
| `mobility` | `integrase_finder.pl`, `tater.pl::CollectGff` |
| `trna`, `tmrna`, `rfam`, `rfind`, `tfind` | `trna.pl`, `tmrna.pl`, `rfam.pl`, `rfind.pl`, `tfind.pl` |
| `introns` | `introns.pl` |
| `stats` | `relAbun.pl`, `dnaStats.pl` |
| `islander` | `island_finder.pl` |
| `core`, `tiger`, `merge` | `tigercore.pl`, `tiger.pl`, `merge.pl` |
| `resolve` | `resolve.pl` |
| `typing_stage` | `typing.pl`, `ice.pl`, `phage.pl`, `gff2fa.pl`, `splitFa.pl`, `makejobs.pl` |
| `report` | the bash loop in the nf module |
| `pipeline`, `cli` | `islander.pl`, `tiger.pl` orchestration |

## Requirements

Python 3.10+, no Python dependencies. External tools: ARAGORN >= 1.2.36,
tRNAscan-SE 2.x, Infernal, HMMER 3.x, BLAST+, pftools (`pfscan`, for the Xer
check). Data: the TIGER 2.1 `db/` directory and Pfam-A 25.0.
