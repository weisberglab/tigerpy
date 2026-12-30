"""tigerpy: a Python rewrite of TIGER 2.1.

TIGER finds integrative genetic elements -- ICEs, prophages and IMEs -- in
bacterial genomes, by two independent routes that are reconciled at the end:

* **Islander** spots a tRNA that an integrase has split in two.
* **TIGER** compares the genome against references that lack the element,
  and reads the integration site off the divergence point.

The stage modules mirror the Perl scripts they replace; see each module's
docstring for what it ports and where it deliberately differs.
"""

__version__ = "0.1.0"

__all__ = [
    "annotate", "cli", "core", "external", "intervals", "introns", "islander",
    "merge", "mobility", "pipeline", "report", "resolve", "rfam", "rfind",
    "seqio", "stats", "tfind", "tiger", "tmrna", "trna", "typing_stage",
]
