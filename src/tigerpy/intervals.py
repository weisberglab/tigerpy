"""bedtools-compatible interval operations, in memory.

``tfind.pl``, ``tmrna.pl`` and the nf-core-beav post-processing script all shell
out to ``intersectBed``/``bedtools intersect``.  Re-implementing the handful of
modes they use removes a runtime dependency and, more usefully, removes the
repeated process spawning and temp-file shuffling.

Coordinates follow the GFF convention used by the callers: 1-based, inclusive
on both ends.  bedtools itself is 0-based half-open, so overlap lengths are
computed the way bedtools reports them for BED-converted GFF input.
"""

from __future__ import annotations

from typing import Callable, Iterable, Sequence, TypeVar

T = TypeVar("T")


def _span(item, start_key, end_key) -> tuple[int, int]:
    return (getattr(item, start_key), getattr(item, end_key))


def overlap_length(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    """Overlapping bases of two inclusive intervals (0 when disjoint)."""
    return max(0, min(a_end, b_end) - max(a_start, b_start) + 1)


def passes_fraction(
    a_start: int,
    a_end: int,
    b_start: int,
    b_end: int,
    *,
    f: float = 1e-9,
    F: float | None = None,
    either: bool = False,
) -> int:
    """Return the overlap length if it satisfies bedtools' -f/-F/-e rules.

    ``f`` is the minimum fraction of A that must be covered, ``F`` the minimum
    fraction of B.  With ``either`` (bedtools ``-e``) satisfying one of the two
    is enough; otherwise both must hold.
    """
    length = overlap_length(a_start, a_end, b_start, b_end)
    if length <= 0:
        return 0
    a_len = a_end - a_start + 1
    b_len = b_end - b_start + 1
    a_ok = length >= f * a_len
    b_ok = True if F is None else length >= F * b_len
    ok = (a_ok or b_ok) if (either and F is not None) else (a_ok and b_ok)
    return length if ok else 0


class IntervalIndex:
    """Grouped, sorted intervals with a linear-scan query.

    Genomes here have at most a few thousand features per contig, so a sorted
    list per (chromosome, strand) is faster in practice than a tree and much
    easier to verify against bedtools.
    """

    def __init__(
        self,
        items: Iterable[T],
        *,
        chrom: Callable[[T], str],
        start: Callable[[T], int],
        end: Callable[[T], int],
        strand: Callable[[T], str] | None = None,
    ):
        self._chrom, self._start, self._end, self._strand = chrom, start, end, strand
        self._groups: dict[tuple[str, str], list[T]] = {}
        for item in items:
            key = (chrom(item), strand(item) if strand else "")
            self._groups.setdefault(key, []).append(item)
        for group in self._groups.values():
            group.sort(key=lambda it: (start(it), end(it)))

    def hits(
        self,
        item,
        *,
        chrom: str,
        start: int,
        end: int,
        strand: str | None = None,
        f: float = 1e-9,
        F: float | None = None,
        either: bool = False,
    ) -> list[tuple[T, int]]:
        keys = [(chrom, strand if strand is not None else "")]
        if strand is None and self._strand is not None:
            keys = [k for k in self._groups if k[0] == chrom]
        out: list[tuple[T, int]] = []
        for key in keys:
            for other in self._groups.get(key, ()):
                length = passes_fraction(
                    start,
                    end,
                    self._start(other),
                    self._end(other),
                    f=f,
                    F=F,
                    either=either,
                )
                if length:
                    out.append((other, length))
        return out


def intersect(
    a: Sequence[T],
    b: Sequence[T],
    *,
    chrom: Callable[[T], str],
    start: Callable[[T], int],
    end: Callable[[T], int],
    strand: Callable[[T], str] | None = None,
    same_strand: bool = False,
    f: float = 1e-9,
    F: float | None = None,
    either: bool = False,
) -> list[tuple[T, T, int]]:
    """bedtools ``intersect -wo``: every overlapping (a, b, bases) triple."""
    index = IntervalIndex(
        b, chrom=chrom, start=start, end=end, strand=strand if same_strand else None
    )
    out: list[tuple[T, T, int]] = []
    for item in a:
        for other, length in index.hits(
            item,
            chrom=chrom(item),
            start=start(item),
            end=end(item),
            strand=strand(item) if (same_strand and strand) else None,
            f=f,
            F=F,
            either=either,
        ):
            out.append((item, other, length))
    return out


def subtract_overlapping(
    a: Sequence[T],
    b: Sequence[T],
    *,
    chrom: Callable[[T], str],
    start: Callable[[T], int],
    end: Callable[[T], int],
) -> list[T]:
    """bedtools ``intersect -v``: A entries with no overlap in B."""
    index = IntervalIndex(b, chrom=chrom, start=start, end=end)
    keep: list[T] = []
    for item in a:
        if not index.hits(
            item, chrom=chrom(item), start=start(item), end=end(item)
        ):
            keep.append(item)
    return keep
