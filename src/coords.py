"""Coordinate algebra for merging ``andro`` output (Stage 3/4 rules).

Two rules are encoded here, both learned empirically (see memory-bank):

Rule 1 -- RC-to-forward conversion
    ``andro`` BED coordinates from a reverse-complemented FASTA are in the RC
    frame. Mapping them back to forward contig coordinates requires the contig
    length ``L`` from the assembly ``.fai``::

        fwd_start = L - rc_end
        fwd_end   = L - rc_start

Rule 2 -- true tandem unit length
    In a tandem array ``andro`` truncates the internal ``RDNA`` intervals at the
    end of ``45S`` when the inter-unit ``IGS`` rows degenerate, and stretches
    ``end`` through the IGS only for the last unit. Measured on a 3x synthetic
    array of the canonical unit::

        RDNA  0..17,075    RDNA  44,838..61,913    RDNA  89,676..134,514

    ``end - start`` is therefore only correct for the **final** unit. For
    internal units the repeat length must come from adjacent start spacing::

        unit_len[i] = start[i + 1] - start[i]

    Use :func:`unit_lengths` rather than ``end - start``.

Rule 2b -- why the spacing must be measured on 45S anchors, not on RDNA starts
    The extension described above happens at the array edge in the *annotated*
    frame. After converting a reverse-complement pass back to forward
    coordinates (Rule 1) the mirrored array is traversed in the opposite
    direction, so the stretched interval is the one with the **smallest** start.
    Verified on the same 3-unit array: the RC pass returns (RC frame)

        0..44,838   72,601..89,676   117,439..134,514

    which converts to forward ``0..44,838 / 72,601..89,676 / 117,439..134,514``.
    Naive start spacing there is ``[72,601, 44,838, 17,075]`` -- wrong. The
    ``45S`` interval, however, is precisely bounded in both orientations: the
    converted 45S starts are ``27,763 / 72,601 / 117,439``, whose consecutive
    differences are ``[44,838, 44,838]`` -- correct.

    => Always measure repeat spacing on **45S anchor starts**
    (:func:`anchor_spacings`); the ``RDNA`` intervals are only trustworthy for
    the edge unit of the pass that produced them.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

from .config import CANONICAL_UNIT_LEN, UNIT_LEN_TOLERANCE

#: Units whose start-to-start spacing exceeds this are treated as separate arrays.
MAX_TANDEM_SPACING = 3 * CANONICAL_UNIT_LEN


@dataclass(frozen=True)
class UnitLength:
    """One repeat unit with its measured length and how that length was derived."""

    unit_index: int
    start: int
    end: int
    length: int
    method: str  # "next_start" (internal/true) or "end_minus_start" (final/edge)
    array_index: int = 0

    @property
    def deviation(self) -> int:
        """Signed difference from the canonical 44,838 bp unit."""
        return self.length - CANONICAL_UNIT_LEN

    @property
    def is_canonical(self) -> bool:
        """True if the length is within ``UNIT_LEN_TOLERANCE`` of canonical."""
        return abs(self.deviation) <= UNIT_LEN_TOLERANCE * CANONICAL_UNIT_LEN

    @property
    def length_is_reliable(self) -> bool:
        """``end_minus_start`` on a contig-edge unit may be truncated."""
        return self.method == "next_start"


def rc_interval_to_forward(start: int, end: int, contig_len: int) -> tuple[int, int]:
    """Convert a BED interval from the RC frame to forward-contig coordinates.

    >>> rc_interval_to_forward(100, 250, 1000)
    (750, 900)
    """
    if contig_len < 0:
        raise ValueError(f"contig_len must be >= 0, got {contig_len}")
    if not 0 <= start <= end <= contig_len:
        raise ValueError(
            f"interval {start}-{end} outside contig of length {contig_len}"
        )
    return contig_len - end, contig_len - start


def split_arrays(
    starts: list[int], ends: list[int], max_spacing: int = MAX_TANDEM_SPACING
) -> list[int]:
    """Assign an array index to each unit row, splitting on large start gaps."""
    if len(starts) != len(ends):
        raise ValueError("starts and ends must have the same length")
    array_ids: list[int] = []
    current = 0
    for i in range(len(starts)):
        if i and starts[i] - starts[i - 1] > max_spacing:
            current += 1
        array_ids.append(current)
    return array_ids


def unit_lengths(
    starts: list[int],
    ends: list[int],
    max_spacing: int = MAX_TANDEM_SPACING,
) -> list[UnitLength]:
    """Derive per-unit repeat lengths using Rule 2.

    ``starts``/``ends`` are the ``RDNA`` BED intervals of one contig, sorted by
    start. Internal units use ``start[i+1] - start[i]``; the final unit of each
    array falls back to ``end - start`` (flagged as less reliable).

    >>> u = unit_lengths([0, 44838, 89676], [17075, 61913, 134514])
    >>> [x.length for x in u]
    [44838, 44838, 44838]
    >>> [x.method for x in u]
    ['next_start', 'next_start', 'end_minus_start']
    """
    if len(starts) != len(ends):
        raise ValueError("starts and ends must have the same length")
    if not starts:
        return []

    array_ids = split_arrays(starts, ends, max_spacing)
    units: list[UnitLength] = []
    for i, (start, end) in enumerate(zip(starts, ends)):
        last_in_array = (i == len(starts) - 1) or (array_ids[i + 1] != array_ids[i])
        if last_in_array:
            units.append(
                UnitLength(i, start, end, end - start, "end_minus_start", array_ids[i])
            )
        else:
            units.append(
                UnitLength(
                    i, start, end, starts[i + 1] - start, "next_start", array_ids[i]
                )
            )
    return units


def array_span(starts: list[int], ends: list[int]) -> int:
    """Length of the spanned array region (first start .. last end)."""
    if not starts:
        return 0
    return max(ends) - min(starts)


def anchor_spacings(anchor_starts: Sequence[int]) -> list[int]:
    """Consecutive distances between 45S anchor starts = true repeat lengths.

    Orientation-agnostic (Rule 2b): the same value is obtained whether the array
    was annotated in the forward or in the reverse-complement frame, because the
    ``45S`` interval is precisely delimited in both.

    >>> anchor_spacings([27763, 72601, 117439])
    [44838, 44838]
    """
    ordered = sorted(anchor_starts)
    return [b - a for a, b in zip(ordered, ordered[1:])]


def canonical_fraction(lengths: Sequence[int]) -> float:
    """Fraction of repeat lengths within ``UNIT_LEN_TOLERANCE`` of canonical."""
    if not lengths:
        return 0.0
    limit = UNIT_LEN_TOLERANCE * CANONICAL_UNIT_LEN
    return sum(1 for value in lengths if abs(value - CANONICAL_UNIT_LEN) <= limit) / len(lengths)


def _self_test() -> int:
    """Minimal regression test for both rules (run: ``python3 -m src.coords``)."""
    # ---- Rule 1: RC -> forward -------------------------------------------
    assert rc_interval_to_forward(0, 100, 1000) == (900, 1000)
    assert rc_interval_to_forward(900, 1000, 1000) == (0, 100)
    assert rc_interval_to_forward(400, 600, 1000) == (400, 600)  # symmetric centre
    # Round-trip: applying the transform twice restores the original interval.
    for start, end, length in [(0, 17_075, 134_514), (44_838, 61_913, 134_514)]:
        fwd = rc_interval_to_forward(start, end, length)
        assert rc_interval_to_forward(fwd[0], fwd[1], length) == (start, end)

    # ---- Rule 2: tandem unit lengths ------------------------------------
    units = unit_lengths([0, 44_838, 89_676], [17_075, 61_913, 134_514])
    assert [u.length for u in units] == [44_838, 44_838, 44_838], units
    assert [u.method for u in units] == ["next_start", "next_start", "end_minus_start"]
    assert all(u.is_canonical for u in units)
    # What the naive end-start would have produced for an internal unit:
    assert units[0].end - units[0].start == 17_075

    # Two separate arrays on one contig -> two "final" (edge) units.
    units2 = unit_lengths(
        [0, 44_838, 500_000, 544_838], [17_075, 61_913, 517_075, 561_913]
    )
    assert [u.array_index for u in units2] == [0, 0, 1, 1]
    assert [u.method for u in units2] == [
        "next_start",
        "end_minus_start",
        "next_start",
        "end_minus_start",
    ]
    assert array_span([0, 44_838], [17_075, 61_913]) == 61_913

    # ---- Rule 2b: the RC asymmetry found by the dry run -------------------
    # RC pass intervals converted to forward coordinates (L = 134,514):
    rc_rdna = [(0, 44_838), (72_601, 89_676), (117_439, 134_514)]
    naive = [u.length for u in unit_lengths([s for s, _ in rc_rdna], [e for _, e in rc_rdna])]
    assert naive == [72_601, 44_838, 17_075], naive      # documented trap
    # Converted 45S anchors give the correct, orientation-independent spacing:
    rc_45s_starts = [27_763, 72_601, 117_439]
    assert anchor_spacings(rc_45s_starts) == [44_838, 44_838]
    # ...and the forward pass agrees:
    assert anchor_spacings([3_744, 48_582, 93_420]) == [44_838, 44_838]
    assert canonical_fraction([44_838, 44_838, 44_000]) == 1.0
    assert canonical_fraction([]) == 0.0

    # ---- Guard rails -----------------------------------------------------
    for bad in [(10, 5, 100), (-1, 5, 100), (0, 101, 100)]:
        try:
            rc_interval_to_forward(*bad)
        except ValueError:
            pass
        else:  # pragma: no cover
            raise AssertionError(f"expected ValueError for {bad}")

    print("src.coords self-test: all assertions passed")
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(_self_test())
