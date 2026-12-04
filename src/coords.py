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

Rule 3 -- window frame to contig frame (why window offsets must be added back)
    Stage 2 never annotates a whole assembly.  Only rDNA-positive windows are
    extracted, with::

        samtools faidx -r window_ids.txt asm.fa.gz > windows.fa

    ``samtools`` renames every extracted record to the region string
    ``<contig>:<win_start>-<win_end>``, **1-based and inclusive**, so ``andro``
    reports that string as its ``chrom`` column and the feature coordinates it
    writes are **window-local**.  Recovering true full-contig 0-based BED
    coordinates therefore needs both the window offset and the window length
    (:func:`window_bed_to_contig`)::

        win_len   = win_end - win_start + 1        # from the header, 1-based
        win_start0 = win_start - 1                 # 0-based offset

        forward pass : fwd_start = win_start0 + local_start
                       fwd_end   = win_start0 + local_end

        RC pass      : fwd_start = win_start0 + (win_len - local_end)
                       fwd_end   = win_start0 + (win_len - local_start)

    Note that this is Rule 1 applied *inside* the window, then shifted by
    ``win_start0``.  A window covering the whole contig (``win_start0 == 0``,
    ``win_len == L``) reduces exactly to Rule 1, which is asserted in the
    self-test.

    > Why the ``+1`` matters: Stage 1 pilot job 26260483 produced headers such as
    > ``HG00097#1#CM094072.1:1134717-3288327`` for the window whose BED interval
    > is ``1134716-3288327``.  Treating ``1134717`` as 0-based shifts every
    > coordinate by one base; treating ``win_len`` as ``end - start`` shifts
    > reverse-strand coordinates by one base in the other direction.

Rule 4 -- an absent ``.rev.bed`` means ZERO reverse units, not a failed task
    ``publish()`` in ``scripts/01_pilot_andro.pbs`` / ``scripts/02_andro_array.pbs``
    skips 0-byte files, and ``andro`` exits ``0`` having written nothing when a
    pass finds no unit at all (verified: the RC pass of ``HG00097_hap1`` produced
    a 0-byte ``.rev.bed`` with ``exit=0``, i.e. 0 reverse-orientation units).
    Therefore::

        .fwd.bed present + .rev.bed absent + exit code 0  =>  rev_units = 0
        .fwd.bed absent  (and no .done marker)            =>  task FAILED

    The Stage 2 ``<sample>_<hap>.done`` marker records ``fwd_units`` and
    ``rev_units`` explicitly, so downstream code never has to guess.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Sequence

from .config import CANONICAL_UNIT_LEN, UNIT_LEN_TOLERANCE

#: Units whose start-to-start spacing exceeds this are treated as separate arrays.
MAX_TANDEM_SPACING = 3 * CANONICAL_UNIT_LEN

#: ``<contig>:<start>-<end>`` (1-based, inclusive) -- the header that
#: ``samtools faidx -r`` gives an extracted window, and therefore the ``chrom``
#: value ``andro`` writes for every feature inside that window.  Parsed from the
#: right, so contig names containing ``:`` cannot break it.
_WINDOW_NAME_RE = re.compile(r"^(?P<contig>.+):(?P<start>[0-9]+)-(?P<end>[0-9]+)$")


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


@dataclass(frozen=True)
class WindowRef:
    """A screened annotation window, parsed from its ``samtools faidx`` header.

    ``chrom`` is the string ``andro`` reports for features of this window, e.g.
    ``HG00097#1#CM094072.1:1134717-3288327`` (1-based, inclusive).  Both
    endpoints are stored 0-based here so that the arithmetic is a plain shift.
    """

    contig: str
    #: 0-based, inclusive start of the window on the full contig.
    win_start: int
    #: 0-based, exclusive end of the window on the full contig.
    win_end: int

    @property
    def win_len(self) -> int:
        """Window length in bp (``faidx_end - faidx_start + 1``)."""
        return self.win_end - self.win_start

    @property
    def region(self) -> str:
        """The ``contig:start-end`` region string, 1-based inclusive (round trip)."""
        return f"{self.contig}:{self.win_start + 1}-{self.win_end}"


def parse_window_name(name: str) -> WindowRef:
    """Parse ``<contig>:<start>-<end>`` (1-based, inclusive) into a :class:`WindowRef`.

    >>> ref = parse_window_name("HG00097#1#CM094072.1:1134717-3288327")
    >>> ref.contig, ref.win_start, ref.win_end, ref.win_len
    ('HG00097#1#CM094072.1', 1134716, 3288327, 2153611)
    >>> ref.region
    'HG00097#1#CM094072.1:1134717-3288327'
    """
    match = _WINDOW_NAME_RE.match(name.strip())
    if not match:
        raise ValueError(
            f"not a '<contig>:<start>-<end>' faidx window name: {name!r} "
            "(expected the header samtools faidx -r writes for a --ids region)"
        )
    start_1based = int(match["start"])
    end_1based = int(match["end"])
    if start_1based < 1:
        raise ValueError(f"window start must be >= 1 (1-based): {name!r}")
    if end_1based < start_1based:
        raise ValueError(f"window end < start: {name!r}")
    return WindowRef(match["contig"], start_1based - 1, end_1based)


def window_bed_to_contig(
    chrom: str,
    start: int,
    end: int,
    strand: str = "+",
    *,
    contig_len: int | None = None,
) -> tuple[int, int]:
    """Map a **window-local** BED interval back to full-contig 0-based coordinates.

    ``andro`` was run on a multi-record FASTA extracted with
    ``samtools faidx -r``, so ``chrom`` is ``contig:win_start-win_end`` (1-based,
    inclusive) and ``start``/``end`` are offsets inside that window.  This
    implements Rule 3:

    * ``strand="+"`` (or ``"."``, which is what ``andro`` writes): the interval
      is simply shifted by the window offset.
    * ``strand="-"``: the interval came from the reverse-complement pass, so it is
      mirrored inside the window first (Rule 1 with ``L = win_len``) and then
      shifted.

    >>> window_bed_to_contig("ctg:1001-2000", 10, 20)
    (1010, 1020)
    >>> window_bed_to_contig("ctg:1001-2000", 10, 20, "-")
    (1980, 1990)

    Args:
        chrom: BED ``chrom`` value, i.e. the ``contig:start-end`` faidx header.
        start: window-local BED start (0-based, inclusive).
        end: window-local BED end (0-based, exclusive).
        strand: ``"+"``/``"."`` for the forward pass, ``"-"`` for the RC pass.
        contig_len: optional contig length from the assembly ``.fai``; when
            given, the result is validated against it.

    Returns:
        ``(fwd_start, fwd_end)``, 0-based half-open on the full contig.
    """
    ref = parse_window_name(chrom)
    if start < 0 or end < start:
        raise ValueError(f"invalid interval {start}-{end} in window {chrom!r}")
    if end > ref.win_len:
        raise ValueError(
            f"interval {start}-{end} exceeds the window length {ref.win_len} "
            f"of {chrom!r}"
        )

    if strand in ("+", "."):
        local_start, local_end = start, end
    elif strand == "-":
        local_start, local_end = ref.win_len - end, ref.win_len - start
    else:
        raise ValueError(f"strand must be '+', '-' or '.', got {strand!r}")

    fwd_start = ref.win_start + local_start
    fwd_end = ref.win_start + local_end
    if contig_len is not None and not 0 <= fwd_start <= fwd_end <= contig_len:
        raise ValueError(
            f"mapped interval {fwd_start}-{fwd_end} outside contig "
            f"{ref.contig!r} of length {contig_len}"
        )
    return fwd_start, fwd_end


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

    # ---- Rule 3: window frame -> contig frame ----------------------------
    # Real header from pilot job 26260483 (window BED 1134716-3288327).
    ref = parse_window_name("HG00097#1#CM094072.1:1134717-3288327")
    assert ref.contig == "HG00097#1#CM094072.1"
    assert (ref.win_start, ref.win_end) == (1_134_716, 3_288_327)
    assert ref.win_len == 3_288_327 - 1_134_717 + 1 == 2_153_611
    assert ref.region == "HG00097#1#CM094072.1:1134717-3288327"   # round trip

    # First RDNA row of that window (local 1601684-1645864) -> contig coordinates
    assert window_bed_to_contig(ref.region, 1_601_684, 1_645_864) == (
        2_736_400,
        2_780_580,
    )
    assert window_bed_to_contig(ref.region, 0, 0) == (1_134_716, 1_134_716)

    # Reverse-complement pass: the interval is mirrored inside the window first.
    rc_start, rc_end = 100, 200
    assert window_bed_to_contig(ref.region, rc_start, rc_end, "-") == (
        ref.win_start + ref.win_len - rc_end,
        ref.win_start + ref.win_len - rc_start,
    )
    assert window_bed_to_contig(ref.region, rc_start, rc_end, "-") == (3_288_127, 3_288_227)
    # and the mirror image of the mirror image is the forward interval
    mirrored = window_bed_to_contig(ref.region, rc_start, rc_end, "-")
    assert (mirrored[1] - mirrored[0]) == (rc_end - rc_start)

    # A window spanning the whole contig must reduce EXACTLY to Rule 1.
    whole = f"ctg:1-{134_514}"
    for start, end in [(0, 17_075), (44_838, 61_913), (117_439, 134_514)]:
        assert window_bed_to_contig(whole, start, end, "-") == rc_interval_to_forward(
            start, end, 134_514
        )
        assert window_bed_to_contig(whole, start, end) == (start, end)
    # ...and `andro` writes strand "." for the forward pass.
    assert window_bed_to_contig(whole, 10, 20, ".") == (10, 20)

    # Offset windows: the same local interval in two windows lands 1 Mb apart.
    left = window_bed_to_contig("ctg:1-3000000", 1_000_000, 1_044_838)
    right = window_bed_to_contig("ctg:1000001-4000000", 1_000_000, 1_044_838)
    assert left == (1_000_000, 1_044_838)
    assert right == (2_000_000, 2_044_838)
    assert right[0] - left[0] == 1_000_000

    # contig_len validation (from the assembly .fai) is optional but enforced
    assert window_bed_to_contig(ref.region, 0, 10, contig_len=3_288_327) == (
        1_134_716,
        1_134_726,
    )

    # ---- Guard rails -----------------------------------------------------
    for bad in [(10, 5, 100), (-1, 5, 100), (0, 101, 100)]:
        try:
            rc_interval_to_forward(*bad)
        except ValueError:
            pass
        else:  # pragma: no cover
            raise AssertionError(f"expected ValueError for {bad}")

    for bad_name in ("ctg", "ctg:abc-def", "ctg:100-", "ctg:0-100", "ctg:200-100"):
        try:
            parse_window_name(bad_name)
        except ValueError:
            pass
        else:  # pragma: no cover
            raise AssertionError(f"expected ValueError for window name {bad_name!r}")

    for bad_args in [
        (ref.region, -1, 10, "+"),
        (ref.region, 50, 10, "+"),
        (ref.region, 0, ref.win_len + 1, "+"),
        (ref.region, 0, 10, "?"),
    ]:
        try:
            window_bed_to_contig(*bad_args)
        except ValueError:
            pass
        else:  # pragma: no cover
            raise AssertionError(f"expected ValueError for {bad_args}")

    try:
        window_bed_to_contig(ref.region, 0, 10, contig_len=1_000)
    except ValueError:
        pass
    else:  # pragma: no cover
        raise AssertionError("expected ValueError for an out-of-contig window")

    print("src.coords self-test: all assertions passed")
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(_self_test())
