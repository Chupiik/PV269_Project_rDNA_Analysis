#!/usr/bin/env python3
"""Validate the completed Stage 2 test batch before the full 462-haplotype array.

The 5-task Stage 2 batch leaves ``results/bed/<sample>_<hap>.done`` markers behind.
Before spending ~9 h of cluster time on the full ``#PBS -J 1-462`` array, this
lightweight script re-derives every coordinate from the raw BEDs and proves the
three things that would silently corrupt Stage 3 if they were wrong:

1. **Contig bounds & deduplication** -- every ``RDNA`` and ``45S`` row is lifted
   to full-contig coordinates with :func:`src.coords.window_bed_to_contig`
   (Rule 3) and checked against the assembly ``.fai``
   (``0 <= start < end <= contig_len``).  Reverse-pass rows are lifted with
   ``strand="-"`` (Rule 1 inside the window).  No two intervals of the same
   feature may overlap within ``.fwd.bed`` / ``.rev.bed`` or between them.
2. **Sequence round-trip** -- up to 3 forward (``+``) and 3 reverse (``-``)
   full-length ``RDNA`` units are sliced from the original ``.fa.gz`` with
   ``samtools faidx`` into ``tmp/`` and aligned to the canonical
   ``KY962518-ROT`` unit with ``minimap2 -x asm5``.  A correct lift gives a
   ~44.8 kb alignment on the expected strand.  An absent ``.rev.bed`` means zero
   reverse units (Rule 4), so the reverse round-trip is *skipped*, not failed.
3. **45S spacing & biological summary** -- a per-haplotype table with
   ``sample_id``, ``hap``, cohort (``hap1/hap2`` vs ``pat/mat``), total ``+`` /
   ``-`` units, rDNA-positive contigs and median / IQR of consecutive ``45S``
   anchor spacings (:func:`src.coords.anchor_spacings`, Rule 2b).

The full report is written to ``logs/validate_stage2_test.txt`` and echoed to
stdout.  Exit status ``0`` only if every check passes; a skipped reverse
round-trip (0 reverse units) is not a failure.

Usage
-----
    cd /storage/brno2/home/patrik-chupac/PV269/Project
    python3 scripts/diagnostics/validate_stage2_test.py
    python3 scripts/diagnostics/validate_stage2_test.py --no-roundtrip
    python3 scripts/diagnostics/validate_stage2_test.py --bed-dir results/bed

Read-only with respect to the HPRC data dir; the only writes are under
``Project/logs/`` and ``Project/tmp/`` (the project workspace boundary).
"""

from __future__ import annotations

import argparse
import csv
import datetime as _dt
import os
import shutil
import statistics
import subprocess
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

if __package__ in (None, ""):  # `python3 scripts/diagnostics/validate_stage2_test.py`
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from src import config  # type: ignore[no-redef]
    from src.build_batch_tasks import MARKER_COLUMNS  # type: ignore[no-redef]
    from src.coords import (  # type: ignore[no-redef]
        anchor_spacings,
        parse_window_name,
        window_bed_to_contig,
    )
else:  # pragma: no cover - imported as a module
    from src import config
    from src.build_batch_tasks import MARKER_COLUMNS
    from src.coords import anchor_spacings, parse_window_name, window_bed_to_contig

#: BED feature column values that carry array geometry (one row per repeat unit).
RDNA_FEATURE = "RDNA"
S45_FEATURE = "45S"
FEATURES = (RDNA_FEATURE, S45_FEATURE)

#: ``batch_tasks.tsv`` cohort vocabulary -> human label requested in the report.
COHORT_LABEL = {"hap_style": "hap1/hap2", "pat_mat_style": "pat/mat"}

#: A round-trip alignment must reach this MAPQ to be trusted.
MAPQ_MIN = 30
#: Fraction of the sliced query the alignment must cover (near full length).
MIN_QUERY_COVERAGE = 0.90
#: Maximum number of examples of each problem kept for the report.
MAX_EXAMPLES = 5

@dataclass(frozen=True)
class BedInterval:
    """One ``RDNA`` / ``45S`` row, lifted to full-contig 0-based half-open coords."""

    tag: str
    feature: str
    source: str  # "fwd" (forward pass) or "rev" (reverse-complement pass)
    chrom: str  # the raw ``contig:start-end`` window name from the BED
    contig: str
    start: int
    end: int

    @property
    def length(self) -> int:
        """Interval length in bp (``end - start``)."""
        return self.end - self.start


@dataclass
class HaplotypeCheck:
    """Everything gathered for one completed haplotype (one ``.done`` marker)."""

    tag: str
    sample_id: str
    hap: str
    cohort: str
    path: Path
    fai_path: Path
    marker: dict[str, str] | None = None
    intervals: list[BedInterval] = field(default_factory=list)
    bounds_issues: list[str] = field(default_factory=list)  # out-of-contig / unparsable
    overlap_issues: list[str] = field(default_factory=list)  # overlapping pairs
    overlap_counts: dict[str, int] = field(default_factory=dict)
    exact_duplicates: int = 0
    parse_errors: int = 0
    fwd_rdna: int = 0
    rev_rdna: int = 0
    rdna_contigs: int = 0
    spacings: list[int] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)  # fatal problems

    @property
    def cohort_label(self) -> str:
        """``hap_style`` -> ``hap1/hap2``; ``pat_mat_style`` -> ``pat/mat``."""
        return COHORT_LABEL.get(self.cohort, self.cohort or "?")

    @property
    def ok(self) -> bool:
        """True if no fatal error, no bounds violation and no overlap was found."""
        return not (self.errors or self.bounds_issues or self.overlap_issues)


@dataclass
class RoundTripResult:
    """Outcome of slicing one interval from the assembly and mapping it to KY962518."""

    tag: str
    source: str
    contig: str
    start: int
    end: int
    expected_strand: str
    slice_path: str
    slice_len: int = 0
    observed_strand: str | None = None
    aln_block_len: int | None = None
    query_span: int | None = None
    target_span: int | None = None
    n_match: int | None = None
    mapq: int | None = None
    checks: dict[str, bool] = field(default_factory=dict)
    note: str = ""

    @property
    def ok(self) -> bool:
        """True only if every individual check passed."""
        return bool(self.checks) and all(self.checks.values()) and not self.note

# --------------------------------------------------------------------------- #
# I/O helpers
# --------------------------------------------------------------------------- #
def read_fai(path: Path) -> dict[str, int]:
    """Read a ``.fai`` index into ``{contig_name: length_bp}``."""
    lengths: dict[str, int] = {}
    with open(path) as handle:
        for line in handle:
            if not line.strip():
                continue
            name, length = line.split("\t")[:2]
            lengths[name] = int(length)
    return lengths


def read_marker(path: Path) -> dict[str, str] | None:
    """Read a ``.done`` marker (header line + data line) into a dict.

    Returns ``None`` when the file is absent/empty/malformed.  The header is
    checked against ``src.build_batch_tasks.MARKER_COLUMNS`` so the column
    contract is enforced instead of assumed.
    """
    if not path.is_file() or path.stat().st_size == 0:
        return None
    lines = [line for line in path.read_text().splitlines() if line.strip()]
    if len(lines) < 2:
        return None
    header = lines[0].split("\t")
    values = lines[-1].split("\t")
    if len(values) != len(header):
        return None
    marker = dict(zip(header, values))
    if set(header) != set(MARKER_COLUMNS):
        return None
    return marker


def load_tasks(path: Path) -> dict[str, dict[str, str]]:
    """Read ``results/qc/batch_tasks.tsv`` into ``{tag: row}`` (for path/cohort)."""
    with open(path, newline="") as handle:
        return {row["tag"]: row for row in csv.DictReader(handle, delimiter="\t")}


def read_bed_rows(path: Path) -> list[tuple[str, int, int, str]]:
    """Return ``(chrom, start, end, feature)`` for every ``RDNA``/``45S`` row."""
    rows: list[tuple[str, int, int, str]] = []
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 4 or fields[3] not in FEATURES:
                continue
            rows.append((fields[0], int(fields[1]), int(fields[2]), fields[3]))
    return rows


def find_done_tags(bed_dir: Path) -> list[str]:
    """Sorted tags of every ``results/bed/*.done`` marker (completed haplotypes)."""
    return sorted(path.stem for path in bed_dir.glob("*.done"))


def _require_tool(name: str, path: str) -> tuple[str | None, str | None]:
    """Resolve a tool to an executable absolute path; return ``(path, error)``."""
    candidate = path
    if not (os.path.isabs(candidate) and os.path.isfile(candidate) and os.access(candidate, os.X_OK)):
        found = shutil.which(name)
        if found:
            candidate = found
        else:
            return None, (
                f"{name} not executable (config gave {path!r}); "
                f"set ${name.upper()}_BIN or `module add {name}`"
            )
    return candidate, None

# --------------------------------------------------------------------------- #
# 1. Contig bounds + deduplication
# --------------------------------------------------------------------------- #
def find_overlaps(intervals: list[BedInterval]) -> tuple[dict[str, int], list[str]]:
    """Count overlapping same-feature interval pairs and collect examples.

    Adjacent intervals (``a.end == b.start``) are allowed -- that is how tandem
    units tile.  A pair overlaps only when ``start < previous_end``.  Pairs are
    classified as ``within-fwd`` / ``within-rev`` (same pass) or ``fwd-rev``
    (a forward unit and a reverse-complement-pass unit claiming the same bases).
    """
    counts: dict[str, int] = {"within-fwd": 0, "within-rev": 0, "fwd-rev": 0}
    examples: list[str] = []
    groups: dict[tuple[str, str], list[BedInterval]] = defaultdict(list)
    for interval in intervals:
        groups[(interval.feature, interval.contig)].append(interval)

    for (feature, contig), group in sorted(groups.items()):
        group.sort(key=lambda iv: (iv.start, iv.end))
        active: list[BedInterval] = []
        for current in group:
            active = [a for a in active if a.end > current.start]
            for other in active:
                kind = f"within-{current.source}" if other.source == current.source else "fwd-rev"
                counts[kind] = counts.get(kind, 0) + 1
                if len(examples) < MAX_EXAMPLES:
                    examples.append(
                        f"{feature} {kind} on {contig}: "
                        f"{other.source} {other.start}-{other.end} vs "
                        f"{current.source} {current.start}-{current.end}"
                    )
            active.append(current)
    return counts, examples


def lift_bed(check: HaplotypeCheck, bed_dir: Path, lengths: dict[str, int]) -> None:
    """Lift every ``RDNA``/``45S`` row of ``.fwd.bed``/``.rev.bed`` to contig coords.

    Bounds violations and unparsable window names are recorded on ``check`` so a
    single bad row does not abort the whole haplotype.
    """
    for suffix, strand, source in (
        (".fwd.bed", ".", "fwd"),
        (".rev.bed", "-", "rev"),
    ):
        path = bed_dir / f"{check.tag}{suffix}"
        if not path.is_file():
            if source == "fwd":
                check.errors.append(f"missing {path.name}")
            # Absent .rev.bed => 0 reverse units (Rule 4); marker check confirms.
            continue
        for chrom, start, end, feature in read_bed_rows(path):
            try:
                window = parse_window_name(chrom)
            except ValueError as exc:
                check.parse_errors += 1
                check.bounds_issues.append(f"{source} {feature} {chrom}: unparsable window ({exc})")
                continue
            try:
                fwd_start, fwd_end = window_bed_to_contig(chrom, start, end, strand)
            except ValueError as exc:
                check.parse_errors += 1
                check.bounds_issues.append(f"{source} {feature} {chrom}: lift failed ({exc})")
                continue
            contig_len = lengths.get(window.contig)
            if contig_len is None:
                check.bounds_issues.append(
                    f"{source} {feature} {chrom}: contig {window.contig!r} not in .fai"
                )
                continue
            if not (0 <= fwd_start < fwd_end <= contig_len):
                check.bounds_issues.append(
                    f"{source} {feature} {window.contig}: {fwd_start}-{fwd_end} "
                    f"outside 0..{contig_len}"
                )
                continue
            check.intervals.append(
                BedInterval(check.tag, feature, source, chrom, window.contig, fwd_start, fwd_end)
            )

def summarise(check: HaplotypeCheck) -> None:
    """Derive unit counts, rDNA-positive contigs and 45S anchor spacings."""
    check.overlap_counts, check.overlap_issues = find_overlaps(check.intervals)

    duplicates = Counter(
        (iv.feature, iv.source, iv.contig, iv.start, iv.end) for iv in check.intervals
    )
    check.exact_duplicates = sum(n - 1 for n in duplicates.values() if n > 1)

    check.fwd_rdna = sum(
        1 for iv in check.intervals if iv.feature == RDNA_FEATURE and iv.source == "fwd"
    )
    check.rev_rdna = sum(
        1 for iv in check.intervals if iv.feature == RDNA_FEATURE and iv.source == "rev"
    )
    check.rdna_contigs = len({iv.contig for iv in check.intervals if iv.feature == RDNA_FEATURE})

    starts: dict[str, list[int]] = defaultdict(list)
    for iv in check.intervals:
        if iv.feature == S45_FEATURE:
            starts[iv.contig].append(iv.start)
    for contig_starts in starts.values():
        check.spacings.extend(anchor_spacings(contig_starts))


def analyse_haplotype(check: HaplotypeCheck, bed_dir: Path) -> None:
    """Run section 1 + the summary statistics for one completed haplotype."""
    if not check.path.is_file():
        check.errors.append(f"assembly FASTA missing: {check.path}")
        return
    if not check.fai_path.is_file():
        check.errors.append(f".fai missing: {check.fai_path}")
        return
    lengths = read_fai(check.fai_path)

    check.marker = read_marker(bed_dir / f"{check.tag}.done")
    if check.marker is None:
        check.errors.append(f"missing/malformed marker {check.tag}.done")

    lift_bed(check, bed_dir, lengths)
    summarise(check)

    if check.marker is not None:
        marker = check.marker
        for column, observed in (("fwd_units", check.fwd_rdna), ("rev_units", check.rev_rdna)):
            try:
                declared = int(marker.get(column, ""))
            except ValueError:
                check.errors.append(f"marker {column} is not an integer: {marker.get(column)!r}")
                continue
            if declared != observed:
                check.errors.append(
                    f"{column} mismatch: marker={declared} but lifted BED has {observed}"
                )
        if marker.get("task_exit") != "0":
            check.errors.append(f"marker task_exit={marker.get('task_exit')} (not 0)")

# --------------------------------------------------------------------------- #
# 2. Sequence round-trip (samtools faidx -> minimap2 vs KY962518-ROT)
# --------------------------------------------------------------------------- #
def canonical_tolerance() -> int:
    """Allowed deviation (bp) from the canonical 44,838 bp unit."""
    return int(config.UNIT_LEN_TOLERANCE * config.CANONICAL_UNIT_LEN)


def select_roundtrip(
    checks: list[HaplotypeCheck], source: str, k: int
) -> list[tuple[HaplotypeCheck, BedInterval]]:
    """Pick up to ``k`` full-length ``RDNA`` intervals of one pass, spread over haplotypes.

    Only near-canonical units are eligible: a truncated edge unit (~17 kb) would
    legitimately align at ~17 kb and could never satisfy the "~44.8 kb" check.
    Round-robin over haplotypes keeps the (tiny) sample representative.
    """
    tolerance = canonical_tolerance()
    canonical = config.CANONICAL_UNIT_LEN
    pools: dict[str, list[BedInterval]] = {}
    for check in checks:
        candidates = [
            iv
            for iv in check.intervals
            if iv.feature == RDNA_FEATURE
            and iv.source == source
            and abs(iv.length - canonical) <= tolerance
        ]
        if candidates:
            candidates.sort(key=lambda iv: (iv.contig, iv.start))
            pools[check.tag] = candidates

    picked: list[tuple[HaplotypeCheck, BedInterval]] = []
    by_tag = {check.tag: check for check in checks}
    tags = sorted(pools)
    while len(picked) < k and tags:
        for tag in list(tags):
            pool = pools[tag]
            if not pool:
                tags.remove(tag)
                continue
            picked.append((by_tag[tag], pool.pop(0)))
            if len(picked) >= k:
                break
    return picked


def slice_interval(
    samtools: str, fasta: Path, interval: BedInterval, out_path: Path
) -> tuple[int, str]:
    """Slice ``contig:(start+1)-end`` from ``fasta`` into ``out_path`` (bgzf random access)."""
    region = f"{interval.contig}:{interval.start + 1}-{interval.end}"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "wb") as handle:
        result = subprocess.run(
            [samtools, "faidx", str(fasta), region],
            stdout=handle,
            stderr=subprocess.PIPE,
            text=False,
        )
    if result.returncode != 0:
        detail = (result.stderr or b"").decode("utf-8", "replace").strip().splitlines()
        return 0, f"samtools faidx failed (exit={result.returncode}): {detail[-1] if detail else ''}"
    seq_len = 0
    with open(out_path) as handle:
        for line in handle:
            if not line.startswith(">"):
                seq_len += len(line.strip())
    return seq_len, ""


def best_paf(text: str) -> list[str] | None:
    """Return the primary PAF record (highest MAPQ, then largest block)."""
    best: list[str] | None = None
    best_key = (-1, -1)
    for line in text.splitlines():
        if not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) < 12:
            continue
        key = (int(fields[11]), int(fields[10]))  # mapq, block length
        if key > best_key:
            best_key = key
            best = fields
    return best


def roundtrip_interval(
    check: HaplotypeCheck,
    interval: BedInterval,
    index: int,
    *,
    samtools: str,
    minimap2: str,
    reference: Path,
    out_dir: Path,
) -> RoundTripResult:
    """Slice one lifted unit and verify its minimap2 alignment to KY962518-ROT."""
    expected = "+" if interval.source == "fwd" else "-"
    clean_contig = interval.contig.replace("/", "_").replace("#", "_").replace(":", "_")
    slice_path = out_dir / f"{index:02d}_{check.tag}_{interval.source}_{clean_contig}.fa"
    result = RoundTripResult(
        tag=check.tag,
        source=interval.source,
        contig=interval.contig,
        start=interval.start,
        end=interval.end,
        expected_strand=expected,
        slice_path=str(slice_path),
    )

    slice_len, note = slice_interval(samtools, check.path, interval, slice_path)
    result.slice_len = slice_len
    if note:
        result.note = note
        return result
    result.checks["slice_len"] = slice_len == interval.length

    alignment = subprocess.run(
        [minimap2, "-x", "asm5", str(reference), str(slice_path)],
        capture_output=True,
        text=True,
    )
    if alignment.returncode != 0:
        result.note = f"minimap2 failed (exit={alignment.returncode})"
        return result

    paf = best_paf(alignment.stdout)
    result.checks["paf"] = paf is not None
    if paf is None:
        result.note = "no minimap2 alignment to KY962518-ROT"
        return result

    query_len, query_start, query_end = int(paf[1]), int(paf[2]), int(paf[3])
    result.observed_strand = paf[4]
    result.target_span = int(paf[8]) - int(paf[7])
    result.n_match = int(paf[9])
    result.aln_block_len = int(paf[10])
    result.mapq = int(paf[11])
    result.query_span = query_end - query_start

    canonical = config.CANONICAL_UNIT_LEN
    tolerance = canonical_tolerance()
    result.checks["strand"] = result.observed_strand == expected
    result.checks["aln_len"] = abs(result.aln_block_len - canonical) <= tolerance
    result.checks["mapq"] = result.mapq >= MAPQ_MIN
    result.checks["coverage"] = (
        query_len > 0 and result.query_span / query_len >= MIN_QUERY_COVERAGE
    )
    return result

# --------------------------------------------------------------------------- #
# 3. Report formatting
# --------------------------------------------------------------------------- #
def spacing_stats(values: list[int]) -> dict[str, float | int | None] | None:
    """Median and IQR of ``values`` (``statistics.quantiles``, inclusive method)."""
    if not values:
        return None
    if len(values) < 2:
        return {"n": len(values), "median": float(values[0]), "q1": None, "q3": None}
    quartiles = statistics.quantiles(values, n=4, method="inclusive")
    return {
        "n": len(values),
        "median": statistics.median(values),
        "q1": quartiles[0],
        "q3": quartiles[2],
    }


def marker_status(check: HaplotypeCheck) -> str:
    """``match`` / ``MISMATCH`` / ``missing`` for the ``.done`` marker counts."""
    if check.marker is None:
        return "missing"
    try:
        matches = (
            int(check.marker["fwd_units"]) == check.fwd_rdna
            and int(check.marker["rev_units"]) == check.rev_rdna
            and check.marker["task_exit"] == "0"
        )
    except (KeyError, ValueError):
        return "bad"
    return "match" if matches else "MISMATCH"


def render_table(headers: list[str], rows: list[list[str]]) -> str:
    """Render a simple left-aligned, pipe-separated ASCII table."""
    widths = [len(header) for header in headers]
    for row in rows:
        for i, cell in enumerate(row):
            widths[i] = max(widths[i], len(cell))
    line = "+".join("-" * (width + 2) for width in widths)
    out = ["+" + line + "+"]
    out.append("| " + " | ".join(h.ljust(widths[i]) for i, h in enumerate(headers)) + " |")
    out.append("+" + line + "+")
    for row in rows:
        out.append("| " + " | ".join(cell.ljust(widths[i]) for i, cell in enumerate(row)) + " |")
    out.append("+" + line + "+")
    return "\n".join(out)


def section_bounds(checks: list[HaplotypeCheck]) -> list[str]:
    """Section 1: contig-bounds and overlap/dedup table + any issue details."""
    headers = [
        "tag", "sample_id", "hap", "cohort", "fwd(+)", "rev(-)",
        "oob", "ov(fwd)", "ov(rev)", "ov(fwd-rev)", "dup", "marker", "status",
    ]
    rows = []
    for check in checks:
        counts = check.overlap_counts
        status = "PASS" if check.ok and check.exact_duplicates == 0 else "FAIL"
        rows.append([
            check.tag, check.sample_id, check.hap, check.cohort_label,
            str(check.fwd_rdna), str(check.rev_rdna), str(len(check.bounds_issues)),
            str(counts.get("within-fwd", 0)), str(counts.get("within-rev", 0)),
            str(counts.get("fwd-rev", 0)), str(check.exact_duplicates),
            marker_status(check), status,
        ])
    lines = ["== 1. Contig bounds & deduplication (.fwd.bed / .rev.bed) ==", ""]
    lines.append(render_table(headers, rows))

    problems: list[str] = []
    for check in checks:
        if check.errors:
            problems.append(f"  {check.tag}: FATAL: " + "; ".join(check.errors))
        problems.extend(f"  {check.tag}: bounds: {msg}" for msg in check.bounds_issues[:MAX_EXAMPLES])
        problems.extend(f"  {check.tag}: overlap: {msg}" for msg in check.overlap_issues[:MAX_EXAMPLES])
    lines.append("")
    if problems:
        lines.append("Issues:")
        lines.extend(problems)
    else:
        lines.append("No out-of-bounds intervals, no overlaps, no duplicates; markers match BEDs.")
    return lines


def section_roundtrip(roundtrips: list[RoundTripResult], notes: dict[str, str]) -> list[str]:
    """Section 2: per-interval slice -> minimap2 verification table."""
    lines = [
        "== 2. Sequence round-trip: samtools faidx -> minimap2 -x asm5 vs KY962518-ROT ==",
        "",
    ]
    if not roundtrips:
        lines.append("  No round-trip performed.")
        lines.extend(f"  {key}: {value}" for key, value in notes.items())
        return lines

    headers = [
        "#", "tag", "pass", "strand exp/obs", "contig", "region",
        "slice bp", "aln bp", "mapq", "checks", "result",
    ]
    rows = []
    for index, result in enumerate(roundtrips, start=1):
        region = f"{result.start + 1}-{result.end}"
        failed = [name for name, passed in result.checks.items() if not passed]
        detail = result.note or ("ok" if not failed else "fail: " + ", ".join(failed))
        rows.append([
            str(index), result.tag, result.source,
            f"{result.expected_strand}/{result.observed_strand or '-'}",
            result.contig, region, str(result.slice_len),
            str(result.aln_block_len if result.aln_block_len is not None else "-"),
            str(result.mapq if result.mapq is not None else "-"),
            detail, "PASS" if result.ok else "FAIL",
        ])
    lines.append(render_table(headers, rows))
    lines.append("")
    lines.append("A correct lift gives ~44.8 kb on the expected strand (+ forward, - reverse pass).")
    lines.extend(f"  {key}: {value}" for key, value in notes.items())
    return lines


def section_summary(checks: list[HaplotypeCheck]) -> list[str]:
    """Section 3: per-haplotype unit counts, rDNA-positive contigs, 45S spacing."""
    headers = [
        "sample_id", "hap", "cohort", "+ units", "- units",
        "rDNA+ contigs", "45S spacings n", "median bp", "IQR bp",
    ]
    rows = []
    for check in checks:
        stats = spacing_stats(check.spacings)
        if stats is None:
            n, median, iqr = "0", "n/a", "n/a"
        else:
            n = str(stats["n"])
            median = f"{float(stats['median']):.1f}"
            iqr = (
                f"[{float(stats['q1']):.1f}, {float(stats['q3']):.1f}]"
                if stats["q1"] is not None else "n/a"
            )
        rows.append([
            check.sample_id, check.hap, check.cohort_label,
            str(check.fwd_rdna), str(check.rev_rdna), str(check.rdna_contigs),
            n, median, iqr,
        ])
    return ["== 3. 45S spacing & biological summary ==", "", render_table(headers, rows)]

def build_report(
    checks: list[HaplotypeCheck],
    roundtrips: list[RoundTripResult],
    notes: dict[str, str],
    meta: dict[str, object],
) -> tuple[str, bool]:
    """Assemble the full text report and compute the overall PASS/FAIL verdict."""
    stamp = _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    tags = ", ".join(check.tag for check in checks) or "(none)"
    lines = [
        "=" * 78,
        " Stage 2 test batch -- pre-array validation",
        "=" * 78,
        f" date (UTC)        : {stamp}",
        f" host              : {meta['host']}",
        f" project           : {meta['project']}",
        f" bed dir           : {meta['bed_dir']}",
        f" task table        : {meta['tasks']}",
        f" completed (.done) : {len(checks)} -> {tags}",
        " contig lengths    : each assembly's <fasta>.fa.gz.fai",
        f" reference         : {meta['reference']}",
        f" samtools          : {meta['samtools'] or '(unavailable)'}",
        f" minimap2          : {meta['minimap2'] or '(unavailable)'}",
        "",
    ]
    lines.extend(section_bounds(checks))
    lines.append("")
    lines.extend(section_roundtrip(roundtrips, notes))
    lines.append("")
    lines.extend(section_summary(checks))
    lines.append("")

    bounds_ok = bool(checks) and all(
        check.ok and check.exact_duplicates == 0 for check in checks
    )
    if roundtrips:
        roundtrip_ok = all(result.ok for result in roundtrips)
        roundtrip_text = "PASS" if roundtrip_ok else "FAIL"
    else:
        roundtrip_ok = bool(meta["roundtrip_ok"])
        if meta["roundtrip_enabled"]:
            roundtrip_text = "PASS (no eligible units)" if roundtrip_ok else "FAIL"
        else:
            roundtrip_text = "SKIPPED (--no-roundtrip)"
    overall = bounds_ok and roundtrip_ok and bool(meta["roundtrip_ok"])

    lines.extend([
        "=" * 78,
        f" OVERALL: {'PASS' if overall else 'FAIL'}",
        f"   contig bounds & dedup : {'PASS' if bounds_ok else 'FAIL'}",
        f"   sequence round-trip   : {roundtrip_text}",
        "=" * 78,
    ])
    return "\n".join(lines) + "\n", overall

def run_roundtrips(
    checks: list[HaplotypeCheck], per_strand: int
) -> tuple[list[RoundTripResult], dict[str, str], dict[str, str], bool]:
    """Resolve tools and run the forward/reverse round-trips.

    Returns ``(results, notes, tools, ok)`` where ``ok`` is False only when the
    round-trip was requested but the toolchain is unavailable (which must fail
    the run, unlike a legitimately empty reverse set).
    """
    notes: dict[str, str] = {}
    samtools, samtools_error = _require_tool("samtools", config.SAMTOOLS_BIN)
    minimap2, minimap2_error = _require_tool("minimap2", config.MINIMAP2_BIN)
    reference = Path(config.ANDRO_REFERENCE)
    tools = {
        "samtools": samtools or "",
        "minimap2": minimap2 or "",
        "reference": str(reference),
    }

    errors = [error for error in (samtools_error, minimap2_error) if error]
    if not reference.is_file():
        errors.append(f"reference missing: {reference}")
    if errors:
        notes["roundtrip"] = "SKIPPED (unavailable): " + "; ".join(errors)
        return [], notes, tools, False

    out_dir = config.TMP_DIR / "validate_stage2_roundtrip"
    out_dir.mkdir(parents=True, exist_ok=True)
    for stale in out_dir.glob("*.fa"):
        stale.unlink()

    results: list[RoundTripResult] = []
    index = 0
    for source in ("fwd", "rev"):
        picked = select_roundtrip(checks, source, per_strand)
        if not picked:
            notes[f"{source} pass"] = (
                f"skipped: 0 full-length {source}-pass RDNA units available "
                "(absent .rev.bed => 0 reverse units, Rule 4)"
            )
            continue
        for check, interval in picked:
            index += 1
            print(
                f"  round-trip [{index}] {check.tag} {source} "
                f"{interval.contig}:{interval.start + 1}-{interval.end}",
                file=sys.stderr,
                flush=True,
            )
            results.append(
                roundtrip_interval(
                    check,
                    interval,
                    index,
                    samtools=samtools,  # type: ignore[arg-type]
                    minimap2=minimap2,  # type: ignore[arg-type]
                    reference=reference,
                    out_dir=out_dir,
                )
            )
    notes["slices"] = f"written to {out_dir}"
    return results, notes, tools, True


def main(argv: list[str] | None = None) -> int:
    """CLI entry point: discover markers, run all checks, write + print the report."""
    parser = argparse.ArgumentParser(
        description="Validate the completed Stage 2 test batch before the full array."
    )
    parser.add_argument("--bed-dir", type=Path, default=config.BED_DIR,
                        help=f"directory of BEDs/.done markers (default: {config.BED_DIR})")
    parser.add_argument("--tasks", type=Path, default=config.QC_DIR / "batch_tasks.tsv",
                        help="Stage 2 task table (default: results/qc/batch_tasks.tsv)")
    parser.add_argument("--out", type=Path,
                        default=config.LOGS_DIR / "validate_stage2_test.txt",
                        help="report path (default: logs/validate_stage2_test.txt)")
    parser.add_argument("--no-roundtrip", action="store_true",
                        help="skip the samtools/minimap2 sequence round-trip")
    parser.add_argument("--roundtrip-per-strand", type=int, default=3, metavar="K",
                        help="max forward and reverse intervals to round-trip (default: 3)")
    args = parser.parse_args(argv)

    tags = find_done_tags(args.bed_dir)
    if not tags:
        print(f"WARNING: no .done markers found in {args.bed_dir}", file=sys.stderr)

    tasks: dict[str, dict[str, str]] = {}
    if args.tasks.is_file():
        tasks = load_tasks(args.tasks)
    else:
        print(f"WARNING: task table missing: {args.tasks}", file=sys.stderr)

    checks: list[HaplotypeCheck] = []
    for tag in tags:
        row = tasks.get(tag)
        if row is None:
            check = HaplotypeCheck(tag=tag, sample_id="?", hap="?", cohort="",
                                   path=Path(""), fai_path=Path(""))
            check.errors.append(f"tag not in {args.tasks.name}")
            checks.append(check)
            continue
        path = Path(row["path"])
        check = HaplotypeCheck(
            tag=tag,
            sample_id=row["sample_id"],
            hap=row["hap"],
            cohort=row.get("cohort", ""),
            path=path,
            fai_path=Path(str(path) + ".fai"),
        )
        print(f"checking {tag} ...", file=sys.stderr, flush=True)
        analyse_haplotype(check, args.bed_dir)
        checks.append(check)

    if args.no_roundtrip:
        roundtrips: list[RoundTripResult] = []
        notes = {"roundtrip": "skipped: --no-roundtrip"}
        tools = {"samtools": "", "minimap2": "", "reference": str(config.ANDRO_REFERENCE)}
        roundtrip_ok, roundtrip_enabled = True, False
    else:
        roundtrips, notes, tools, roundtrip_ok = run_roundtrips(
            checks, max(0, args.roundtrip_per_strand)
        )
        roundtrip_enabled = True

    meta: dict[str, object] = {
        "host": os.uname().nodename,
        "project": str(config.PROJECT_DIR),
        "bed_dir": str(args.bed_dir),
        "tasks": str(args.tasks),
        "reference": tools["reference"],
        "samtools": tools["samtools"],
        "minimap2": tools["minimap2"],
        "roundtrip_enabled": roundtrip_enabled,
        "roundtrip_ok": roundtrip_ok,
    }
    report, overall = build_report(checks, roundtrips, notes, meta)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(report)
    print(report)
    print(f"[written] {args.out}", file=sys.stderr)
    return 0 if overall else 1


if __name__ == "__main__":
    raise SystemExit(main())

