#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# diagnostics/test_screen_merge.sh -- proves that the window-explosion bug of
# Stage 1 pilot job 26260483 is fixed in src/screen_contigs.py.
#
# It generates a MOCK minimap2 PAF that reproduces the pilot's pathology on a
# 3.03 Gbp haplotype (same contig naming, same three hit classes as the log):
#
#   * 15 "noise" contigs with 200 sub-2 kb asm20 hits each -> 3,000 spurious
#     hits, each of which used to become its own ~2 Mb window
#   * 5 large contigs with 2 sparse rDNA arrays each (8 x 44,838 bp hits spaced
#     400 kb) -> every hit was > merge_gap from the next, so each got its own
#     +/-1 Mb window and the windows overlapped massively
#   * 40 short contigs (< 1 Mb) with 1-3 genuine units -> windows clipped to the
#     contig (these are what the Truncated classification needs)
#
# It then runs the ORIGINAL implementation (git HEAD:src/screen_contigs.py) and
# the CURRENT one on the same PAF and asserts that
#   * windows collapse from thousands (>>100 % of the genome) to <= 50 windows
#     covering <= 65 Mb (~2 % of the genome),
#   * no two windows of one contig overlap,
#   * every hit that survives the 2 kb filter lies inside one window.
#
# Usage:  bash scripts/diagnostics/test_screen_merge.sh
#         (writes logs/test_screen_merge.txt, cleans tmp/screen_test)
# ---------------------------------------------------------------------------
set -euo pipefail
PROJECT="$(cd "$(dirname "$0")/../.." && pwd)"
PY="${PY:-python3}"
WORK="$PROJECT/tmp/screen_test"
LOG="$PROJECT/logs/test_screen_merge.txt"

mkdir -p "$PROJECT/logs" "$WORK"
exec > >(tee "$LOG") 2>&1
trap 'rm -rf "$WORK"' EXIT

echo "=================================================================="
echo " src.screen_contigs window-merge regression (pilot job 26260483)"
echo " host: $(hostname)   date: $(date -u)"
echo "=================================================================="

echo
echo "== 1. generating the mock .fai + overlapping PAF =="
"$PY" - "$WORK" <<'PY'
import random
import sys
from pathlib import Path

work = Path(sys.argv[1])
random.seed(20261203)          # deterministic fixture

SAMPLE = "HG00097#1#"
UNIT_ALN = 44_838              # canonical 45S repeat length
NOISE_ALN = 1_500              # < MIN_ALN_LEN (2 kb) -> must be filtered

contigs: list[tuple[str, int]] = []      # (name, length)
paf: list[str] = []


def add_hit(contig: str, start: int, aln: int) -> None:
    # PAF: q name, q len, q start, q end, strand, t name, t len, t start,
    #      t end, n match, aln block len, mapq
    paf.append(
        "\t".join(
            [contig, "1000000", str(start), str(start + aln), "+", "KY962518_ROT",
             "44838", "0", str(aln), str(aln - 60), str(aln), "60"]
        )
    )


# --- 5 large contigs: 2 sparse rDNA arrays + 300 scattered noise hits ------
# The pilot's explosion came from hits that were 200 kb - 2 Mb apart: close
# enough that +/-1 Mb padding overlapped, far enough that merge_gap (200 kb)
# did NOT cluster them. Reproduced here exactly.
for index, length in enumerate((251_561_931, 242_754_100, 201_300_970, 182_940_928, 160_240_943)):
    name = f"{SAMPLE}CM09406{index}.1"
    contigs.append((name, length))
    for array in range(2):
        array_start = 5_000_000 + array * 40_000_000 + index * 1_000_000
        for unit in range(6):                     # 6 units, 400 kb apart
            add_hit(name, array_start + unit * 400_000, UNIT_ALN)
    for _ in range(300):                          # sub-2 kb k-mer noise
        add_hit(name, random.randrange(1_000, length - 3_000), NOISE_ALN)

# --- 40 short contigs with 1-3 genuine units ------------------------------
for index in range(40):
    name = f"{SAMPLE}JBIRDD02{index:06d}.1"
    length = 60_000 + index * 21_000              # 60 kb .. 879 kb
    contigs.append((name, length))
    for unit in range(1 + index % 3):
        start = 5_000 + unit * 45_000
        if start + UNIT_ALN <= length:
            add_hit(name, start, UNIT_ALN)

random.shuffle(paf)                              # PAF order is arbitrary
(work / "mock.fai").write_text(
    "".join(f"{name}\t{length}\t0\t60\t61\n" for name, length in contigs)
)

(work / "mock.paf").write_text("\n".join(paf) + "\n")

genome = sum(length for _, length in contigs)
kept = sum(1 for line in paf if int(line.split("\t")[10]) >= 2000)
print(f"  contigs    : {len(contigs)}  ({genome / 1e9:.3f} Gbp)")
print(f"  PAF lines  : {len(paf)}  (alignment block >= 2 kb: {kept})")
PY

# ---------------------------------------------------------------------------
# 2. The ORIGINAL implementation, straight out of git HEAD
# ---------------------------------------------------------------------------
echo
echo "== 2. running the ORIGINAL src/screen_contigs.py (git HEAD) =="
mkdir -p "$WORK/old/src"
git -C "$PROJECT" show HEAD:src/screen_contigs.py > "$WORK/old/src/screen_contigs.py"
: > "$WORK/old/src/__init__.py"
cp "$PROJECT/src/fasta_utils.py" "$WORK/old/src/fasta_utils.py"
"$PY" "$WORK/old/src/screen_contigs.py" "$WORK/mock.paf" --fai "$WORK/mock.fai" \
      --out "$WORK/old.windows.bed" --summary "$WORK/old.summary.json" \
      --flank 1000000 > /dev/null
"$PY" - "$WORK/old.summary.json" <<'PY'
import json
import sys

s = json.load(open(sys.argv[1]))
print(f"  hits         : {s['n_hits']} on {s['n_contigs_with_hits']} contigs")
print(f"  windows      : {s['n_windows']}")
print(f"  window bp    : {s['window_bp'] / 1e6:.1f} Mb "
      f"({100 * s['window_fraction']:.1f} % of the genome)")
PY

# ---------------------------------------------------------------------------
# 3. The CURRENT implementation
# ---------------------------------------------------------------------------
echo
echo "== 3. running the FIXED src/screen_contigs.py (min-aln-len 2000 + merge) =="
PYTHONPATH="$PROJECT" "$PY" -m src.screen_contigs "$WORK/mock.paf" --fai "$WORK/mock.fai" \
      --out "$WORK/new.windows.bed" --summary "$WORK/new.summary.json" \
      --ids "$WORK/new.window_ids.txt" --flank 1000000 > /dev/null
head -8 "$WORK/new.windows.bed"
echo "  ..."
"$PY" - "$WORK/new.summary.json" <<'PY'
import json
import sys

s = json.load(open(sys.argv[1]))
print(f"  hits (>=2 kb): {s['n_hits']} on {s['n_contigs_with_hits']} contigs")
print(f"  clusters     : {s['n_clusters']}")
print(f"  windows      : {s['n_windows']}")
print(f"  window bp    : {s['window_bp'] / 1e6:.1f} Mb "
      f"({100 * s['window_fraction']:.2f} % of the genome)")
PY


# ---------------------------------------------------------------------------
# 4. Assertions
# ---------------------------------------------------------------------------
echo
echo "== 4. assertions =="
PYTHONPATH="$PROJECT" "$PY" - "$WORK" <<'PY'
import json
import sys
from pathlib import Path

from src.screen_contigs import MIN_ALN_LEN, parse_paf, read_fai_lengths

work = Path(sys.argv[1])
old = json.load(open(work / "old.summary.json"))
new = json.load(open(work / "new.summary.json"))
lengths = read_fai_lengths(work / "mock.fai")
genome_bp = sum(lengths.values())


def windows(path):
    rows = []
    for line in path.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.split("\t")
        rows.append((f[0], int(f[1]), int(f[2]), f[3], int(f[5])))
    return rows


old_windows = windows(work / "old.windows.bed")
new_windows = windows(work / "new.windows.bed")

print(f"  BEFORE : {len(old_windows):5d} windows, {old['window_bp'] / 1e6:8.1f} Mb "
      f"({100 * old['window_fraction']:6.1f} % of genome)  <- job 26260483")
print(f"  AFTER  : {len(new_windows):5d} windows, {new['window_bp'] / 1e6:8.1f} Mb "
      f"({100 * new['window_fraction']:6.2f} % of genome)")

assert len(old_windows) > 1_000, f"mock did not reproduce the explosion: {len(old_windows)}"
assert old["window_bp"] > 2 * genome_bp, old["window_bp"]
assert len(new_windows) <= 50, f"expected <= 50 windows, got {len(new_windows)}"
assert new["window_bp"] <= 65_000_000, new["window_bp"]
assert new["window_bp"] * 20 < old["window_bp"], (
    f"reduction is not decisive: {old['window_bp']} -> {new['window_bp']}"
)

by_contig: dict[str, list[tuple[int, int]]] = {}
for contig, start, end, _wid, _n in new_windows:
    by_contig.setdefault(contig, []).append((start, end))
for contig, intervals in by_contig.items():
    intervals.sort()
    for left, right in zip(intervals, intervals[1:]):
        assert left[1] < right[0], f"overlapping windows on {contig}: {left} vs {right}"
print(f"  OK: no overlapping windows on any of the {len(by_contig)} windowed contigs")

ids = [row[3] for row in new_windows]
assert len(ids) == len(set(ids)), "duplicate window_id"
for contig, start, end, wid, _n in new_windows:
    assert wid == f"{contig}:{start + 1}-{end}", (wid, contig, start, end)
assert (work / "new.window_ids.txt").read_text().split() == ids
print("  OK: window_id == faidx region (1-based inclusive), unique, --ids matches")

hits = parse_paf(work / "mock.paf")
n_hits = 0
for contig, contig_hits in hits.items():
    intervals = by_contig.get(contig, [])
    for hit in contig_hits:
        n_hits += 1
        covering = sum(1 for s, e in intervals if s <= hit.q_start and hit.q_end <= e)
        assert covering >= 1, f"hit {contig}:{hit.q_start}-{hit.q_end} not covered"
print(f"  OK: all {n_hits} hits >= {MIN_ALN_LEN} bp are covered by a window")
print("  ALL ASSERTIONS PASSED")
PY

echo
echo "== done: $LOG =="
