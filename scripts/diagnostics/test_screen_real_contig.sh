#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# diagnostics/test_screen_real_contig.sh -- re-screen ONE real pilot contig with
# the ORIGINAL and the FIXED src/screen_contigs.py, on real minimap2 output.
#
# Default target: HG00097#1#JBIRDD010000049.1 (129.9 Mb) -- the contig that got
# 47 overlapping ~2 Mb windows in pilot job 26260483. Only this single contig is
# extracted from the bgzf assembly with `samtools faidx` (random access, ~1 s),
# so nothing heavy runs on the login node.
#
# Usage:
#   bash scripts/diagnostics/test_screen_real_contig.sh
#   CONTIG='HG00097#1#CM094060.1' bash scripts/diagnostics/test_screen_real_contig.sh
#   (writes logs/screen_real_contig.txt, cleans tmp/screen_real)
# ---------------------------------------------------------------------------
set -euo pipefail
PROJECT="$(cd "$(dirname "$0")/../.." && pwd)"
PY="${PY:-python3}"
CONTIG="${CONTIG:-HG00097#1#JBIRDD010000049.1}"
ASM="${ASM:-/storage/brno2/home/patrik-chupac/diploma/data/assembly/HG00097_hap1_hprc_r2_v1.0.1.fa.gz}"
MINIMAP2="${MINIMAP2:-/storage/brno2/home/patrik-chupac/miniconda3/envs/pv269/bin/minimap2}"
SAMTOOLS="${SAMTOOLS:-/storage/brno2/home/patrik-chupac/miniconda3/bin/samtools}"
REF="$PROJECT/.envs/andro/lib/python3.14/site-packages/andro/ref/KY962518-ROT.fa"
WORK="$PROJECT/tmp/screen_real"
LOG="$PROJECT/logs/screen_real_contig.txt"

mkdir -p "$PROJECT/logs" "$WORK/old/src"
exec > >(tee "$LOG") 2>&1
trap 'rm -rf "$WORK"' EXIT

echo "=================================================================="
echo " real-data screen regression on one pilot contig"
echo " contig: $CONTIG"
echo " host  : $(hostname)   date: $(date -u)"
echo "=================================================================="

echo
echo "== 1. extract the contig from the bgzf assembly (random access) =="
"$SAMTOOLS" faidx "$ASM" "$CONTIG" > "$WORK/contig.fa" 2>/dev/null
grep -F "$CONTIG" "${ASM}.fai" > "$WORK/contig.fa.fai"
"$PY" - "$WORK/contig.fa.fai" <<'PY'
import sys
from pathlib import Path

name, length = Path(sys.argv[1]).read_text().split("\t")[:2]
print(f"  {name}  {int(length) / 1e6:.1f} Mb")
PY

echo
echo "== 2. minimap2 -x asm20 -N 200 -p 0.1 (same flags as the pilot) =="
"$MINIMAP2" -x asm20 -N 200 -p 0.1 -t 2 "$REF" "$WORK/contig.fa" > "$WORK/contig.paf"
echo "  PAF lines: $(wc -l < "$WORK/contig.paf")"

echo
echo "== 3. ORIGINAL src/screen_contigs.py (git HEAD, min-aln-len 1000) =="
git -C "$PROJECT" show HEAD:src/screen_contigs.py > "$WORK/old/src/screen_contigs.py"
: > "$WORK/old/src/__init__.py"
cp "$PROJECT/src/fasta_utils.py" "$WORK/old/src/fasta_utils.py"
"$PY" "$WORK/old/src/screen_contigs.py" "$WORK/contig.paf" --fai "$WORK/contig.fa.fai" \
      --out "$WORK/old.windows.bed" --summary "$WORK/old.summary.json" \
      --flank 1000000 > /dev/null
"$PY" - "$WORK/old.summary.json" <<'PY'
import json
import sys

s = json.load(open(sys.argv[1]))
print(f"  hits         : {s['n_hits']}")
print(f"  windows      : {s['n_windows']}")
print(f"  window bp    : {s['window_bp'] / 1e6:.1f} Mb "
      f"({100 * s['window_fraction']:.1f} % of the contig)")
PY

echo
echo "== 4. FIXED src/screen_contigs.py (min-aln-len 2000 + merge) =="
PYTHONPATH="$PROJECT" "$PY" -m src.screen_contigs "$WORK/contig.paf" --fai "$WORK/contig.fa.fai" \
      --out "$WORK/new.windows.bed" --summary "$WORK/new.summary.json" \
      --ids "$WORK/new.window_ids.txt" --flank 1000000 > /dev/null
cat "$WORK/new.windows.bed"
"$PY" - "$WORK/new.summary.json" <<'PY'
import json
import sys

s = json.load(open(sys.argv[1]))
print(f"  hits (>=2 kb): {s['n_hits']}")
print(f"  clusters     : {s['n_clusters']}")
print(f"  windows      : {s['n_windows']}")
print(f"  window bp    : {s['window_bp'] / 1e6:.1f} Mb "
      f"({100 * s['window_fraction']:.2f} % of the contig)")
PY

echo
echo "== 5. assertions =="
PYTHONPATH="$PROJECT" "$PY" - "$WORK" <<'PY'
import json
import sys
from pathlib import Path


def windows(path):
    rows = []
    for line in Path(path).read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.split("\t")
        rows.append((f[0], int(f[1]), int(f[2])))
    return rows


work = Path(sys.argv[1])
old = json.load(open(work / "old.summary.json"))
new = json.load(open(work / "new.summary.json"))
old_windows = windows(work / "old.windows.bed")
new_windows = windows(work / "new.windows.bed")

print(f"  BEFORE : {len(old_windows):4d} windows, {old['window_bp'] / 1e6:7.1f} Mb "
      f"({100 * old['window_fraction']:6.1f} %)")
print(f"  AFTER  : {len(new_windows):4d} windows, {new['window_bp'] / 1e6:7.1f} Mb "
      f"({100 * new['window_fraction']:6.2f} %)")

intervals = sorted((start, end) for _c, start, end in new_windows)
for left, right in zip(intervals, intervals[1:]):
    assert left[1] <= right[0], f"overlapping windows: {left} vs {right}"
print("  OK: the emitted windows are non-overlapping")
assert new["window_bp"] <= old["window_bp"], "the fix made the input larger"
assert len(new_windows) <= max(1, len(old_windows)), "window count did not drop"
print("  ALL ASSERTIONS PASSED")
PY

echo
echo "== done: $LOG =="
