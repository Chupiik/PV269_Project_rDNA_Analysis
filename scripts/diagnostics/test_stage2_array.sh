#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# diagnostics/test_stage2_array.sh -- LOCAL end-to-end test of
# scripts/02_andro_array.pbs WITHOUT the cluster and WITHOUT a 0.9 GB genome.
#
# It builds two tiny bgzf assemblies (random access needs .fai + .gzi, exactly
# like the HPRC release) and a two-row task table, then runs the array script
# twice per task with PBS_JOBID set (so it takes the real, non-dry-run path):
#
#   task 1  two contigs: a 3x tandem array forward AND the same array
#           reverse-complemented  ->  fwd_units=3, rev_units=3, both BEDs published
#   task 2  one contig, forward array only
#           ->  fwd_units=3, rev_units=0 and NO .rev.bed (Rule 4: publish() skips
#               0-byte files, andro exits 0 when it finds no unit) -- the second
#               run of each task must hit the idempotent .done skip
#
# Asserted: unit counts in the BEDs, the .done marker columns (fwd_units,
# rev_units, n_windows, task_exit), the per-step timing table, the screening
# JSON, published file names, and the "already done -> exit 0" behaviour.
#
# Usage:  bash scripts/diagnostics/test_stage2_array.sh
#         (writes logs/test_stage2_array.txt, cleans tmp/stage2_test)
# ---------------------------------------------------------------------------
set -euo pipefail
PROJECT="$(cd "$(dirname "$0")/../.." && pwd)"
PY="$PROJECT/.envs/andro/bin/python"
WORK="$PROJECT/tmp/stage2_test"
LOG="$PROJECT/logs/test_stage2_array.txt"

export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$PROJECT/logs" "$WORK/bed" "$WORK/qc/batch" "$WORK/scratch"
exec > >(tee "$LOG") 2>&1
trap 'rm -rf "$WORK"' EXIT

echo "=================================================================="
echo " Stage 2 array script -- local end-to-end test (synthetic input)"
echo " host: $(hostname)   date: $(date -u)"
echo "=================================================================="

echo
echo "== 1. building synthetic bgzf assemblies + task table =="
"$PY" - "$WORK" "$PROJECT" <<'PY'
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, ".")
from src.build_batch_tasks import COLUMNS  # noqa: E402

work = Path(sys.argv[1])
project = Path(sys.argv[2])
REF = project / ".envs/andro/lib/python3.14/site-packages/andro/ref/KY962518-ROT.fa"
BGZIP = "/storage/brno2/home/patrik-chupac/miniconda3/bin/bgzip"
SAMTOOLS = "/storage/brno2/home/patrik-chupac/miniconda3/bin/samtools"

sys.path.insert(0, str(project))
from src.fasta_utils import iter_fasta, revcomp  # noqa: E402

unit = next(iter_fasta(REF))[1]
array = unit * 3                      # 134,514 bp tandem array


def wrap(seq: bytes, width: int = 60) -> bytes:
    return b"\n".join(seq[i:i + width] for i in range(0, len(seq), width)) + b"\n"


def build(name: str, records: list[tuple[str, bytes]]) -> Path:
    plain = work / f"{name}.fa"
    plain.write_bytes(b"".join(b">" + n.encode() + b"\n" + wrap(s) for n, s in records))
    gz = work / f"{name}.fa.gz"
    subprocess.run(f"{BGZIP} -c '{plain}' > '{gz}'", shell=True, check=True)
    subprocess.run(f"{SAMTOOLS} faidx '{gz}' 2>/dev/null", shell=True, check=True)
    plain.unlink()
    assert (work / f"{name}.fa.gz.fai").is_file(), "missing .fai"
    assert (work / f"{name}.fa.gz.gzi").is_file(), "missing .gzi"
    print(f"  {gz.name}: {len(records)} contig(s) x {len(array)} bp (+ .fai/.gzi)")
    return gz


fwd_only = build("synth_fwd", [("synth_fwd", array)])
both = build("synth_both", [("synth_fwd", array), ("synth_rev", revcomp(array))])

rows = [
    {"task_id": "1", "sample_id": "TEST_BOTH", "hap": "hap1", "tag": "TEST_BOTH_hap1",
     "path": str(both), "cohort": "hap_style", "superpopulation": "EUR",
     "population_abbreviation": "GBR", "size_gb": "0.000", "total_bp": str(2 * len(array)),
     "n_contigs": "2"},
    {"task_id": "2", "sample_id": "TEST_FWD", "hap": "hap2", "tag": "TEST_FWD_hap2",
     "path": str(fwd_only), "cohort": "hap_style", "superpopulation": "EAS",
     "population_abbreviation": "CHB", "size_gb": "0.000", "total_bp": str(len(array)),
     "n_contigs": "1"},
]
table = work / "tasks.tsv"
table.write_text(
    "\t".join(COLUMNS) + "\n"
    + "".join("\t".join(row[c] for c in COLUMNS) + "\n" for row in rows)
)
print(f"  task table: {table.name} ({len(rows)} tasks)")
PY


echo
echo "== 2. running the array script for both tasks (PBS_JOBID forced) =="
run_task() {  # run_task <task_id> [extra env assignments...]
    local task_id="$1"; shift
    env PBS_JOBID="TESTARRAY[$task_id]" TASK_ID="$task_id" \
        TASKS="$WORK/tasks.tsv" BEDDIR="$WORK/bed" BATCHDIR="$WORK/qc/batch" \
        FAILED_TSV="$WORK/qc/batch_failed.tsv" SCRATCHDIR="$WORK/scratch" \
        NCPUS=1 "$@" \
        bash "$PROJECT/scripts/02_andro_array.pbs"
}

run_task 1
run_task 2

echo
echo "== 3. assertions on markers, BEDs, timing and Rule 4 =="
"$PY" - "$WORK" <<'PY'
import json
import sys
from pathlib import Path

sys.path.insert(0, ".")
from src.build_batch_tasks import MARKER_COLUMNS
from src.coords import parse_window_name, window_bed_to_contig

work = Path(sys.argv[1])
bed_dir, batch_dir = work / "bed", work / "qc" / "batch"


def read_marker_at(directory: Path, tag: str) -> dict[str, str] | None:
    """Read ``<directory>/<tag>.done`` (header line + data line)."""
    path = directory / f"{tag}.done"
    if not path.is_file():
        return None
    lines = [line for line in path.read_text().splitlines() if line.strip()]
    if len(lines) < 2:
        return None
    return dict(zip(MARKER_COLUMNS, lines[-1].split("\t")))


def units(path: Path, feature: str = "RDNA") -> list[tuple[str, int, int]]:
    rows = []
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        f = line.split("\t")
        if f[3] == feature:
            rows.append((f[0], int(f[1]), int(f[2])))
    return rows


# ---- task 1: forward + reverse-complement arrays ------------------------
marker = read_marker_at(bed_dir, "TEST_BOTH_hap1")
assert marker is not None, "task 1 wrote no .done marker"
print(f"  task 1 marker: fwd={marker['fwd_units']} rev={marker['rev_units']} "
      f"windows={marker['n_windows']} exit={marker['task_exit']}")
assert set(marker) == set(MARKER_COLUMNS), sorted(set(MARKER_COLUMNS) ^ set(marker))
assert marker["task_exit"] == "0"
assert marker["fwd_units"] == "3" and marker["rev_units"] == "3", marker
assert marker["n_windows"] == "2", marker["n_windows"]

fwd_bed = bed_dir / "TEST_BOTH_hap1.fwd.bed"
rev_bed = bed_dir / "TEST_BOTH_hap1.rev.bed"
assert fwd_bed.is_file() and rev_bed.is_file(), "BEDs were not published"
fwd_units, rev_units = units(fwd_bed), units(rev_bed)
assert len(fwd_units) == 3 and {u[0] for u in fwd_units} == {"synth_fwd:1-134514"}, fwd_units
assert len(rev_units) == 3, rev_units
assert {u[0] for u in rev_units} == {"synth_rev:1-134514"}, rev_units
print(f"  task 1 BEDs: fwd 3 units on {sorted({u[0] for u in fwd_units})}, "
      f"rev 3 units on {sorted({u[0] for u in rev_units})}")

# the `chrom` column must be the faidx region form that Rule 3 can parse
for chrom, start, end in fwd_units + rev_units:
    ref = parse_window_name(chrom)
    assert ref.win_start == 0 and ref.win_end == 134_514, ref
    assert window_bed_to_contig(chrom, start, end, "+", contig_len=134_514) == (start, end)
print("  task 1 window names parse with src.coords.parse_window_name (Rule 3 OK)")

timing = batch_dir / "TEST_BOTH_hap1.timing.tsv"
steps = [line.split("\t")[2] for line in timing.read_text().splitlines()[1:] if line]
print(f"  task 1 timing rows: {steps}")
for required in ("stage_copy", "screen_minimap2", "screen_windows", "extract_windows",
                 "andro_forward", "revcomp", "andro_reverse"):
    assert required in steps, f"missing timing row: {required}"
screen = json.loads((batch_dir / "TEST_BOTH_hap1.screen.json").read_text())
print(f"  task 1 screen: {screen['n_windows']} window(s), {screen['window_bp']} bp, "
      f"{screen['n_hits']} hits")
assert screen["n_windows"] == 2 and screen["n_hits"] >= 2, screen

# ---- task 2: no reverse units -> no .rev.bed at all (Rule 4) ------------
marker2 = read_marker_at(bed_dir, "TEST_FWD_hap2")
assert marker2 is not None, "task 2 wrote no .done marker"
print(f"  task 2 marker: fwd={marker2['fwd_units']} rev={marker2['rev_units']} "
      f"windows={marker2['n_windows']} exit={marker2['task_exit']}")
assert marker2["fwd_units"] == "3" and marker2["rev_units"] == "0", marker2
assert marker2["rev_bed_bytes"] == "0", marker2
assert not (bed_dir / "TEST_FWD_hap2.rev.bed").exists(), "0-byte .rev.bed must NOT be published"
assert (bed_dir / "TEST_FWD_hap2.fwd.bed").is_file()
print("  task 2: absent .rev.bed + exit=0 => rev_units=0 (Rule 4 verified end-to-end)")

failed = sorted(p.name for p in batch_dir.glob("*.failed"))
assert not failed, f"unexpected failure markers: {failed}"
assert not (work / "qc" / "batch_failed.tsv").exists()
print("  no failure markers written")
print("  ALL ASSERTIONS PASSED")
PY

echo
echo "== 4. idempotent rerun: the task must skip and exit 0 =="
before=$(cat "$WORK/bed/TEST_BOTH_hap1.done")
run_task 1
after=$(cat "$WORK/bed/TEST_BOTH_hap1.done")
[ "$before" = "$after" ] || { echo "ERROR: rerun rewrote the .done marker" >&2; exit 1; }
echo "  .done marker unchanged after the rerun -> idempotent skip works"

echo
echo "== done: $LOG =="
