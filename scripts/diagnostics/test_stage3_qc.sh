#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# diagnostics/test_stage3_qc.sh -- LOCAL dry-run test of src/qc_and_assign.py
# and scripts/03_map_and_qc.pbs, WITHOUT the cluster, WITHOUT minimap2 and
# WITHOUT writing anything into results/.
#
# Five parts:
#   1. bash -n + py_compile of everything Stage 3 ships
#   2. python3 -m src.qc_and_assign --self-test   (classifier logic, no data)
#   3. end-to-end on a SYNTHETIC fixture: a units_master shard (4 arrays:
#      Complete->chr14, Complete->acrocentric_unassigned, Truncated at the
#      contig end, no CHM13 alignment) + a hand-written PAF whose coordinates
#      are derived from src.config landmarks.  The run must produce the two
#      shards with exactly the expected status/chr verdicts, and --merge
#      (redirected with --out-dir) must produce 4 array rows + all 5 CNV scopes.
#   4. PBS script DRY_RUN: `DRY_RUN=1 TASK_ID=1 bash scripts/03_map_and_qc.pbs`
#      must resolve a real task from results/qc/batch_tasks.tsv and print the
#      plan without running anything (no qsub, no data touched).
#   5. Optional REAL data check: if RDNA_TEST_PAF is set (or a PAF is left in
#      results/qc/array_qc/ or tmp/stage3test/), classify it and print the
#      summary.  This is the only part that needs a real assembly PAF.
#
# Rule 4 is covered explicitly: the fixture tag has NO .rev.bed (sthe classifier
# and the PBS script must both cope with the missing file).
#
# Usage:  bash scripts/diagnostics/test_stage3_qc.sh
#         RDNA_TEST_PAF=tmp/stage3test/HG00097_hap1.paf \
#             bash scripts/diagnostics/test_stage3_qc.sh
#   writes logs/test_stage3_qc.txt, cleans tmp/stage3_test
# ---------------------------------------------------------------------------
set -uo pipefail

PROJECT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$PROJECT" || exit 2
PY="${PY:-python3}"
WORK="$PROJECT/tmp/stage3_test"
LOG="$PROJECT/logs/test_stage3_qc.txt"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

mkdir -p "$PROJECT/logs" "$WORK"
exec > >(tee "$LOG") 2>&1

FAILURES=0
pass() { printf '  [PASS] %s\n' "$*"; }
fail() { printf '  [FAIL] %s\n' "$*"; FAILURES=$((FAILURES + 1)); }
check() {  # check <description> <expected> <actual>
    if [ "$2" = "$3" ]; then pass "$1 ($3)"; else fail "$1: expected '$2', got '$3'"; fi
}

echo "=================================================================="
echo " Stage 3 QC / chromosome assignment -- local dry-run test"
echo " host: $(hostname)   date: $(date -u)"
echo " work: $WORK"
echo "=================================================================="

echo
echo "== 1. syntax =="
if bash -n scripts/03_map_and_qc.pbs 2>"$WORK/bash_n.err"; then
    pass "bash -n scripts/03_map_and_qc.pbs"
else
    fail "bash -n scripts/03_map_and_qc.pbs: $(cat "$WORK/bash_n.err")"
fi
if "$PY" -m py_compile src/qc_and_assign.py src/parse_bed.py 2>"$WORK/pyc.err"; then
    pass "py_compile src/{qc_and_assign,parse_bed}.py"
else
    fail "py_compile: $(cat "$WORK/pyc.err")"
fi

echo
echo "== 2. python3 -m src.qc_and_assign --self-test =="
if "$PY" -m src.qc_and_assign --self-test; then
    pass "classifier self-test"
else
    fail "classifier self-test"
fi


echo
echo "== 3. end-to-end on a synthetic fixture =="
FIX="$WORK/fixture"
rm -rf "$FIX"; mkdir -p "$FIX/shards" "$FIX/out"

"$PY" - "$FIX" <<'PY'
"""Write a units_master shard + a PAF from the src.config landmarks."""
import csv
import sys
from pathlib import Path

sys.path.insert(0, ".")
from src import config                              # noqa: E402
from src.qc_and_assign import ARRAY_QC_COLUMNS      # noqa: E402

fix = Path(sys.argv[1])
TAG = "TESTQC_hap1"
array_start, array_end = config.CHM13_RDNA_ARRAYS["chr14"]
dj_start = max(0, array_start - config.DJ_FLANK_LEN)
pj_end = array_end + config.PJ_FLANK_LEN
base = dj_start


def q(target: int) -> int:
    """Reference coordinate -> query (contig) coordinate."""
    return target - base


array_q0, array_q1 = q(array_start), q(array_end)
pj_end_q = q(pj_end)
qarm_len = 5_000_000
array_len = array_q1 - array_q0

# contig, array_len, n_units, contig_len, expect_status, expect_chr
arrays = [
    ("ctg_complete_chr14", array_len, 16, pj_end_q + qarm_len,
     "Complete", "chr14"),
    ("ctg_complete_shared", array_len, 16, pj_end_q + 300_000,
     "Complete", config.UNASSIGNED_LABEL),
    ("ctg_truncated", 700_000, 15, 700_000,
     "Truncated", config.UNASSIGNED_LABEL),
    ("ctg_noaln", array_len, 16, 4_000_000,
     "Truncated", config.UNASSIGNED_LABEL),
]

rows = []
for contig, alen, n_units, clen, _status, _chrom in arrays:
    step = alen // n_units
    for i in range(n_units):
        start = array_q0 + i * step
        rows.append({
            "run_id": "FIXTURE", "sample_id": "TESTQC", "hap": "hap1", "tag": TAG,
            "cohort": "hap_style", "superpopulation": "EUR",
            "population_abbreviation": "GBR", "sex": "female", "phasing": "hic",
            "assembly_method": "hifiasm", "contig": contig, "contig_len": clen,
            "window_id": f"{contig}:1-{clen}", "strand": "+", "array_id": "0",
            "unit_index": i, "start": start, "end": start + step,
            "rdna_len": config.CANONICAL_45S_LEN, "anchor_start": start,
            "anchor_end": start + config.CANONICAL_45S_LEN,
            "anchor_len": config.CANONICAL_45S_LEN, "unit_len": step,
            "len_method": "next_start", "len_reliable": "True",
            "dev_from_canonical": step - config.CANONICAL_UNIT_LEN,
            "length_shifted": str(abs(step - config.CANONICAL_UNIT_LEN) > 1000),
        })

units = fix / f"{TAG}.units.tsv"
with open(units, "w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t",
                            lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
print(f"  fixture units : {units.name} ({len(rows)} rows, {len(arrays)} arrays)")


def paf(qn, qs, qe, ts, te, mapq=60):
    """One PAF record: 12 mandatory columns (qlen/tlen are placeholders here)."""
    block = te - ts
    return (f"{qn}\t1000000000\t{qs}\t{qe}\t+\tCHM13#0#chr14\t1000000000"
            f"\t{ts}\t{te}\t{block}\t{block}\t{mapq}")


lines = [
    # DJ + rDNA + PJ at MAPQ 0 (shared acrocentric sequence), then 5 Mb of
    # unique q-arm at MAPQ 60 -> Complete and nameable
    paf("ctg_complete_chr14", 0, pj_end_q, dj_start, pj_end, 0),
    paf("ctg_complete_chr14", pj_end_q, pj_end_q + qarm_len, pj_end,
        pj_end + qarm_len, 60),
    # Complete, but the contig stops inside the shared centromere
    paf("ctg_complete_shared", 0, pj_end_q + 300_000, dj_start,
        pj_end + 300_000, 0),
    # Truncated: the alignment stops inside the array, PJ never covered
    paf("ctg_truncated", 0, 700_000, dj_start, dj_start + 700_000, 0),
]
(fix / f"{TAG}.paf").write_text("\n".join(lines) + "\n")
print(f"  fixture PAF   : {TAG}.paf ({len(lines)} records)")

with open(fix / "expect.tsv", "w", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
    writer.writerow(["contig", "status", "chr"])
    for contig, _alen, _n, _clen, status, chrom in arrays:
        writer.writerow([contig, status, chrom])
print("  fixture expect: expect.tsv")

missing = [c for c in ("status", "chr", "n_units") if c not in ARRAY_QC_COLUMNS]
assert not missing, f"ARRAY_QC_COLUMNS lost {missing} (the PBS script greps them)"
PY
check "fixture build exit" "0" "$?"

TAG=TESTQC_hap1
if [ -s "$FIX/$TAG.units.tsv" ] && [ -s "$FIX/$TAG.paf" ]; then
    "$PY" -m src.qc_and_assign --tag "$TAG" --paf "$FIX/$TAG.paf" \
        --units "$FIX/$TAG.units.tsv" --shard-dir "$FIX/shards" \
        >"$WORK/run.log" 2>&1
    check "qc run exit" "0" "$?"
    sed 's/^/    /' "$WORK/run.log"

    check "array_qc shard rows" "4" \
        "$(awk 'END{print NR-1}' "$FIX/shards/$TAG.array_qc.tsv" 2>/dev/null)"
    check "cnv shard rows" "10" \
        "$(awk 'END{print NR-1}' "$FIX/shards/$TAG.cnv_summary.tsv" 2>/dev/null)"

    awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next}
        {print $(c["contig"]) "\t" $(c["status"]) "\t" $(c["chr"])}' \
        "$FIX/shards/$TAG.array_qc.tsv" 2>/dev/null | sort > "$WORK/got.tsv"
    awk -F'\t' 'NR>1{print $1 "\t" $2 "\t" $3}' "$FIX/expect.tsv" | sort > "$WORK/want.tsv"
    if diff -q "$WORK/want.tsv" "$WORK/got.tsv" >/dev/null 2>&1; then
        pass "status/chr verdicts match the fixture"
    else
        fail "status/chr verdicts differ (want -> got):"
        diff "$WORK/want.tsv" "$WORK/got.tsv" | sed 's/^/    /'
    fi

    # every array must stay its own row in the array scope, even when three of
    # them share the acrocentric_unassigned label
    check "array-scope contigs" "ctg_complete_chr14 ctg_complete_shared ctg_noaln ctg_truncated" \
        "$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next}
              $(c["scope"])=="array"{print $(c["contig"])}' \
           "$FIX/shards/$TAG.cnv_summary.tsv" 2>/dev/null | sort -u | paste -sd' ' -)"

    # --merge + --out-dir keeps every output out of results/tables
    "$PY" -m src.qc_and_assign --merge --shard-dir "$FIX/shards" \
        --out-dir "$FIX/out" >"$WORK/merge.log" 2>&1
    check "merge exit" "0" "$?"
    sed 's/^/    /' "$WORK/merge.log"
    check "merged array_qc rows" "4" \
        "$(awk 'END{print NR-1}' "$FIX/out/array_qc.tsv" 2>/dev/null)"
    check "merged scopes" "array:4 diploid:1 diploid_chr:2 haplotype:1 haplotype_chr:2" \
        "$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next}
              {n[$(c["scope"])]++} END{for (k in n) print k ":" n[k]}' \
           "$FIX/out/cnv_summary.tsv" 2>/dev/null | sort | paste -sd' ' -)"
    check "results/tables/array_qc.tsv" "absent" \
        "$([ -e results/tables/array_qc.tsv ] && echo present || echo absent)"
else
    fail "fixture files missing -- skipping the end-to-end run"
fi

echo
echo "== 4. PBS script dry run (no qsub, nothing executed) =="
if [ -s results/qc/batch_tasks.tsv ]; then
    DRY_RUN=1 TASK_ID=1 bash scripts/03_map_and_qc.pbs >"$WORK/pbs_dry.log" 2>&1
    check "03_map_and_qc.pbs DRY_RUN exit" "0" "$?"
    sed 's/^/    /' "$WORK/pbs_dry.log"
    if grep -q 'DRY RUN: would QC+assign' "$WORK/pbs_dry.log"; then
        pass "dry run printed the plan"
    else
        fail "dry run did not print the plan"
    fi
    if grep -q 'qc_and_assign --tag' "$WORK/pbs_dry.log"; then
        pass "dry run mentions src.qc_and_assign"
    else
        fail "dry run does not mention src.qc_and_assign"
    fi
    if [ -s results/qc/array_qc/TESTQC_hap1.done ]; then
        fail "the PBS dry run wrote a marker into results/"
    else
        pass "no marker written by the dry run"
    fi
else
    fail "results/qc/batch_tasks.tsv missing -- cannot dry-run the PBS script"
fi

echo
echo "== 5. real data (optional) =="
REAL_PAF="${RDNA_TEST_PAF:-}"
if [ -z "$REAL_PAF" ]; then
    REAL_PAF=$(ls results/qc/array_qc/*.paf tmp/stage3test/*.paf 2>/dev/null | head -1)
fi
if [ -n "$REAL_PAF" ] && [ -s "$REAL_PAF" ]; then
    REAL_TAG=$(basename "$REAL_PAF" .paf)
    echo "  using $REAL_PAF (tag $REAL_TAG)"
    "$PY" -m src.qc_and_assign --tag "$REAL_TAG" --paf "$REAL_PAF" --dry-run \
        >"$WORK/real.log" 2>&1
    check "real-data dry run exit" "0" "$?"
    sed 's/^/    /' "$WORK/real.log"
else
    echo "  skipped (no PAF found; set RDNA_TEST_PAF=<tag>.paf to enable)"
fi

echo
echo "=================================================================="
if [ "$FAILURES" -eq 0 ]; then
    echo " RESULT: ALL CHECKS PASSED -- src/qc_and_assign.py is ready for"
    echo "         scripts/03_map_and_qc.pbs (the human runs qsub)."
    echo "=================================================================="
    exit 0
fi
echo " RESULT: $FAILURES CHECK(S) FAILED -- see $LOG"
echo "=================================================================="
exit 1

