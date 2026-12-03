#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# diagnostics/test_pilot_dryrun.sh -- LOCAL end-to-end test of
# scripts/01_pilot_andro.pbs WITHOUT the cluster and WITHOUT a 0.9 GB genome.
#
# It builds a 2-contig synthetic assembly (134,514 bp each):
#   synth_fwd : canonical KY962518-ROT unit x3, forward orientation
#   synth_rev : the same array reverse-complemented
# then runs the pilot script via FASTA_OVERRIDE and asserts that
#   * the forward pass finds exactly 3 RDNA units, all on synth_fwd,
#   * the RC pass finds exactly 3 RDNA units, all on synth_rev,
#   * converting the RC intervals with src.coords Rule 1 reproduces the
#     44,838 bp tandem spacing (Rule 2) inside the forward frame,
#   * results/qc/pilot_timing.tsv received one row per pipeline step.
# Test artefacts are deleted afterwards, so a later real `qsub` starts clean.
#
# Usage:  bash scripts/diagnostics/test_pilot_dryrun.sh
# ---------------------------------------------------------------------------
set -euo pipefail
PROJECT="$(cd "$(dirname "$0")/../.." && pwd)"
PY="$PROJECT/.envs/andro/bin/python"
REF="$PROJECT/.envs/andro/lib/python3.14/site-packages/andro/ref/KY962518-ROT.fa"
WORK="$PROJECT/tmp/dryrun"
TAG="TEST_SYN3_hap1"
cd "$PROJECT"

rm -rf "$WORK"; mkdir -p "$WORK"
trap 'rm -rf "$WORK"; rm -f "$PROJECT"/results/bed/TEST_*.bed \
      "$PROJECT/results/qc/pilot_timing.tsv"' EXIT

echo "== 1. building synthetic 2-contig assembly =="
"$PY" - "$REF" "$WORK" <<'PY'
import gzip
import sys
from pathlib import Path

sys.path.insert(0, ".")
from src.fasta_utils import iter_fasta, revcomp

ref_path, work = sys.argv[1], Path(sys.argv[2])
unit = next(iter_fasta(ref_path))[1]          # canonical KY962518-ROT, 44,838 bp
array = unit * 3                              # 134,514 bp tandem array
fwd_contig = b"synth_fwd"
rev_contig = b"synth_rev"

def wrap(seq, w=60):
    return b"\n".join(seq[i:i + w] for i in range(0, len(seq), w)) + b"\n"

multi = b"".join(
    b">" + name + b" comment\n" + wrap(seq)
    for name, seq in ((fwd_contig, array), (rev_contig, revcomp(array)))
)
plain = work / "synthetic_2contig.fa"
plain.write_bytes(multi)

with gzip.open(str(plain) + ".gz", "wb") as fh:
    fh.write(multi)

fai = "".join(
    f"{name.decode()}\t{len(seq)}\t0\t{len(seq)}\t{len(seq)}\n"
    for name, seq in ((fwd_contig, array), (rev_contig, revcomp(array)))
)
Path(str(plain) + ".gz.fai").write_text(fai)
print(f"  wrote {plain}.gz  ({len(multi)} bytes, 2 contigs x {len(array)} bp)")
PY

echo "== 2. running the pilot script against the synthetic assembly (MODE=full) =="
SAMPLE=TEST_SYN3 HAP=hap1 MODE=full \
FASTA_OVERRIDE="$WORK/synthetic_2contig.fa.gz" \
SCRATCHDIR="$WORK/scratch" \
bash scripts/01_pilot_andro.pbs

echo
echo "== 3. asserting the results =="
"$PY" - "$PROJECT/results/bed" "$PROJECT/results/qc/pilot_timing.tsv" <<'PY'
import csv
import sys
from pathlib import Path

sys.path.insert(0, ".")
from src.coords import anchor_spacings, rc_interval_to_forward, unit_lengths

bed_dir, timing = Path(sys.argv[1]), Path(sys.argv[2])
L = 134_514  # each synthetic contig


def rows(path, feature):
    out = []
    for line in path.read_text().splitlines():
        if line.strip():
            f = line.split("\t")
            if f[3] == feature:
                out.append((f[0], int(f[1]), int(f[2])))
    return out


fwd_bed = bed_dir / "TEST_SYN3_hap1.fwd.bed"
rev_bed = bed_dir / "TEST_SYN3_hap1.rev.bed"

fwd, rev = rows(fwd_bed, "RDNA"), rows(rev_bed, "RDNA")
fwd_45s, rev_45s = rows(fwd_bed, "45S"), rows(rev_bed, "45S")
print(f"  fwd: {len(fwd)} RDNA / {len(fwd_45s)} 45S on {sorted({r[0] for r in fwd})}")
print(f"  rev: {len(rev)} RDNA / {len(rev_45s)} 45S on {sorted({r[0] for r in rev})}")

assert len(fwd) == 3 and {r[0] for r in fwd} == {"synth_fwd"}
assert len(rev) == 3 and {r[0] for r in rev} == {"synth_rev"}

# Rule 1: the RC intervals must land inside the forward frame of synth_rev.
converted = sorted(rc_interval_to_forward(s, e, L) for _, s, e in rev)
assert all(0 <= s < e <= L for s, e in converted), converted
print(f"  converted RC RDNA intervals      : {converted}")

# Rule 2 trap (documented): naive RDNA start spacing is WRONG for an RC pass.
naive = [u.length for u in unit_lengths([s for s, _ in converted], [e for _, e in converted])]
print(f"  naive RDNA-derived unit lengths  : {naive}  <- why Rule 2b exists")
assert naive == [72_601, 44_838, 17_075], naive

# Rule 2b: 45S anchors give the correct spacing in BOTH orientations.
rev_45s_fwd = sorted(rc_interval_to_forward(s, e, L) for _, s, e in rev_45s)
rev_spacings = anchor_spacings([s for s, _ in rev_45s_fwd])
fwd_spacings = anchor_spacings([s for _, s, _ in fwd_45s])
print(f"  fwd 45S spacings                 : {fwd_spacings}")
print(f"  rev 45S spacings (converted)     : {rev_spacings}")
assert fwd_spacings == [44_838, 44_838], fwd_spacings
assert rev_spacings == [44_838, 44_838], rev_spacings

with open(timing, newline="") as fh:
    steps = [r["step"] for r in csv.DictReader(fh, delimiter="\t")]
print(f"  timing rows: {steps}")
for required in ("stage_copy", "decompress", "andro_forward", "revcomp", "andro_reverse"):
    assert required in steps, f"missing timing row: {required}"
print("  ALL ASSERTIONS PASSED (MODE=full + both coordinate rules)")
PY

echo
echo "== 3b. running the pilot in MODE=window (screen -> extract -> annotate) =="
"$PY" - "$WORK" <<'PY'
import subprocess
import sys
from pathlib import Path

work = Path(sys.argv[1])
plain = work / "synthetic_2contig.fa"
bgz = work / "synthetic_bgzf.fa.gz"
subprocess.run(
    f"/storage/brno2/home/patrik-chupac/miniconda3/bin/bgzip -c '{plain}' > '{bgz}'",
    shell=True, check=True,
)
subprocess.run(
    f"/storage/brno2/home/patrik-chupac/miniconda3/bin/samtools faidx '{bgz}'",
    shell=True, check=True,
)
print(f"  built bgzf fixture: {bgz.name} (+ .fai/.gzi) for random-access extraction")
PY

SAMPLE=TEST_WIN HAP=hap1 MODE=window FLANK=200000 \
FASTA_OVERRIDE="$WORK/synthetic_bgzf.fa.gz" \
SCRATCHDIR="$WORK/scratch_win" \
bash scripts/01_pilot_andro.pbs

"$PY" - "$PROJECT/results/bed" <<'PY'
import sys
from pathlib import Path

bed_dir = Path(sys.argv[1])
for strand in ("fwd", "rev"):
    bed = bed_dir / f"TEST_WIN_hap1.{strand}.bed"
    units = [line.split("\t") for line in bed.read_text().splitlines()
             if line.strip() and line.split("\t")[3] == "RDNA"]
    contigs = sorted({u[0] for u in units})
    print(f"  {strand}: {len(units)} RDNA rows on {contigs}")
    assert len(units) == 3, f"{strand}: expected 3 units, got {len(units)}"
print("  SCREEN -> WINDOW -> EXTRACT -> ANNOTATE path works")
PY

echo
echo "== dry run OK: both modes, both coordinate rules and the timing table"
echo "   behave correctly. Test artefacts removed on exit. =="
