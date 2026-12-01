#!/usr/bin/env bash
# ------------------------------------------------------------------
# tmp/andro_smoke.sh -- LOCAL, tiny (<1 MB) validation of `andro` 0.3
#   1. run on the bundled KY962518-ROT reference  -> BED schema
#   2. run on a 3x tandem copy                   -> multi-unit behaviour
#   3. run on the REVERSE-COMPLEMENTED reference -> confirms strand limitation
# All outputs stay inside Project/tmp/. No PBS, no large files.
# ------------------------------------------------------------------
set -u
PROJ="$(cd "$(dirname "$0")/.." && pwd)"
ANDRO="$PROJ/.envs/andro/bin/andro"
PY="$PROJ/.envs/andro/bin/python"
REF="$PROJ/.envs/andro/lib/python3.14/site-packages/andro/ref/KY962518-ROT.fa"
OUT="$PROJ/logs/andro_smoke.txt"
cd "$PROJ/tmp" || exit 1
exec >"$OUT" 2>&1

echo "### 0. reference headers / length"
grep -c '^>' "$REF"
awk 'NR==1{print "header: "$0}' "$REF"
awk '!/^>/{n+=length($0)} END{print "total bp: " n}' "$REF"
echo

echo "### 1. andro on single canonical unit (default mode)"
"$ANDRO" "$REF" -o ref_x1.bed 2>&1
echo "exit=$?  lines=$(wc -l < ref_x1.bed 2>/dev/null || echo 0)"
echo "--- raw BED (full, it is tiny) ---"
cat ref_x1.bed 2>/dev/null
echo

echo "### 2. andro on 3x tandem array"
"$PY" - <<'PY'
from Bio import SeqIO
rec = next(SeqIO.parse("/storage/brno2/home/patrik-chupac/PV269/Project/.envs/andro/lib/python3.14/site-packages/andro/ref/KY962518-ROT.fa", "fasta"))
seq = str(rec.seq)
open("ref_x3.fa", "w").write(">synthetic_3x\n" + seq * 3 + "\n")
open("ref_rc.fa", "w").write(">synthetic_rc\n" + str(rec.seq.reverse_complement()) + "\n")
open("ref_x3_rc.fa", "w").write(">synthetic_3x_rc\n" + str(rec.seq.reverse_complement()) * 3 + "\n")
print("wrote ref_x3.fa (%d bp), ref_rc.fa (%d bp), ref_x3_rc.fa (%d bp)" % (len(seq)*3, len(seq), len(seq)*3))
PY
"$ANDRO" ref_x3.fa -o ref_x3.bed 2>&1
echo "exit=$?  lines=$(wc -l < ref_x3.bed 2>/dev/null || echo 0)"
echo "--- BED ---"; cat ref_x3.bed 2>/dev/null
echo

echo "### 3. STRAND TEST: andro on reverse-complemented unit(s), default mode"
"$ANDRO" ref_rc.fa -o ref_rc.bed 2>&1
echo "rc single: exit=$?  lines=$(wc -l < ref_rc.bed 2>/dev/null || echo 0)"
"$ANDRO" ref_x3_rc.fa -o ref_x3_rc.bed 2>&1
echo "rc 3x    : exit=$?  lines=$(wc -l < ref_x3_rc.bed 2>/dev/null || echo 0)"
echo "(0 lines => confirms andro is forward-strand only: RC pass is mandatory)"
echo

echo "### 4. --partial on the RC unit (does it recover anything?)"
timeout 300 "$ANDRO" --partial ref_rc.fa -o ref_rc_partial.bed 2>&1 | tail -5
echo "rc partial: lines=$(wc -l < ref_rc_partial.bed 2>/dev/null || echo 0)"
cat ref_rc_partial.bed 2>/dev/null | head -10
echo

echo "### 5. dotplot smoke test (-p ref -d plots)"
mkdir -p plots
timeout 300 "$ANDRO" ref_x3.fa -o /dev/null -p ref -d plots 2>&1 | tail -5
echo "files in plots/:"; ls -la plots 2>/dev/null | head -10; du -sh plots 2>/dev/null
echo

echo "### 6. BED column schema from source (andro/bed.py, first 40 lines)"
sed -n '1,40p' "$PROJ/.envs/andro/lib/python3.14/site-packages/andro/bed.py"
echo "### END"
