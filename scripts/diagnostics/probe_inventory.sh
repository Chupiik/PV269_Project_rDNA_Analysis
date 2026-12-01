#!/usr/bin/env bash
# ------------------------------------------------------------------
# tmp/probe_inventory.sh -- READ-ONLY inventory of HPRC assembly files,
# naming schemes, metadata vocabularies and module availability.
# Output -> logs/probe_inventory.txt  (small text, safe to read).
# ------------------------------------------------------------------
set -u
OUT="$(cd "$(dirname "$0")/.." && pwd)/logs/probe_inventory.txt"
DATA="/storage/brno2/home/patrik-chupac/diploma/data"
ASM="$DATA/assembly"
MD="$DATA/metadata"
exec >"$OUT" 2>&1

echo "### 1. FASTA (.fa.gz) COUNT BY RELEASE / HAPLOTYPE LABEL"
ls -1 "$ASM"/*.fa.gz | sed -E 's#.*/##; s/^[A-Z0-9]+_//' \
  | sed -E 's/^([a-z0-9]+)_(hprc_r[0-9]+_v[0-9.]+)\.fa\.gz/\1_\2/' | sort | uniq -c | sort -rn
echo

echo "### 2. SAMPLES USING hap1/hap2 vs pat/mat NAMING (sample_id level)"
ls -1 "$ASM"/*_hap1_*.fa.gz 2>/dev/null | sed -E 's#.*/##; s/_hap1_.*//' | sort -u > /tmp/_s_hap.txt
ls -1 "$ASM"/*_hap2_*.fa.gz 2>/dev/null | sed -E 's#.*/##; s/_hap2_.*//' | sort -u > /tmp/_s_hap2.txt
ls -1 "$ASM"/*_pat_*.fa.gz  2>/dev/null | sed -E 's#.*/##; s/_pat_.*//'  | sort -u > /tmp/_s_pat.txt
ls -1 "$ASM"/*_mat_*.fa.gz  2>/dev/null | sed -E 's#.*/##; s/_mat_.*//'  | sort -u > /tmp/_s_mat.txt
echo "samples with hap1: $(wc -l < /tmp/_s_hap.txt)"
echo "samples with hap2: $(wc -l < /tmp/_s_hap2.txt)"
echo "samples with pat : $(wc -l < /tmp/_s_pat.txt)"
echo "samples with mat : $(wc -l < /tmp/_s_mat.txt)"
echo "BOTH styles: $(comm -12 <(sort -u <(cat /tmp/_s_hap.txt /tmp/_s_hap2.txt)) <(sort -u <(cat /tmp/_s_pat.txt /tmp/_s_mat.txt)) | wc -l)"
echo "union of all sample ids: $(cat /tmp/_s_hap.txt /tmp/_s_hap2.txt /tmp/_s_pat.txt /tmp/_s_mat.txt | sort -u | wc -l)"
echo "-- first 10 hap-style --"; head -10 /tmp/_s_hap.txt
echo "-- first 10 pat-style --"; head -10 /tmp/_s_pat.txt
rm -f /tmp/_s_hap.txt /tmp/_s_hap2.txt /tmp/_s_pat.txt /tmp/_s_mat.txt
echo

echo "### 3. NON-HPRC REFERENCE ASSEMBLIES PRESENT"
ls -1 "$ASM" | grep -viE '^(HG|NA)[0-9]{3,5}_' | head -20
echo "### 3b. v1.1.0 assemblies"
ls -1 "$ASM" | grep -E 'v1\.1\.0' | head -10
echo

echo "### 4. FASTA SIZE DISTRIBUTION"
ls -l "$ASM"/*.fa.gz | awk '{s+=$5; n++; if($5>mx)mx=$5; if(mn==0||$5<mn)mn=$5} END {printf "all .fa.gz: n=%d total=%.0f GB mean=%.2f GB min=%.2f GB max=%.2f GB\n", n, s/1e9, s/n/1e9, mn/1e9, mx/1e9}'
echo

echo "### 5. CONTIG HEADER STYLE (from .fai, no sequence read)"
for f in "$ASM"/HG00097_hap1_hprc_r2_v1.0.1.fa.gz.fai "$ASM"/HG00408_pat_hprc_r2_v1.0.1.fa.gz.fai; do
  [ -f "$f" ] || { echo "$(basename $f): MISSING"; continue; }
  echo "--- $(basename $f)  (contigs=$(wc -l < "$f"))"
  head -3 "$f" | awk '{print "   "$1"\tlen="$2}'
  echo "   ...last 2:"
  tail -2 "$f" | awk '{print "   "$1"\tlen="$2}'
done
echo

echo "### 6. CONTIG NAME TOKEN STRUCTURE (split by '#')"
awk -F'\t' '{n=split($1,a,"#"); print "fields="n}' "$ASM"/HG00097_hap1_hprc_r2_v1.0.1.fa.gz.fai 2>/dev/null | sort | uniq -c
echo "distinct accession tokens: $(awk -F'\t' '{n=split($1,a,"#"); if(n>=3) print a[3]}' "$ASM"/HG00097_hap1_hprc_r2_v1.0.1.fa.gz.fai 2>/dev/null | sort -u | wc -l)"
echo "contigs < 1 Mb: $(awk -F'\t' '$2<1000000' "$ASM"/HG00097_hap1_hprc_r2_v1.0.1.fa.gz.fai 2>/dev/null | wc -l)"
echo "contigs >= 100 Mb: $(awk -F'\t' '$2>=100000000' "$ASM"/HG00097_hap1_hprc_r2_v1.0.1.fa.gz.fai 2>/dev/null | wc -l)"
echo

echo "### 7. METADATA: population vocabulary"
python3 - <<'PY' 2>&1
import csv, collections
p = "/storage/brno2/home/patrik-chupac/diploma/data/metadata/hprc_release2_sample_metadata.csv"
with open(p) as fh:
    r = list(csv.DictReader(fh))
print("rows:", len(r))
print("columns:", list(r[0].keys()))
c = collections.Counter(x["population_abbreviation"] for x in r)
print("population_abbreviation counts:")
for k, v in sorted(c.items(), key=lambda kv: -kv[1]):
    print(f"  {k:6s} {v}")
print("distinct population_descriptor:", len(set(x["population_descriptor"] for x in r)))
print("sex:", dict(collections.Counter(x["sex"] for x in r)))
print("project:", dict(collections.Counter(x["project"] for x in r)))
PY
echo

echo "### 8. assemblies_index.csv vocab"
python3 - <<'PY' 2>&1
import csv, collections
p = "/storage/brno2/home/patrik-chupac/diploma/data/metadata/assemblies_index.csv"
with open(p) as fh:
    r = list(csv.DictReader(fh))
print("rows:", len(r), "columns:", list(r[0].keys()))
for col in ("haplotype", "phasing", "assembly_method", "source"):
    print(f"{col}:", dict(collections.Counter(x[col] for x in r)))
print("distinct sample_id:", len(set(x["sample_id"] for x in r)))
print("assembly_name 2nd token:", dict(collections.Counter(x["assembly_name"].split("_")[1] for x in r)))
PY
echo

echo "### 9. MODULE AVAILABILITY"
export MODULES_AVAIL_INDEPTH=1
( module load bedtools2/2.30.0-gcc-10.2.1-5acjqve 2>&1 && echo "bedtools2 LOAD OK -> $(command -v bedtools)" && bedtools --version )
echo "---"
( module load minimap2/2.22-gcc-10.2.1-ppphn7y 2>&1 && echo "minimap2 LOAD OK -> $(command -v minimap2)" && minimap2 --version )
echo

echo "### 10. pv269 CONDA ENV"
PV=/storage/brno2/home/patrik-chupac/miniconda3/envs/pv269
"$PV/bin/minimap2" --version 2>&1 | head -2
"$PV/bin/python" --version 2>&1
OPENBLAS_NUM_THREADS=1 "$PV/bin/python" - <<'PY' 2>&1
import importlib
for m in ("pandas","numpy","scipy","statsmodels","matplotlib","seaborn","pysam"):
    try:
        mod=importlib.import_module(m); print(f"{m:12s} {getattr(mod,'__version__','n/a')}")
    except Exception: print(f"{m:12s} MISSING")
PY
echo

echo "### 11. RUST / BUILD TOOLCHAIN (for compiling andro if needed)"
for t in cargo rustc gcc git curl wget; do printf '%-8s %s\n' "$t" "$(command -v $t 2>/dev/null || echo '<none>')"; done
echo

echo "### 12. WORKFLOW RUNTIMES"
for t in nextflow singularity apptainer docker cmake make; do printf '%-12s %s\n' "$t" "$(command -v $t 2>/dev/null || echo '<none>')"; done
echo "### END"
