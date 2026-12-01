#!/usr/bin/env bash
# ------------------------------------------------------------------
# tmp/probe_tools.sh -- READ-ONLY probe: locate andro / minimap2 /
# bedtools across conda envs and the MetaCentrum module system, and
# dump the metadata CSV headers. Output -> logs/probe_tools.txt
# ------------------------------------------------------------------
set -u
OUT="$(cd "$(dirname "$0")/.." && pwd)/logs/probe_tools.txt"
DATA="/storage/brno2/home/patrik-chupac/diploma/data"
exec >"$OUT" 2>&1

echo "### CONDA ENV BIN SCAN"
for e in /storage/brno2/home/patrik-chupac/miniconda3 /storage/brno2/home/patrik-chupac/miniconda3/envs/* \
         /storage/brno2/home/patrik-chupac/.conda/envs/* /auto/brno2/brno2/patrik-chupac/PV269/cvic3/my_hifi_env; do
  [ -d "$e/bin" ] || continue
  hits=$(ls -1 "$e/bin" 2>/dev/null | grep -ixE 'andro|minimap2|bedtools|bedtools.*|samtools|sambamba|paftools.js' | tr '\n' ' ')
  [ -n "$hits" ] && printf '%-70s -> %s\n' "$e" "$hits"
done
echo

echo "### PIP: andro in conda envs"
for e in /storage/brno2/home/patrik-chupac/miniconda3 /storage/brno2/home/patrik-chupac/.conda/envs/pv269 \
         /storage/brno2/home/patrik-chupac/miniconda3/envs/pv269 /storage/brno2/home/patrik-chupac/miniconda3/envs/verkko_env; do
  echo "--- $e"
  "$e/bin/pip" list 2>/dev/null | grep -iE 'andro|pysam|pandas|seaborn|statsmodels|numpy|scipy' || echo "(no pip / no matches)"
done
echo

echo "### SITE-PACKAGES andro glob"
ls -d /storage/brno2/home/patrik-chupac/miniconda3/**/andro* 2>/dev/null | head
ls -d /storage/brno2/home/patrik-chupac/.conda/envs/*/lib/python*/site-packages/andro* 2>/dev/null | head
echo

echo "### MODULE SYSTEM: modules providing andro/minimap2/bedtools"
export MODULES_AVAIL_INDEPTH=3
module avail 2>&1 | grep -iE 'andro|minimap2|bedtools' | head -20 || echo "(module avail produced no matches)"
echo "--- module avail bedtools (spider unfiltered) ---"
module spider bedtools 2>&1 | head -15
echo "--- module avail minimap2 ---"
module spider minimap2 2>&1 | head -15
echo

echo "### FILESYSTEM SEARCH for andro executable (bounded)"
for root in /storage/brno2/home/patrik-chupac/diploma /storage/brno2/home/patrik-chupac/PV269 /auto/brno2/brno2/patrik-chupac; do
  [ -d "$root" ] && find "$root" -maxdepth 4 -name 'andro' -type f 2>/dev/null | head -5
done
echo

echo "### METADATA: assemblies_index.csv header + 3 rows"
head -n 4 "$DATA/metadata/assemblies_index.csv" 2>/dev/null | cut -c1-400
echo "... rows: $(wc -l < "$DATA/metadata/assemblies_index.csv")"
echo

echo "### METADATA: hprc_release2_sample_metadata.csv header + 3 rows"
head -n 4 "$DATA/metadata/hprc_release2_sample_metadata.csv" 2>/dev/null | cut -c1-400
echo "... rows: $(wc -l < "$DATA/metadata/hprc_release2_sample_metadata.csv")"
echo

echo "### METADATA: cat_v1.3_index.csv header + 3 rows"
head -n 4 "$DATA/annotations/cat_v1.3_index.csv" 2>/dev/null | cut -c1-400
echo

echo "### METADATA: hprc_urls.txt first 3 lines / hprc_bed_urls.txt first 3"
head -n 3 "$DATA/metadata/hprc_urls.txt" 2>/dev/null | cut -c1-200
echo '---'
head -n 3 "$DATA/metadata/hprc_bed_urls.txt" 2>/dev/null | cut -c1-200
echo

echo "### FASTA .fai CONTIG COUNT (pilot: HG00097 hap1) -- chrom-level QC proxy"
if [ -f "$DATA/assembly/HG00097_hap1_hprc_r2_v1.0.1.fa.gz.fai" ]; then
  echo "contigs: $(wc -l < "$DATA/assembly/HG00097_hap1_hprc_r2_v1.0.1.fa.gz.fai")"
  echo "--- contig name + length (first 8 columns 1-2) ---"
  awk '{print $1"\t"$2}' "$DATA/assembly/HG00097_hap1_hprc_r2_v1.0.1.fa.gz.fai" | head -8
  echo "--- entries whose name mentions chr13/14/15/21/22 ---"
  awk '$1 ~ /chr(13|14|15|21|22)([^0-9]|$)/ {print $1"\t"$2}' "$DATA/assembly/HG00097_hap1_hprc_r2_v1.0.1.fa.gz.fai" | head -20
fi
echo

echo "### END"
