# Active Context — Where we are RIGHT NOW

> Last updated: **2026-12-04** (Stage 2 finished 462/462 with 0 failures; Stage 3 code written and locally tested — the PBS array is *not* submitted yet)

## 1. Current state (one paragraph)
**Stage 2 is complete and clean.** All **462/462** tasks finished, **0 failures**, producing
**50,829 forward (`+`) + 66 reverse (`-`) = 50,895 RDNA units**. `python3 -m src.parse_bed`
lifted them into `results/tables/units_master.tsv` in 5.1 s: **462 haplotypes, 13,523 tandem
arrays on 13,340 rDNA contigs, 50,884 reliable unit lengths (11 edge-unreliable), 33,358
canonical (|Δ|≤1 kb, 65.6 %) and 17,526 length-shifted units, 2,189.8 Mb of repeat**. The 66
`-` units were validated end-to-end on live data (9/9 PASS, `results/qc/reverse_roundtrip.tsv`:
window→contig lift, `samtools faidx` slice, `minimap2 -x asm20` vs `KY962518-ROT` → strand `-`,
44.2–49.3 kb blocks, MAPQ 60). **Stage 3 is built**: `src/qc_and_assign.py` (Complete vs
Truncated + chr13/14/15/21/22 vs `acrocentric_unassigned`, per-array/hap/diploid CNV) and
`scripts/03_map_and_qc.pbs` (`-J 1-462%20`, 4 cpus, 24 GB, 10 GB scratch, 2 h) exist and pass
`scripts/diagnostics/test_stage3_qc.sh` (all checks). Reference landmarks are derived and
frozen in `src/config.py` (`CHM13_RDNA_ARRAYS`, `DJ_FLANK_LEN=380 kb`, `PJ_FLANK_LEN=207 kb`;
table `results/qc/chm13_rdna_arrays.tsv`). **Nothing was submitted — the human runs `qsub` (see §5).**

### Stage 2 measured totals (authoritative)
| Quantity | Value |
|---|---|
| tasks finished / failed | **462 / 0** |
| forward (`+`) RDNA units | **50,829** |
| reverse (`-`) RDNA units | **66** |
| total units | **50,895** |
| tandem arrays / rDNA contigs | 13,523 / 13,340 |
| canonical (|Δ| ≤ 1 kb) / length-shifted | 33,358 (65.6 %) / 17,526 |
| summed unit length | 2,189.8 Mb |

### Stage 3 spike (one haplotype, `HG00097_hap1`, real CHM13 alignment)
40 arrays, **2 Complete (5 %)**, 6 chromosome-assigned (chr13=1, chr14=2, chr15=1, chr21=1,
chr22=1), 34 `acrocentric_unassigned`; the 31 "no flank at all" rows are arrays sitting on
**rDNA-only contigs of 60–440 kb** (`contig_start_edge;contig_end_edge`) — exactly the truncated
arrays the classification is meant to expose, not a bug.


## 2. Decisions locked in
| # | Decision | Rationale |
|---|---|---|
| D1 | `andro` lives in `Project/.envs/andro` (PyPI `andro==0.3`), not in a global env | honours the workspace-write boundary; pinned & reproducible |
| D2 | Unit counting uses BED rows with `feature == "RDNA"` | 1 row per repeat unit; `IGS` rows degenerate in arrays |
| D3 | Two `andro` passes per haplotype: **forward** (`strand=+`) and **reverse-complement** (`strand=-`) | andro returns 0 rows on RC input — otherwise ± and CNV are wrong |
| D4 | Unified haplotype naming `hap1`≡`pat`, `hap2`≡`mat` | header token `#1#`/`#2#` proves equivalence |
| D5 | Chromosome assignment only via `minimap2 -x asm5` vs T2T-CHM13 | HPRC contig headers contain accessions, not `chr` names |
| D6 | Batch jobs run **default mode**; `--partial` only in isolated, retry-wrapped contig loops | documented crash-proneness; `--partial` marks rows `*_inc` |
| D7 | Analysis Python = conda base (python 3.14 stack) with `OPENBLAS_NUM_THREADS=1` | pv269 lacks pandas; base has the full stack |
| D8 | Screen hits at **alignment block ≥ 2 kb**, cluster ≤ 200 kb, pad ±1 Mb, **merge padded intervals** | 3,561 → dozens of windows; k-mer noise carried no rDNA signal |
| D9 | One PBS array over a dense 1..462 task table, idempotent via `results/bed/<tag>.done` | a full resubmit is safe; only missing/failed tasks run |
| D10 | `window_id` **is** the `samtools faidx` region (`<contig>:<start>-<end>`, 1-based inclusive) | one string for `windows.bed`, `window_ids.txt` and `andro`'s `chrom`; kills the off-by-one trap |
| D11 | Stage 3 ships as **per-task shards** (`results/qc/array_qc/<tag>.{array_qc,cnv_summary}.tsv` + `.done`) merged afterwards by `--merge` | 462 tasks must not rewrite one table concurrently; merge is a 1 s concatenation |
| D12 | `Complete` = contig covers **both** DJ (`array_start − 380 kb`) and PJ (`array_end + 207 kb`) with ≥ 50 % of each interval aligned on the same chromosome | the flanks are the only way to prove an array is not cut by a contig break |
| D13 | Chromosome is assigned **only** from a MAPQ ≥ 20, ≥ 100 kb alignment lying centromeric of the PJ (`tstart ≥ pj_end`) | the five p-arms/centromeres are near-identical; only q-arm sequence is chromosome-unique |
| D14 | `acrocentric_unassigned` is a *legal* label, kept in all totals | a Complete array that ends inside the shared centromere is real data, not an error |
| D15 | minimap2 runs **without `--cs`** (the PAF parser reads only columns 1–12) | `--cs=short` cost +1.2 GB peak RSS (15.2 vs 14.0 GB) for tags nothing reads |

## 3. Open questions / risks
| # | Item | Impact | Mitigation |
|---|---|---|---|
| R1 | Real window total per haplotype is larger than the mock (contig `JBIRDD010000049.1` alone needs 109 Mb) | each task extracts/annotates more than the 59 Mb ideal | measured `andro` ≈ 110 s per Gbp on real windows, so 2 h walltime is ample; watch `results/qc/batch/<tag>.timing.tsv` |
| R2 | No `chr` labels in contigs → Stage 3 needs whole-contig alignments | contig-level PAF for 462 haplotypes is heavy | **done**: align only the rDNA-positive contigs (`samtools faidx -r`) vs the 5 acrocentric CHM13 chromosomes |
| R3 | 45 contigs < 1 Mb per haplotype → many unplaced/short contigs | could hide truncated arrays | keep them; that is what `Truncated` classification is for |
| R4 | Arrays split across contig breaks | CNV undercount per chromosome | report `Truncated` explicitly + `acrocentric_unassigned` bucket |
| R5 | 462 × 2 `andro` passes is the dominant cost | ~1 week of wall-clock if serialised | `%30` throttling; 34 min/pilot → ≈ 462/30 × 35 min ≈ 9 h elapsed |
| R6 | `.rev.bed` absence misread as failure | wrong "failed task" counts | Rule 4 + `.done` markers carry `fwd_units`/`rev_units` explicitly |
| R7 | `minimap2 -x asm5` of 389 MB of rDNA contigs vs 411 Mb of acrocentric reference peaks at **14.0 GB** RSS (4 threads) — `mem=16gb` would be too tight | OOM kills mid-array | measured: `-t 4` 148 s / 14.0 GB, `-t 2` 288 s / 10.3 GB, `--cs=short` 223 s / 15.2 GB ⇒ request **24 GB**, drop `--cs` |
| R8 | Only ~5 % of arrays are `Complete` in the first spike | could look like a broken classifier | verified: the 31 "empty" rows sit on 60–440 kb rDNA-only contigs; CHM13 landmark rows (chr14, 5 Mb q-arm) classify `Complete/chr14` in the fixture test |
| R9 | A complete array that stops in the shared centromere cannot be named | CNV per chromosome undercounts | reported as `acrocentric_unassigned` in every scope, so `diploid` totals stay correct |

## 4. Immediate next steps (ordered)
1. **[user]** `qsub scripts/03_map_and_qc.pbs` (uses `#PBS -J 1-462%20`, 4 cpus, 24 GB, 10 GB
   scratch, 2 h) — the agent never submits. Prerequisite, already satisfied:
   `results/tables/units_master.tsv` exists.
2. **[user]** monitor `qstat -u $USER -J`, `ls results/qc/array_qc/*.done | wc -l`,
   `ls results/qc/array_qc/*.failed 2>/dev/null`.
3. **[me]** after the array: `python3 -m src.qc_and_assign --merge` →
   `results/tables/{array_qc,cnv_summary}.tsv`, then read the cohort summary and triage
   `Truncated` reasons per haplotype.
4. **[me]** Stage 4: CNV/heterogeneity statistics (per superpopulation, per chromosome,
   `Complete`-only vs all) + figures A/B/C.

## 5. Scratchpad — exact commands to copy/paste
```bash
cd /storage/brno2/home/patrik-chupac/PV269/Project
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

# --- regression tests (all local, no cluster) ------------------------------
python3 -m src.screen_contigs --self-test
python3 -m src.coords
python3 -m src.qc_and_assign --self-test
bash scripts/diagnostics/test_screen_merge.sh          # mock PAF, old vs new (logs/)
bash scripts/diagnostics/test_screen_real_contig.sh    # real contig before/after (logs/)
bash scripts/diagnostics/test_stage2_array.sh          # full array script end-to-end (logs/)
bash scripts/diagnostics/test_stage3_qc.sh             # Stage 3 classifier + PBS dry run (logs/)

# --- Stage 2 -> 3 tables (already done, re-runnable) -----------------------
python3 -m src.parse_bed                   # -> results/tables/units_master.tsv (5 s)
python3 -m src.parse_bed --limit 5         # quick look, writes nothing
python3 -m src.parse_bed --tags HG005_hap1 # one haplotype
bash scripts/diagnostics/validate_reverse_roundtrip.py   # the 66 '-' units -> results/qc/reverse_roundtrip.tsv
python3 scripts/diagnostics/define_chm13_arrays.py       # re-derive CHM13 array landmarks

# --- Stage 3 (the human submits) ------------------------------------------
qsub scripts/03_map_and_qc.pbs             # -J 1-462%20, 4 cpus, 24 GB, 2 h
qstat -u $USER -J
python3 -m src.qc_and_assign --merge       # -> results/tables/{array_qc,cnv_summary}.tsv
python3 -m src.qc_and_assign --summary results/tables/array_qc.tsv
python3 -m src.qc_and_assign --tag HG00097_hap1 --paf <tag>.paf --dry-run   # single haplotype
# resubmit everything (safe: finished tasks exit 0 immediately)
qsub scripts/03_map_and_qc.pbs

# --- diagnostics ------------------------------------------------------------
bash scripts/diagnostics/probe_env.sh
bash scripts/diagnostics/andro_smoke.sh && less logs/andro_smoke.txt
```

