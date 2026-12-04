# Active Context — Where we are RIGHT NOW

> Last updated: **2026-12-03** (Stage 1 pilot finished; three pilot defects fixed; Stage 2 ready to submit)

## 1. Current state (one paragraph)
**Stage 1 is complete and green.** Pilot job **26260483** (`HG00097_hap1`) exited 0 and found
**194 forward (`+`) RDNA units on 48 window records** and **0 reverse (`-`) units**
(`andro_forward` 1207 s / 1.6 GB RSS, `revcomp` 200 s, `andro_reverse` 307 s, whole job ≈ 34 min).
Its log exposed three defects, all now fixed and regression-tested:
**(1)** the screening step produced **3,561 overlapping windows covering 7,536 Mb (248 % of the
3.03 Gbp genome)** because `±1 Mb` padding was never merged — `src/screen_contigs.py` now filters
hits to an alignment block `>= 2 kb` and merges overlapping/adjacent padded intervals
(mock: 1,174 → 50 windows / 59 Mb; real contig `JBIRDD010000049.1`: 151 → 16 windows);
**(2)** the window-frame coordinate rule is now code (`src/coords.window_bed_to_contig()`, Rule 3)
plus the "absent `.rev.bed` = 0 reverse units" rule (Rule 4);
**(3)** `results/qc/batch_tasks.tsv` (462 indexed tasks) and `scripts/02_andro_array.pbs`
(`#PBS -J 1-462%30`, 2 h, 8 GB, idempotent `.done` markers) are ready.
**Nothing has been submitted for Stage 2 — the human runs `qsub` (see §5).**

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

## 3. Open questions / risks
| # | Item | Impact | Mitigation |
|---|---|---|---|
| R1 | Real window total per haplotype is larger than the mock (contig `JBIRDD010000049.1` alone needs 109 Mb) | each task extracts/annotates more than the 59 Mb ideal | measured `andro` ≈ 110 s per Gbp on real windows, so 2 h walltime is ample; watch `results/qc/batch/<tag>.timing.tsv` |
| R2 | No `chr` labels in contigs → Stage 3 needs whole-contig alignments | contig-level PAF for 462 haplotypes is heavy | align only rDNA-positive contigs + flanks (bgzf random access) |
| R3 | 45 contigs < 1 Mb per haplotype → many unplaced/short contigs | could hide truncated arrays | keep them; that is what `Truncated` classification is for |
| R4 | Arrays split across contig breaks | CNV undercount per chromosome | report `Truncated` explicitly + `acrocentric_unassigned` bucket |
| R5 | 462 × 2 `andro` passes is the dominant cost | ~1 week of wall-clock if serialised | `%30` throttling; 34 min/pilot → ≈ 462/30 × 35 min ≈ 9 h elapsed |
| R6 | `.rev.bed` absence misread as failure | wrong "failed task" counts | Rule 4 + `.done` markers carry `fwd_units`/`rev_units` explicitly |

## 4. Immediate next steps (ordered)
1. **[user]** `python3 -m src.build_batch_tasks` (refresh) then `qsub scripts/02_andro_array.pbs` — see §5.
2. **[user]** monitor with `qstat -u $USER -J` and `python3 -m src.build_batch_tasks --status`.
3. **[me]** Stage 3: `src/parse_bed.py` → `results/tables/units_master.tsv` using
   `coords.window_bed_to_contig()` (Rule 3) + `anchor_spacings` (Rule 2b).
4. **[me]** Stage 3b: `minimap2 -x asm5` of rDNA-positive contigs vs T2T-CHM13 for
   chr13/14/15/21/22 assignment and PJ/DJ classification.
5. Stage 4: CNV/heterogeneity statistics + figures A/B/C.

## 5. Scratchpad — exact commands to copy/paste
```bash
cd /storage/brno2/home/patrik-chupac/PV269/Project
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

# --- regression tests (all local, no cluster, ~3 min total) ---------------
python3 -m src.screen_contigs --self-test
python3 -m src.coords
bash scripts/diagnostics/test_screen_merge.sh          # mock PAF, old vs new (logs/)
bash scripts/diagnostics/test_screen_real_contig.sh    # real contig before/after (logs/)
bash scripts/diagnostics/test_stage2_array.sh          # full array script end-to-end (logs/)

# --- Stage 2 ---------------------------------------------------------------
python3 -m src.build_batch_tasks            # 462 rows + integrity check
qsub scripts/02_andro_array.pbs             # uses #PBS -J 1-462%30 (2 h, 2 cpus, 8 GB)
qsub -J 1-462%60 scripts/02_andro_array.pbs # more concurrency
qstat -u $USER -J ; python3 -m src.build_batch_tasks --status
# resubmit everything (safe: done tasks exit 0 immediately)
qsub scripts/02_andro_array.pbs
# inspect the outcome
awk -F'\t' 'FNR==1{next} {print}' results/bed/*.done | head
ls results/qc/batch/*.failed 2>/dev/null

# --- diagnostics ------------------------------------------------------------
bash scripts/diagnostics/probe_env.sh
bash scripts/diagnostics/andro_smoke.sh && less logs/andro_smoke.txt
```
