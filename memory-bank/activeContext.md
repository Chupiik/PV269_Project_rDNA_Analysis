# Active Context — Where we are RIGHT NOW

> Last updated: **2026-12-05** (Stage 3 `--merge` done — 0 failed tasks; **Stage 4 statistics + figures complete**: `stats_cnv.tsv`, `stats_sv.tsv`, `stage4_summary.txt`, Figures A/B/C (PNG+PDF) and the `andro -p ref` dotplots are on disk. Nothing is waiting for a cluster job.)

## 1. Current state (one paragraph)
**All four stages are finished.** Stage 2 produced **50,895 RDNA units** (50,829 `+` / 66 `-`) for
462 haplotypes; Stage 3 (`src/qc_and_assign.py`, PBS array `-J 1-462%20`) merged with **0 failed
tasks** into `results/tables/array_qc.tsv` (**13,523 tandem arrays: 568 `Complete` / 12,955
`Truncated`**, 2,148 assigned to chr13/14/15/21/22 and 11,375 `acrocentric_unassigned`) and
`results/tables/cnv_summary.tsv` (19,254 rows). **Stage 4A** (`src/stats_profile.py`) reuses those
columns verbatim and writes `stats_cnv.tsv` (110 rows), `stats_sv.tsv` (55 rows) and a readable
`stage4_summary.txt`; **Stage 4B** (`src/plot_figures.py`) draws Figures A/B/C (300 dpi PNG + vector
PDF) plus three `andro -p ref` dotplots. Headline numbers: **110.2 mean haploid / 220.3 mean diploid
copies** (median 109 / 215, range 5–259 / 15–445), **7.6 haploid Complete-only** (lower bound),
**34.4 % of reliable units are length-shifted** (13,245 contractions < 43,838 bp, 4,281 expansions
> 45,838 bp), **66 units in 11 arrays sit on the `-` strand and every one of those arrays is fully
inverted**. Superpopulation copy number is **not** significantly different (haploid KW p = 0.094,
diploid p = 0.288); array completeness **is** (hifiasm 4.0 % vs verkko 45.2 %, p = 3.2e-56).

### Stage 3 cohort totals (`results/tables/array_qc.tsv`, `cnv_summary.tsv`)
| Quantity | Value |
|---|---|
| haplotypes / diploid individuals | 462 / 231 |
| tandem arrays | **13,523** |
| `Complete` / `Truncated` | **568 (4.2 %) / 12,955** |
| assigned to chr13/14/15/21/22 | **2,148** (chr13 413, chr14 440, chr15 437, chr21 391, chr22 467) |
| `acrocentric_unassigned` | **11,375** (84.1 %; 36 of them `Complete`) |
| Complete rate, assigned / unassigned | 20.1–34.7 % (chr22 best) / 0.3 % |
| Complete rate by `assembly_method` | hifiasm 540/13,461 (4.0 %), **verkko 28/62 (45.2 %)** |
| Complete rate by `phasing` | trio 275/7,861 (3.5 %), hic 293/5,662 (5.2 %) |
| `cnv_summary.tsv` rows | 19,254 |

### Stage 4A headline statistics (`stats_cnv.tsv`, `stats_sv.tsv`)
| Test | Result |
|---|---|
| haploid total CNV, mean / median (n=462) | 110.2 / 109 (q1–q3 87–133, range 5–259) |
| diploid total CNV, mean / median (n=231) | 220.3 / 215 (q1–q3 181.5–258, range 15–445) |
| Complete-only CNV, haploid → diploid | 7.6 → 15.2 (median 5 → 12) |
| CNV vs superpopulation (haploid / diploid) | KW p = 0.094 / 0.288, **0/10** pairs BH-significant |
| Complete-array CNV vs chromosome (per array) | KW p = 0.977 (no chromosome is intrinsically bigger) |
| Complete CNV per haplotype-chromosome, zeros included | KW p = 3.3e-07, 4/10 pairs significant; **every** assigned chromosome < chr22 (Cliff δ ≈ −0.15) |
| Complete CNV per haplotype-chromosome, ≥1 Complete array | KW p = **0.92** → chr22 is not a bigger array set, it is **recovered more often** (34.7 % vs 20.1–24.5 %) |
| `Complete` vs `Truncated` by chromosome (assigned) | chi2 = 34.2, p = 6.8e-07, V = 0.13 |
| `Complete` vs `Truncated` by `assembly_method` | chi2 = 249.6, **p = 3.2e-56**, V = 0.14 (Fisher OR 0.05) |
| `Complete` vs `Truncated` by `phasing` | chi2 = 22.6, p = 2.0e-06, V = 0.04 |
| length-shifted units (reliable) | **17,526 / 50,884 = 34.4 %** (2 of the 17,528 flagged units have unreliable lengths) |
| contractions / expansions | 13,245 (< 43,838 bp, median 39,870) / 4,281 (> 45,838 bp, median 46,860) |
| canonical units | 33,358 (median 44,850 bp) |
| inversions | **66 units, 11 arrays, 0 mixed-strand arrays** (all 11 fully inverted) |
| shift rate by chromosome (assigned) | 24.3–29.1 % (chr14 lowest, chr13 highest); chi2 p = 2.8e-04 |
| shift rate by superpopulation | AFR 28.9 % → SAS 40.3 %; chi2 p = 3.6e-91 (V = 0.09) |
| shift rate by `phasing` | chi2 p = 6.4e-31 (trio lower than hic) |
| inverted arrays vs QC status | 5/568 Complete vs 6/12,955 Truncated, Fisher **OR 19.2**, p = 4.8e-05 |
| length shifts at array boundary (`unit_index` 0 / last) | 8,806/19,825 (44.4 %) vs 6,474/27,455 (23.6 %) interior, OR 2.59, p < 1e-300 |
| mean \|Δ\| from canonical, boundary vs interior | MWU p < 1e-300, Cliff δ = 0.27 |

### Stage 4B deliverables (`results/figures/`)
| File | Content |
|---|---|
| `figA_assembly_qc.{png,pdf}` | (a) stacked Complete/Truncated proportions per chromosome + unassigned (counts + % on bars); (b) Complete recovery by `assembly_method` and `phasing` with Wilson 95 % CI |
| `figB_cnv_distributions.{png,pdf}` | violins + inner boxplots: haploid CNV by superpopulation, diploid CNV by superpopulation, Complete-array CNV by chromosome (`n=` in tick labels, KW p in titles) |
| `figC_intra_array_waterfall.{png,pdf}` | (a) 568-row unit-class waterfall (Canonical / Length shift / Inversion / Unreliable) sorted shortest → longest + span strip; (b) unit-length distribution around 44,838 bp (log-y counts per 250 bp bin + KDE) |
| `dotplots/figD1_canonical.png` | `HG02559_hap1` chr13 `CM088240.1:2907171-3039208` (132 kb, 3 canonical `+` units) |
| `dotplots/figD2_length_shift.png` | `HG02392_hap2` chr14 `CM099895.1:2861592-3062490` (201 kb, 5/5 length-shifted) |
| `dotplots/figD3_inversion.png` | `NA19159_hap2` chr14 `JBJXQM010000048.1:4901830-5392522` (491 kb, 11/11 inverted, sliced as **reverse complement**) |
| `dotplots/dotplots.tsv` | provenance for the three dotplots (region, orientation, shown unit, panel count) |

### Stage 2 measured totals (authoritative, unchanged)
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
| D16 | Stage 4 **reads** `Complete`/`Truncated`, `chr`, `length_shifted` and every CNV scope from the Stage 3 tables and never re-derives them | one definition in the codebase; a caption and `stats_cnv.tsv` cannot disagree |
| D17 | Diploid CNV is rebuilt as the **sum of a sample's two `haplotype` rows** (`derived_from=haplotype` in `notes`) | Stage 3 writes `diploid`/`diploid_chr` **per haplotype task** (a PBS task sees one haplotype), so `sum(n_units)` over those rows = 50,895 = the haploid total |
| D18 | The array⇄unit join key is **`(tag, contig, strand, array_id)`** | `array_id` restarts at `0` per strand: 3 contigs carry both a `+` and a `-` array with `array_id == "0"`, which silently merged them (39,258 vs 50,895 units, 7 vs 5 inverted Complete arrays) |
| D19 | Figures are **pure matplotlib + numpy + scipy** (no seaborn/pandas) | matplotlib 3.11 + pandas 3.0 is an untested pairing here and the rest of `src/` uses `csv`, not pandas; violins + inner boxes are ~40 lines |
| D20 | p-values on figures are **looked up in `stats_cnv.tsv` / `stats_sv.tsv`**, never recomputed in the plot code | the figure and the table can never disagree; the plot script warns if the stats tables are missing |
| D21 | `-` strand arrays are dot-plotted from a **reverse-complement slice** (`samtools faidx -i`) with the record header rewritten | `andro` reports rDNA only in the forward orientation (D3), so a forward slice of an inverted array yields **zero** panels |
| D22 | Only **one published panel per exemplar array** (the unit with the largest \|Δ\|; all panels stay in `tmp/dotplots/panels/`) | Slide 6 needs 3 dotplots, not 19; `dotplots.tsv` records which unit each PNG shows |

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
| R10 | Only 568/13,523 arrays (4.2 %) are `Complete`, and **verkko is only n = 62** | Complete-only CNV (7.6 per haploid) is a **lower bound**, and the 45 % verkko rate has a wide Wilson CI (33–58 %) | every Complete-only row is labelled `Complete arrays only` in `notes`; the summary states the lower-bound caveat explicitly |
| R11 | QC tests treat **one array as one observation** (568 arrays in 462 haplotypes) | p-values describe assembly/array structure, not population genetics | superpopulation tests use whole-haplotype / whole-individual values (the independent units); the caveat is printed in `stage4_summary.txt` |
| R12 | Boundary "enrichment" of length shifts | edge lengths come from different estimators (`next_start` for the first unit, `end-start` for the last) | reported (OR 2.59) **with** the methodological caveat in `stats_sv.tsv` notes and in the summary |
| R13 | Inversions are extremely sparse (66 units / 11 arrays) | chi-square cells fall below 5 expected counts | Fisher exact used for the 2×2 (OR 19.2), per-chromosome result flagged `expect_small_cells` |

## 4. Immediate next steps (ordered)
1. **[me]** Turn `results/tables/stage4_summary.txt` + Figures A/B/C into Slide 6 of the
   presentation (Figure A = left, Figure B = middle, Figure C = right, one dotplot as inset).
2. **[optional]** `python3 -m src.stats_profile --self-test` and
   `python3 -m src.plot_figures --self-test` are the regression gates for any later edit
   (18/18 and 14/14 checks currently).
3. **[optional]** If a sharper CNV estimate is wanted: relax `Complete` to "array flanked on the
   q-arm side only" and re-run Stage 3 (`--merge`) — but that changes D12, so decide explicitly.
4. **[optional]** Resolve the 11,375 `acrocentric_unassigned` arrays by mapping arrays (not
   contigs) to CHM13 p-arm haplotypes; would turn CNV-per-chromosome into a real estimate.
5. **No cluster job is needed** for anything currently planned.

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

# --- Stage 3 (already merged: 0 failed tasks) ------------------------------
python3 -m src.qc_and_assign --merge       # -> results/tables/{array_qc,cnv_summary}.tsv
python3 -m src.qc_and_assign --summary results/tables/array_qc.tsv
python3 -m src.qc_and_assign --tag HG00097_hap1 --paf <tag>.paf --dry-run   # single haplotype
# resubmit everything (safe: finished tasks exit 0 immediately)
qsub scripts/03_map_and_qc.pbs

# --- Stage 4 (all local, no cluster) ---------------------------------------
python3 -m src.stats_profile --self-test   # 18/18 logic checks
python3 -m src.stats_profile               # -> stats_cnv.tsv, stats_sv.tsv, stage4_summary.txt
python3 -m src.plot_figures --self-test    # 14/14 logic checks
python3 -m src.plot_figures                # -> figures A/B/C (png+pdf) + dotplots (~3 min)
python3 -m src.plot_figures --skip-dotplots # figures only (~20 s)
python3 -m src.plot_figures --only-dotplots # dotplots only
less results/tables/stage4_summary.txt     # the readable report
ls results/figures results/figures/dotplots

# --- diagnostics ------------------------------------------------------------
bash scripts/diagnostics/probe_env.sh
bash scripts/diagnostics/andro_smoke.sh && less logs/andro_smoke.txt
```

