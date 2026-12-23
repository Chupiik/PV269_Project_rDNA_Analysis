# 2026-12-15 | Completed cohort and independent flank QC

The user completed the pilot and remaining 461 CIGAR mapping tasks. Keep the
raw local_flanks_v2 shards unchanged. The production merge is now
`python3 -m src.merge_cohort`. It validates the shards then separates flank
recovery from chromosome confidence. Use results/tables and results/figures,
including the regenerated reverse-orientation dotplot. The review preview and
older counts are obsolete. No additional cluster work is required for this revision.

The 13,521 arrays include 345 Complete (2,206 units), 13,176 Truncated and
zero Ambiguous. Chromosome confidence is anchored for 646, tentative for 335
and unresolved for 12,540. Only 22 Complete have anchored labels. The primary
chr field excludes tentative calls. Exploratory within-haplotype comparisons
average differences per person, with and without tentative calls. Neither
set has BH-significant pairs. Avoid interpreting sparse recovery as absence.
No scheduler submissions by the agent. Run bash scripts/diagnostics/test_local.sh
for five module self-tests and nine regression tests.

## Archived context through December 13

The earlier decisions and numbers below are historical. The sections above
and the revised README take precedence.

# Active Context — Where we are RIGHT NOW

> Last updated: **2026-12-13** (Stage 4 **audited**: every superpopulation analysis is now **hifiasm-only primary** (450 assigned haplotypes / 225 individuals; HG005's 2 haplotypes / 1 individual unassigned), while verkko stays in cohort totals, assembler comparisons and chromosome/intra-array analyses; a runtime guard now refuses to mix `next_start` with the `end_minus_start` last-unit estimator; **PBS profile fixed**: SGE `-cwd` removed, `scripts/qsub_retry.sh` added, `logs/` auto-created, 1 job/s + 1 status check/s throttling, `restart-times: 3`; stats self-test 38/38, figure self-test 19/19, full 462+462 DAG dry-run clean. Nothing is waiting for a cluster job.)

## 1. Current state (one paragraph)
**All four stages are finished.** Stage 2 produced **50,895 RDNA units** (50,829 `+` / 66 `-`) for
462 haplotypes; Stage 3 (`src/qc_and_assign.py`, PBS array `-J 1-462%20`) merged with **0 failed
tasks** into `results/tables/array_qc.tsv` (**13,523 tandem arrays: 568 `Complete` / 12,955
`Truncated`**, 2,148 assigned to chr13/14/15/21/22 and 11,375 `acrocentric_unassigned`) and
`results/tables/cnv_summary.tsv` (19,254 rows). **Stage 4A** (`src/stats_profile.py`) reuses those
columns verbatim and writes `stats_cnv.tsv` (137 rows), `stats_sv.tsv` (135 rows) and a readable
`stage4_summary.txt` (hifiasm-only primary superpopulation tests, with explicit
`n_total`/`n_assigned`/`n_unassigned` provenance); **Stage 4B** (`src/plot_figures.py`) draws Figures A/B/C (300 dpi PNG + vector
PDF) plus three `andro -p ref` dotplots. Headline numbers: **110.2 mean haploid / 220.3 mean diploid
copies** (median 109 / 215, range 5–259 / 15–445), **7.6 haploid Complete-only** (lower bound),
**34.4 % of reliable units are length-shifted** (13,245 contractions < 43,838 bp, 4,281 expansions
> 45,838 bp), **66 units in 11 arrays sit on the `-` strand and every one of those arrays is fully
inverted**. Superpopulation tests are now **hifiasm-only by default** (450 assigned
haplotypes / 225 individuals): haploid p = 0.0014, diploid p = 0.0280. The 10
verkko haplotypes (8 in EUR) are no longer pooled into those tests — their
collapsed arrays and lack of unplaced contigs had depressed EUR unit counts. The old "boundary enrichment" was a **length-estimator
artifact**: `first_unit` and `interior_unit` both use `next_start` (23.6 % vs 23.6 %, Fisher OR 1.002,
p = 0.945), while `last_unit` uses `end - start` (65.2 %) and is now reported separately. Homologue
CNV is correlated (Spearman rho = 0.567, p = 4.4e-21); IGS carries **672.6×** the 45S variance.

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
| CNV vs superpopulation, hifiasm-only (haploid / diploid) | KW p = 0.0014 / 0.0280, 4/10 and 1/10 pairs BH-significant; N = 450 / 225 assigned (452 / 226 total) |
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
| shift rate by superpopulation | hifiasm-only per-entity rates: individual KW p = 1.71e-09 (N = 225), haplotype p = 2.89e-14 (N = 450); unit-level table is descriptive only |
| shift rate by `phasing` | chi2 p = 6.4e-31 (trio lower than hic) |
| inverted arrays vs QC status | 5/568 Complete vs 6/12,955 Truncated, Fisher **OR 19.2**, p = 4.8e-05 |
| array position (3 separate groups) | first 2,342/9,917 (23.6 %), interior 6,474/27,455 (23.6 %), **last 6,464/9,908 (65.2 %, `end_minus_start` artifact)** |
| first vs interior (same `next_start` estimator) | Fisher OR 1.002, p = 0.945; MWU on \|Δ\| Cliff δ = 0.007, p = 0.280 — **no boundary effect** |
| hifiasm-only Complete-only CNV by superpopulation | haploid KW p = 0.0926 (0/10 BH pairs), N = 450 assigned |
| per-individual / per-haplotype shift rate by superpopulation | KW p = 1.71e-09 / 2.89e-14 (N = 225 / 450 assigned); Complete-arrays-only p = 3.80e-04 / 2.17e-05 (N = 198 / 306) |
| 45S core vs IGS | median 13,354 vs 31,397 bp; SD 280.5 vs 7,274.7; Levene p < 1e-300, variance ratio **672.6×** |
| homologue CNV (hap1 vs hap2) | Spearman ρ = 0.567 (N = 231), hifiasm-only ρ = 0.538 (N = 226); trio pat/mat Wilcoxon p = 0.163, hic hap1/hap2 p = 1.7e-04 |
| biological sex (diploid CNV) | female n = 116 mean 224.6 vs male n = 115 mean 216.0; MWU p = 0.475 |
| all-assigned-array sensitivity (N = 2,148) | KW p = 0.536 — per-chromosome array-size conclusion holds without the Complete filter |

### Stage 4B deliverables (`results/figures/`)
| File | Content |
|---|---|
| `figA_assembly_qc.{png,pdf}` | (a) stacked Complete/Truncated proportions per chromosome + unassigned (counts + % on bars); (b) Complete recovery by `assembly_method` and `phasing` with Wilson 95 % CI |
| `figB_cnv_distributions.{png,pdf}` | violins + inner boxplots: hifiasm-only haploid/diploid CNV by superpopulation (N = 450 / 225 assigned, 452 / 226 total, HG005 unassigned noted) + all-assembler Complete-array CNV by chromosome (`n=` in tick labels, KW p in titles) |
| `figC_intra_array_waterfall.{png,pdf}` | (a) 568-row unit-class waterfall (Canonical / Length shift / Inversion / Unreliable) sorted shortest → longest + span strip; (b) unit-length distribution around 44,838 bp (log-y counts per 250 bp bin + KDE) |
| `dotplots/figD1_canonical.png` | `HG02559_hap1` chr13 `CM088240.1:2907171-3039208` (132 kb, 3 canonical `+` units) |
| `dotplots/figD2_length_shift.png` | `HG02392_hap2` chr14 `CM099895.1:2861592-3062490` (201 kb, 5/5 length-shifted) |
| `dotplots/figD3_inversion.png` | `NA19159_hap2` chr14 `JBJXQM010000048.1:4901830-5392522` (491 kb, 11/11 inverted, sliced as **reverse complement**) |
| `dotplots/dotplots.tsv` | provenance for the three dotplots (region, orientation, shown unit, panel count) |

### Reproducible Snakemake workflow (`Snakefile`, `config/`, `profiles/`, `docs/`)
| Item | Value |
|---|---|
| Snakemake binary (preferred) | `/storage/brno2/home/patrik-chupac/miniconda3/envs/verkko_env/bin/snakemake` (**7.32.4**, no install) |
| Snakemake module (alternative) | `snakemake/6.15.1-gcc-10.2.1-y2jhxcw` (`module load snakemake`) |
| DAG | `build_manifest` → `build_batch_tasks` (462 tags) → `annotate_rdna` (462) → `parse_bed` → `map_and_qc` (462) → `merge_qc` → `stats_profile` → `plot_figures`; optional `dotplots` |
| Completion tokens | `results/bed/{tag}.done` and `results/qc/array_qc/{tag}.done` (both `ancient()`), so **0 heavy jobs** are re-queued |
| Dry run verified | `snakemake -n --profile profiles/metacentrum` → **"Nothing to be done"**; `--forceall --dag` (dry-run only) shows 462 `annotate_rdna` + 462 `map_and_qc` nodes |
| PBS profile | `qsub -l select=1:ncpus={threads}:mem={resources.mem_mb}mb:scratch_local={resources.scratch_mb}mb -l walltime={resources.walltime}`; Stage 1/3-merge/4 are `localrules` |
| Clean-checkout bootstrap | `snakemake --until build_batch_tasks`, then re-run (tags are read at parse time) |
| Portable paths | `PROJECT = Path(workflow.basedir).resolve()`; no `project_root` override; profile uses `-o {PROJECT}/logs`; a `/tmp` clone dry run schedules only clone-local targets (0 references to the original checkout) |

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
| D23 | Array-position analysis uses **three groups** (`first_unit`, `interior_unit`, `last_unit`), never a pooled "boundary" | first + interior share `next_start`; last uses `end - start`, whose 65.2 % shift rate is an estimator artifact (first vs interior OR 1.002, p = 0.945) |
| D24 | Superpopulation SV inference uses **per-individual / per-haplotype shift rates**, not unit-level chi-square | units within a haplotype are pseudoreplicated; unit-level counts stay descriptive only, and Complete-arrays-only rates are reported alongside |
| D25 | **Every superpopulation-stratified analysis is hifiasm-only primary** (CNV, QC rates, length-shift rates); no pooled-plus-secondary duplicate is reported | 4/5 verkko individuals (8/10 haplotypes) are EUR and have almost no unplaced contigs, which depressed EUR unit counts; N = 450 assigned haplotypes / 225 individuals, with HG005's 2 unassigned haplotypes / 1 individual explicit in `n_total` vs `n_a` |
| D26 | Snakemake reads the 462 tags **at parse time** from `batch_tasks.tsv` (two-step bootstrap) | Snakemake 6.15/7.32 on this cluster did not re-evaluate checkpoint-dependent input functions reliably; a `--until build_batch_tasks` bootstrap is explicit and robust |
| D27 | Snakemake completion inputs are `ancient()` | the 462 Stage 2 + 462 Stage 3 jobs are already done; only missing markers trigger work, so a dry run schedules **0** heavy jobs |
| D28 | Snakemake paths are anchored at `workflow.basedir`, never a hard-coded `project_root` | a fresh `git clone` writes to its own `results/`/`logs/`; the PBS profile uses `-o {PROJECT}/logs/`; external read-only data and tool installs remain absolute |
| D29 | PBS submission goes through `scripts/qsub_retry.sh`, never SGE `-cwd` | PBS Pro rejects `-cwd`; the wrapper creates `logs/` and retries transient Kerberos/PBS failures, while `max-jobs-per-second: 1`, `max-status-checks-per-second: 1` and `restart-times: 3` prevent submission bursts and retry failed jobs |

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
| R11 | QC tests treat **one array as one observation** (568 arrays in 462 haplotypes) | p-values describe assembly/array structure, not population genetics | superpopulation CNV tests use whole-haplotype / whole-individual values; SV shift tests now use per-individual / per-haplotype rates, and the unit-level superpopulation chi-square was removed (descriptive counts only) |
| R12 | Array-edge length-shift artifact | `last_unit` uses `end - start` and shows 65.2 % shifted, while `first_unit`/`interior_unit` share `next_start` (23.6 %/23.6 %) | **fixed**: three separate position groups; first vs interior Fisher OR 1.002, p = 0.945; the `end_minus_start` caveat is printed in `stats_sv.tsv` and `stage4_summary.txt` |
| R13 | Inversions are extremely sparse (66 units / 11 arrays) | chi-square cells fall below 5 expected counts | Fisher exact used for the 2×2 (OR 19.2), per-chromosome result flagged `expect_small_cells` |

## 4. Immediate next steps (ordered)
1. **[me]** Turn `results/tables/stage4_summary.txt` + Figures A/B/C into Slide 6 of the
   presentation (Figure A = left, Figure B = middle, Figure C = right, one dotplot as inset).
2. **[optional]** `python3 -m src.stats_profile --self-test` and
   `python3 -m src.plot_figures --self-test` are the regression gates for any later edit
   (36/36 and 18/18 checks currently).
3. **[optional]** Re-run the Snakemake dry run after any pipeline change:
   `snakemake -n --profile profiles/metacentrum` must stay at **0 jobs**.
4. **[optional]** If a sharper CNV estimate is wanted: relax `Complete` to "array flanked on the
   q-arm side only" and re-run Stage 3 (`--merge`) — but that changes D12, so decide explicitly.
5. **[optional]** Resolve the 11,375 `acrocentric_unassigned` arrays by mapping arrays (not
   contigs) to CHM13 p-arm haplotypes; would turn CNV-per-chromosome into a real estimate.
6. **No cluster job is needed** for anything currently planned.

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
python3 -m src.stats_profile --self-test   # 36/36 logic checks
python3 -m src.stats_profile               # -> stats_cnv.tsv, stats_sv.tsv, stage4_summary.txt
python3 -m src.plot_figures --self-test    # 18/18 logic checks (incl. all 12 stat keys)
python3 -m src.plot_figures                # -> figures A/B/C (png+pdf) + dotplots (~3 min)
python3 -m src.plot_figures --skip-dotplots # figures only (~8 s)
python3 -m src.plot_figures --only-dotplots # dotplots only
less results/tables/stage4_summary.txt     # the readable report
ls results/figures results/figures/dotplots

# --- Snakemake (human; agent only ever uses -n / --dag) ---------------------
SMK=/storage/brno2/home/patrik-chupac/miniconda3/envs/verkko_env/bin/snakemake
$SMK -n -p --profile profiles/metacentrum  # dry run: 0 jobs
$SMK --profile profiles/metacentrum        # submits only missing jobs via qsub
$SMK --profile profiles/metacentrum --until build_batch_tasks  # clean bootstrap
$SMK --profile profiles/metacentrum dotplots                   # optional
$SMK --forceall --profile profiles/metacentrum --dag > tmp/full_dag.dot  # DAG check only
grep -c 'label = "annotate_rdna' tmp/full_dag.dot   # 462
grep -c 'label = "map_and_qc' tmp/full_dag.dot     # 462

# --- diagnostics ------------------------------------------------------------
bash scripts/diagnostics/probe_env.sh
bash scripts/diagnostics/andro_smoke.sh && less logs/andro_smoke.txt
```

