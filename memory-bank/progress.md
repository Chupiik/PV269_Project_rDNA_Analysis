# Progress Log

## 2026-12-01 — Session 1: Initialization & environment validation

### ✅ Completed
| # | Task | Evidence |
|---|---|---|
| 1 | `.clineignore` created (sequence/alignment/result/log ignores) | `Project/.clineignore` |
| 2 | `memory-bank/` initialized with all 5 files | `memory-bank/{projectbrief,systemPatterns,techContext,activeContext,progress}.md` |
| 3 | Directory scaffold: `scripts/ src/ notebooks/ results/{bed,tables,figures,qc} logs/ tmp/` | `ls Project` |
| 4 | Read-only environment + data inventory (3 probe scripts) | `scripts/diagnostics/probe_{env,tools,inventory}.sh` → `logs/probe_*.txt` |
| 5 | **Discovered `andro` missing from the cluster**; confirmed it is PyPI `andro==0.3` (rDNA annotator, MIT) | `logs/probe_final.txt`, PyPI JSON metadata |
| 6 | **Installed `andro==0.3`** into Project-local venv `.envs/andro` (with mappy, biopython, numpy, scipy, matplotlib) | `logs/andro_install.txt` |
| 7 | Captured `andro --help` (exact flags) | `logs/andro_install.txt` |
| 8 | **BED schema reverse-engineered + verified** (9 cols, `RDNA` unit rows, `_inc` suffix) | `logs/andro_smoke.txt`, `andro/bed.py` |
| 9 | **Empirically proved the forward-strand-only limitation** (0 rows on RC input, even with `--partial`) | `logs/andro_smoke.txt` §3–§4 |
| 10 | Dotplot mode verified (`-p ref -d dir` → per-unit PNG) | `tmp/plots/*.png` (3 files, smoke only) |
| 11 | Data inventory: 462 haplotype FASTAs / 231 samples / 416 GB; two disjoint naming cohorts; no `chr` in headers | `logs/probe_inventory.txt` |
| 12 | Population vocabulary (28 abbreviations) mapped to 5 superpopulations | `techContext.md` §4.3 |
| 13 | Tool matrix verified: minimap2 (module 2.22 / conda 2.31), bedtools 2.30 (module), samtools+sambamba (conda base) | `logs/probe_tools.txt` |
| 14 | `src/config.py` written (single source of truth: paths, tool resolution, canonical lengths, `SUPERPOP_MAP`) | `src/config.py` |
| 15 | `scripts/diagnostics/validate_config.py` — **6 check groups, all passing** against live env + metadata | `logs/validate_config.txt` |
| 16 | Metadata trap found & handled: `assembly_name` ≠ filename for 4 rows → use `basename(assembly)` URL tail | `logs/meta_edge_cases.txt` |
| 17 | `README.md` with quickstart & rules of engagement | `Project/README.md` |


### ⚠️ Deviations from the original plan (and why)
1. **`andro` was not installed** on MetaCentrum and is **not** a module/bioconda package. Installed from **PyPI**
   into `Project/.envs/andro` instead (pure-Python wheel, no compiler needed; `cargo` absent).
2. **The pipeline needs ×2 `andro` passes.** The tool is forward-strand-only by design, so `+`/`-` arrays cannot be
   separated — or even detected — from a single pass. Stage 2 must therefore run forward **and** reverse-complement.
   This supersedes the "one run per FASTA" assumption in the original 4-stage plan.
3. **Pilot smoke test done locally on ≤135 kb synthetic input** rather than on a full assembly — avoids 0.9 GB
   login-node compute while still validating the BED contract.

### 🔜 Not started (next session)
- `src/build_manifest.py` (manifest of all 462 haplotype FASTAs + metadata join)
- `scripts/01_pilot_andro.pbs` (pilot: 1 haplotype, forward + RC, timing)
- `scripts/02_andro_array.pbs` (4 job arrays) → `results/bed/`
- Stage 3 parsing (`src/parse_bed.py`), minimap2 mapping, PJ/DJ classification
- Stage 4 stats + figures

### 📌 Handover notes
- Everything needed to resume is in `memory-bank/techContext.md` (exact paths/flags) and
  `memory-bank/activeContext.md` §4–§5 (next steps + copy-paste commands).
- Re-run any probe with: `bash scripts/diagnostics/probe_inventory.sh`.
- **No PBS job has been submitted yet** — the pipeline is still pre-Stage-1-pilot.

---

## 2026-12-03 — Session 2: Stage 1 deliverables + two design-changing discoveries

### ✅ Delivered
| # | Item | Evidence |
|---|---|---|
| 1 | `src/build_manifest.py` — joins both metadata tables with the filesystem; **verifies every haplotype label against the `.fai` contig token**; emits `results/qc/manifest.tsv` (466 rows: 462 analysis + 4 references; 231 samples; 412.7 GB; 1391 Gbp; AFR 140 / AMR 88 / EAS 100 / EUR 60 / SAS 72 / unassigned 2) + `--lookup` for jobs | `logs/manifest_build.txt` |
| 2 | `src/fasta_utils.py` — streaming stdlib revcomp (byte-identical to Biopython, verified round-trip), `.fai` parsing | `logs/_module_tests3.txt` |
| 3 | `src/coords.py` — Rule 1, Rule 2, **Rule 2b**, `anchor_spacings`, with self-tests | `python3 -m src.coords` |
| 4 | `src/screen_contigs.py` — PAF→merged padded windows (+ self-test) | `python3 -m src.screen_contigs --self-test` |
| 5 | `scripts/01_pilot_andro.pbs` — forward + RC passes, per-step timing (wall + peak RSS), `$SCRATCHDIR` → `clean_scratch`, publishes `results/bed/*.fwd.bed`, `*.rev.bed` and `results/qc/pilot_timing.tsv` | `bash -n` clean |
| 6 | `scripts/diagnostics/test_pilot_dryrun.sh` — local end-to-end test on synthetic 3-unit arrays (no cluster, no 0.9 GB genome) | `logs/dryrun_final.txt` |

### 🔴 Discovery 1 — `andro` is far too slow for whole genomes
`t ≈ 5 s + 76.5 s per Mb` → **65 h per strand pass** per 3.03 Gbp haplotype
(130 h both passes; ~60,000 CPU-h for 462 haplotypes). ⇒ The pilot (and Stage 2)
now **screen first**: `minimap2` vs `KY962518-ROT` → merge hits into ±1 Mb windows
→ `samtools faidx -r` (bgzf random access, 0.17 s per contig) → `andro` on the
windows only. `MODE=full` is retained only for synthetic tests.

### 🔴 Discovery 2 — Rule 2 needed a correction (found by the dry run, not by theory)
Naive `RDNA` start spacing on a **converted RC** array gives `[72,601, 44,838, 17,075]`
instead of `[44,838, 44,838]`, because the IGS extension lands on the *smallest*
start after mirroring. Measuring on `45S` anchor starts is correct in both
orientations → **Rule 2b**. Both rules are now code + assertions.

### ⏭ Next
1. User submits the pilot (`qsub scripts/01_pilot_andro.pbs`); we read
   `results/qc/pilot_timing.tsv` for real per-Mb cost and unit counts.
2. Then Stage 2 = the same step as a 4-array batch over `manifest.tsv`.
3. Then Stage 3 parsing (`results/tables/units_master.tsv`) using Rule 1 + 2b.

---

## 2026-12-03 — Session 3: pilot triage → window-merge fix, coordinate rules, Stage 2 array

### ✅ Delivered
| # | Item | Evidence |
|---|---|---|
| 1 | **Window-explosion fix** in `src/screen_contigs.py`: 2 kb alignment-block filter, clusters, `±flank` padding + clamping, then **merge of overlapping/adjacent padded intervals**; `max_window` now *tiles* instead of dropping hits; `window_id` = faidx region | `python3 -m src.screen_contigs --self-test` (9 groups, incl. the 47-window pilot contig) |
| 2 | **Mock overlapping-PAF regression** (old `git HEAD` code vs new, same PAF) | `scripts/diagnostics/test_screen_merge.sh` → **1,174 windows / 2,324.7 Mb (219.8 %)** → **50 windows / 59.2 Mb (5.60 %)**; `logs/test_screen_merge.txt` |
| 3 | **Real-data regression on the worst pilot contig** (`HG00097#1#JBIRDD010000049.1`, 129.9 Mb, real `minimap2 -x asm20 -N 200 -p 0.1`) | `scripts/diagnostics/test_screen_real_contig.sh` → **151 windows / 314.1 Mb (241.8 %)** → **16 windows / 109.2 Mb (84.0 %)**, non-overlapping; `logs/screen_real_contig.txt` |
| 4 | **Rule 3** in `src/coords.py`: `WindowRef`, `parse_window_name()`, `window_bed_to_contig()` (forward **and** RC, `win_len = win_end - win_start + 1`, 1-based faidx headers → true 0-based contig BED) | `python3 -m src.coords` (self-test incl. round trip + reduction to Rule 1) and 10 doctests |
| 5 | **Rule 4** documented (module docstring + memory bank): absent `.rev.bed` + `exit=0` ⇒ 0 reverse units, because `publish()` skips 0-byte files and `andro` exits 0 on "no unit" | `src/coords.py` docstring, `systemPatterns.md` §3.3b |
| 6 | `src/build_batch_tasks.py` → **`results/qc/batch_tasks.tsv`** (462 dense task ids from `manifest.tsv`, 4 references excluded, 412.7 GB) + `--status` / `--lookup`; defines the `.done` marker contract | `python3 -m src.build_batch_tasks` → "462 → task_id 1..462, integrity OK" |
| 7 | **`scripts/02_andro_array.pbs`** — PBS array `#PBS -J 1-462%30`, `select=1:ncpus=2:mem=8gb:scratch_local=8gb`, `walltime=02:00:00`, idempotent `.done` skip, per-task timing/screen JSON/failure markers, 0-window tasks recorded as 0 units instead of failing | `bash -n` clean; `DRY_RUN=1 TASK_ID=1` resolves `HG00097_hap1` (EUR) |
| 8 | `scripts/lib/rdna_tools.sh` — one shared tool resolver (`rdna_init`, `rdna_resolve_minimap2`, `rdna_banner`) for stage ≥ 2 jobs | sourced by `02_andro_array.pbs` |
| 9 | **End-to-end test of the array script** on synthetic bgzf assemblies (fwd+RC array / forward-only array), 2 tasks, marker assertions, idempotent rerun | `scripts/diagnostics/test_stage2_array.sh` → fwd 3 / rev 3 (both BEDs) and fwd 3 / rev 0 (no `.rev.bed`), skip on rerun; `logs/test_stage2_array.txt` |
| 10 | `01_pilot_andro.pbs` now passes `--min-aln-len` explicitly (default 2000) | `bash -n` clean |

### 📊 Measured (pilot job 26260483, `HG00097_hap1`)
| Step | Wall | Peak RSS | Rows | Units |
|---|---|---|---|---|
| `screen_minimap2` | 259.7 s | 5.5 GB | 287,243 | – |
| `screen_windows` (old) | 1.5 s | 20 MB | 3,562 | 11,572 hits / 3,561 windows / 7,536 Mb |
| `extract_windows` (old) | 57.0 s | 16 MB | 125.6 M | 7.66 GB FASTA, scratch 16 G |
| `andro_forward` | 1207.3 s | 1.6 GB | 5,187 | **194 (+)** |
| `revcomp` | 200.0 s | 56 MB | – | 7.54 Gbp |
| `andro_reverse` | 307.1 s | 132 MB | **0** | **0 (−)** (0-byte BED, exit 0 → Rule 4) |

### ⚠️ Deviations / corrections
1. The `andro` cost model (76.5 s/Mb) **badly overestimates** the windowed regime: 7.5 Gbp of windows
   took 1,207 s ⇒ ≈ 160 s per Gbp. The model stays conservative for planning, but 2 h walltime per
   task is ample once windows are merged.
2. Merging is not cosmetic: on contig `JBIRDD010000049.1` the rDNA-like hits genuinely span the whole
   contig, so post-merge windows still cover 84 % of *that* contig. Genome-wide totals will therefore be
   larger than the 59 Mb mock figure — expected, and still ~15–25× below the 7.5 Gb the pilot extracted.
3. `clean_scratch` refuses to run outside PBS ("We're out of a job!"); both scripts fall back to
   `rm -rf "$STAGE"`, which is why local tests clean up correctly.

### ⏭ Next
1. User submits Stage 2 (`qsub scripts/02_andro_array.pbs`, `#PBS -J 1-462%30`).
2. Stage 3 parsing with Rule 3 + Rule 2b → `results/tables/units_master.tsv`.

| Item | Value |
|---|---|
| Branch | `main` (unborn-branch default was already `main`) |
| Initial commit | `74c47e1` — *chore: scaffold rDNA project, memory bank, and validated andro toolchain* (15 files, 1,354 insertions) |
| Author | `Patrik Chupac <chupacpatrik23@gmail.com>` |
| Tracked content | `.clineignore`, `.gitignore`, `README.md`, `memory-bank/*.md` (5), `src/{__init__,config}.py`, `scripts/diagnostics/*` (5) |
| Deliberately excluded | `.envs/` (344 MB venv), `results/`, `logs/`, `tmp/`, all `*.fa*`, `*.bed`, `*.paf`, `*.png` |
| `.git` size | 77 KB — lightweight, no sequence data ever enters history |

### Push status: **deferred (user decision, 2026-12-01)**
No remote is configured yet, so the commit is **local only**. Verified at the time:
outbound SSH to `github.com`/`gitlab.com` works, but the cluster key
`SHA256:zYoZPrZsn3JVXsxkm5q8jRXMC/tP13dYFgwLUBXOaw` is **not registered** on either account;
no `gh` CLI, no `GITHUB_TOKEN`, no credential helper, no Composio GitHub connection.

To publish later, pick one:

```bash
cd /storage/brno2/home/patrik-chupac/PV269/Project

# (a) SSH — after adding the key above to the account and creating the repo
git remote add origin git@github.com:<username>/<repo>.git
git push -u origin main

# (b) HTTPS — with a Personal Access Token (do not store the token in the repo)
git remote add origin https://github.com/<username>/<repo>.git
git push -u origin main     # prompts for username + PAT as password
```

> Reminder for the future: keep `git add -A` safe by never relaxing `.gitignore` — the venv alone
> would add ~344 MB and raw assemblies would be catastrophic.


---

## 2026-12-04 — Session 4: Stage 2 finished (462/462), reverse-strand proof, units table, Stage 3 built

### ✅ Delivered
| # | Item | Evidence |
|---|---|---|
| 1 | **Stage 2 closed out: 462/462 tasks, 0 failures** | `results/bed/*.done` (462 markers), `results/qc/batch/*.failed` empty |
| 2 | **`src/parse_bed.py`** — BED → per-unit table using Rule 3 (`coords.window_bed_to_contig`) and Rule 2b (`coords.anchor_spacings` on `45S` starts), `coords.split_arrays` for `array_id`, manifest metadata join, `length_shifted` flag, marker/BED cross-check, `.cmd` provenance sidecar | `python3 -m src.parse_bed` → `results/tables/units_master.tsv` (11.9 MB, 5.1 s) |
| 3 | **Reverse-strand round-trip validated on live data** — window→contig lift, `samtools faidx` slice of the `.fa.gz`, `minimap2 -x asm20` vs `KY962518-ROT` | `scripts/diagnostics/validate_reverse_roundtrip.py` → `results/qc/reverse_roundtrip.tsv`, **9/9 PASS** |
| 4 | **CHM13 rDNA landmarks derived** for chr13/14/15/21/22 (`minimap2 -x asm20` of `KY962518-ROT` vs each whole chromosome) and frozen in `src/config.py` | `scripts/diagnostics/define_chm13_arrays.py` → `results/qc/chm13_rdna_arrays.tsv`, `config.CHM13_RDNA_ARRAYS` |
| 5 | **`src/qc_and_assign.py`** — `Complete`/`Truncated` from DJ+PJ coverage, chromosome from a unique q-arm anchor, CNV scopes `array`/`haplotype_chr`/`haplotype`/`diploid_chr`/`diploid`, `--self-test`, `--tag`, `--merge`, `--out-dir`, `--summary`, `--dry-run` | `python3 -m src.qc_and_assign --self-test` (7 assertions incl. CNV bucketing) |
| 6 | **`scripts/03_map_and_qc.pbs`** — per task: rDNA-contig union from both BEDs (Rule 4 safe) → `samtools faidx -r` extract → acrocentric CHM13 set via a scratch symlink + `faidx` (no 3.1 Gbp copy) → `minimap2 -x asm5` → `src.qc_and_assign`; idempotent `.done`, `.failed`, per-step timing | `bash -n` clean; `DRY_RUN=1 TASK_ID=1` resolves `HG00097_hap1` |
| 7 | **`scripts/diagnostics/test_stage3_qc.sh`** — syntax, self-test, synthetic fixture end-to-end (4 arrays incl. Rule-4-style missing `.rev.bed`), `--merge` into a temp dir, PBS dry run, optional real-PAF check | run → **ALL CHECKS PASSED**, `logs/test_stage3_qc.txt` |
| 8 | Stage 2 codebase committed (`src/`, `scripts/`, `scripts/diagnostics/validate_stage2_test.py`, `memory-bank/`) | `git log` — `12d1364` *feat(stage2): window-screened andro array, batch table, and validation* |

### 📊 Stage 2 cohort totals (`results/tables/units_master.tsv`)
| Quantity | Value |
|---|---|
| haplotypes with units | 462 |
| forward (`+`) / reverse (`-`) units | **50,829 / 66** |
| total repeat units | **50,895** |
| tandem arrays / rDNA contigs | 13,523 / 13,340 |
| reliable / edge-unreliable lengths | 50,884 / 11 |
| canonical (abs Δ ≤ 1 kb) | 33,358 (65.6 %) |
| length-shifted | 17,526 |
| summed unit length | 2,189.8 Mb |

### 🔬 Reverse-strand proof (the 66 `-` units)
`scripts/diagnostics/validate_reverse_roundtrip.py` samples `-` units and, for each one,
re-derives the window→contig interval with `coords.window_bed_to_contig()`, slices ±2 kb from the
bgzf assembly with `samtools faidx`, and aligns the slice to `KY962518-ROT.fa` with
`minimap2 -x asm20`. Every sampled unit came back on the **`-` strand with MAPQ 60** and a
block of **44.2–49.3 kb** (canonical 44,838 bp), e.g.
`HG02922_hap1` 45,299 bp / 93.5 % id, `HG03521_hap2` 45,126 bp / 97.2 % id,
`HG03270_hap2` 45,132 bp / 98.8 % id, `NA20827_hap2` 49,262 bp / 85.7 % id.
**9/9 PASS** (4 in the first run, 5 more in the extended run) → `results/qc/reverse_roundtrip.tsv`.

### 🧭 Stage 3 reference landmarks (T2T-CHM13, 0-based half-open)
| chr | rDNA array | span | DJ (telomeric, 380 kb) | PJ (centromeric, 207 kb) |
|---|---|---|---|---|
| chr13 | 5,770,551–9,347,981 | 3.58 Mb (~80 units) | 5,390,551–5,770,551 | 9,347,981–9,554,981 |
| chr14 | 2,099,541–2,817,834 | 0.72 Mb (~16 units) | 1,719,541–2,099,541 | 2,817,834–3,024,834 |
| chr15 | 2,506,446–4,707,425 | 2.20 Mb (~49 units) | 2,126,446–2,506,446 | 4,707,425–4,914,425 |
| chr21 | 3,108,302–5,604,641 | 2.50 Mb (~56 units) | 2,728,302–3,108,302 | 5,604,641–5,811,641 |
| chr22 | 4,793,798–5,720,638 | 0.93 Mb (~21 units) | 4,413,798–4,793,798 | 5,720,638–5,927,638 |

### ⚠️ Deviations / corrections found this session
1. **`--cs=short` is pure cost.** The first CHM13 alignment used it (223 s, 15.2 GB peak);
   `src.qc_and_assign.read_paf` only reads PAF columns 1–12, so it was dropped → 148 s / 14.0 GB.
   `-t 2` drops further to 10.3 GB but doubles wall time. PBS therefore asks for **24 GB**, not 16.
2. **CNV `array` scope was collapsing rows.** Keying the bucket by `(scope, sample, hap, chr)`
   merged every `acrocentric_unassigned` array into one row; the key now includes
   `contig`+`array_id` (self-test has a two-twin regression for exactly this).
3. **`best_chr_aln_bp` now sums query-side bp**, not `block_len`: repeat-bearing contigs align to
   many targets and the old sum exceeded the contig length.
4. **Only ~5 % of `HG00097_hap1` arrays are `Complete`** — not a classifier bug: 31 of 40 arrays
   sit on **rDNA-only contigs (60–440 kb)**, so `contig_start_edge;contig_end_edge` is the honest
   answer; the fixture test proves a real DJ+rDNA+PJ+q-arm contig classifies `Complete/chr14`.

### ⏭ Next
1. **User** submits `qsub scripts/03_map_and_qc.pbs` (`-J 1-462%20`).
2. **Me**: `python3 -m src.qc_and_assign --merge` → `results/tables/{array_qc,cnv_summary}.tsv`,
   then triage `Truncated` reasons and `acrocentric_unassigned` share per haplotype.
3. Stage 4 statistics + figures A/B/C.

---

## 2026-12-05 — Session 5: Stage 3 merged, Stage 4 statistics + publication figures

### ✅ Delivered
| # | Item | Evidence |
|---|---|---|
| 1 | **Stage 3 `--merge` closed out: 0 failed tasks**, 428 stage-3 task dirs → 13,523 arrays / 19,254 CNV rows | `results/tables/{array_qc,cnv_summary}.tsv` |
| 2 | **`src/stats_profile.py`** (Stage 4A) — RQ1 CNV/QC + RQ2 structural heterogeneity, all columns reused verbatim from Stage 3; writes two tidy tables + a readable report; `--self-test` (18 assertions) | `python3 -m src.stats_profile` → `stats_cnv.tsv` (110 rows), `stats_sv.tsv` (55 rows), `stage4_summary.txt` (121 lines) |
| 3 | **`src/plot_figures.py`** (Stage 4B) — Figures A/B/C at 300 dpi (PNG) + vector PDF, pure matplotlib/numpy/scipy; `--self-test` (14 assertions), `--skip-dotplots`, `--only-dotplots` | `results/figures/fig{A,B,C}_*` (6 files) |
| 4 | **Representative `andro -p ref` dotplots** — `samtools faidx` slice (132 / 201 / 491 kb, all ≤ 500 kb) → `andro -p ref` per slice, one published panel per array + provenance table | `results/figures/dotplots/{figD1_canonical,figD2_length_shift,figD3_inversion}.png`, `dotplots.tsv` |
| 5 | Memory bank (this file + `activeContext.md`) updated; Stage 4 code committed | `git log` |

### 📊 Stage 3 cohort totals
| Quantity | Value |
|---|---|
| haplotypes / diploid individuals | 462 / 231 |
| tandem arrays | 13,523 |
| `Complete` / `Truncated` | **568 (4.2 %) / 12,955** |
| assigned (chr13/14/15/21/22) / `acrocentric_unassigned` | 2,148 / **11,375** |
| Complete rate by method | hifiasm 4.0 % (540/13,461) vs **verkko 45.2 %** (28/62) |
| Complete rate by phasing | trio 3.5 % vs hic 5.2 % |

### 📊 Stage 4 statistics (headlines)
| Question | Answer |
|---|---|
| haploid / diploid copy number | mean **110.2 / 220.3**, median 109 / 215 (range 5–259 / 15–445) |
| Complete-only (lower bound) | 7.6 per haplotype, 15.2 per individual |
| CNV vs superpopulation | **no** signal: haploid KW p = 0.094, diploid p = 0.288, 0/10 pairs after BH |
| array size vs chromosome | no difference (KW p = 0.98); chr22 only *recovers* arrays more often (p = 0.92 once conditioned) |
| array completeness vs method / phasing | **p = 3.2e-56** / p = 2.0e-06 (chi-square) |
| length-shifted units | **17,526 / 50,884 = 34.4 %** (13,245 contractions, 4,281 expansions) |
| inversions | 66 units in **11 arrays, all fully inverted, 0 mixed** |
| shift rate vs chromosome / superpopulation | p = 2.8e-04 / p = 3.6e-91 (AFR 28.9 % → SAS 40.3 %) |
| boundary enrichment | 44.4 % vs 23.6 % shifted at first/last unit, Fisher OR 2.59, p < 1e-300 |

### 🐞 Bug found and fixed (would have corrupted every RQ2 number)
`array_id` in `array_qc.tsv` is numbered **per contig *and* strand**, so the join key
`(tag, contig, array_id)` merged 3 contigs that carry both a `+` and a `-` array with
`array_id == "0"`. Symptoms: 39,258 "units" instead of 50,895, 7 instead of 5 inverted
`Complete` arrays, and 3 phantom "mixed-strand" arrays. Fixed by keying on
`(tag, contig, strand, array_id)` (decision D18) and by re-running Stage 4A; the
`stage4_summary.txt` numbers above are post-fix.

### 🐞 Second trap: `andro` cannot dot-plot an inverted array from a forward slice
A forward 491 kb slice of `NA19159_hap2` (11 units, all `-`) gave **0 rows** — exactly the
Stage-1 discovery (decision D3). The plot code now slices `-` arrays with
`samtools faidx -i` (reverse complement) and rewrites the record header, because `-i`
appends `/rc` and `andro` turns that into a directory path
(`FileNotFoundError: .../<name>/rc_0-45051.png`). Result: 11 clean panels, one published.

### ⚠️ Deviations
1. Figures are **matplotlib-only** (no seaborn, no pandas) — matplotlib 3.11 + pandas 3.0 is
   an untested pairing in this environment and no other `src/` module uses pandas (D19).
2. `p = 0` in chi-square output is rendered as `p < 1e-300`, and `epsilon^2` can be slightly
   negative (bias-corrected estimator) — both are cosmetic, not errors.
3. The "boundary enrichment" result is reported **with** a caveat: the first/last unit lengths
   come from different estimators (`next_start` vs `end-start`) than interior units.

### ⏭ Next
1. Slide 6 (Figure A/B/C + one dotplot inset) from `stats*` + `results/figures/`.
2. Optional: relax the `Complete` definition (D12) and re-merge Stage 3 for a sharper CNV;
   or map `acrocentric_unassigned` arrays to CHM13 p-arm haplotypes.
---

## 2026-12-12 — Session 6: Stage 4 statistical revision + Snakemake workflow

### ✅ Delivered
| # | Item | Evidence |
|---|---|---|
| 1 | **Array-position artifact fixed** in `src/stats_profile.py`: three groups (`first_unit`, `interior_unit`, `last_unit`), Fisher + MWU only for the comparable `next_start` pair | `stats_sv.tsv` (`shift_at_array_position`, `shift_first_vs_interior_unit`, `deviation_first_vs_interior_unit`); first 23.6 % vs interior 23.6 %, OR 1.002, p = 0.945; last 65.2 % flagged as `end_minus_start` |
| 2 | **hifiasm-only CNV stratification** (N = 452 haplotypes / 226 individuals) + hifiasm-only trio/hic Complete recovery | `cnv_superpopulation_hifiasm_only` (haploid KW p = 0.0014, diploid p = 0.028), `qc_status_by_phasing_hifiasm_only` (Fisher p = 5.2e-06) |
| 3 | **Pseudoreplication-free SV tests**: per-individual (N = 231) and per-haplotype (N = 462) shift rates + Complete-arrays-only variants; unit-level superpopulation chi-square removed | `shift_rate_superpopulation_per_*` (KW p = 1.4e-09 / 3.4e-14; Complete-only 2.7e-04 / 2.1e-05) |
| 4 | **Four new brief analyses**: 45S/IGS decomposition (Levene/MWU), homologue Spearman + pat/mat Wilcoxon, all-assigned-array sensitivity (N = 2,148), biological sex | `core_igs_variance` (variance ratio 672.6×), `homolog_cnv_correlation` (ρ = 0.567), `homolog_cnv_wilcoxon`, `cnv_chromosome_all_assigned_sensitivity` (p = 0.536), `cnv_by_sex` (p = 0.475) |
| 5 | **Figures synchronised**: all 12 figure lookup keys audited; hifiasm-only / sensitivity / first-vs-interior annotations added; zero missing-key warnings | `python3 -m src.plot_figures --skip-dotplots` → "all 12 figure lookup keys present"; Figures A/B/C regenerated |
| 6 | Self-tests expanded: stats 36/36, figures 18/18 | `python3 -m src.stats_profile --self-test`, `python3 -m src.plot_figures --self-test` |
| 7 | **Snakemake workflow**: `Snakefile`, `config/snakemake.yaml`, `profiles/metacentrum/config.yaml`, `docs/snakemake.md`, README section | `snakemake -n --profile profiles/metacentrum` → **0 jobs**; `--forceall --dag` shows 462 `annotate_rdna` + 462 `map_and_qc` + parse/merge/stats/plot nodes |
| 8 | Snakemake availability recorded | `verkko_env/bin/snakemake` 7.32.4; module `snakemake/6.15.1-gcc-10.2.1-y2jhxcw` |

### 📊 Revised Stage 4 headline numbers
| Question | Answer |
|---|---|
| first vs interior unit shift (same `next_start`) | OR 1.002, p = 0.945 — **no boundary effect**; last-unit 65.2 % is the `end_minus_start` estimator |
| hifiasm-only CNV by superpopulation | haploid p = 0.0014 (4/10 BH pairs), diploid p = 0.028 (AMR vs EUR q = 0.021) |
| per-individual / per-haplotype shift rate | KW p = 1.4e-09 / 3.4e-14; Complete-only 2.7e-04 / 2.1e-05 |
| 45S vs IGS | median 13,354 vs 31,397 bp; SD 280.5 vs 7,274.7; Levene p < 1e-300; IGS/45S variance ratio 672.6 |
| homologue CNV | Spearman ρ = 0.567 (N = 231), hifiasm-only ρ = 0.538 (N = 226); trio pat/mat p = 0.163, hic hap1/hap2 p = 1.7e-04 |
| biological sex | female 224.6 vs male 216.0 mean diploid CNV, MWU p = 0.475 |
| all-assigned-array sensitivity | KW p = 0.536 (N = 2,148) — chromosome conclusion holds without the Complete filter |

### 🐞 Bugs / design corrections
1. **Boundary artifact** (was OR 2.59, p < 1e-300): pooling first + last units mixed `next_start`
   with `end_minus_start`. Replaced with three position groups and a same-estimator test.
2. **Unit-level pseudoreplication**: the superpopulation shift chi-square treated 50,884 units as
   independent. It is now descriptive-only; inference uses 231 individual / 462 haplotype rates.
3. **Checkpoint fragility**: Snakemake 6.15/7.32 did not re-evaluate checkpoint-dependent input
   functions on this cluster (verified with minimal workflows). The Snakefile reads the 462 tags
   at parse time and documents a `--until build_batch_tasks` bootstrap instead.

### ⏭ Next
1. Slide 6 from the revised `stage4_summary.txt` + Figures A/B/C (mention the hifiasm-stratified
   CNV result and the corrected boundary analysis).
2. Optional: run `snakemake --profile profiles/metacentrum` (human) only if a marker is deleted.
3. Optional: resolve `acrocentric_unassigned` arrays or relax the `Complete` definition (D12).
---

## 2026-12-12 — Session 7: Snakemake portability fix (fresh-clone safe)

### ✅ Delivered
| # | Item | Evidence |
|---|---|---|
| 1 | `Snakefile` anchors every workflow path at `PROJECT = Path(workflow.basedir).resolve()`; removed the `project_root` override from `config/snakemake.yaml` | `Snakefile`, `config/snakemake.yaml` |
| 2 | PBS profile writes its catch-all log to `{PROJECT}/logs` instead of the author's checkout | `profiles/metacentrum/config.yaml` |
| 3 | `scripts/02_andro_array.pbs` and `scripts/03_map_and_qc.pbs` resolve `PROJECT` from `$PROJECT` → `$PBS_O_WORKDIR` → script location (no hard-coded checkout) | `bash -n` clean on both + `scripts/lib/rdna_tools.sh` |
| 4 | Docs/README/memory bank document the basedir-relative convention and the clone check | `docs/snakemake.md`, `README.md`, `systemPatterns.md`, `activeContext.md` D28 |
| 5 | Removed a duplicated `plot_figures --only-dotplots` shell line in the `dotplots` rule | `Snakefile` |

### 🧪 Verification (safe: dry-run only, no qsub, `Project/results/` untouched)
- In `Project/`: `snakemake -n --profile profiles/metacentrum` → **"Nothing to be done"** (0 jobs).
- Fresh `git clone` into `/tmp/pv269-clone-test` (no `results/`): `snakemake -n -p --profile profiles/metacentrum` schedules the 7 local jobs (`build_manifest`, `build_batch_tasks`, `parse_bed`, `merge_qc`, `stats_profile`, `plot_figures`, `all`), every target under `/tmp/pv269-clone-test/results/`; `grep -c '/storage/brno2/home/patrik-chupac/PV269/Project/results'` = **0**.
- `src/config.py` imported from the clone resolves `PROJECT_DIR`/`RESULTS_DIR`/`BED_DIR`/`QC_DIR` inside the clone while `DATA_DIR` stays `/storage/brno2/home/patrik-chupac/diploma/data` (shared read-only input).
- `{PROJECT}` cluster-placeholder expansion verified with a throwaway `--cluster 'echo {PROJECT}'` workflow in `/tmp` (no real submission).
## 2026-12-13 — Session 8: hifiasm-only superpopulation audit + PBS hardening

### ✅ Delivered
| # | Item | Evidence |
|---|---|---|
| 1 | **Every superpopulation-stratified analysis is hifiasm-only primary** (RQ1 CNV, Complete-only CNV, QC rates, RQ2 length-shift rates); the old pooled + secondary `cnv_superpopulation_hifiasm_only` duplicate is gone | `stats_cnv.tsv` (137 rows), `stats_sv.tsv` (135 rows): omnibus `n_a` = 450 haplotypes / 225 individuals with `n_total=452/226`, `n_assigned=450/225`, `n_unassigned=2/1`; `qc_status_by_superpopulation` n_a = 13,366 assigned hifiasm arrays (13,461 total, 95 unassigned) |
| 2 | **verkko retained where it belongs**: cohort totals (462 haplotypes / 231 individuals), assembler comparisons (`qc_status_by_assembly_method`, `shift_by_assembly_method`, figA panel b), chromosome-level and intra-array analyses (figC, `cnv_chromosome_*`, `shift_at_array_position`, core/IGS) | `stats_cnv.tsv`, `stats_sv.tsv`, `stage4_summary.txt`, `figA/B/C` |
| 3 | **Exact N consistency**: `n_a` and `notes` no longer disagree; `add_rate_analysis` computes total/assigned entity counts instead of hard-coding them | per-individual N = 225 (226 total), per-haplotype N = 450 (452 total); Complete-only N = 198/199 individuals, 306/307 haplotypes; summary + figB subtitles carry the same numbers |
| 4 | **Boundary estimator guard**: `analyse_boundaries` now raises if `first_unit`/`interior_unit` are not `next_start` or `last_unit` is not `end_minus_start`; the `end - start` last unit is never pooled with the comparable pair | `src/stats_profile.py`, `shift_at_array_position`, `shift_first_vs_interior_unit` (OR 1.002, p = 0.945) |
| 5 | **Pseudoreplication-free superpopulation shift inference**: one rate per individual/haplotype; unit-level superpopulation table is descriptive only | `shift_rate_superpopulation_per_individual` p = 1.71e-09 (N = 225), `..._per_haplotype` p = 2.89e-14 (N = 450); Complete-only p = 3.80e-04 / 2.17e-05 (N = 198 / 306) |
| 6 | **Assembler/phasing confounder sensitivity rows** added for chromosome QC, chromosome shift and phasing shift | `qc_status_by_chromosome_assigned_hifiasm_only` (p = 4.19e-07), `shift_by_chromosome_assigned_hifiasm_only` (p = 3.15e-04), `shift_by_phasing_hifiasm_only` (p = 1.77e-31) |
| 7 | **Figures audited**: figB panels a–b are hifiasm-only (no pooled violins + secondary p); panel c keeps all assemblers; figA legend says `Assembly method` / `Phasing`; figC labels unit-level tests as descriptive and shows the hifiasm-only sensitivity p | `figA_assembly_qc`, `figB_cnv_distributions`, `figC_intra_array_waterfall`; PDF word-bbox check: **0 overlapping text pairs** in all three |
| 8 | **PBS/Snakemake hardening**: SGE `-cwd` removed; `scripts/qsub_retry.sh` creates the `-o` directory and retries transient Kerberos/PBS failures with exponential backoff; `max-jobs-per-second: 1`, `max-status-checks-per-second: 1`, `restart-times: 3`; `jobs: 100`; remaining hard-coded checkout paths removed from PBS/diagnostic scripts | `profiles/metacentrum/config.yaml`, `scripts/qsub_retry.sh`, `scripts/01_pilot_andro.pbs`, `scripts/02_andro_array.pbs`, `scripts/03_map_and_qc.pbs`, `scripts/diagnostics/test_qsub_retry.sh` |
| 9 | **Statistical edge fixes**: epsilon-squared truncated at 0 (the unbiased estimator can be slightly negative when H < df); 45S/IGS Levene/MWU explicitly marked as paired-component descriptive tests | `stats_cnv.tsv`, `stats_sv.tsv`, `stage4_summary.txt` caveats |

### 🧪 Verification (safe: dry-run / local Stage 4 only, no qsub)
- `python3 -m src.stats_profile --self-test` → **38/38**; `python3 -m src.plot_figures --self-test` → **19/19**.
- `python3 -m src.stats_profile` and `python3 -m src.plot_figures --skip-dotplots` → regenerated all tables/figures; an independent assertion script over `stats_cnv.tsv`, `stats_sv.tsv`, `stage4_summary.txt` → **ALL OUTPUT ASSERTIONS PASSED**.
- `snakemake -n -p --profile profiles/metacentrum` → **0 jobs** (all requested files present); `--forceall --dag` → **462 `annotate_rdna` + 462 `map_and_qc`** + parse/merge/stats/plot nodes, RC 0.
- Fresh-copy portability check (`/tmp/pv269-clone.*`, source + `batch_tasks.tsv` only): **0** references to the original checkout's `results/`, **2,791** references under the copy; DAG resolves.
- `bash scripts/diagnostics/test_qsub_retry.sh` → **PASS** (mock qsub fails twice, wrapper creates `logs/`, retries, passes the job id; profile has no active `-cwd`).
- `git diff --check` clean; all `src/*.py` compile; all PBS/shell scripts `bash -n` clean.

### 🐞 Critical review / caveats
1. **HG005 is the only unassigned hifiasm individual** (2 haplotypes, 95 arrays). It is counted in `n_total` but excluded from the five-population `n_a`; the old notes said `n=452` next to `n_a=450`, which was confusing and is now explicit.
2. **Unit-level chromosome/QC chi-squares remain descriptive** (units/arrays within a haplotype are not independent). They are labelled `descriptive_only` and the figure titles say so; only the superpopulation shift rates are tested on independent entities.
3. **45S core and IGS are paired components of the same unit**, so the Levene/MWU independence assumption is violated; those p-values are now explicitly descriptive.
4. **Phasing is confounded with assembly method** (8/10 verkko haplotypes are hic). The pooled phasing tests remain for completeness, but hifiasm-only sensitivity rows are provided and figA uses the hifiasm-only Fisher p for trio vs hic.
5. **Epsilon-squared can be slightly negative** for non-significant Kruskal-Wallis tests; it is now truncated at zero rather than reported as negative variance explained.
6. **The last-unit `end - start` artifact is real** (65.2 % vs 23.6 % shift rate). A runtime guard makes it impossible to silently pool it with `first_unit`/`interior_unit` if Stage 3 changes its length estimator.


## 2026-12-15 — Physical arrays, cohort merge and inference revision

Implemented strand-independent array identities, conservative mixed-array length
filtering, local CIGAR-based flank checks with an Ambiguous status, validated
cohort merges and one diploid total per person. Added observed haplotype counts
to chromosome rows. Paired chromosome comparisons require all four observations.
Population inference uses hifiasm individuals. Added contig-count, recovery,
unassigned-fraction and phasing sensitivity summaries and updated Figures A–C.

All five module suites, cohort regression tests, local Stage 3 diagnostic and
workflow dry runs passed. The preview retains historical chromosome and flank
information. Revised production QC and optional dotplots remain outstanding.
No scheduler submissions. See activeContext.md for validation commands.

## 2026-12-15 | Completed cohort and independent flank QC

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
