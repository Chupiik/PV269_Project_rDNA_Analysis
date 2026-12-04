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

