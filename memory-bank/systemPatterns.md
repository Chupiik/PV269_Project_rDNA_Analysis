# System Patterns — Architecture & Conventions

> Current cohort update, December 15. The CIGAR run is complete. Use
> src.merge_cohort for independent_flanks_v3. Complete describes local flank
> recovery independent of chromosome confidence. See activeContext.md for
> final counts and interpretation. This supersedes older workflow notes.


## Revision of 2026-12-15 (supersedes conflicting details below)

Physical array joins use (tag, contig, array_id). Strand belongs to the unit.
Local flank projection uses cg:Z: CIGAR, query orientation and adjacent-array
bounds. Ambiguous is distinct from Truncated. Per-task CNV has no diploid rows.
The strict cohort merge checks both haplotypes, shard identities, counts and
unit agreement. Missing chromosome assignments remain unknown.
Snakemake tracks actual products and sources. Frozen BED reuse is opt-in.


> Last updated: 2026-12-12 (Stage 4 revised + Snakemake workflow; see docs/snakemake.md)

## 1. Directory layout (workspace = the checkout containing `Snakefile`; on MetaCentrum `/storage/brno2/home/patrik-chupac/PV269/Project`)

```
Project/
├── .clineignore            # keeps sequences/alignments/results out of LLM context
├── .envs/andro/            # Project-local venv holding `andro==0.3` (NOT on cluster PATH)
├── Snakefile               # 4-stage Snakemake DAG (462 tags from batch_tasks.tsv)
├── config/snakemake.yaml   # basedir-relative inputs, Snakemake binary/module, resources
├── profiles/metacentrum/   # PBS Pro submission profile (qsub template)
├── docs/snakemake.md       # DAG, bootstrap, dry-run / --dag verification
├── memory-bank/            # projectbrief · systemPatterns · techContext · activeContext · progress
├── scripts/                # .pbs job scripts (the user submits them)
│   ├── 01_pilot_andro.pbs  # Stage 1 pilot: ONE haplotype, forward + RC, per-step timing
│   ├── 02_andro_array.pbs  # Stage 2: PBS array 1..462%30 over results/qc/batch_tasks.tsv
│   ├── lib/rdna_tools.sh   # shared tool resolution (sourced by stage ≥ 2 scripts)
│   └── diagnostics/        # read-only probes + local end-to-end tests (test_*.sh)
├── src/                    # reusable Python library code (parsers, stats, plotting)
│   ├── config.py           # single source of truth: paths, tools, biology, vocab
│   ├── coords.py           # Rules 1, 2, 2b, 3, 4 (coordinate algebra)
│   ├── screen_contigs.py   # PAF -> 2 kb filter -> clusters -> padded MERGED windows
│   ├── fasta_utils.py      # streaming revcomp (contig names/order preserved)
│   ├── build_manifest.py   # metadata + filesystem -> results/qc/manifest.tsv (466 rows)
│   └── build_batch_tasks.py# manifest -> results/qc/batch_tasks.tsv (462 dense task ids)
├── notebooks/              # exploratory analysis only, never the source of truth
├── results/
│   ├── bed/                # <sample>_<hap>.{fwd,rev}.bed + <sample>_<hap>.done markers
│   ├── tables/             # TSV summaries: units_master, cnv_*, array_qc, stats_*
│   ├── figures/            # publication-grade PNG/PDF
│   └── qc/                 # manifest.tsv, batch_tasks.tsv, batch/<tag>.{timing,screen}.json,
│                           # batch_failed.tsv, pilot_timing.tsv
├── logs/                   # PBS stdout/stderr + inventory probes (git-ignored)
└── tmp/                    # scratch for local experiments (git-ignored)
```

## 2. Four-stage pipeline (data flow)

```
[read-only] /storage/brno2/.../diploma/data/assembly/*.fa.gz  (462 hap FASTAs, 416 GB)
        │
        │  STAGE 1  inventory + pilot (1 haplotype)
        ▼
STAGE 2  PBS array: copy .fa.gz → $SCRATCHDIR → gunzip → andro (default) → BED → copy back
        │   results/bed/<sample>_<hap>.bed     (+ optional per-contig FASTA slices)
        ▼
STAGE 3  QC & chromosome mapping
        │   • parse BEDs → results/tables/units_master.tsv
        │   • minimap2 -x asm5 rDNA-positive contigs + DJ/PJ flanks vs T2T-CHM13 → PAF (tables/qc only)
        │   • classify array: Complete (DJ + rDNA + PJ) vs Truncated (contig edge)
        │   • assign chr13/14/15/21/22 via unique q-arm anchor; else `acrocentric_unassigned`
        ▼
STAGE 4  profiling & visualization (localrules)
            • CNV per chr / hap / diploid; hifiasm-only primary superpopulation tests
              (verkko retained in cohort / assembler / chromosome / intra-array analyses)
            • 45S/IGS variance decomposition; homologue correlation + pat/mat symmetry
            • SV shift rates per individual / per haplotype (no unit pseudoreplication)
            • three array-position groups (first/interior next_start; last end-start)
            • Kruskal–Wallis, Mann–Whitney U + BH-FDR, Fisher, Levene, Wilcoxon, Spearman
            • Figures A (QC stacked bars), B (CNV violins), C (waterfalls + dotplots)
```

### 2.1 Snakemake wrapper (reproducibility)

`Snakefile` + `config/snakemake.yaml` + `profiles/metacentrum/config.yaml` wrap the four
stages. The 462 tags are read at parse time from `results/qc/batch_tasks.tsv` (clean
checkout: `snakemake --until build_batch_tasks` first, then re-run). Heavy rules target the
**existing** `results/bed/{tag}.done` / `results/qc/array_qc/{tag}.done` markers and wrap
their completion inputs in `ancient()`, so a normal dry run schedules **0 jobs**; the full
DAG is validated with `snakemake --forceall --dag` (462 `annotate_rdna` + 462
`map_and_qc`). Only `annotate_rdna` and `map_and_qc` are cluster rules; everything else is a
`localrule`. See `docs/snakemake.md`.

**Portable checkout root (2026-12-12):** `PROJECT = Path(workflow.basedir).resolve()`
is the single anchor for every result/log/input path; `config/snakemake.yaml`
has no `project_root` override and the PBS profile uses `-o {PROJECT}/logs/`.
A fresh `git clone` therefore writes only inside its own `results/`/`logs/`
(verified with a `/tmp` copy dry run: 0 references to the original checkout).
`src/config.py` already derives `PROJECT_DIR` from `__file__`; only the shared
read-only data (`diploma/data`) and external tool installations stay absolute.
The Snakemake-invoked PBS scripts resolve `PROJECT` from `$PROJECT` →
`$PBS_O_WORKDIR` → their own location instead of a hard-coded checkout. PBS
submission goes through `scripts/qsub_retry.sh` (creates `logs/`, retries
transient Kerberos/PBS failures); SGE `-cwd` is never used.

## 3. Design patterns & conventions

### 3.1 Scratch-first compute (MetaCentrum rule)
Every heavy job: `cp` inputs to `$SCRATCHDIR` → work there → `cp` **only small results** back →
`clean_scratch` in an `EXIT` trap. Never compute directly on `/storage/brno2`.

```bash
trap 'clean_scratch' EXIT        # or: trap 'cp -r "$SCRATCHDIR/out" . 2>/dev/null; clean_scratch' EXIT
```

### 3.2 Tool resolution (single source of truth)
No tool is global on the cluster except standard utils. Resolve in this order and export from one place:

| Tool | Resolution | Verified version |
|---|---|---|
| `andro` | `$PROJECT/.envs/andro/bin/andro`, override with `ANDRO_BIN` | 0.3 (PyPI) |
| `minimap2` | `$PROJECT/.envs/andro/bin/` NO → use `minimap2/2.22-gcc-10.2.1-ppphn7y` module **or** `/storage/brno2/home/patrik-chupac/miniconda3/envs/pv269/bin/minimap2` | 2.22 / 2.31 |
| `bedtools` | module `bedtools2/2.30.0-gcc-10.2.1-5acjqve` | 2.30.0 |
| `samtools` | conda base `/storage/brno2/home/patrik-chupac/miniconda3/bin/samtools` (prints harmless libtinfo warnings) | see techContext |
| Python stack | conda **base** python 3.14 (`pandas/numpy/scipy/statsmodels/matplotlib/seaborn` present) | see techContext |

**In job scripts**: `src/config.py` is the source of truth and `scripts/lib/rdna_tools.sh` is the
one helper that turns it into validated absolute paths:

```bash
. "$PROJECT/scripts/lib/rdna_tools.sh"
rdna_init                 # PROJECT, PY, ANDRO, SAMTOOLS, BEDTOOLS, RDNA_REF + 1-thread BLAS
rdna_resolve_minimap2     # absolute, executable minimap2 or a hard failure (exit=127 trap)
rdna_banner "Stage 2 task $TASK_ID/462 -- $TAG"
```

`01_pilot_andro.pbs` keeps an inline copy of the minimap2 resolution (that script is validated);
every later stage sources the library. Never let `minimap2` degrade to a bare name — job
26260150 died exactly that way.

### 3.3 Strand-aware annotation (RQ2)
`andro` only detects **forward-orientation** units relative to `KY962518-ROT`. Pattern:
1. Extract rDNA-positive contigs (from a cheap forward pass / k-mer screen).
2. Run `andro` on the contig as-is → `strand = "+"`.
3. Run `andro` on its **reverse complement** → hits map back to `strand = "-"`.
4. Merge, de-duplicate overlaps, keep a `strand` column in `units_master.tsv`.

### 3.3b MANDATORY coordinate rules for Stage 3/4 (verified, not theoretical)
Encoded in `src/coords.py` (with self-tests). Both were validated end-to-end on
synthetic 3-unit arrays in `scripts/diagnostics/test_pilot_dryrun.sh`.

**Rule 1 — RC → forward coordinate conversion.** `ando` runs on the
reverse-complemented FASTA produce coordinates in the RC frame. Convert with the
contig length `L` from the assembly `.fai`:

```
fwd_start = L - rc_end
fwd_end   = L - rc_start
```

`revcomp_fasta()` preserves contig names *and order*, so the mapping is exact.

**Rule 2 — true tandem unit length.** In a tandem array `ando` truncates internal
`RDNA` intervals at the end of `45S` and stretches `end` through the IGS only for
the final unit (smoke test: `0–17,075 / 44,838–61,913 / 89,676–134,514`).
Therefore `end - start` is only valid for the **final** unit; for internal units:

```
unit_len[i] = start[i + 1] - start[i]
```

**Rule 2b — measure spacing on `45S` anchors, NOT on `RDNA` starts.** The
extension always happens at the array edge *of the annotated frame*. After Rule 1
the mirrored array is traversed in the opposite direction, so the stretched
interval becomes the one with the **smallest** start. Measured on the same array:
the RC pass returns `0–44,838 / 72,601–89,676 / 117,439–134,514`, which converts
to forward coordinates unchanged — naive start spacing there is
`[72,601, 44,838, 17,075]` (**wrong**). The `45S` interval is precisely bounded in
both orientations (converted starts `27,763 / 72,601 / 117,439`) and yields
`[44,838, 44,838]` (**correct**).

> ⇒ CNV unit ordering and spacing must use `45S` anchor starts
> (`coords.anchor_spacings`). `RDNA` intervals are trustworthy only for the edge
> unit of the pass that produced them.

**Rule 3 — window frame → contig frame (Stage 2 offsets).** Windows are extracted with
`samtools faidx -r window_ids.txt asm.fa.gz`, which renames every record to
`<contig>:<win_start>-<win_end>` **1-based, inclusive**; `andro` reports that string as `chrom` and
emits **window-local** coordinates. Convert with `coords.window_bed_to_contig()`:

```
win_len    = win_end - win_start + 1        # from the header
win_start0 = win_start - 1                  # 0-based offset

forward : fwd_start = win_start0 + local_start     fwd_end = win_start0 + local_end
RC pass : fwd_start = win_start0 + (win_len - local_end)
          fwd_end   = win_start0 + (win_len - local_start)
```

`coords.parse_window_name()` parses the header into `WindowRef(contig, win_start, win_end)` with
`win_len`/`region` properties. A window covering the whole contig reduces exactly to Rule 1
(asserted in `python3 -m src.coords`). Real example: header
`HG00097#1#CM094072.1:1134717-3288327` ↔ BED window `1134716-3288327`; treating `1134717` as
0-based shifts everything by one base, and `win_len = end - start` shifts RC coordinates back.

> `src/screen_contigs.py` therefore writes `window_id` **as the faidx region string** (1-based
> inclusive), so `windows.bed`, `window_ids.txt` and `andro`'s `chrom` all agree.

**Rule 4 — an absent `.rev.bed` means ZERO reverse units, not a failed task.** `publish()` skips
0-byte files and `andro` exits `0` when a pass finds no unit (verified: the RC pass of
`HG00097_hap1` wrote 0 bytes with `exit=0`).

```
.fwd.bed present + .rev.bed absent + exit 0  =>  rev_units = 0
.fwd.bed absent and no .done marker          =>  task FAILED
```

The Stage 2 `<sample>_<hap>.done` marker records `fwd_units`/`rev_units` explicitly, so downstream
code never has to guess from file presence.

### 3.3c Cost-driven design: screen before you annotate
`andro` costs ≈ **5 s + 76.5 s per Mb** on small inputs (44.8 kb→8.4 s, 134 kb→15.4 s,
538 kb→46.2 s). A 3.03 Gbp haplotype therefore needs **~65 h per strand pass** (~130 h for both)
— 10× over a 6 h walltime, ~60,000 CPU-hours for 462 haplotypes. Hence the pipeline **never
annotates a whole assembly**:

```
minimap2 -x asm20 (assembly vs KY962518-ROT)
   -> drop hits with alignment block < 2 kb            (k-mer noise, no rDNA signal)
   -> cluster hits <= 200 kb apart                      (one array = one cluster)
   -> pad each cluster by +/-1 Mb and clamp to the contig
   -> MERGE overlapping/adjacent padded intervals       (one array = ONE window)
   -> samtools faidx -r windows (bgzf random access, seconds, no 3 GB decompress)
   -> andro forward + RC on the windows only
```

**The merge step is mandatory** — job 26260483 skipped it and produced 3,561 overlapping windows
covering 7,536 Mb (248 % of a 3.03 Gbp genome) with scratch at its 16 GB limit. Post-fix
measurements:

| Case | Windows | Window bp | Note |
|---|---|---|---|
| Pilot, before | 3,561 | 7,536 Mb (248 % of genome) | `screen_minimap2` 260 s, `extract_windows` 57 s, 7.66 GB FASTA |
| Mock regression (`test_screen_merge.sh`) | 1,174 → **50** | 2,325 Mb (220 % of genome) → **59 Mb (5.6 %)** | reproduces the pilot's hit spacing |
| Real contig `JBIRDD010000049.1` (129.9 Mb) | 151 → **16** | 314 Mb (242 % of contig) → **109 Mb (84 %)** | real minimap2 output; hits genuinely span that contig |

`src/screen_contigs.py` implements steps 1–5 (`MODE=window`, the default in both PBS scripts);
`MODE=full` exists only for synthetic tests. `max_window` (20 Mb) is a guard rail that **tiles** a
pathological merged window instead of dropping its outer hits.

### 3.4 Naming & key conventions
- Assembly file: `{sample}_{hap1|hap2|pat|mat}_hprc_r2_v{ver}.fa.gz` — **two disjoint naming cohorts**
  (104 samples `hap1/hap2`, 127 samples `pat/mat`, no sample uses both).
- Internal FASTA header: `{sample}#{1|2}#{ACCESSION}` — the middle token is **always 1/2**
  (`pat` files → `#1#`, `mat` files → `#2#`), so it maps cleanly onto the filename cohort.
- Canonical haplotype label in tables: `hap1` := `pat`; `hap2` := `mat`.
- BED output per haplotype: `results/bed/{sample}_{hap}.fwd.bed` (strand `+`) and
  `results/bed/{sample}_{hap}.rev.bed` (RC frame, strand `-`), plus the `{sample}_{hap}.done`
  marker. `.rev.bed` may legitimately be **absent** (0 reverse units — Rule 4).
- Screening windows: `results/qc/batch/{tag}.screen.json` + `windows.bed`/`window_ids.txt` while the
  task runs; `window_id` is the faidx region `<contig>:<start>-<end>` (1-based, inclusive).
- Primary analysis keys: `(sample_id, hap, contig)`; derived: `array_id`, `chr`.

### 3.5 Fault tolerance
- Batch = **one PBS Pro job array**, one haplotype per task, densely indexed:
  `#PBS -J 1-462%30` (`-J X-Y[:Z][%max_subjobs]`, verified against `qsub` 23.06.06 / `man qsub`).
  A command-line `-J` overrides the directive, so chunked runs need no script edit.
- The task table `results/qc/batch_tasks.tsv` (`python3 -m src.build_batch_tasks`) maps
  `$PBS_ARRAY_INDEX` → `task_id` → `sample_id/hap/tag/path`; the job looks the row up **by column
  name** (`awk`), never by field position.
- **Idempotent**: a task whose `results/bed/<tag>.done` exists exits `0` immediately, so a rerun
  (or a second array) only processes missing/failed tasks. `FORCE=1` redoes one task.
- Per-task artefacts (no shared append races): `results/qc/batch/<tag>.timing.tsv`,
  `<tag>.screen.json`, `<tag>.failed`. Failures are additionally appended to
  `results/qc/batch_failed.tsv`.
- A task that screens **zero** windows is a legitimate result (0 units), not a failure:
  `src.screen_contigs` exits 3 and the job writes a 0/0 marker instead of dying.
- Never let one bad assembly kill the batch: `set -euo pipefail` + explicit `[ -s out ]` checks,
  a `FAILED_STEP` variable that names the failing step in the failure marker, and `cleanup` in an
  `EXIT` trap that publishes only on success.
- `--partial` runs live only in isolated, retry-wrapped loops over candidate contigs.

### 3.6 Marker contract (`results/bed/<tag>.done`)
Two tab-separated lines, header + one data row (`src.build_batch_tasks.MARKER_COLUMNS`):

```
tag sample_id hap task_id fwd_units rev_units total_units n_windows window_bp \
    fwd_bed_bytes rev_bed_bytes task_exit job_id completed_utc
```

Aggregate everything with `awk -F'\t' 'FNR==1{next} {print}' results/bed/*.done`, or use
`python3 -m src.build_batch_tasks --status` (done / pending / failed + unit totals).

### 3.7 Reproducibility
- Every result table gets a `run_id` / timestamp and the exact command line in a sidecar `.cmd` file.
- Seeds fixed for any resampling; versions recorded in `results/qc/tool_versions.txt`.
- **One-command workflow:** `snakemake --profile profiles/metacentrum` (human) rebuilds any
  missing stage; `snakemake -n --profile profiles/metacentrum` is the no-side-effect gate and
  must report 0 jobs on the completed cohort. `--forceall --dag` validates the full 462+462
  DAG and is always a dry run.
- Every screening rule has an executable regression test:
  `python3 -m src.screen_contigs --self-test`, `python3 -m src.coords`,
  `bash scripts/diagnostics/test_screen_merge.sh` (mock PAF, old vs new),
  `bash scripts/diagnostics/test_screen_real_contig.sh` (real contig before/after),
  `bash scripts/diagnostics/test_stage2_array.sh` (full array script, synthetic, no cluster).
- Stage 4 regression gates: `python3 -m src.stats_profile --self-test` (36/36) and
  `python3 -m src.plot_figures --self-test` (18/18, including all 12 figure stat keys).

## 4. Anti-patterns (do not do)
- ❌ Reading `.fa/.bam/.paf` into context or into `git`.
- ❌ Copying FASTAs into `Project/` (416 GB).
- ❌ Running `qsub` from the agent, or computing heavy work on the login node.
- ❌ Relying on `andro --partial` for headline numbers.
- ❌ Trusting filename haplotype without checking the `#1#`/`#2#` header token.
