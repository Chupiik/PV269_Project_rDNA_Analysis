# System Patterns — Architecture & Conventions

> Last updated: 2026-12-01

## 1. Directory layout (workspace = `/storage/brno2/home/patrik-chupac/PV269/Project`)

```
Project/
├── .clineignore            # keeps sequences/alignments/results out of LLM context
├── .envs/andro/            # Project-local venv holding `andro==0.3` (NOT on cluster PATH)
├── memory-bank/            # projectbrief · systemPatterns · techContext · activeContext · progress
├── scripts/                # .pbs job scripts + thin bash/Python drivers (user submits these)
│   └── diagnostics/        # read-only environment/inventory probes (probe_*.sh)
├── src/                    # reusable Python library code (parsers, stats, plotting)
├── notebooks/              # exploratory analysis only, never the source of truth
├── results/
│   ├── bed/                # per-haplotype `andro` BED output (lightweight, copied back from scratch)
│   ├── tables/             # TSV summaries: units_master, cnv_*, array_qc, stats_*
│   ├── figures/            # publication-grade PNG/PDF
│   └── qc/                 # mapping/PJ-DJ classification, alignment summaries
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
STAGE 4  profiling & visualization
            • CNV per chr / hap / diploid; unit-length deltas vs 44,838 bp; ±/ strand flips
            • Kruskal–Wallis, Mann–Whitney U + BH-FDR, Fisher's exact
            • Figures A (QC stacked bars), B (CNV violins), C (waterfalls + dotplots)
```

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

### 3.3 Strand-aware annotation (RQ2)
`andro` only detects **forward-orientation** units relative to `KY962518-ROT`. Pattern:
1. Extract rDNA-positive contigs (from a cheap forward pass / k-mer screen).
2. Run `andro` on the contig as-is → `strand = "+"`.
3. Run `andro` on its **reverse complement** → hits map back to `strand = "-"`.
4. Merge, de-duplicate overlaps, keep a `strand` column in `units_master.tsv`.

### 3.4 Naming & key conventions
- Assembly file: `{sample}_{hap1|hap2|pat|mat}_hprc_r2_v{ver}.fa.gz` — **two disjoint naming cohorts**
  (104 samples `hap1/hap2`, 127 samples `pat/mat`, no sample uses both).
- Internal FASTA header: `{sample}#{1|2}#{ACCESSION}` — the middle token is **always 1/2**
  (`pat` files → `#1#`, `mat` files → `#2#`), so it maps cleanly onto the filename cohort.
- Canonical haplotype label in tables: `hap1` := `pat`; `hap2` := `mat`.
- BED output per haplotype: `results/bed/{sample}_{hap}.bed` (+ `.dotplot.png` when `--plot` is used).
- Primary analysis keys: `(sample_id, hap, contig)`; derived: `array_id`, `chr`.

### 3.5 Fault tolerance
- Batch = PBS **job array**, one haplotype per task (`-t 1-N%M` throttling).
- Per-task `set -o pipefail` + explicit `[ -s out.bed ]` checks; failures logged to `results/qc/failed_tasks.tsv`
  and re-submitted as a second, smaller array. Never let one bad assembly kill the batch.
- `--partial` runs live only in isolated, retry-wrapped loops over candidate contigs.

### 3.6 Reproducibility
- Every result table gets a `run_id` / timestamp and the exact command line in a sidecar `.cmd` file.
- Seeds fixed for any resampling; versions recorded in `results/qc/tool_versions.txt`.

## 4. Anti-patterns (do not do)
- ❌ Reading `.fa/.bam/.paf` into context or into `git`.
- ❌ Copying FASTAs into `Project/` (416 GB).
- ❌ Running `qsub` from the agent, or computing heavy work on the login node.
- ❌ Relying on `andro --partial` for headline numbers.
- ❌ Trusting filename haplotype without checking the `#1#`/`#2#` header token.
