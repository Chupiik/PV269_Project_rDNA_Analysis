# Active Context — Where we are RIGHT NOW

> Last updated: **2026-12-01** (initialization session)

## 1. Current state (one paragraph)
The project skeleton is in place and the environment is **fully characterized and validated**. `andro` v0.3 —
which was originally **not installed anywhere on the cluster** — has been installed into a **Project-local venv**
(`.envs/andro`) and smoke-tested on the bundled `KY962518-ROT` reference: BED schema captured, dotplot mode
verified, and (critically) the **forward-strand-only limitation empirically confirmed**. No production annotation
has been run yet; nothing has been submitted to PBS. **Next action: build and pilot Stage 1/2 job scripts.**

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

## 3. Open questions / risks
| # | Item | Impact | Mitigation |
|---|---|---|---|
| R1 | **Reverse-strand runs double batch cost** (462 FASTAs × 2) | 1-week timeline | 4 `PBS -t` arrays × ~115 tasks, 4 h walltime, run in parallel; or restrict RC pass to rDNA-positive contigs |
| R2 | No `chr` labels in contigs → Stage 3 needs whole-contig alignments | contig-level PAF for 462 haplotypes is heavy | align only rDNA-positive contigs + 1 Mb flanks (`samtools faidx` on bgzf FASTA) |
| R3 | `andro` runtime per 0.9 GB assembly is **unmeasured** | may exceed walltime | **Stage 1 pilot must time it** and set `walltime`/array chunk size accordingly |
| R4 | 45 contigs < 1 Mb per haplotype → many unplaced/short contigs | could hide truncated arrays | keep them; they are what `Truncated` classification is for |
| R5 | Arrays split across contig breaks | CNV undercount per chromosome | report `Truncated` explicitly + `acrocentric_unassigned` bucket |
| R6 | `pysam` absent from base python | may need BED/FASTA IO | use `bedtools` + `samtools faidx` via subprocess, or `Bio.SeqIO` (installed) |

## 4. Immediate next steps (ordered)
1. **[user]** Confirm the pilot sample choice (default: `HG00097_hap1`, 75 contigs, hap-style naming).
2. **[me]** Write `scripts/01_pilot_andro.pbs` — forward + RC passes on ONE haplotype, timing + row counts,
   output to `results/bed/HG00097_hap1.{fwd,rev}.bed` and `results/qc/pilot_timing.tsv`.
3. **[me]** Write `src/build_manifest.py` → `results/qc/manifest.tsv` (sample, hap, filename, path, size,
   population, superpop, phasing, source) generated from the two metadata CSVs + directory scan.
4. **[user]** `qsub scripts/01_pilot_andro.pbs`, then report the walltime + BED row counts.
5. Then: scale to Stage 2 arrays (4 arrays) → Stage 3 parsing/mapping → Stage 4 stats/plots.

## 5. Scratchpad — exact commands to copy/paste
```bash
# Activate the andro venv (login node or inside a PBS job)
export PROJECT=/storage/brno2/home/patrik-chupac/PV269/Project
export ANDRO_BIN=$PROJECT/.envs/andro/bin/andro
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

# Re-run the diagnostics that produced the memory bank
bash $PROJECT/scripts/diagnostics/probe_env.sh
bash $PROJECT/scripts/diagnostics/probe_tools.sh
bash $PROJECT/scripts/diagnostics/probe_inventory.sh

# Re-run the andro regression/smoke test (tiny, ~1 min, writes into tmp/)
bash $PROJECT/scripts/diagnostics/andro_smoke.sh && less $PROJECT/logs/andro_smoke.txt
```
