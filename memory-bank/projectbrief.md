# Project Brief — Human 45S rDNA Tandem Repeat Characterization (HPRC, MetaCentrum)

> Current cohort update, December 15. The CIGAR run is complete. Use
> src.merge_cohort for independent_flanks_v3. Complete describes local flank
> recovery independent of chromosome confidence. See activeContext.md for
> final counts and interpretation. This supersedes older workflow notes.


## Revision of 2026-12-15 (supersedes conflicting details below)

Interpret copy counts as assembly-derived. Distinguish orientation candidates
from verified structural variation. Haplotype names imply parental origin only
when phasing metadata support it. Report Ambiguous separately in D3. The
primary population comparisons use individuals, with paired chromosome tests.


> **Status:** Active · **Horizon:** 1-week semestral project (PV269) · **Last updated:** 2026-12-01

## 1. One-sentence goal
Characterize **human 45S ribosomal DNA (rDNA) tandem repeat arrays** in **haplotype-resolved diploid HPRC assemblies** — quantifying copy number, intra-array structural heterogeneity, and chromosome/ancestry stratification.

## 2. Biological background (essential facts)
| Concept | Value / Note |
|---|---|
| 45S rDNA loci | P-arms of the five acrocentric autosomes: **chr13, chr14, chr15, chr21, chr22** |
| Canonical repeat unit | **~43–45 kb**; reference **`KY962518-ROT` = 44,838 bp** |
| Transcribed region | Conserved **~13 kb**: `5'ETS–18S–ITS1–5.8S–ITS2–28S–3'ETS` |
| Intergenic spacer (IGS) | Variable **~30 kb**, carries most length polymorphism |
| Proximal junction (PJ) | ~**207 kb** flank, **centromere-proximal** side of array |
| Distal junction (DJ) | ~**380 kb** flank, **telomere-proximal** side of array |
| Array polarity | Arrays may be oriented `+` or `-` relative to `KY962518-ROT` (see §5 caveat) |

## 3. Core research questions
1. **CNV** — distribution of rDNA repeat counts **per chromosome**, **per haplotype** (`hap1`/`hap2` = paternal/maternal), and **per complete diploid individual**.
2. **Intra-array structural heterogeneity** — frequency of units deviating from canonical ~44.8 kb (IGS indels, truncated units) and of strand-orientation flips (`+` vs `-` inversions).
3. **Chromosome & ancestry stratification** — do specific acrocentrics or HPRC superpopulations (**AFR, AMR, EAS, EUR, SAS**) show distinct CNV ranges or SV rates?

## 4. Deliverables
| # | Deliverable | Location |
|---|---|---|
| D1 | Per-unit annotation table (BED-derived, unified schema) | `results/tables/units_master.tsv` |
| D2 | Per-array / per-haplotype / per-diploid CNV table | `results/tables/cnv_*.tsv` |
| D3 | Assembly-QC table (`Complete` vs `Truncated`, `acrocentric_unassigned`) | `results/tables/array_qc.tsv` |
| D4 | Statistics report (Kruskal–Wallis, Mann–Whitney U + BH-FDR, Fisher exact) | `results/tables/stats_*.tsv` |
| D5 | Figures: (A) QC stacked bars, (B) CNV violin/box by chr & superpopulation, (C) waterfall maps + dotplots | `results/figures/` |
| D6 | Reproducible pipeline + memory bank | `scripts/`, `src/`, `memory-bank/` |

## 5. Hard constraints & gotchas (read before coding)
1. **Workspace boundary** — all writes only under `Project/`. HPRC data dir is **read-only**, never copy FASTAs into `Project/`.
2. **Never run `qsub`/`qdel`/`qalter`** from the agent. Job scripts are written to `scripts/`; the **user submits** and confirms.
3. **No raw sequence into context** — only trees, `head -n 20`, or small summary tables.
4. **`andro` default mode only** for batch runs. `--partial` is experimental (floor ~2,500 bp, crash-prone) → only inside fault-tolerant loops on isolated rDNA-positive contigs.
5. **`andro` strand limitation (critical for RQ2)** — upstream README states *"`andro` searches for rDNA units in the forward orientation relative to `KY962518-ROT`; if an assembly contains rDNA arrays in the reverse-complemented orientation, run `andro` on a reverse-complemented copy"*. Therefore **`+`/`-` inversion analysis requires running `andro` on both the forward and reverse-complemented sequence of each rDNA-positive contig**, then merging with a strand flag. A forward-only run systematically under-counts reverse-oriented arrays.
6. **Contig headers carry no chromosome names** — HPRC r2 FASTA headers are `SAMPLE#HAPLOTYPE#ACCESSION` (e.g. `HG00097#1#CM094060.1`). Chromosome identity **must** be recovered by alignment to T2T-CHM13 (Stage 3).
7. **Pilot first** — one haplotype end-to-end before launching batch arrays (~462 haplotype FASTAs, 416 GB).

## 6. Out of scope
Read-level (BAM) rDNA estimation, methylation, non-human organisms, de novo array assembly, and IGS sub-repeat fine mapping beyond length/indel description.
