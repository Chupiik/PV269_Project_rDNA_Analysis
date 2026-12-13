# Human 45S rDNA Tandem Repeat Characterization

Copy-number, structural heterogeneity and ancestry stratification of human 45S
ribosomal DNA repeat arrays in haplotype-resolved diploid assemblies from the
Human Pangenome Reference Consortium (HPRC).

Semestral project (PV269).

## Overview

The 45S rDNA repeats encode the 18S, 5.8S and 28S ribosomal RNAs. In the human
genome they form large tandem arrays on the short arms of the five acrocentric
chromosomes (chr13, chr14, chr15, chr21 and chr22). A canonical repeat unit is
about 43–45 kb long (reference `KY962518-ROT`, 44,838 bp) and consists of a
conserved ~13 kb transcribed region (`5'ETS–18S–ITS1–5.8S–ITS2–28S–3'ETS`) and a
variable ~30 kb intergenic spacer (IGS) that carries most of the length
polymorphism.

Array copy number and structure vary widely between chromosomes, individuals and
populations, but the repeats are difficult to assemble and are frequently
truncated or collapsed. This project uses the `andro` repeat annotator together
with whole-assembly alignment to characterize, across 231 HPRC individuals
(462 haplotype assemblies):

- **Copy-number variation (CNV):** repeat counts per chromosome, per haplotype
  and per diploid individual.
- **Intra-array structural heterogeneity:** units deviating from the canonical
  length (IGS indels, truncated units) and strand-orientation flips.
- **Chromosome and ancestry stratification:** differences between acrocentric
  chromosomes and between the AFR, AMR, EAS, EUR and SAS superpopulations.

## Data

| Input | Description |
|---|---|
| HPRC release 2 assemblies | 231 samples, 462 haplotype FASTAs (~416 GB), two disjoint naming cohorts (`hap1/hap2` and `pat/mat`); `hap1 = pat`, `hap2 = mat` |
| Assembly metadata | `assemblies_index.csv`, `hprc_release2_sample_metadata.csv`, `cat_v1.3_index.csv` |
| `KY962518-ROT` | 44,838 bp canonical 45S unit used by `andro` |
| T2T-CHM13 v2.0 | Chromosome-label donor for assigning contigs to chr13/14/15/21/22 |

The source data are read-only and are **not** part of this repository; their
location is configured in `src/config.py`. Population abbreviations are mapped
to the five superpopulations in the same file. Raw sequences, alignments and
annotation files are excluded by `.gitignore`.

## Pipeline

The analysis is organized as a four-stage Snakemake workflow (`Snakefile`,
`config/snakemake.yaml`, `profiles/metacentrum/`). All workflow paths are
anchored at `workflow.basedir`, so a clone runs from any directory without path
edits.

1. **Manifest and task table (local).** Resolve the real assembly file names
   from the assembly index and build one task per haplotype
   (`results/qc/manifest.tsv`, `results/qc/batch_tasks.tsv`, 462 tasks).
2. **rDNA annotation (PBS cluster).** For each haplotype: screen the assembly
   against `KY962518-ROT` with `minimap2`, merge hits into windows, extract the
   windows, and annotate them with `andro` in both forward and
   reverse-complement orientation. Coordinates are converted back to contig
   space and the two passes are merged with a `strand` column.
3. **Parsing, chromosome assignment and QC (cluster + local).** Parse the BED
   output into a unified per-unit table, align contigs to T2T-CHM13
   (`minimap2 -x asm5`) to assign acrocentric chromosomes, and classify every
   array by its junction coverage.
4. **Statistics and figures (local).** Copy-number and structural-variant
   profiling with Kruskal–Wallis, Mann–Whitney U (Benjamini–Hochberg FDR),
   chi-square and Fisher exact tests; generation of the QC, CNV and intra-array
   figures.

### Why two `andro` passes?

`andro` only detects rDNA units in the forward orientation relative to
`KY962518-ROT`; a reverse-complemented array yields zero rows, even with
`--partial`. Every window is therefore annotated twice and the results are
merged with an explicit strand flag. A forward-only run would systematically
underestimate copy number and make inversion analysis impossible.

### Array QC

Arrays are classified from the coverage of the proximal junction (PJ, ~207 kb,
centromere side) and distal junction (DJ, ~380 kb, telomere side):

- **Complete** — both flanks covered; the array is bounded and its copy number
  is reliable.
- **Truncated** — one or both flanks missing; copy number is a lower bound.
- **acrocentric_unassigned** — the contig maps only to shared acrocentric
  p-arm/centromeric sequence, so no single chromosome can be assigned. These
  arrays remain in cohort totals but are excluded from per-chromosome tests.

## Results

All products are generated under `results/` (git-ignored):

| Output | Contents |
|---|---|
| `results/tables/units_master.tsv` | Per-unit annotation (50,895 units) with coordinates, strand, length and structural flags |
| `results/tables/array_qc.tsv` | Per-array QC, chromosome assignment and flank coverage (13,523 arrays) |
| `results/tables/cnv_summary.tsv` | Copy number per array, haplotype and diploid individual |
| `results/tables/stats_cnv.tsv`, `stats_sv.tsv` | Statistical test results for CNV and structural heterogeneity |
| `results/tables/stage4_summary.txt` | Full text report of the Stage 4 analysis |
| `results/figures/` | `figA_assembly_qc`, `figB_cnv_distributions`, `figC_intra_array_waterfall` (PNG + PDF), optional `dotplots/` |

Headline findings:

- Median copy number is **109 units per haplotype** (range 5–259) and **215 per
  diploid individual** (range 15–445).
- Only **568 of 13,523 arrays (4.2 %)** pass both flank checks, so
  Complete-array copy numbers are a lower bound rather than a cohort estimate.
- **34.4 %** of reliably measured units are length-shifted, mostly contractions;
  the IGS is far more variable than the 45S core (variance ratio ≈ 673).
- 66 units on the `-` strand were found in 11 arrays; no array mixes `+` and
  `-` units.
- Total copy number differs between superpopulations (EUR highest in the
  hifiasm-only tests), as do per-individual length-shift rates.

Important interpretation notes: chromosome- and superpopulation-stratified
tests use one value per haplotype or individual to avoid pseudoreplication;
superpopulation tests are hifiasm-only because 4 of 5 verkko individuals are
EUR; `acrocentric_unassigned` arrays are kept in totals but excluded from
chromosome tests.

## Repository layout

```
Snakefile, config/, profiles/   Snakemake workflow and PBS profile
scripts/                        PBS job scripts and diagnostic/test scripts
src/                            configuration, coordinate handling, parsing,
                                QC, statistics and plotting code
docs/                           workflow documentation
notebooks/                      exploratory analysis
results/                        generated tables, figures and QC (git-ignored)
logs/, tmp/                     runtime logs and scratch (git-ignored)
.envs/                          local tool environments (git-ignored)
```

## Reproducing the analysis

Requirements:

- Python 3 with `numpy`, `pandas`, `scipy`, `statsmodels`, `matplotlib`,
  `seaborn` and `biopython`
- `andro` 0.3 in a project-local virtual environment (`.envs/andro`)
- `minimap2`, `bedtools` and `samtools`
- Snakemake 7.32.4 (or the 6.15.1 cluster module)
- PBS Pro for the two cluster stages; `src/config.py` and
  `config/snakemake.yaml` hold the site-specific tool and data paths

Setup and validation:

```bash
cd /path/to/Project

# andro and its dependencies
python3 -m venv .envs/andro
.envs/andro/bin/pip install andro==0.3
export ANDRO_BIN=$PWD/.envs/andro/bin/andro

# single-threaded BLAS (required on the login node)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

# check configuration and run read-only environment probes
python3 scripts/diagnostics/validate_config.py
bash scripts/diagnostics/probe_env.sh
bash scripts/diagnostics/probe_tools.sh
bash scripts/diagnostics/probe_inventory.sh

# regression test of andro on synthetic input
bash scripts/diagnostics/andro_smoke.sh
```

Running the workflow:

```bash
SMK=/path/to/snakemake        # e.g. .../envs/verkko_env/bin/snakemake (7.32.4)

$SMK -n -p --profile profiles/metacentrum     # dry run

# clean checkout only: build the task table, then re-invoke to expand 462 jobs
$SMK --profile profiles/metacentrum --until build_batch_tasks

$SMK --profile profiles/metacentrum           # run all missing stages
$SMK --profile profiles/metacentrum dotplots  # optional representative dotplots
```

The heavy rules target per-haplotype completion markers
(`results/bed/<tag>.done`, `results/qc/array_qc/<tag>.done`), so finished jobs
are not repeated. PBS submission goes through `scripts/qsub_retry.sh`, which
creates `logs/` and retries transient Kerberos/PBS failures; submission is
throttled to 1 job/s and 1 status check/s with `restart-times: 3`. See
`docs/snakemake.md` for the DAG, the clean-checkout bootstrap, PBS resource
settings and dry-run/DAG validation.

## Scope and limitations

- Read-level (BAM) rDNA estimation, methylation, non-human organisms, de novo
  array assembly and fine IGS sub-repeat mapping are out of scope.
- Complete-array copy number is a lower bound because most arrays are truncated
  in current assemblies.
- Inversions are sparse (66 units in 11 arrays), too few for per-chromosome
  inference.
- Unit-level tests are descriptive where units are not independent; inference
  uses per-haplotype or per-individual summaries.
