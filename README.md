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
  length (candidate contractions and expansions) and mixed-strand candidates.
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

The analysis is organized as a five-stage Snakemake workflow (`Snakefile`,
`config/snakemake.yaml`, `profiles/metacentrum/`). All workflow paths are
anchored at `workflow.basedir`. Run from the checkout root with the site paths configured.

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
   (`minimap2 -c -x asm5`) to assign acrocentric chromosomes, and classify every
   array by its junction coverage.
4. **Statistics and figures (local).** Copy-number and structural-variant
   profiling with Kruskal–Wallis, Mann–Whitney U (Benjamini–Hochberg FDR),
   paired Wilcoxon chromosome comparisons and descriptive contingency tables.
   Figures cover QC, observed copy counts and intra-array variation.

5. **Sequence-level structural variation (local).** Compare bounded intergenic
   spacers with KY962518-ROT and examine changes of orientation in the original
   assembly coordinates. See [Stage 5 methods and limitations](docs/structural.md).

### Why two `andro` passes?

`andro` only detects rDNA units in the forward orientation relative to
`KY962518-ROT`; a reverse-complemented array yields zero rows, even with
`--partial`. Every window is therefore annotated twice and the results are
merged with an explicit strand flag. A forward-only run would systematically
underestimate copy number and obscure orientation changes.

### Array QC

An array is identified by `(tag, contig, array_id)`. Both strands participate
in the same genomic spacing rule. Mixed arrays retain individual unit orientations.
Their lengths are excluded from shift tests because anchors change orientation.

Stage 3 projects aligned CIGAR blocks to the query regions on either side of the
array, bounded by adjacent arrays. DJ and PJ must each cover at least 50% of
the corresponding reference flank on the same chromosome and orientation.

- **Complete** passes both checks away from contig edges. Collapse inside the
  array remains possible.
- **Truncated** indicates an edge or insufficient evidence for both flanks.
- **Ambiguous** indicates unresolved base-level flank evidence away from edges.
- **Chromosome confidence** is assessed independently. The primary `chr` field
  requires a compatible q-arm anchor. For competing anchors, agreement of the
  highest summed contig alignment and array overlap labels gives a tentative
  `chr_candidate` only when there is no recorded flank conflict or multiple
  flank pair. These signals share alignments and cannot verify each other.
  Other unassigned calls remain unresolved.

## Results and limitations

All 462 mapping tasks completed with CIGAR evidence on December 15.
The local cohort merge applies `independent_flanks_v3` to those saved shards.
It retains the original classification in `mapping_status` and separates
flank reasons from `chr_reason`. This recovers 317 additional flank-supported
arrays. Of the 345 Complete arrays, 22 have anchored chromosome labels,
40 have tentative labels and 283 remain unresolved.

| Cohort measurement | Result |
|---|---:|
| Complete arrays / units on these arrays | 345 / 2,206 |
| Truncated / Ambiguous arrays | 13,176 / 0 |
| Anchored / tentative / unresolved arrays | 646 / 335 / 12,540 |
| Annotated units | 50,895 |
| Physical arrays | 13,521 |
| Haplotypes / individuals | 462 / 231 |
| Median assembled counts per haplotype / individual | 109 / 215 |
| Reverse-oriented units / arrays containing them | 66 / 11 |
| Mixed-strand candidates | 2 |
| Length-shifted among retained units | 17,524 / 50,880 (34.44%) |

Orientation does not establish a biological inversion. Last-unit lengths use
a different estimator and are reported separately for position comparisons.
Observed counts can be affected by assembly collapse, fragmentation and
chromosome assignment.

Population inference uses diploid counts and individual shift rates for assigned
hifiasm samples (225 individuals). The unadjusted population omnibus test for
diploid counts gives p = 0.028. These are associations, sensitive to assembly
and sampling differences. Haplotype distributions are descriptive.

Strict diploid comparisons require both haplotypes for both chromosomes,
leaving at most six individuals per pair. Exploratory comparisons pair observed
chromosomes within each haplotype and average those differences per individual.
Anchored calls give 6–63 individuals per pair. Adding tentative candidates gives
41–90. Neither analysis detected a pair after BH adjustment within each set of
ten comparisons. Sparse, selective recovery limits interpretation. Missing assignments are unknown. A zero Complete count
means no observed array passed QC. Check `n_haplotypes_observed` before using
`diploid_chr` rows. Coverage metadata were unavailable in the manifest.

### Outputs

The production workflow writes `units_master.tsv`, `array_qc.tsv`,
`cnv_summary.tsv`, `stats_cnv.tsv`, `stats_sv.tsv` and `stage4_summary.txt`
under `results/tables/`, with PNG/PDF plots in `results/figures/`.
The historical `results/review/` preview is obsolete. To test and reproduce
the final cohort from existing mapping shards locally:

```bash
bash scripts/diagnostics/test_local.sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -m src.merge_cohort
python3 -m src.stats_profile
python3 -m src.plot_figures --skip-dotplots
```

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

- Python 3.14.7 with the analysis packages pinned in `requirements.txt`
- `andro` 0.3 in a project-local virtual environment (`.envs/andro`)
- `minimap2` (configured module 2.22), `bedtools` and `samtools`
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

The default workflow tracks both strand BEDs, markers, QC shards, scripts
and reference inputs. Legacy annotations can be used as frozen inputs with
`--config reuse_beds=true` after confirming the original assembly and reference
provenance. This mode checks marker identities, success, file sizes and parsed counts.
See [workflow documentation](docs/snakemake.md) before scheduling a rebuild.

The bundled KY962518-ROT FASTA has SHA-256
`9223429b8499582253bbb197c159ea96409be11c2c10d4dc79ff141910591a77`.
External assembly files are read-only and distributed separately.

Read-level estimation, methylation, de novo assembly, non-human organisms and
fine IGS sub-repeat mapping are out of scope.
