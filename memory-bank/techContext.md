# Tech Context — Environment, Versions & Exact CLI Reference

> Current cohort update, December 15. The CIGAR run is complete. Use
> src.merge_cohort for independent_flanks_v3. Complete describes local flank
> recovery independent of chromosome confidence. See activeContext.md for
> final counts and interpretation. This supersedes older workflow notes.


## Revision of 2026-12-15 (supersedes conflicting details below)

See requirements.txt for the tested analysis stack. Stage 3 now requests
minimap2 CIGAR, so historical resource figures need pilot confirmation.
Local diagnostics and provisional results are documented in activeContext.md.
Use dry runs only. Never submit cluster jobs from an agent.


> All facts below were **verified on the login node `skirit.grid.cesnet.cz` on 2026-12-01** by read-only probes
> (`scripts/diagnostics/probe_*.sh` → `logs/probe_*.txt`). Re-run the probes if the environment changes.

## 1. Scheduler & filesystem

| Item | Value |
|---|---|
| Scheduler | **PBS Pro** (`/usr/bin/qsub`, `qstat`, `qdel`, `qalter`) |
| Login node | `skirit.grid.cesnet.cz` (compute forbidden here) |
| Workspace | `/storage/brno2/home/patrik-chupac/PV269/Project` (allow **all writes only here**) |
| Data (read-only) | `/storage/brno2/home/patrik-chupac/diploma/data` (388 G assemblies + 48 G annotations) |
| Storage FS | `storage-brno2:/brno2` — 2.0 P total, **298 T free (86 % used)** |
| Scratch | `$SCRATCHDIR` (job-local, e.g. `/scratch/local.ssd/<user>`); clean via `clean_scratch` |
| `clean_scratch` | `/software/meta-utils/public/clean_scratch` |
| Modules | `modules-5` (`/cvmfs/software.metacentrum.cz`) |

### PBS header recipe used in this project
```bash
#!/bin/bash
#PBS -N rdna_<stage>_<sample>_<hap>
#PBS -l select=1:ncpus=4:mem=32gb:scratch_local=12gb
#PBS -l walltime=4:00:00
#PBS -m ae
#PBS -j oe
#PBS -o /storage/brno2/home/patrik-chupac/PV269/Project/logs/
```
> ⚠️ `andro` is **single-threaded** → `ncpus=1..4` is enough. Memory = uncompressed FASTA (~900 MB) +
> internal structures; **~12 GB scratch** is a safe per-task budget (0.9 GB gz + ~3 GB FA + slices).

## 2. Tools — verified paths & versions

| Tool | Status | Exact invocation |
|---|---|---|
| **`andro`** | ✅ **installed by us** in a Project-local venv | `./.envs/andro/bin/andro` (**version 0.3**, PyPI, MIT, github.com/dmelkovic/andro) |
| `andro` deps | inside that venv | `mappy 2.31`, `biopython 1.88`, `numpy 2.5.5`, `scipy 1.18.1`, `matplotlib 3.11.2`, `pyahocorasick 2.3.1` (Python 3.14.7) |
| `minimap2` | not global | `module load minimap2/2.22-gcc-10.2.1-ppphn7y` (**2.22-r1101**) **or** `/storage/brno2/home/patrik-chupac/miniconda3/envs/pv269/bin/minimap2` (**2.31-r1302**) |
| `bedtools` | not global | `module load bedtools2/2.30.0-gcc-10.2.1-5acjqve` (**v2.30.0**) |
| `samtools` | conda base | `/storage/brno2/home/patrik-chupac/miniconda3/bin/samtools` (harmless `libtinfow/libncursesw ... no version information available` warnings) |
| `sambamba` | conda base | `/storage/brno2/home/patrik-chupac/miniconda3/bin/sambamba` |
| Rust/cargo | ❌ absent | not needed (andro ships pure-Python wheels) |
| nextflow / docker | ❌ absent | `singularity` **is** available at `/usr/bin/singularity` if ever needed |
| conda | ✅ | `conda` / `mamba`; envs: **base** (analysis stack), `pv269` (minimap2 only!), `verkko_env` (pysam 0.24), `hifiasm_env` |

### 2.1 Python stack (conda **base**, python 3.14.7)
`pandas 3.0.6` · `numpy 2.5.4` · `scipy 1.18.1` · `statsmodels 0.15.0` · `matplotlib 3.11.2` · `seaborn 0.13.2` ·
`Bio (biopython) 1.88` · `pysam` ❌ missing in base (present only in `verkko_env`).
> ❗ **BLAS pitfall:** importing numpy/pandas on the login node spawns 96 OpenBLAS threads and fails with
> `pthread_create failed ... Resource temporarily unavailable`. **Always export**
> `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1` before running Python.

## 3. `andro` v0.3 — verified CLI reference

```
usage: andro [-h] [-V] [-k num] [-o file] [-p {self,ref}] [-d dir] [--partial] file

  file                  input sequence file in FASTA format
  -k, --kmer num        k-mer size for sequence analysis (5-20)
  -o, --output file     write results to file in BED format
  -p, --plot {self,ref} generate dotplot against itself or against KY962518-ROT
  -d, --dir dir         directory to store dotplot images
  --partial             report incomplete rDNA units without a complete 45S region
  -V, --version         print version
```
Bundled reference: `.envs/andro/lib/python3.14/site-packages/andro/ref/KY962518-ROT.fa`
(header `>KY962518_ROT KY962518.1 rDNA reference sequence rotated to begin at base 41096`, **44,838 bp**).

### 3.1 BED output schema (verified empirically — 9 columns = BED6 + thickStart/thickEnd + RGB)
```
chrom  start  end  feature  score(0)  strand(.)  thickStart  thickEnd  R,G,B
```
- The **strand column is always `.`** → orientation must be supplied by us (forward pass vs RC pass).
- Feature vocabulary & hierarchy (from `andro/bed.py: FEATURE_LEVEL`):
  `RDNA` (level 0 = **one row per repeat unit**) → `spacer_promoter`, `upstream_control_element`, `main_promoter`,
  `45S` → `5_ETS`, `18S`, `ITS1`, `5.8S`, `ITS2`, `28S`, `3_ETS`; `IGS` → `TR`, `LR` → `CT_sat`; `TTF1`.
- Incomplete units (only with `--partial`) carry the suffix **`_inc`** (`RDNA_inc`, `45S_inc`).
- **Count `feature == "RDNA"` rows for CNV**; derive IGS length as `unit_len − (45S.end − 45S.start)` because
  `IGS` rows can be degenerate (0 bp) inside tandem arrays.

### 3.2 Measured behaviour on the canonical reference (smoke test, 2026-12-01)
| Test | Result |
|---|---|
| `andro KY962518-ROT.fa` | 30 BED rows, 1 `RDNA` unit (0–44,838); `45S` = 3,744–17,075 (**13,331 bp**); `IGS` = 17,075–44,838 (**27,763 bp**) |
| `andro` on 3× tandem copy | 3 `RDNA` units (0–17,075 / 44,838–61,913 / 89,676–134,514); IGS rows degenerate (0 bp) |
| **`andro` on reverse complement (1×, 3×, and `--partial`)** | **0 rows → reverse-oriented arrays are invisible** |
| `-p ref -d plots` | writes `<contig>_<start>-<end>.png` per unit (~0.6–1.3 MB each) |

> 🔴 **Design consequence:** every haplotype needs **two `andro` runs** (forward + reverse-complement) to capture
> `+`/`-` arrays; otherwise copy number is underestimated and the RQ2 inversion analysis is impossible.

## 4. Input data inventory (read-only)

```
/storage/brno2/home/patrik-chupac/diploma/data
├── assembly/     388 G · 1390 files · 466 *.fa.gz (416 G total, mean 0.89 G, range 0.77–0.98 G)
│                 + matching .fai / .gzi (bgzf-indexed → random access OK)
├── annotations/   48 G · 463 files · `*_hap{1,2}_hprc_r2_v1.0.1_cat_v1.3.gff3.gz` (CAT gene annotation)
├── metadata/     1.5 M · 6 files (see §4.2)
└── processed/    899 M · previous projects (pilot/, htt/, c9orf72/) — NOT part of this project
```

### 4.1 Assembly naming cohorts (two **disjoint** schemes — no sample uses both)
| Cohort | Samples | Files | Filename pattern | Internal FASTA header |
|---|---|---|---|---|
| hap-style | 104 | 104 `hap1` + 104 `hap2` (`hprc_r2_v1.0.1`) | `{sample}_hap{1,2}_hprc_r2_v1.0.1.fa.gz` | `{sample}#1#…` / `{sample}#2#…` |
| pat/mat-style | 127 | 123 `pat`+123 `mat` (v1.0.1) + 3+3 (v1.1.0) + 1+1 (v1.0.genbank) | `{sample}_pat`/`_mat_hprc_r2_v*.fa.gz` | `{sample}#1#…` (pat) / `{sample}#2#…` (mat) |
| **Union** | **231** samples | **462 haplotype FASTAs** | | |
| Reference extras | — | 4 | `chm13v2.0_maskedY_rCRS.fa.PanSN`, `GCA_000001405.15_GRCh38_no_alt_analysis_set.PanSN`, `hg002v1.1.pat.PanSN`, `hg002v1.1.mat_MT.PanSN` | PanSN `sample#hap#contig` |

> ✅ **`hap1 ≡ pat`, `hap2 ≡ mat`**, confirmed by the `#1#`/`#2#` header token → a single unified `hap` column is safe.

### 4.2 Metadata files
| File | Rows | Key columns |
|---|---|---|
| `assemblies_index.csv` | 466 | `sample_id, haplotype(1/2/0), phasing(trio 256 / hic 208), assembly_method(hifiasm 452 / verkko 12), assembly_name, source(hprc 432 / hpp 28 / extramural 6), genbank_accession, assembly_fai, assembly` |
| `hprc_release2_sample_metadata.csv` | 234 | `sample_id, population_descriptor, population_abbreviation, sex(116 F / 116 M / 2 N/A), project(HPRC 200, HPRC_PLUS 15, HPP 14, extramural 5), …` |
| `cat_v1.3_index.csv` | 462 | `sample_id, haplotype, assembly_name, location` |
| `hprc_urls.txt`, `hprc_bed_urls.txt`, `hprc_annotation_meth_index.csv` | — | S3 URLs (raw HiFi BAM / methylation) — **not needed** |

> ⚠️ **`assembly_name` is unreliable as a filename.** 4 rows are truncated / non-standard:
> `HG06807_pat_v1` → file `HG06807_pat_v1.0.genbank.fa.gz`; `hg002v1.1.pat` → `hg002v1.1.pat.PanSN.fa.gz`;
> `GCA_000001405.15_GRCh38_no_alt_analysis_set` → `….PanSN.fa.gz`; `chm13v2.0_maskedY_rCRS` → `….fa.PanSN.fa.gz`.
> **Always derive the real file name from `basename(assembly)`** (the S3 URL tail), which matches the
> filesystem 466/466. GRCh38 and CHM13 have `haplotype == 0` (references, not samples).


### 4.3 Population vocabulary → superpopulation mapping (28 `population_abbreviation` values)
Observed (counts in `logs/probe_inventory.txt`): GWD 17, JPT 16, PUR 16, PEL 15, KHV 13, ACB 12, CLM 11, CHS 11,
BEB 10, GBR 10, ESN 10, PJL 10, FIN 9, MSL 9, TSI 8, GIH 8, YRI 8, ASW 6, LWK 6, CDX 5, CHB 5, STU 5, IBS 3,
ITU 3, MXL 2, **ASL 1**, **MKK 1**, `N/A` 4.

| Superpop | Member `population_abbreviation`s |
|---|---|
| **AFR** | ACB, ASW, ESN, GWD, LWK, MSL, YRI, **ASL**, **MKK** |
| **AMR** | CLM, MXL, PEL, PUR |
| **EAS** | CDX, CHB, CHS, JPT, KHV |
| **EUR** | FIN, GBR, IBS, TSI (CEU not observed in this release) |
| **SAS** | BEB, GIH, ITU, PJL, STU |
| *unassigned* | `N/A` (4 samples) — keep in totals, exclude from superpop tests |

> This mapping must live in **one constant in `src/`** and be unit-tested: every abbreviation in the CSV must
> either map or be explicitly `unassigned`.

### 4.4 Contig naming (drives Stage 3)
- Headers are `{sample}#{1|2}#{ACCESSION}` — **no `chr` prefix anywhere**.
- Pilot `HG00097_hap1`: **75 contigs**, 14 contigs ≥ 100 Mb, **45 contigs < 1 Mb**, all names have exactly 3 tokens.
- ⇒ chromosome identity for chr13/14/15/21/22 **must** be recovered by `minimap2 -x asm5` against T2T-CHM13
  (`assembly/chm13v2.0_maskedY_rCRS.fa.PanSN.fa.gz`, PanSN headers).

## 4.5 Performance model & coordinate rules (measured 2026-12-03)
| Item | Value |
|---|---|
| `andro` cost | **t ≈ 5 s + 76.5 s per Mb** (44.8 kb→8.4 s, 134 kb→15.4 s, 538 kb→46.2 s; linear over a 12× range) |
| 3.03 Gbp haplotype | ≈ **65 h per strand pass**, ≈130 h for both → **never annotate a whole assembly** |
| full HPRC (462 haps) | ≈60,000 CPU-hours for both passes |
| bgzf random access | middle 194 kb contig in **0.17 s**; 251 Mb contig in 1.3 s (`samtools faidx` + `.gzi`) |
| minimap2 screen | 3.03 Gbp vs 45 kb rDNA ref; ~0.09 s for 0.27 Mb in the dry run |
| `samtools faidx -r` | region-file mode supported (use it; avoids argv limits with many windows) |

**Rule 1 (RC→forward):** `fwd_start = L - rc_end`, `fwd_end = L - rc_start`, `L` from `.fai`.
**Rule 2 (unit length):** internal `unit_len[i] = start[i+1] - start[i]`; `end - start` valid only for the final unit.
**Rule 2b (critical):** after Rule 1 the extended `RDNA` interval becomes the one with the *smallest* start, so naive start spacing on RC data is wrong (`[72601, 44838, 17075]` instead of `[44838, 44838]`). **Measure spacing on `45S` anchor starts** — correct in both orientations. Implemented in `src/coords.py` (`anchor_spacings`, `rc_interval_to_forward`, `unit_lengths`).

## 4.6 Stage 1 pilot measured (job 26260483, `HG00097_hap1`, 3.03 Gbp, 16 GB scratch, 6 h)
| Step | Wall | Peak RSS | Output |
|---|---|---|---|
| `stage_copy` (`.fa.gz` → scratch) | 3.8 s | 2.7 MB | 0.90 GB |
| `screen_minimap2` (`-x asm20 -N 200 -p 0.1 -t 2`) | 259.7 s | 5.5 GB | 287,243 PAF lines (41.6 MB) |
| `screen_windows` | 1.5 s | 20 MB | **3,561 overlapping windows / 7,536 Mb (248 % of the genome)** ← the bug |
| `extract_windows` (`samtools faidx -r`) | 57.0 s | 16 MB | 7.66 GB FASTA (125.6 M lines) |
| `andro_forward` | **1207.3 s** | 1.6 GB | 5,187 rows, **194 `RDNA` units (+) on 48 window records** |
| `revcomp` | 200.0 s | 56 MB | 7.54 Gbp |
| `andro_reverse` | 307.1 s | 132 MB | **0 rows → 0-byte `.rev.bed`, exit 0** (Rule 4) |

**Cost model correction.** The 76.5 s/Mb figure comes from ≤0.6 Mb inputs. On 7.5 Gbp of *windowed*
input `andro` ran at ≈ **160 s per Gbp** (both passes ≈ 1,514 s), i.e. the model overestimates by ~400×.
Keep the model for whole-genome "do not do this" projections, but walltime planning for Stage 2 uses
the measured figures: after the merge fix a 3 Gbp haplotype needs roughly 0.1–0.5 Gbp of windows, i.e.
minutes, not hours.

**Post-fix window counts.** Mock PAF reproducing the pilot's hit spacing: 1,174 → **50 windows**
(2,325 Mb → **59 Mb**). Real contig `HG00097#1#JBIRDD010000049.1`: 151 → **16 windows**
(314 Mb → **109 Mb**, that contig really is full of rDNA-like sequence).

**Rule 3 (window frame).** `samtools faidx -r` headers are `<contig>:<win_start>-<win_end>`,
**1-based inclusive**, and that exact string is `andro`'s `chrom`; the coordinates it writes are
window-local. Convert with `coords.window_bed_to_contig()`:
`win_len = win_end - win_start + 1`, `win_start0 = win_start - 1`;
forward `fwd = win_start0 + local`, RC `fwd = win_start0 + (win_len - local_end .. win_len - local_start)`.

## 5. Safe vs. forbidden commands for the agent
| ✅ Safe (read-only / tiny) | ❌ Forbidden |
|---|---|
| `ls`, `find -maxdepth`, `du -sh`, `wc -l`, `head -n 20`, `awk` on `.fai` | reading `.fa/.paf/.bam` into context |
| `module avail`, `module load` (shell-local), `qstat`, `pip index versions` | `qsub`, `qdel`, `qalter` |
| `andro` on **≤ a few Mb** of test input, on the login node | `andro` on a whole 0.9 G assembly on the login node |
| `OPENBLAS_NUM_THREADS=1 python3 -c …` | writing anything outside `Project/` |


