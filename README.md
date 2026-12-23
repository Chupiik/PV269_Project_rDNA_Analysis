# Human 45S rDNA Tandem Repeat Characterization

How many copies of the 45S ribosomal DNA repeat do human genome assemblies
contain, and how much do those copies differ? This project measures both in 231
people from the Human Pangenome Reference Consortium (HPRC).

**Author:** Patrik Chupáč · **Course:** PV269 semestral project ·
**Slides:** [presentation/45S-rDNA.pptx](presentation/45S-rDNA.pptx)

## Background

The 45S rDNA repeat encodes the 18S, 5.8S and 28S ribosomal RNAs. Its copies form
long tandem arrays on the short arms of five chromosomes: 13, 14, 15, 21 and 22.
One repeat unit is about 45 kb long. It has a conserved transcribed region
(~13 kb) and a more variable intergenic spacer (IGS, ~30 kb).

Because the copies are nearly identical, assemblers often break or collapse the
arrays. The project therefore also checks how much of each array the assembly
captured. It asks three questions:

1. **Copy number:** how many units are there per haplotype, person and chromosome?
2. **Structure:** how do units differ in length, spacer sequence and orientation?
3. **Groups:** do these measures differ between chromosomes or the five
   superpopulations (AFR, AMR, EAS, EUR and SAS)?

## Main results

![Copy number per haplotype, per person and in complete arrays](docs/images/copy_number.png)

*Assembled copy number by superpopulation, per haplotype (a) and per person (b),
and in complete arrays with a confident chromosome (c).*

- **Copy number varies widely.** The median is 215 assembled copies per person,
  with a range of 15–445.
- **Few arrays are fully resolved.** Only 345 of 13,521 arrays (2.6%) have both
  flanks supported, and only 22 of those have a confident chromosome. This is too
  few to rank the chromosomes by copy number.
- **One unit in three has an unusual length.** 17,524 of 50,880 units (34.4%)
  differ from the 44,838 bp reference by more than 1 kb.
- **Most spacers contain insertions or deletions.** 31,892 of 35,085 usable
  spacers (90.9%) have at least one alignment gap of 50 bp or more.
- **Orientation changes are rare.** Two arrays contain units in both
  orientations. Neither is a confirmed inversion.
- **Superpopulations overlap but show some differences.** Copy number differs
  overall (p = 0.028). After correction, only AMR and EUR differ (medians 202 and
  254.5, adjusted p = 0.021). The share of units with an unusual length also
  differs (p = 1.7 × 10⁻⁹).

**Limitations.** These are counts of *assembled* copies. Collapsed or fragmented
arrays can make them too low, and assembly quality can explain part of the group
differences. The results are associations and would need read-level validation.
See the [methods notes](docs/methods.md) for details.

## How it works

The analysis is a five-stage Snakemake workflow.

| Stage | What it does | Runs on |
|---|---|---|
| 1. Prepare | Matches metadata to assembly files and creates 462 tasks, one per haplotype | local |
| 2. Annotate | Finds candidate regions with `minimap2`, then annotates repeat units with `andro` in both orientations | PBS cluster |
| 3. Check | Groups units into arrays, checks their flanks against T2T-CHM13 and assigns chromosomes | PBS cluster + local |
| 4. Compare | Runs the copy-number and length statistics and draws the figures | local |
| 5. Compare sequence | Finds spacer insertions, deletions and orientation changes | local |

More detail: [methods notes](docs/methods.md),
[Stage 5 methods](docs/structural.md), [workflow guide](docs/snakemake.md).

## Reproducing the analysis

The full analysis needs about 413 GB of assemblies and a PBS Pro cluster. It was
developed on MetaCentrum. You can run the tests without the data or a cluster.

### 1. Install

You need Python 3.14 (tested with 3.14.7), `minimap2` (2.31), `samtools` (1.24) and
Snakemake 7.32.4.

```bash
git clone https://github.com/Chupiik/PV269_Project_rDNA_Analysis.git
cd PV269_Project_rDNA_Analysis

# analysis environment
python3.14 -m venv .envs/analysis
.envs/analysis/bin/pip install -r requirements.txt

# andro environment, which also provides the KY962518-ROT reference
python3.14 -m venv .envs/andro
.envs/andro/bin/pip install andro==0.3

source .envs/analysis/bin/activate
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
```

The pinned versions were tested with Python 3.14 only. If Snakemake is not installed, see the
[workflow guide](docs/snakemake.md).

### 2. Run the tests

```bash
bash scripts/diagnostics/test_local.sh
```

### 3. Get the data

The data are not part of this repository. Download them from the
[HPRC release 2](https://humanpangenome.org/hprc-data-release-2/) and arrange them
like this:

```
<DATA_DIR>/
├── assembly/    all assemblies in the index, each HPRC file with its .fai and .gzi
│                (also chm13v2.0_maskedY_rCRS.fa.PanSN.fa.gz)
└── metadata/    assemblies_index.csv
                 hprc_release2_sample_metadata.csv
```

`assemblies_index.csv` lists the download address of every file, including the
reference assemblies.

### 4. Set your paths

The committed paths point to the author's MetaCentrum account. Change these:

| Setting | File | Set it to |
|---|---|---|
| `DATA_DIR` | environment variable (`export DATA_DIR=...`) | absolute path of your data directory |
| `python_bin` | `config/snakemake.yaml` | absolute path of `.envs/analysis/bin/python` |
| `MINIMAP2_BIN`, `SAMTOOLS_BIN` | environment variables | absolute paths of the two tools |

Then check the setup:

```bash
python scripts/diagnostics/validate_config.py
```

### 5. Run the workflow

```bash
# create the task table first (local, clean checkout only)
snakemake --profile profiles/metacentrum --until build_batch_tasks

# preview, then run everything
snakemake -n --profile profiles/metacentrum
snakemake --profile profiles/metacentrum
```

> **Check the preview first.** A full run submits 924 cluster jobs, and Snakemake
> may plan all of them even where results already exist.

### Rebuild only the final tables and figures

This needs the Stage 1–3 outputs in `results/`, which are not in the repository.
Stage 5 also needs the assemblies.

```bash
python -m src.merge_cohort
python -m src.stats_profile
python -m src.plot_figures --skip-dotplots
python -m src.structural
```

## Outputs

| Location | Contents |
|---|---|
| `results/tables/` | `units_master.tsv` (one row per unit), `array_qc.tsv`, `cnv_summary.tsv`, `stats_cnv.tsv`, `stats_sv.tsv`, `stage4_summary.txt` |
| `results/figures/` | Assembly QC, copy-number and unit-length figures (PNG and PDF) |
| `results/structural/` | Spacer insertions and deletions, orientation changes, figures and `summary.txt` |

The final statistics and summaries are also committed in
[docs/final_statistics/](docs/final_statistics/), so the numbers above can be checked without
running the pipeline.

## Repository layout

```
Snakefile        workflow definition
config/          workflow settings and cluster resources
profiles/        PBS submission profile
src/             Python analysis code
scripts/         cluster job scripts, setup checks and diagnostics
tests/           unit tests
docs/            methods, workflow guide, README figure and final statistics
presentation/    project slides
results/         generated outputs (not in the repository)
```

## References

- **HPRC:** Liao et al. (2023), [A draft human pangenome reference](https://doi.org/10.1038/s41586-023-05896-x)
- **T2T-CHM13:** Nurk et al. (2022), [The complete sequence of a human genome](https://doi.org/10.1126/science.abj6987)
- **minimap2:** Li (2018), [Minimap2: pairwise alignment for nucleotide sequences](https://doi.org/10.1093/bioinformatics/bty191)
- **Snakemake:** Mölder et al. (2021), [Sustainable data analysis with Snakemake](https://doi.org/10.12688/f1000research.29032.2)
- **andro:** [github.com/dmelkovic/andro](https://github.com/dmelkovic/andro)
- **45S reference unit:** GenBank [KY962518](https://www.ncbi.nlm.nih.gov/nuccore/KY962518)
