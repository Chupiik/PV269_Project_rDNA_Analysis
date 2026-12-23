# =============================================================================
# Snakefile -- reproducible 5-stage human 45S rDNA pipeline (HPRC, MetaCentrum)
#
#   Stage 1  build_manifest -> build_batch_tasks            (localrules)
#   Stage 2  annotate_rdna  per {tag}                       (PBS cluster)
#            wraps scripts/02_andro_array.pbs: minimap2 screen -> merged
#            windows -> andro forward + reverse-complement inside $SCRATCHDIR
#   Stage 3  map_and_qc     per {tag}                       (PBS cluster)
#            wraps scripts/03_map_and_qc.pbs inside $SCRATCHDIR
#            parse_bed -> units_master.tsv                  (localrule)
#            merge_qc  -> array_qc.tsv, cnv_summary.tsv     (localrule)
#   Stage 4  stats_profile, plot_figures                    (localrules)
#
#   Stage 5  structural_variation (local, indexed assembly slices)
#
# The DAG is driven by results/qc/batch_tasks.tsv (462 tags), read at parse
# time.  On a clean checkout, run `snakemake --until build_batch_tasks` once
# (documented bootstrap) and re-invoke Snakemake to fan out over all 462 tags.
#
# Usage (human; the agent never submits jobs), from any checkout location:
#   export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
#   SMK=/storage/brno2/home/patrik-chupac/miniconda3/envs/verkko_env/bin/snakemake
#   $SMK -n -p --profile profiles/metacentrum          # inspect the planned rebuild
#   $SMK --profile profiles/metacentrum                # submits via qsub
#   $SMK --profile profiles/metacentrum dotplots       # optional dotplots
#
# PORTABILITY: every result/log/input path is anchored at workflow.basedir
# (the directory containing this Snakefile), never at the author's checkout.
# A fresh `git clone` therefore writes to its own results/ and logs/.
# =============================================================================

from pathlib import Path
import csv
import sys
sys.path.insert(0, workflow.basedir)
from src import config as site_config

configfile: "config/snakemake.yaml"

#: Absolute root of *this* checkout.  `workflow.basedir` is the directory of
#: the Snakefile Snakemake is executing, so clones need no path edits.
PROJECT = Path(workflow.basedir).resolve()
PYTHON = config.get("python_bin", "python3")


def P(relative: str) -> str:
    """Absolute path inside the Project workspace."""
    return str(PROJECT / relative)


MANIFEST = P(config["inputs"]["manifest"])
TASKS = P(config["inputs"]["batch_tasks"])
UNITS = P(config["inputs"]["units"])
ARRAY_QC = P(config["inputs"]["array_qc"])
CNV = P(config["inputs"]["cnv_summary"])

STATS_CNV = P("results/tables/stats_cnv.tsv")
STATS_SV = P("results/tables/stats_sv.tsv")
SUMMARY = P("results/tables/stage4_summary.txt")

FIG_STEMS = ("figA_assembly_qc", "figB_cnv_distributions",
             "figC_intra_array_waterfall")


def figure_outputs() -> list[str]:
    return [P(f"results/figures/{stem}.{ext}")
            for stem in FIG_STEMS for ext in ("png", "pdf")]


DOTPLOT_OUTPUTS = [P("results/figures/dotplots/dotplots.tsv")] + [
    P(f"results/figures/dotplots/figD{i}_{label}.png")
    for i, label in ((1, "canonical"), (2, "length_shift"),
                     (3, "reverse"))
]


def read_tags(path: str) -> list[str]:
    with open(path, newline="") as handle:
        return [row["tag"] for row in csv.DictReader(handle, delimiter="\t")]


def task_id_for(path: str, tag: str) -> str:
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["tag"] == tag:
                return row["task_id"]
    raise ValueError(f"tag {tag!r} not found in {path}")


#: The 462 tags are read once, at parse time, from the Stage 1 task table.
#: On a clean checkout the table does not exist yet; run the documented
#: bootstrap (`snakemake --until build_batch_tasks`) and re-invoke Snakemake,
#: which then expands the full per-tag DAG.  This is deliberately simpler and
#: more robust than a checkpoint (Snakemake 6.15/7.32 on this cluster do not
#: re-evaluate checkpoint-dependent input functions reliably).
if Path(TASKS).is_file():
    TAGS = read_tags(TASKS)
else:
    TAGS = []
    print(f"NOTE: {TASKS} does not exist yet -- run "
          f"`snakemake --until build_batch_tasks` first, then re-run "
          f"Snakemake to expand the 462 per-tag jobs.")


REUSE_BEDS = str(config.get("reuse_beds", "false")).lower() == "true"


def bed_markers(wildcards):
    """All 462 Stage 2 completion markers (one per tag in batch_tasks.tsv)."""
    if REUSE_BEDS:
        from src.build_batch_tasks import read_marker
        files = []
        for tag in TAGS:
            marker = read_marker(tag)
            if not marker or marker["tag"] != tag or marker["task_exit"] != "0":
                raise ValueError(f"Invalid annotation marker for {tag}")
            files.append(P(f"results/bed/{tag}.done"))
            for direction in ("fwd", "rev"):
                path = Path(P(f"results/bed/{tag}.{direction}.bed"))
                size = int(marker[direction + "_bed_bytes"])
                if not path.exists() and not size and not int(marker[direction + "_units"]):
                    continue
                if not path.is_file() or path.stat().st_size != size:
                    raise ValueError(f"Missing or modified BED for {tag}: {direction}")
                files.append(str(path))
        return files
    return expand(P("results/bed/{tag}.{suffix}"), tag=TAGS, suffix=["done", "fwd.bed", "rev.bed"])


def qc_markers(wildcards):
    """All 462 Stage 3 completion markers (one per tag in batch_tasks.tsv)."""
    return expand(P("results/qc/array_qc/{tag}.{suffix}"), tag=TAGS,
                  suffix=["done", "array_qc.tsv", "cnv_summary.tsv"])


wildcard_constraints:
    tag=r"[^/]+"


localrules: build_manifest, build_batch_tasks, parse_bed, merge_qc, \
    stats_profile, plot_figures, dotplots, structural_variation, all


SV_FILES = [P("results/structural/" + name) for name in (
    "summary.txt", "spacers.tsv", "spacers.paf.gz", "indels.tsv", "switches.tsv", "blocks.tsv",
    "recurrence.tsv", "sensitivity.tsv", "indels.png", "indels.pdf",
    "orientation.png", "orientation.pdf")]


def structural_inputs(wildcards):
    if not Path(TASKS).exists():
        return []
    with open(TASKS) as handle:
        return [r["path"] + suffix for r in csv.DictReader(handle, delimiter="\t")
                for suffix in (("", ".fai", ".gzi") if r["path"].endswith(".gz")
                               else ("", ".fai"))]


rule all:
    input:
        TASKS,
        STATS_CNV,
        STATS_SV,
        SUMMARY,
        figure_outputs(),
        SV_FILES,
        bed_markers,
        qc_markers,


rule build_manifest:
    """Stage 1: metadata + filesystem inventory -> manifest.tsv (466 rows)."""
    input:
        P("src/build_manifest.py"), P("src/config.py"),
        str(site_config.ASSEMBLIES_INDEX), str(site_config.SAMPLE_METADATA),
    output:
        MANIFEST,
    log:
        P("logs/snakemake/build_manifest.log"),
    shell:
        "mkdir -p {PROJECT}/logs/snakemake && cd {PROJECT} && "
        "export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 && "
        "{PYTHON} -m src.build_manifest > {log} 2>&1"


rule build_batch_tasks:
    """Stage 1: manifest -> dense 1..462 task table (drives the whole DAG)."""
    input:
        MANIFEST, P("src/build_batch_tasks.py"),
    output:
        TASKS,
    log:
        P("logs/snakemake/build_batch_tasks.log"),
    shell:
        "mkdir -p {PROJECT}/logs/snakemake && cd {PROJECT} && "
        "export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 && "
        "{PYTHON} -m src.build_batch_tasks > {log} 2>&1"


if not REUSE_BEDS:
    rule annotate_rdna:
        """Stage 2: one haplotype per job (02_andro_array.pbs in $SCRATCHDIR)."""
        input:
            tasks=TASKS,
            code=[P("scripts/02_andro_array.pbs"), P("scripts/lib/rdna_tools.sh"),
                  P("src/screen_contigs.py"), P("src/fasta_utils.py")],
            reference=str(site_config.ANDRO_REFERENCE),
        output:
            P("results/bed/{tag}.done"),
            P("results/bed/{tag}.fwd.bed"),
            P("results/bed/{tag}.rev.bed"),
        log:
            P("logs/snakemake/annotate_rdna/{tag}.log"),
        threads: config["threads"]["annotate_rdna"]
        resources:
            mem_mb=config["resources"]["annotate_rdna"]["mem_mb"],
            scratch_mb=config["resources"]["annotate_rdna"]["scratch_mb"],
            walltime=config["resources"]["annotate_rdna"]["walltime"],
        params:
            task_id=lambda wc: task_id_for(TASKS, wc.tag),
        shell:
            "mkdir -p {PROJECT}/logs/snakemake/annotate_rdna && cd {PROJECT} && "
            "export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 && "
            "FORCE=1 TASK_ID={params.task_id} bash scripts/02_andro_array.pbs "
            "> {log} 2>&1"


rule parse_bed:
    """Stage 3: all Stage 2 BEDs -> units_master.tsv (5 s, local)."""
    input:
        bed=bed_markers,
        tasks=TASKS, manifest=MANIFEST,
        code=[P("src/parse_bed.py"), P("src/coords.py"), P("src/fasta_utils.py")],
    output:
        UNITS,
    log:
        P("logs/snakemake/parse_bed.log"),
    shell:
        "mkdir -p {PROJECT}/logs/snakemake && cd {PROJECT} && "
        "export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 && "
        "{PYTHON} -m src.parse_bed > {log} 2>&1"


rule map_and_qc:
    """Stage 3: per-haplotype CHM13 mapping + array QC (03_map_and_qc.pbs)."""
    input:
        bed=P("results/bed/{tag}.done"),
        units=UNITS,
        tasks=TASKS,
        manifest=MANIFEST,
        code=[P("scripts/03_map_and_qc.pbs"), P("scripts/lib/rdna_tools.sh"),
              P("src/qc_and_assign.py"), P("src/config.py")],
        reference=str(site_config.CHM13_FASTA),
    output:
        P("results/qc/array_qc/{tag}.done"),
        P("results/qc/array_qc/{tag}.array_qc.tsv"),
        P("results/qc/array_qc/{tag}.cnv_summary.tsv"),
    log:
        P("logs/snakemake/map_and_qc/{tag}.log"),
    threads: config["threads"]["map_and_qc"]
    resources:
        mem_mb=config["resources"]["map_and_qc"]["mem_mb"],
        scratch_mb=config["resources"]["map_and_qc"]["scratch_mb"],
        walltime=config["resources"]["map_and_qc"]["walltime"],
    params:
        task_id=lambda wc: task_id_for(TASKS, wc.tag),
    shell:
        "mkdir -p {PROJECT}/logs/snakemake/map_and_qc && cd {PROJECT} && "
        "export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 && "
        "FORCE=1 TASK_ID={params.task_id} bash scripts/03_map_and_qc.pbs "
        "> {log} 2>&1"


rule merge_qc:
    """Stage 3: concatenate the 462 QC shards into the two master tables."""
    input:
        qc=qc_markers, units=UNITS, tasks=TASKS, code=[P("src/qc_and_assign.py"), P("src/merge_cohort.py")],
    output:
        ARRAY_QC,
        CNV,
    log:
        P("logs/snakemake/merge_qc.log"),
    shell:
        "mkdir -p {PROJECT}/logs/snakemake && cd {PROJECT} && "
        "export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 && "
        "{PYTHON} -m src.merge_cohort > {log} 2>&1"


rule stats_profile:
    """Stage 4A: RQ1/RQ2 statistics + stage4_summary.txt (local)."""
    input:
        units=UNITS,
        arrays=ARRAY_QC,
        cnv=CNV, tasks=TASKS, code=[P("src/stats_profile.py"), P("src/cohort_report.py")],
    output:
        STATS_CNV,
        STATS_SV,
        SUMMARY,
    log:
        P("logs/snakemake/stats_profile.log"),
    shell:
        "mkdir -p {PROJECT}/logs/snakemake && cd {PROJECT} && "
        "export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 && "
        "{PYTHON} -m src.stats_profile > {log} 2>&1"


rule plot_figures:
    """Stage 4B: Figures A/B/C (PNG + PDF), dotplots excluded (local)."""
    input:
        units=UNITS,
        arrays=ARRAY_QC,
        cnv=CNV,
        stats_cnv=STATS_CNV,
        stats_sv=STATS_SV, code=P("src/plot_figures.py"),
    output:
        figure_outputs(),
    log:
        P("logs/snakemake/plot_figures.log"),
    shell:
        "mkdir -p {PROJECT}/logs/snakemake && cd {PROJECT} && "
        "export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 && "
        "{PYTHON} -m src.plot_figures --skip-dotplots > {log} 2>&1"


rule dotplots:
    """Optional Stage 4B: three representative andro -p ref dotplots (local)."""
    input:
        units=UNITS,
        arrays=ARRAY_QC,
        cnv=CNV,
        stats_cnv=STATS_CNV,
        stats_sv=STATS_SV, code=P("src/plot_figures.py"),
    output:
        DOTPLOT_OUTPUTS,
    log:
        P("logs/snakemake/dotplots.log"),
    shell:
        "mkdir -p {PROJECT}/logs/snakemake && cd {PROJECT} && "
        "export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 && "
        "{PYTHON} -m src.plot_figures --only-dotplots > {log} 2>&1"


rule structural_variation:
    """Stage 5: sequence-level spacer indels and local orientation evidence."""
    input:
        units=UNITS, arrays=ARRAY_QC, tasks=TASKS,
        code=[P("src/structural.py"), P("src/config.py")],
        reference=str(site_config.ANDRO_REFERENCE), sequences=structural_inputs,
    output:
        SV_FILES
    log:
        P("logs/snakemake/structural_variation.log")
    shell:
        "mkdir -p {PROJECT}/logs/snakemake && cd {PROJECT} && "
        "export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 && "
        "{PYTHON} -m src.structural > {log} 2>&1"
