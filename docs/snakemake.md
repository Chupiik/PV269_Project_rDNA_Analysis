# Reproducible Snakemake workflow (5 stages)

The whole pipeline is wrapped in `Snakefile` + `config/snakemake.yaml` +
`profiles/metacentrum/config.yaml`.  The DAG is driven by the Stage 1 task
table `results/qc/batch_tasks.tsv` (462 tags). Always review the dry run before
submission: a full run submits 924 cluster jobs.

## 1. Where Snakemake is (checked on `skirit`, 2026-12-12)

| Source | Exact path / module | Version | Use |
|---|---|---|---|
| Existing conda env (preferred) | `/storage/brno2/home/patrik-chupac/miniconda3/envs/verkko_env/bin/snakemake` | **7.32.4** | no install, no env modification |
| Cluster module | `snakemake/6.15.1-gcc-10.2.1-y2jhxcw` | 6.15.1 | `module load snakemake` |

If neither exists, create a **Project-local** environment (never install into
`base`, `pv269` or `verkko_env`):

```bash
cd /path/to/Project          # the directory containing Snakefile (any clone)
python3 -m venv .envs/snakemake
.envs/snakemake/bin/pip install 'snakemake==7.32.4'
# then use .envs/snakemake/bin/snakemake in the commands below
```

**Portability:** the Snakefile anchors every workflow path at
`workflow.basedir` (the directory containing the `Snakefile` being executed),
not at the author's checkout.  Clone the repository anywhere and run the
commands below from that clone's top level; `results/`, `logs/` and `tmp/` are
resolved inside the clone.  External tool installations and the read-only data
directory remain absolute. Another user must set the environment variables
`DATA_DIR`, `MINIMAP2_BIN` and `SAMTOOLS_BIN`, and change `python_bin` in
`config/snakemake.yaml`.

**Before any Snakemake command, including a dry run:** `.envs/andro` must exist
before the workflow is parsed. It supplies the `KY962518-ROT` reference, which
is an input of the workflow. See the setup section of the [README](../README.md).

The exact binary/module paths are also recorded in `config/snakemake.yaml`
under `snakemake:`.

## 2. DAG

```
Stage 1 (local)   build_manifest -> build_batch_tasks (results/qc/batch_tasks.tsv)
                                        │ 462 tags (read at parse time)
Stage 2 (cluster) annotate_rdna  {tag} -> results/bed/{tag}.done
                                        │
Stage 3 (local)   parse_bed            -> results/tables/units_master.tsv
Stage 3 (cluster) map_and_qc     {tag} -> results/qc/array_qc/{tag}.done
Stage 3 (local)   merge_qc             -> array_qc.tsv, cnv_summary.tsv
                                        │
Stage 4 (local)   stats_profile        -> stats_cnv.tsv, stats_sv.tsv,
                                           stage4_summary.txt
Stage 4 (local)   plot_figures         -> figA/figB/figC.{png,pdf}
                  dotplots (optional)  -> results/figures/dotplots/*
Stage 5 (local)   structural_variation -> results/structural/* (from Stage 3)
```

`annotate_rdna` and `map_and_qc` wrap `scripts/02_andro_array.pbs` and
`scripts/03_map_and_qc.pbs`; those scripts already copy inputs to
`$SCRATCHDIR`, run the two-pass `andro` / `minimap2` work there and publish
only small results.  The PBS profile supplies `scratch_local` and the
walltime/memory limits from `config/snakemake.yaml`.

## 3. Commands

```bash
cd /path/to/Project          # the directory containing Snakefile (any clone)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
SMK=/storage/brno2/home/patrik-chupac/miniconda3/envs/verkko_env/bin/snakemake

# Dry run. A clone with a task table plans 930 jobs, 924 of them on the cluster
# (462 annotate_rdna + 462 map_and_qc). The original workspace also plans all 924
# cluster jobs, because its outputs predate the tracked inputs (section 4).
$SMK -n -p --profile profiles/metacentrum

# Clean-checkout bootstrap (only when results/qc/batch_tasks.tsv is absent):
$SMK --profile profiles/metacentrum --until build_batch_tasks
# then re-invoke Snakemake: the 462 tags are now read at parse time.

# Full workflow: submits missing or outdated Stage 2/3 jobs via qsub.
$SMK --profile profiles/metacentrum

# Optional representative dotplots (small <=500 kb slices only).
$SMK --profile profiles/metacentrum dotplots
```

## 4. Dependency tracking and the historical cohort

The workflow tracks source files, task metadata, references, strand BEDs,
markers and both per-task QC tables. Scheduled PBS wrappers receive `FORCE=1`
so their internal skip logic cannot override Snakemake. Both wrappers publish
data before the success marker. Empty strand passes now produce empty files.

The original workspace holds complete results, but Snakemake still plans all
462 annotations and 462 mappings there. Do not start a full run only to
regenerate the final tables: use the local commands in the README instead. When the original assemblies and annotation
settings are unchanged, the existing BEDs can be treated as frozen inputs.

```bash
$SMK --cores 1 --dry-run --quiet
$SMK --cores 1 --dry-run --quiet --config reuse_beds=true
```

Before the CIGAR run the second dry run scheduled zero annotations and 462 mappings.
The reuse check permits missing historical zero-byte passes and verifies marker
identity, success and byte counts. The parser also checks unit counts at runtime.
These checks cannot establish that references and assemblies are unchanged.

The December 15 CIGAR run completed all 462 mappings. The immutable
`local_flanks_v2` shards and their markers record the original joint QC.
The local `merge_qc` rule executes `python3 -m src.merge_cohort`, which validates
these inputs and rebuilds both cohort tables under `independent_flanks_v3`.
Use this entry point for cohort output. The lower-level `src.qc_and_assign --merge`
alone writes the intermediate joint classification. Its status counts differ
from the final flank-only counts. No new mapping is required for this change.

## 5. DAG verification

Fresh-clone portability check (safe: `-n` only; a clone has no `results/`):

```bash
git clone /path/to/Project /tmp/Project-clone
cd /tmp/Project-clone
SMK=/storage/brno2/home/patrik-chupac/miniconda3/envs/verkko_env/bin/snakemake
$SMK -n -p --profile profiles/metacentrum > /tmp/clone_dryrun.txt 2>&1

# Must print nothing: no target may point back at the original checkout.
grep '/storage/brno2/home/patrik-chupac/PV269/Project/results' /tmp/clone_dryrun.txt
# Must show only /tmp/Project-clone/results/... targets.
grep -o '/tmp/Project-clone/results[^ ,]*' /tmp/clone_dryrun.txt | sort -u
```

The clone needs `.envs/andro` first (see section 1). Without it, Snakemake stops
with `MissingInputException` for `KY962518-ROT.fa`.

Because the clone has no `results/qc/batch_tasks.tsv`, no per-tag jobs can be
planned yet. Run the documented `--until build_batch_tasks` bootstrap, which has
two local jobs (`build_manifest`, `build_batch_tasks`). A new dry run then plans
930 jobs: `annotate_rdna` and `map_and_qc` (462 each), and one each of
`parse_bed`, `merge_qc`, `stats_profile`, `plot_figures`,
`structural_variation` and `all`.

## 6. PBS profile

`profiles/metacentrum/config.yaml` submits non-local rules with:

```bash
mkdir -p {PROJECT}/logs && {PROJECT}/scripts/qsub_retry.sh -V -j oe \
  -o {PROJECT}/logs/ \
  -l select=1:ncpus={threads}:mem={resources.mem_mb}mb:scratch_local={resources.scratch_mb}mb \
  -l walltime={resources.walltime}
```

`{PROJECT}` is the Snakefile global `Path(workflow.basedir).resolve()`, so the
PBS catch-all log is written to the current checkout's `logs/` (a clone never
writes into the original workspace).  The SGE-only `-cwd` flag is **not** used
(PBS Pro rejects it); Snakemake already does `cd {PROJECT}` before invoking the
cluster command.  `qsub_retry.sh` creates the `-o` directory and retries
transient Kerberos/GSS/PBS connection failures with exponential backoff, while
Snakemake's `restart-times: 3` retries jobs that fail during execution.

Resources come from `config/snakemake.yaml` (Stage 2: 2 CPU / 8 GB / 8 GB
scratch / 2 h; Stage 3: 4 CPU / 24 GB / 10 GB scratch / 2 h).  Submission is
throttled to `max-jobs-per-second: 1` and
`max-status-checks-per-second: 1`; `jobs: 100` is the concurrency cap (override
with `--jobs N`).  Stage 1, `parse_bed`, `merge_qc`, both Stage 4 rules and Stage 5 are
`localrules`.

Per-rule logs land in `logs/snakemake/` (`annotate_rdna/<tag>.log`,
`map_and_qc/<tag>.log`, `stats_profile.log`, `plot_figures.log`, ...).

See [Stage 5](structural.md) for a direct run against completed data.
