# Reproducible Snakemake workflow (4 stages)

The whole pipeline is wrapped in `Snakefile` + `config/snakemake.yaml` +
`profiles/metacentrum/config.yaml`.  The DAG is driven by the Stage 1 task
table `results/qc/batch_tasks.tsv` (462 tags), and every heavy rule targets
the **existing completion markers**, so the finished 462 Stage 2 and 462
Stage 3 jobs are never re-queued.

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
resolved inside the clone.  Only external tool installations and the shared
read-only data directory (`/storage/brno2/home/patrik-chupac/diploma/data`)
remain absolute.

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
```

`annotate_rdna` and `map_and_qc` wrap `scripts/02_andro_array.pbs` and
`scripts/03_map_and_qc.pbs`; those scripts already copy inputs to
`$SCRATCHDIR`, run the two-pass `andro` / `minimap2` work there and publish
only small results.  The PBS profile supplies `scratch_local` and the
walltime/memory limits from `config/snakemake.yaml`.

## 3. Commands (human)

```bash
cd /path/to/Project          # the directory containing Snakefile (any clone)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
SMK=/storage/brno2/home/patrik-chupac/miniconda3/envs/verkko_env/bin/snakemake

# Dry run: must print "Nothing to be done" on the current workspace.
$SMK -n -p --profile profiles/metacentrum

# Clean-checkout bootstrap (only when results/qc/batch_tasks.tsv is absent):
$SMK --profile profiles/metacentrum --until build_batch_tasks
# then re-invoke Snakemake: the 462 tags are now read at parse time.

# Full workflow: submits only missing/failed Stage 2/3 jobs via qsub.
$SMK --profile profiles/metacentrum

# Optional representative dotplots (small <=500 kb slices only).
$SMK --profile profiles/metacentrum dotplots
```

**Agent boundary:** the agent never runs these commands without `-n` and never
runs `qsub`/`qdel`/`qalter`.  The human submits the workflow.

## 4. Why the 462 finished cluster jobs are not re-run

* `annotate_rdna` outputs `results/bed/{tag}.done`; `map_and_qc` outputs
  `results/qc/array_qc/{tag}.done` — the exact files already on disk.
* Their completion inputs (`batch_tasks.tsv`, `units_master.tsv`, BED markers,
  QC shards) are wrapped in `ancient()`, so only **existence** matters, not
  mtime.  A regenerated upstream table cannot invalidate a finished job.
* To deliberately redo one haplotype, delete its marker (human decision), e.g.
  `rm results/bed/HG00097_hap1.done`, then re-run Snakemake.  `FORCE=1` in the
  PBS scripts is the equivalent manual override.

## 5. Dry-run / DAG verification (safe, no qsub)

```bash
# Normal dry run: 0 jobs, 0 Stage 2/3 jobs to re-run.
$SMK -n --profile profiles/metacentrum
#   -> "Nothing to be done (all requested files are present and up to date)."

# Full DAG validation (also dry-run: --dag implies -n).  This is the ONLY
# sanctioned use of --forceall; never combine it with real execution.
$SMK --forceall --profile profiles/metacentrum --dag > tmp/full_dag.dot
grep -c 'label = "annotate_rdna' tmp/full_dag.dot   # 462
grep -c 'label = "map_and_qc'   tmp/full_dag.dot   # 462
grep -c 'label = "parse_bed'    tmp/full_dag.dot   # 1
grep -c 'label = "merge_qc'     tmp/full_dag.dot   # 1
grep -c 'label = "stats_profile' tmp/full_dag.dot  # 1
grep -c 'label = "plot_figures'  tmp/full_dag.dot  # 1
```

Verified on 2026-12-12: the normal dry run schedules **0 jobs** and the full
DAG contains **462 `annotate_rdna` + 462 `map_and_qc`** nodes.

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

Because the clone has no `results/qc/batch_tasks.tsv`, `TAGS` is empty at parse
time and the dry run schedules only the 7 local jobs (`build_manifest`,
`build_batch_tasks`, `parse_bed`, `merge_qc`, `stats_profile`, `plot_figures`,
`all`).  After the documented `--until build_batch_tasks` bootstrap, re-running
Snakemake expands the 462 per-tag jobs, all under the clone's `results/`.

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
with `--jobs N`).  Stage 1, `parse_bed`, `merge_qc` and both Stage 4 rules are
`localrules`.

Per-rule logs land in `logs/snakemake/` (`annotate_rdna/<tag>.log`,
`map_and_qc/<tag>.log`, `stats_profile.log`, `plot_figures.log`, ...).