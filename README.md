# Human 45S rDNA Tandem Repeat Characterization (HPRC · MetaCentrum)

Semestral project (PV269): copy-number, structural heterogeneity and ancestry stratification of
45S rDNA repeat arrays in haplotype-resolved diploid HPRC assemblies.

**Read `memory-bank/` first** — it is the authoritative project state:

| File | Contents |
|---|---|
| `projectbrief.md` | goals, biology, research questions, deliverables, hard constraints |
| `systemPatterns.md` | directory layout, 4-stage data flow, conventions, anti-patterns |
| `techContext.md` | **verified** tool paths/versions, `andro` CLI + BED schema, data inventory, superpop mapping |
| `activeContext.md` | what is done right now, locked decisions, risks, next steps |
| `progress.md` | dated progress log with evidence |

## Quickstart

```bash
cd /path/to/Project   # the directory containing Snakefile (any clone)

# 1. Python on this cluster must be single-threaded BLAS, otherwise numpy dies
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

# 2. andro v0.3 lives in a Project-local venv (NOT on the cluster PATH)
export ANDRO_BIN=$PWD/.envs/andro/bin/andro

# 3. Validate that config.py matches the live environment + data
python3 scripts/diagnostics/validate_config.py

# 4. Re-run environment / inventory probes (read-only, write to logs/)
bash scripts/diagnostics/probe_env.sh
bash scripts/diagnostics/probe_tools.sh
bash scripts/diagnostics/probe_inventory.sh

# 5. Regression test of andro itself on tiny synthetic input (~1 min)
bash scripts/diagnostics/andro_smoke.sh && less logs/andro_smoke.txt
```

## Rules of engagement

- **All writes stay inside this directory.** `/storage/brno2/home/patrik-chupac/diploma/data` is read-only.
- **`qsub` is run by the human, never by the agent.** Job scripts are prepared in `scripts/`; submission is manual.
- No raw `.fa/.paf/.bam` content is ever read into the assistant's context — only trees, `head`, and summaries.

## Layout

```
scripts/       PBS job scripts + drivers (diagnostics/ = read-only probes)
src/           config.py (single source of truth) + analysis library code
notebooks/     exploratory only
results/       bed/ · tables/ · figures/ · qc/      (all lightweight products)
logs/          PBS logs + probe reports            (git-ignored)
tmp/           local scratch                        (git-ignored)
.envs/andro/   Project-local venv with andro==0.3
```

## Key scientific caveat (already verified empirically)

`andro` **only detects rDNA units in the forward orientation** relative to `KY962518-ROT`
(0 rows on reverse-complemented input, even with `--partial`). Every haplotype therefore needs
**two runs — forward and reverse-complement — merged with a `strand` column**, otherwise copy
number is underestimated and `+`/`-` inversion frequencies cannot be computed.
## Reproducible workflow (Snakemake)

The full 4-stage pipeline is wrapped in `Snakefile` + `config/snakemake.yaml` +
`profiles/metacentrum/config.yaml` (PBS Pro). It targets the existing
completion markers, so the 462 finished Stage 2 and 462 Stage 3 jobs are not
re-queued. All workflow paths are anchored at `workflow.basedir` (the
directory containing the `Snakefile`), so a fresh clone writes to its own
`results/` and `logs/` without any path edits.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
SMK=/storage/brno2/home/patrik-chupac/miniconda3/envs/verkko_env/bin/snakemake

$SMK -n -p --profile profiles/metacentrum   # dry run: 0 jobs on this workspace
$SMK --profile profiles/metacentrum         # human submits missing jobs via qsub
$SMK --profile profiles/metacentrum dotplots  # optional dotplots
```

See `docs/snakemake.md` for the DAG, the two-step clean-checkout bootstrap
(`--until build_batch_tasks`), the PBS submission template, and the
`--forceall --dag` dry-run validation (462 `annotate_rdna` + 462 `map_and_qc`
nodes). `config/snakemake.yaml` records the exact Snakemake binary (7.32.4)
and module (`snakemake/6.15.1-gcc-10.2.1-y2jhxcw`).
