# Progress Log

## 2026-12-01 — Session 1: Initialization & environment validation

### ✅ Completed
| # | Task | Evidence |
|---|---|---|
| 1 | `.clineignore` created (sequence/alignment/result/log ignores) | `Project/.clineignore` |
| 2 | `memory-bank/` initialized with all 5 files | `memory-bank/{projectbrief,systemPatterns,techContext,activeContext,progress}.md` |
| 3 | Directory scaffold: `scripts/ src/ notebooks/ results/{bed,tables,figures,qc} logs/ tmp/` | `ls Project` |
| 4 | Read-only environment + data inventory (3 probe scripts) | `scripts/diagnostics/probe_{env,tools,inventory}.sh` → `logs/probe_*.txt` |
| 5 | **Discovered `andro` missing from the cluster**; confirmed it is PyPI `andro==0.3` (rDNA annotator, MIT) | `logs/probe_final.txt`, PyPI JSON metadata |
| 6 | **Installed `andro==0.3`** into Project-local venv `.envs/andro` (with mappy, biopython, numpy, scipy, matplotlib) | `logs/andro_install.txt` |
| 7 | Captured `andro --help` (exact flags) | `logs/andro_install.txt` |
| 8 | **BED schema reverse-engineered + verified** (9 cols, `RDNA` unit rows, `_inc` suffix) | `logs/andro_smoke.txt`, `andro/bed.py` |
| 9 | **Empirically proved the forward-strand-only limitation** (0 rows on RC input, even with `--partial`) | `logs/andro_smoke.txt` §3–§4 |
| 10 | Dotplot mode verified (`-p ref -d dir` → per-unit PNG) | `tmp/plots/*.png` (3 files, smoke only) |
| 11 | Data inventory: 462 haplotype FASTAs / 231 samples / 416 GB; two disjoint naming cohorts; no `chr` in headers | `logs/probe_inventory.txt` |
| 12 | Population vocabulary (28 abbreviations) mapped to 5 superpopulations | `techContext.md` §4.3 |
| 13 | Tool matrix verified: minimap2 (module 2.22 / conda 2.31), bedtools 2.30 (module), samtools+sambamba (conda base) | `logs/probe_tools.txt` |
| 14 | `src/config.py` written (single source of truth: paths, tool resolution, canonical lengths, `SUPERPOP_MAP`) | `src/config.py` |
| 15 | `scripts/diagnostics/validate_config.py` — **6 check groups, all passing** against live env + metadata | `logs/validate_config.txt` |
| 16 | Metadata trap found & handled: `assembly_name` ≠ filename for 4 rows → use `basename(assembly)` URL tail | `logs/meta_edge_cases.txt` |
| 17 | `README.md` with quickstart & rules of engagement | `Project/README.md` |


### ⚠️ Deviations from the original plan (and why)
1. **`andro` was not installed** on MetaCentrum and is **not** a module/bioconda package. Installed from **PyPI**
   into `Project/.envs/andro` instead (pure-Python wheel, no compiler needed; `cargo` absent).
2. **The pipeline needs ×2 `andro` passes.** The tool is forward-strand-only by design, so `+`/`-` arrays cannot be
   separated — or even detected — from a single pass. Stage 2 must therefore run forward **and** reverse-complement.
   This supersedes the "one run per FASTA" assumption in the original 4-stage plan.
3. **Pilot smoke test done locally on ≤135 kb synthetic input** rather than on a full assembly — avoids 0.9 GB
   login-node compute while still validating the BED contract.

### 🔜 Not started (next session)
- `src/build_manifest.py` (manifest of all 462 haplotype FASTAs + metadata join)
- `scripts/01_pilot_andro.pbs` (pilot: 1 haplotype, forward + RC, timing)
- `scripts/02_andro_array.pbs` (4 job arrays) → `results/bed/`
- Stage 3 parsing (`src/parse_bed.py`), minimap2 mapping, PJ/DJ classification
- Stage 4 stats + figures

### 📌 Handover notes
- Everything needed to resume is in `memory-bank/techContext.md` (exact paths/flags) and
  `memory-bank/activeContext.md` §4–§5 (next steps + copy-paste commands).
- Re-run any probe with: `bash scripts/diagnostics/probe_inventory.sh`.
- **No PBS job has been submitted yet** — the pipeline is still pre-Stage-1-pilot.

---

## Git state

| Item | Value |
|---|---|
| Branch | `main` (unborn-branch default was already `main`) |
| Initial commit | `74c47e1` — *chore: scaffold rDNA project, memory bank, and validated andro toolchain* (15 files, 1,354 insertions) |
| Author | `Patrik Chupac <chupacpatrik23@gmail.com>` |
| Tracked content | `.clineignore`, `.gitignore`, `README.md`, `memory-bank/*.md` (5), `src/{__init__,config}.py`, `scripts/diagnostics/*` (5) |
| Deliberately excluded | `.envs/` (344 MB venv), `results/`, `logs/`, `tmp/`, all `*.fa*`, `*.bed`, `*.paf`, `*.png` |
| `.git` size | 77 KB — lightweight, no sequence data ever enters history |

### Push status: **deferred (user decision, 2026-12-01)**
No remote is configured yet, so the commit is **local only**. Verified at the time:
outbound SSH to `github.com`/`gitlab.com` works, but the cluster key
`SHA256:zYoZPrZsn3JVXsxkm5q8jRXMC/tP13dYFgwLUBXOaw` is **not registered** on either account;
no `gh` CLI, no `GITHUB_TOKEN`, no credential helper, no Composio GitHub connection.

To publish later, pick one:

```bash
cd /storage/brno2/home/patrik-chupac/PV269/Project

# (a) SSH — after adding the key above to the account and creating the repo
git remote add origin git@github.com:<username>/<repo>.git
git push -u origin main

# (b) HTTPS — with a Personal Access Token (do not store the token in the repo)
git remote add origin https://github.com/<username>/<repo>.git
git push -u origin main     # prompts for username + PAT as password
```

> Reminder for the future: keep `git add -A` safe by never relaxing `.gitignore` — the venv alone
> would add ~344 MB and raw assemblies would be catastrophic.

