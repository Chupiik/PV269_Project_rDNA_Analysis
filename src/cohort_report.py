"""Individual-level sensitivity analyses and human-readable cohort report."""
from collections import Counter, defaultdict
from itertools import combinations
from statistics import median

from scipy import stats


def matched_haplotypes(table, arrays, chromosomes, adjust, include_candidates=False):
    """Compare like haplotypes, averaging paired differences within a person."""
    counts = Counter()
    for r in arrays:
        chrom = r["chr"]
        if include_candidates and chrom not in chromosomes:
            chrom = r.get("chr_candidate", "")
        if chrom in chromosomes:
            counts[r["sample_id"], r["hap"], chrom] += int(r["n_units"])
    analysis = "matched_haplotypes_" + ("with_candidates" if include_candidates else "anchored")
    tests = []
    for a, b in combinations(chromosomes, 2):
        pairs = defaultdict(list)
        for (person, hap, chrom), count in counts.items():
            if chrom == a and (person, hap, b) in counts:
                pairs[person].append(count - counts[person, hap, b])
        diff = [sum(v)/len(v) for v in pairs.values()]
        notes = ("exploratory;within_haplotype_difference;mean_per_person;"
                 f"paired_haplotypes={sum(map(len, pairs.values()))};missing_excluded")
        base = dict(rq="RQ1", analysis=analysis, trait="mean_haplotype_difference",
                    group_by="chr", group_a=a, group_b=b, n_a=len(diff), notes=notes)
        if not diff:
            table.add(**base, test="no_observations")
            continue
        w, p = stats.wilcoxon(diff) if any(diff) else (0, 1)
        tests.append(dict(**base, test="wilcoxon_signed_rank", statistic=w,
                          p_value=p, effect=median(diff)))
    for row, q in zip(tests, adjust([r["p_value"] for r in tests])):
        table.add(**row, p_adj_bh=q, significant_bh="yes" if q < 0.05 else "no")


def sensitivity(table, arrays, cnv, chromosomes, adjust, tasks=()):
    """Use only observed pairs. Each person contributes once per comparison."""
    by_sample = defaultdict(list)
    for row in arrays:
        by_sample[row["sample_id"]].append(row)
    observed = {(r["sample_id"], r["hap"], r["chr"]): int(r["n_units"])
                for r in cnv if r["scope"] == "haplotype_chr"}
    totals = {}
    for chrom in chromosomes:
        totals[chrom] = {}
        for sample in by_sample:
            pair = [observed.get((sample, h, chrom)) for h in ("hap1", "hap2")]
            if None not in pair:
                totals[chrom][sample] = sum(pair)
        n = sum(key[2] == chrom for key in observed)
        table.describe(rq="RQ1", analysis="chromosome_observation", trait="assigned_cnv",
                       group_by="chr", label=chrom, values=list(totals[chrom].values()),
                       notes=f"observed_haplotypes={n};missing_haplotypes={2*len(by_sample)-n};both_haplotypes_required")
    tests = []
    for a, b in combinations(chromosomes, 2):
        common = totals[a].keys() & totals[b].keys()
        if not common:
            continue
        diff = [totals[a][s] - totals[b][s] for s in sorted(common)]
        w, p = stats.wilcoxon(diff) if any(diff) else (0, 1)
        tests.append(dict(rq="RQ1", analysis="paired_chromosomes", trait="assigned_cnv",
                          group_by="chr", group_a=a, group_b=b, n_a=len(diff),
                          test="wilcoxon_signed_rank", statistic=w, p_value=p,
                          effect=median(diff), notes="median_paired_difference;both_haps_observed;all_status"))
    for row, q in zip(tests, adjust([r["p_value"] for r in tests])):
        table.add(**row, p_adj_bh=q, significant_bh="yes" if q < 0.05 else "no")

    if arrays and "chr_confidence" in arrays[0]:
        for include in (False, True):
            matched_haplotypes(table, arrays, chromosomes, adjust, include)

    metrics = defaultdict(list)
    contigs = Counter()
    for task in tasks:
        contigs[task["sample_id"]] += int(task["n_contigs"])
    phasing = defaultdict(list)
    counts = []
    for r in cnv:
        if r["scope"] != "diploid" or r["assembly_method"] != "hifiasm":
            continue
        group = by_sample[r["sample_id"]]
        n = int(r["n_units"])
        counts.append(n)
        if tasks:
            metrics["assembly_contigs"].append(contigs[r["sample_id"]])
            phasing[r["phasing"]].append(n)
        metrics["repeat_contigs"].append(len({(x["hap"], x["contig"]) for x in group}))
        metrics["unassigned_unit_fraction"].append(
            sum(int(x["n_units"]) for x in group if x["chr"] not in chromosomes) / n)
        metrics["complete_array_fraction"].append(int(r["n_arrays_complete"]) / len(group))
    for phase, values in sorted(phasing.items()):
        table.describe(rq="RQ1", analysis="assembly_sensitivity", trait="diploid_total_cnv",
                       group_by="phasing", label=phase, values=values, notes="hifiasm_only")
    for name, values in metrics.items():
        if len(set(values)) < 2 or len(set(counts)) < 2:
            continue
        rho, p = stats.spearmanr(counts, values)
        table.add(rq="RQ1", analysis="assembly_sensitivity", trait="diploid_total_cnv",
                  group_by=name, n_a=len(values), test="spearman", effect=rho, p_value=p,
                  notes="exploratory;hifiasm_only;shared_counts_can_induce_association")


def render_summary(arrays, cnv, rq1, rq2, boundary, rows):
    methods = sorted({r["qc_method"] for r in arrays})
    out = ["Human 45S rDNA | Assembly-derived copy counts", "QC method: " + ", ".join(methods)]
    if methods not in (["local_flanks_v2"], ["independent_flanks_v3"]):
        out.append("PROVISIONAL | Historical contig-level QC. Local flanks have not been verified.")
    out.extend([f"Task tags: {len({r['tag'] for r in arrays})}",
                f"Arrays: {len(arrays):,}   {dict(Counter(r['status'] for r in arrays))}",
                "Complete means both flanks passed QC. Internal collapse remains possible.",
                "Missing chromosome assignments are unknown. Complete-only counts measure recovery.",
                ""])
    if methods == ["independent_flanks_v3"]:
        complete = [r for r in arrays if r["status"] == "Complete"]
        out.extend([f"Chromosome confidence: {dict(Counter(r['chr_confidence'] for r in arrays))}",
                    f"Among Complete: {dict(Counter(r['chr_confidence'] for r in complete))}",
                    "Primary chromosome labels require compatible q-arm evidence.",
                    "Exploratory paired results average within-haplotype differences per person.",
                    "The with_candidates analysis also uses tentative contig/array agreement.",
                    "Sparse diploid chromosome pairs are insufficient for cohort inference.", ""])
    for scope in ("haplotype", "diploid"):
        values = [int(r["n_units"]) for r in cnv if r["scope"] == scope]
        out.append(f"{scope}: n={len(values)}, median={median(values):g}, range={min(values)}–{max(values)}")
    out.append("Superpopulation (hifiasm only, unassigned excluded)")
    for r in rq1["superpop_stats"]:
        out.append(f"  {r['superpopulation']}  individuals={r['n_individuals']}  median diploid={r['median_diploid']:g}")
    out.append(f"Excluded hifiasm individuals: {rq1['n_superpop_unassigned_individuals']}")
    out.append("Chromosome | arrays | Complete | assigned units")
    for chrom, r in rq1["per_chr"].items():
        out.append(f"  {chrom}  {r['n_arrays']}  {r['n_complete']}  {r['units']}")
    out.extend(["", f"Length shifts: {rq2['n_shifted']:,}/{rq2['n_reliable']:,} reliable units "
                f"({rq2['n_shifted']/rq2['n_reliable']:.2%}), {rq2['n_unreliable']} excluded",
                f"Reverse-oriented units: {rq2['n_inverted_units']} in {rq2['n_inverted_arrays']} arrays",
                f"Mixed-strand candidates: {rq2['n_mixed_arrays']}. Orientation alone cannot establish inversion.",
                "Position counts (last units use a different length estimator)"])
    for label, counts in boundary["counts"].items():
        out.append(f"  {label}  {counts}")
    out.extend(["", "Primary population comparisons use individuals. Chromosome tests use paired individuals.",
                "Wilcoxon effects are median differences (first minus second). BH within comparison families.",
                "Assembly correlations are exploratory. Quality and ascertainment can confound associations.",
                "Other unit and array statistics in the TSVs are descriptive due to repeated observations."])
    for row in rows:
        if row["analysis"] == "chromosome_observation":
            out.append(f"  {row['group_a']}  {row['notes']}")
        elif row["analysis"] == "core_igs_variance" and row["test"] == "levene":
            out.append(f"  IGS/core variance ratio (descriptive): {row['effect']}")
        elif row["test"] == "descriptive" and row["analysis"] in {"assembly_sensitivity", "shift_rate_superpopulation_per_individual"}:
            out.append(f"  {row['trait']} {row['group_a']} n={row['n_a']} median={row['median_a']}")
        elif row["analysis"] in {"matched_haplotypes_anchored", "matched_haplotypes_with_candidates", "homolog_cnv_correlation", "homolog_cnv_wilcoxon", "cnv_by_sex", "cnv_superpopulation", "paired_chromosomes", "assembly_sensitivity",
                                 "shift_rate_superpopulation_per_individual"}:
            if row["test"] == "descriptive":
                continue
            detail = " ".join(f"{k}={row[k]}" for k in ("n_a", "n_b", "p_value", "p_adj_bh", "effect")
                              if row[k] != "")
            out.append("  " + str(row["analysis"]) + "  " + " ".join(str(row[k]) for k in ("trait", "group_by", "group_a", "group_b", "test"))
                       + "  " + detail)
    return "\n".join(out)
