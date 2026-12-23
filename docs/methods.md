# Array QC and interpretation notes

Details behind the summary in the [README](../README.md).

## Why andro runs twice

`andro` only detects rDNA units in the forward orientation of `KY962518-ROT`.
A reverse-complemented array yields zero rows, even with `--partial`. Every
window is therefore annotated in both orientations. The results are converted
back to contig coordinates and merged with a `strand` column.

## Array definition

An array is identified by `(tag, contig, array_id)`. Both strands take part in
the same genomic spacing rule. Mixed arrays keep the orientation of each unit,
but their lengths are excluded from length-shift tests because the anchors
change orientation.

## Completeness

Contigs are aligned to T2T-CHM13 with `minimap2 -c -x asm5`. Aligned CIGAR
blocks are projected onto the query regions on either side of the array, bounded
by adjacent arrays. The distal junction (DJ) and proximal junction (PJ) must each
cover at least 50% of the corresponding reference flank on the same chromosome
and in the same orientation.

- **Complete:** both flanks pass, away from contig edges. The assembly can
  still have collapsed copies inside the array.
- **Truncated:** the array is at a contig edge or lacks evidence for both flanks.
- **Ambiguous:** base-level flank evidence away from edges is unresolved.

The final classification is labelled `independent_flanks_v3` in the `qc_method`
column. It is applied by `src.merge_cohort` to the saved per-haplotype mapping
results. The original classification remains in `mapping_status`. The final
rule recovers 317 additional flank-supported arrays.

## Chromosome assignment

Chromosome confidence is assessed separately from completeness.

- **Anchored:** the `chr` field requires a compatible q-arm anchor.
- **Tentative:** `chr_candidate` is set when the highest summed contig alignment
  and the array overlap agree, with no recorded flank conflict or multiple flank
  pairs. These two signals share alignments, so they cannot verify each other.
- **Unresolved:** everything else. A missing assignment means unknown.

| | Anchored | Tentative | Unresolved |
|---|---:|---:|---:|
| All arrays (13,521) | 646 | 335 | 12,540 |
| Complete arrays (345) | 22 | 40 | 283 |

## Statistics

- Population tests use one value per individual: 225 individuals with hifiasm
  assemblies and an assigned superpopulation. Haplotype distributions are
  descriptive.
- Pairwise tests are Mann–Whitney U with Benjamini–Hochberg (BH) correction
  within each family of comparisons.
- Strict diploid chromosome comparisons need both haplotypes for both
  chromosomes, which leaves at most six individuals per pair.
- Exploratory chromosome comparisons average within-haplotype differences per
  individual: 6–63 individuals per pair for anchored calls, or 41–90 with
  tentative calls. No pair was significant after BH correction.
- The last unit of an array uses a different length estimator, so position
  comparisons report it separately.
- A zero Complete count means that no observed array passed QC. Check
  `n_haplotypes_observed` before using `diploid_chr` rows.
- Sequencing coverage was not available in the manifest.

Sequence-level methods are described in [structural.md](structural.md).
