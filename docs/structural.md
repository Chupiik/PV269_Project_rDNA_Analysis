# Stage 5 structural variation screen

Run `python3 -m src.structural` in the project root to reuse the current
`results/qc/batch_tasks.tsv`, `results/tables/units_master.tsv` and
`results/tables/array_qc.tsv`. The default Snakemake DAG includes the local
`structural_variation` rule. It and Stage 4 share the Stage 3 outputs. A
Snakemake invocation can schedule upstream work if the provenance of those
outputs has changed. Inspect a dry run before submission.

The run needs the indexed assemblies, samtools, minimap2 and the bundled
44,838-base KY962518-ROT reference checked in src/config.py. The new stage
reads one assembly at a time through samtools faidx. It runs minimap2 with
one mapping thread and writes tables, alignment evidence and plots to
`results/structural/`. Run `bash scripts/diagnostics/test_local.sh` for tests.

## Three different measurements

1. The existing length analysis reports absolute deviations **over 1,000 bp**
   from 44,838 bp among reliable unit estimates. Total length can hide smaller
   or opposing changes. The final unit uses a different estimator.
2. Stage 5 looks for individual alignment gaps **at least 50 bp** long in a
   spacer bounded by adjacent 45S features. Only neighbouring features on the
   same strand define a spacer. Singletons, array ends without a neighbour
   and opposite-strand junctions are excluded. Both complete and truncated
   arrays can contain usable internal spacers. Failed alignments remain
   unknown. Filtered results may underrepresent large or complex changes.
3. At each change of strand, Stage 5 re-aligns the original assembly segment
   spanning the annotated array against one repeat. A change of direction is
   a candidate junction. Both boundaries, independent long reads spanning the
   junctions and comparisons with the surrounding DNA would help establish
   an inversion and rule out misassembly. Reversing an entire contig can
   change all its strand labels without creating an inversion.

## Coordinates and filtering

Coordinates are zero-based, end-exclusive. The 45S annotation occupies
[3744,17075) in the rotated reference. The 31,507-base spacer is the suffix
[17075,44838) followed by the prefix [0,3744). The assembly spacer extends
from the left feature end to the right feature start. Include 2,000 bases
of each flanking feature for alignment and reverse-complement minus-strand
queries. Exclude invalid bounds and non-ACGT sequences.

Use minimap2 `-cx asm10 --secondary=no`. Require a single forward alignment,
mapping quality 30–254, matches divided by alignment block length at least
0.80 and at most 100 unaligned bases at each end of both sequences. Require
each retained CIGAR insertion or deletion to lie strictly inside both spacer
boundaries. The 50 bp threshold is an exploratory reporting choice.
The summary also counts events at least 1,000 bp long. A gap describes a
difference relative to this particular reference. Repetitive DNA can make
the placement and number of gaps depend on alignment settings. Positions
are approximate. No ancestral direction is inferred.

## Files

- `summary.txt` records filters, denominators, event counts, versions and input
  hashes. `spacers.tsv` includes failed pairs and the number of retained events
  for each passing pair. Use the filter column before counting negative cases.
- `indels.tsv` lists individual events. The pair key uses tag, contig, array ID
  and zero-based left unit index. The displayed left_copy column begins at
  one. I and D are relative to the reference. Insertions occupy an empty
  interval in the reference and deletions an empty interval in the assembly.
  The igs columns use the joined spacer coordinates. reference_start maps
  back to KY962518-ROT. Assembly coordinates always refer to the original
  contig. `spacers.paf.gz` retains the primary and supplementary alignment
  records, including CIGAR strings, for auditing.
- `recurrence.tsv` groups identical operation, size and reference spacer start.
  Counts include repeated observations from the same person. Even identical
  gap descriptions need not represent identical inserted sequences.
  `indels.png` and its PDF show event sizes and positions.
- `sensitivity.tsv` compares the asm5, asm10 and asm20 presets for bounded
  spacers in the two forward dotplot haplotypes, listing events of 500 bp or
  more. This checks selected samples only.
- `blocks.tsv` gives original-direction alignment blocks for all three presets.
  `orientation.png` and its PDF connect endpoints of asm10 alignments. These
  are schematic alignment segments. Each rise or fall represents direction.
- `switches.tsv` reports the last end on the left strand and first start on
  the right strand in the transition region, including partial alignments
  within the intervening sequence. Blocks require at least 500 query bases,
  mapping quality 30–254 and a match fraction of 0.80. Blocks may stop up to
  1,000 bp short of their annotated neighbour. The signed gap is positive
  for separation, negative for overlap and blank if evidence is missing.
  It is neither the size of an inversion nor a confidence interval.

## Completed cohort, 16 December 2026

All 462 assemblies contributed repeat annotations. Of 37,374 adjacent
pairs, two changed strand. Of the 37,372 same-strand pairs, 35,085 spacers
passed. The rest had split alignments (1,422), ambiguous bases (503), low
match fractions (318), insufficient alignment span (40) or invalid bounds (4).

| Minimum gap | Spacers with at least one gap | Insertion calls | Deletion calls |
|---|---:|---:|---:|
| 50 bp | 31,892 (90.9%) | 36,963 | 29,765 |
| 1,000 bp | 6,348 (18.1%) | 3,303 | 3,383 |

The 1,000 bp subset includes 319 of 1,724 passing spacers in complete
arrays (18.5%). At spacer offset 28,737, a 95 bp insertion description
recurred 22,256 times across 230 people. Sequence identity of these
insertions has not been established. The HG02392 dotplot example has two
large deletion calls at reference offsets 18,282 and 28,497 (785 and
4,536 bp). Both asm10 and asm20 recovered both gaps. The stricter asm5
split the spacer alignment and failed this screen.

The two strand switches are in truncated arrays. In HG02818 hap1 all
three presets left the same interval [26160,26218) on JAHEOS020000027.1.
In NA20827 hap2 the interval on CM102571.1 varied from 1,842 to 14,275 bp.
Neither constitutes a confirmed inversion.

Run `python3 scripts/diagnostics/audit_structural.py` from the project root
with assertions enabled to recompute gap coordinates and sizes from the
saved alignment operations and check pair membership against the source
annotations. This checks computational consistency only.
