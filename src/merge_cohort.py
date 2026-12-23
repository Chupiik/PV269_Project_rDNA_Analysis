"""Resolve flank recovery and chromosome evidence independently at local merge.

Raw local_flanks_v2 shards stay immutable. Their coverage flags are computed
before rounding, so they are preferable to reapplying thresholds to fractions.
"""
from pathlib import Path
from tempfile import TemporaryDirectory

from . import config, qc_and_assign as qc

EXTRA = ["mapping_status", "chr_confidence", "chr_candidate", "chr_reason"]
CHR_FLAGS = {"multiple_qarm_anchors", "flank_anchor_disagreement",
             "multiple_flank_pairs", "shared_p_arm_centromere_only"}


def resolve(row):
    if row["qc_method"] != "local_flanks_v2":
        raise ValueError("Expected raw local_flanks_v2 evidence")
    reasons = list(filter(None, row["reason"].split(";")))
    flags = set(reasons)
    both = row["dj_covered"] == row["pj_covered"] == "True"
    if flags & {"contig_start_edge", "contig_end_edge", "no_chm13_alignment"}:
        status = "Truncated"
    elif "missing_base_alignment" in flags:
        status = "Ambiguous"
    else:
        status = "Complete" if both else "Truncated"

    # A v2 assignment required a unique, compatible q-arm anchor.
    # best_chr is a contig-wide alignment sum, not a q-arm winner.
    # Agreement with the array overlap supports an exploratory label only.
    candidate = ""
    if row["chr"] in config.ACROCENTRIC_CHROMS:
        confidence = "anchored"
    elif ("multiple_qarm_anchors" in flags
          and not flags & {"flank_anchor_disagreement", "multiple_flank_pairs",
                           "missing_base_alignment"}
          and row["best_chr"] in config.ACROCENTRIC_CHROMS
          and row["best_chr"] == row["array_best_chr"]):
        candidate = row["best_chr"]
        confidence = "tentative"
    else:
        confidence = "unresolved"
    chr_reasons = [r for r in reasons if r in CHR_FLAGS]
    if not int(row["qarm_anchor_len"]):
        chr_reasons.append("no_qualifying_anchor")
    return dict(row, status=status, mapping_status=row["status"],
                reason=";".join(r for r in reasons if r not in CHR_FLAGS),
                chr_reason=";".join(chr_reasons), chr_candidate=candidate,
                chr_confidence=confidence, qc_method="independent_flanks_v3")


def main():
    out = config.TABLES_DIR
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out) as tmp:
        stage = Path(tmp)
        qc.merge_shards(out_dir=stage)
        arrays_path = stage / qc.ARRAY_QC_TABLE.name
        cnv_path = stage / qc.CNV_TABLE.name
        arrays = [resolve(r) for r in qc.read_units(arrays_path)]
        run_id = qc.read_units(cnv_path)[0]["run_id"]
        cnv = qc.cnv_rows(arrays, run_id)
        qc.write_tsv(arrays, qc.ARRAY_QC_COLUMNS + EXTRA, arrays_path)
        qc.write_tsv(cnv, qc.CNV_COLUMNS, cnv_path)
        arrays_path.replace(qc.ARRAY_QC_TABLE)
        cnv_path.replace(qc.CNV_TABLE)
    print(qc.summarise(arrays))


if __name__ == "__main__":
    main()
