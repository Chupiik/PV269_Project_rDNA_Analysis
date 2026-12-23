#!/usr/bin/env python3
"""Stage 3: array-specific junction coverage and chromosome assignment.

Use minimap2 -c -x asm5 PAF records. Project aligned blocks onto the
contig regions flanking each physical array, limited by neighbouring arrays.
Complete requires both flank thresholds on one chromosome and orientation.
Ambiguous flags conflicting or unresolved evidence. Chromosome naming
requires a q-arm anchor. Merge paired task shards before calculating diploids.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

if __package__ in (None, ""):  # allow `python3 src/qc_and_assign.py`
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from src import config  # type: ignore[no-redef]
else:
    from . import config

#: Minimum fraction of a DJ/PJ interval that an alignment must cover.
FLANK_COVER_MIN = 0.5
#: Directory holding the per-task shards written by the PBS array.
SHARD_DIR = config.QC_DIR / "array_qc"
#: Final merged tables.
ARRAY_QC_TABLE = config.TABLES_DIR / "array_qc.tsv"
CNV_TABLE = config.TABLES_DIR / "cnv_summary.tsv"

#: ``CHM13#0#chr14 CP068264.2 ...`` (PanSN) -> ``chr14``; also accepts ``chr14``.
_CHR_RE = re.compile(r"(?:^|[#|/])(chr(?:1[0-9]|2[0-2]|X|Y|M))(?:\b|$)")

#: Columns of ``results/tables/array_qc.tsv`` (order is part of the contract).
ARRAY_QC_COLUMNS = [
    "run_id",
    "sample_id", "hap", "tag", "superpopulation", "population_abbreviation",
    "sex", "phasing", "assembly_method",
    "contig", "contig_len", "strand", "array_id",
    "array_start", "array_end", "array_span", "n_units", "unit_bp",
    "mean_unit_len", "canonical_units", "length_shifted_units",
    "status", "reason", "chr", "array_best_chr",
    "dj_covered", "pj_covered", "dj_frac", "pj_frac",
    "qarm_anchor_len", "qarm_anchor_mapq", "best_chr", "best_chr_aln_bp", "qc_method",
]

#: Columns of ``results/tables/cnv_summary.tsv``.
CNV_COLUMNS = [
    "run_id",
    "scope", "sample_id", "hap", "chr", "contig", "array_id",
    "superpopulation", "population_abbreviation", "sex", "phasing",
    "assembly_method", "n_haplotypes_observed",
    "n_arrays", "n_arrays_complete", "n_arrays_truncated", "n_arrays_ambiguous",
    "n_units", "n_units_complete", "array_bp", "mean_unit_len",
    "canonical_units", "length_shifted_units",
]


@dataclass
class Alignment:
    """One PAF record (query = haplotype contig, target = T2T-CHM13)."""

    query: str
    query_start: int
    query_end: int
    strand: str
    target: str
    target_start: int
    target_end: int
    matches: int
    block_len: int
    mapq: int
    cigar: str = ""

    @property
    def chr(self) -> str | None:
        """``chr14`` for ``CHM13#0#chr14``; ``None`` for non-acrocentric targets."""
        match = _CHR_RE.search(self.target)
        if not match:
            return None
        chrom = match.group(1)
        return chrom if chrom in config.ACROCENTRIC_CHROMS else None


@dataclass
class Array:
    """One tandem rDNA array of one haplotype contig (aggregated from the units)."""

    tag: str
    sample_id: str
    hap: str
    contig: str
    strand: str
    array_id: str
    start: int
    end: int
    contig_len: int
    n_units: int
    unit_bp: int
    canonical_units: int
    length_shifted_units: int
    meta: dict[str, str] = field(default_factory=dict)

    @property
    def span(self) -> int:
        return self.end - self.start

    @property
    def mean_unit_len(self) -> float:
        return (self.unit_bp / self.n_units) if self.n_units else 0.0


def read_units(path: Path, tag: str | None = None) -> list[dict[str, str]]:
    """Read ``units_master.tsv``, optionally restricted to one haplotype tag."""
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return [r for r in rows if tag is None or r["tag"] == tag]


def collect_arrays(rows: list[dict[str, str]]) -> list[Array]:
    """Aggregate per-unit rows into arrays (one per tag/contig/array_id)."""
    grouped: dict[tuple[str, str, str], list[dict[str, str]]] = {}
    for row in rows:
        key = (row["tag"], row["contig"], row["array_id"])
        grouped.setdefault(key, []).append(row)

    arrays: list[Array] = []
    for (tag, contig, array_id), members in sorted(grouped.items()):
        strands = {m["strand"] for m in members}
        strand = next(iter(strands)) if len(strands) == 1 else "mixed"
        first = members[0]
        reliable = [m for m in members if m["len_reliable"] == "True"]
        arrays.append(
            Array(
                tag=tag,
                sample_id=first["sample_id"],
                hap=first["hap"],
                contig=contig,
                strand=strand,
                array_id=array_id,
                start=min(int(m["start"]) for m in members),
                end=max(int(m["end"]) for m in members),
                contig_len=int(first["contig_len"] or 0),
                n_units=len(members),
                unit_bp=sum(int(m["unit_len"]) for m in members),
                canonical_units=sum(1 for m in reliable if m["length_shifted"] != "True"),
                length_shifted_units=sum(1 for m in reliable
                                         if m["length_shifted"] == "True"),
                meta={
                    key: first.get(key, "")
                    for key in ("superpopulation", "population_abbreviation", "sex",
                                "phasing", "assembly_method")
                },
            )
        )
    return arrays


def read_paf(path: Path) -> dict[str, list[Alignment]]:
    """``{query: [Alignment, ...]}`` from a ``minimap2`` PAF file."""
    by_query: dict[str, list[Alignment]] = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                raise ValueError(f"Malformed PAF in {path}")
            by_query.setdefault(f[0], []).append(
                Alignment(
                    query=f[0],
                    query_start=int(f[2]),
                    query_end=int(f[3]),
                    strand=f[4],
                    target=f[5],
                    target_start=int(f[7]),
                    target_end=int(f[8]),
                    matches=int(f[9]),
                    block_len=int(f[10]),
                    mapq=int(f[11]),
                    cigar=next((x[5:] for x in f[12:] if x.startswith("cg:Z:")), ""),
                )
            )
    return by_query


def interval_cover(alignments: list[Alignment], start: int, end: int) -> int:
    """bp of ``[start, end)`` covered by the union of alignment target blocks."""
    if end <= start:
        return 0
    spans = sorted((max(a.target_start, start), min(a.target_end, end))
                   for a in alignments
                   if a.target_end > start and a.target_start < end)
    covered = 0
    current_start, current_end = None, None
    for span_start, span_end in spans:
        if span_end <= span_start:
            continue
        if current_end is None or span_start > current_end:
            if current_end is not None:
                covered += current_end - current_start
            current_start, current_end = span_start, span_end
        else:
            current_end = max(current_end, span_end)
    if current_end is not None:
        covered += current_end - current_start
    return covered


def landmarks(chrom: str) -> dict[str, int]:
    """DJ/PJ intervals of one acrocentric chromosome (0-based half-open)."""
    array_start, array_end = config.CHM13_RDNA_ARRAYS[chrom]
    return {
        "array_start": array_start,
        "array_end": array_end,
        "dj_start": max(0, array_start - config.DJ_FLANK_LEN),
        "dj_end": array_start,
        "pj_start": array_end,
        "pj_end": array_end + config.PJ_FLANK_LEN,
    }


def aligned_blocks(aln):
    """Yield target and forward-query bounds of gap-free aligned blocks."""
    if not aln.cigar:
        if aln.matches == aln.block_len == aln.query_end - aln.query_start == aln.target_end - aln.target_start:
            yield aln.target_start, aln.target_end, aln.query_start, aln.query_end
        return
    reverse = aln.strand == "-"
    q = aln.query_end if reverse else aln.query_start
    t = aln.target_start
    offset = 0
    for match in re.finditer(r"(\d+)([MIDN=X])", aln.cigar):
        if match.start() != offset:
            raise ValueError("Invalid PAF CIGAR")
        offset = match.end()
        size, op = int(match[1]), match[2]
        q2 = q if op in "DN" else q + (-size if reverse else size)
        t2 = t if op == "I" else t + size
        if op in "M=X":
            yield t, t2, min(q, q2), max(q, q2)
        q, t = q2, t2
    if (offset != len(aln.cigar) or t != aln.target_end
            or q != (aln.query_start if reverse else aln.query_end)):
        raise ValueError("PAF CIGAR disagrees with alignment bounds")


def flank_support(array, alignments, lower, upper):
    """Count aligned bases on opposite sides, bounded by neighbouring arrays."""
    from dataclasses import replace
    support = {}
    unresolved = False
    for aln in alignments:
        if not aln.chr or aln.query_end <= lower or aln.query_start >= upper:
            continue
        marks = landmarks(aln.chr)
        if aln.target_end <= marks["dj_start"] or aln.target_start >= marks["pj_end"]:
            continue
        pair = support.setdefault((aln.chr, aln.strand), [[], []])
        found = False
        for t, end, q, qe in aligned_blocks(aln):
            found = True
            if end <= marks["dj_start"] or t >= marks["pj_end"]:
                continue
            for side, (lo, hi) in enumerate(((lower, array.start), (array.end, upper))):
                left, right = max(q, lo), min(qe, hi)
                if right <= left:
                    continue
                rev = aln.strand == "-"
                start = t + (qe - right if rev else left - q)
                pair[side ^ rev].append(replace(aln, target_start=start,
                                                target_end=start + right - left))
        unresolved |= not found and not aln.cigar
    scores = {}
    for key, (dj, pj) in support.items():
        m = landmarks(key[0])
        scores[key] = (interval_cover(dj, m["dj_start"], m["dj_end"]) /
                       (m["dj_end"] - m["dj_start"]),
                       interval_cover(pj, m["pj_start"], m["pj_end"]) /
                       (m["pj_end"] - m["pj_start"]))
    return scores, unresolved


def classify(array: Array, alignments: list[Alignment], lower=0, upper=None) -> dict[str, str]:
    scores, unresolved = flank_support(array, alignments, lower, upper or array.contig_len or array.end)
    winners = [k for k, v in scores.items() if min(v) >= FLANK_COVER_MIN]
    best = max(scores, key=lambda k: (k in winners, sum(scores[k])), default=("", ""))
    dj_frac, pj_frac = scores.get(best, (0.0, 0.0))

    # ---- completeness ----------------------------------------------------
    reasons: list[str] = []
    if array.contig_len:
        if array.start <= config.TRUNCATION_MARGIN:
            reasons.append("contig_start_edge")
        if array.contig_len - array.end <= config.TRUNCATION_MARGIN:
            reasons.append("contig_end_edge")
    if not alignments:
        reasons.append("no_chm13_alignment")
    if dj_frac < FLANK_COVER_MIN:
        reasons.append("dj_missing")
    if pj_frac < FLANK_COVER_MIN:
        reasons.append("pj_missing")
    complete = not reasons
    status = "Complete" if complete else "Truncated"

    # ---- chromosome assignment (unique sequence centromeric of the PJ) ---
    anchors = set()
    anchor_chrom, anchor_len, anchor_mapq = "", 0, 0
    for chrom in config.ACROCENTRIC_CHROMS:
        marks = landmarks(chrom)
        for aln in alignments:
            if aln.chr != chrom or aln.target_start < marks["pj_end"]:
                continue
            if aln.mapq < config.QARM_ANCHOR_MIN_MAPQ:
                continue
            if aln.block_len < config.QARM_ANCHOR_MIN_LEN:
                continue
            if (aln.strand == "+" and aln.query_start < array.end
                    or aln.strand == "-" and aln.query_end > array.start):
                continue
            anchors.add((chrom, aln.strand))
            if aln.block_len > anchor_len:
                anchor_chrom, anchor_len, anchor_mapq = chrom, aln.block_len, aln.mapq
    conflicts = []
    if unresolved:
        conflicts.append("missing_base_alignment")
    if len(winners) > 1:
        conflicts.append("multiple_flank_pairs")
    if len(anchors) > 1:
        conflicts.append("multiple_qarm_anchors")
    if winners and anchors and best not in anchors:
        conflicts.append("flank_anchor_disagreement")
    chrom_assignment = anchor_chrom or config.UNASSIGNED_LABEL
    if len(anchors) > 1 or (winners and anchors and best not in anchors):
        chrom_assignment = config.UNASSIGNED_LABEL
    if conflicts:
        if not any(reason.endswith("_edge") for reason in reasons):
            status, complete = "Ambiguous", False
        reasons.extend(conflicts)
    if complete and not anchor_chrom:
        reasons.append("shared_p_arm_centromere_only")

    # ---- supporting evidence --------------------------------------------
    # query-side bp (not block_len): a repeat-bearing contig can align to the
    # same chromosome many times, so summing target blocks would exceed the
    # contig length and mislead.
    aln_bp: dict[str, int] = {}
    for aln in alignments:
        if aln.chr:
            aln_bp[aln.chr] = aln_bp.get(aln.chr, 0) + (aln.query_end - aln.query_start)
    best_chr = max(aln_bp, key=aln_bp.get) if aln_bp else ""

    array_bp: dict[str, int] = {}
    for aln in alignments:
        if not aln.chr:
            continue
        overlap = min(aln.query_end, array.end) - max(aln.query_start, array.start)
        if overlap > 0:
            array_bp[aln.chr] = array_bp.get(aln.chr, 0) + overlap
    array_best_chr = max(array_bp, key=array_bp.get) if array_bp else ""

    return {
        "status": status,
        "reason": ";".join(reasons),
        "chr": chrom_assignment,
        "array_best_chr": array_best_chr,
        "dj_covered": "True" if dj_frac >= FLANK_COVER_MIN else "False",
        "pj_covered": "True" if pj_frac >= FLANK_COVER_MIN else "False",
        "dj_frac": f"{dj_frac:.3f}",
        "pj_frac": f"{pj_frac:.3f}",
        "qarm_anchor_len": str(anchor_len),
        "qarm_anchor_mapq": str(anchor_mapq),
        "best_chr": best_chr,
        "best_chr_aln_bp": str(aln_bp.get(best_chr, 0)),
        "qc_method": "local_flanks_v2",
    }


def qc_rows(tag: str, arrays: list[Array],
            paf: dict[str, list[Alignment]], run_id: str) -> list[dict[str, str]]:
    """One ``array_qc`` row per array, with the classification attached."""
    rows: list[dict[str, str]] = []
    ordered = sorted(arrays, key=lambda a: (a.contig, a.start))
    for i, array in enumerate(ordered):
        lower = ordered[i-1].end if i and ordered[i-1].contig == array.contig else 0
        upper = (ordered[i+1].start if i+1 < len(ordered)
                 and ordered[i+1].contig == array.contig else array.contig_len)
        verdict = classify(array, paf.get(array.contig, []), lower, upper)
        row = {
            "run_id": run_id,
            "sample_id": array.sample_id,
            "hap": array.hap,
            "tag": tag,
            "contig": array.contig,
            "contig_len": str(array.contig_len),
            "strand": array.strand,
            "array_id": array.array_id,
            "array_start": str(array.start),
            "array_end": str(array.end),
            "array_span": str(array.span),
            "n_units": str(array.n_units),
            "unit_bp": str(array.unit_bp),
            "mean_unit_len": f"{array.mean_unit_len:.1f}",
            "canonical_units": str(array.canonical_units),
            "length_shifted_units": str(array.length_shifted_units),
        }
        row.update(array.meta)
        row.update(verdict)
        rows.append(row)
    return rows


def _empty_bucket(scope: str, sample_id: str, hap: str, chrom: str,
                  meta: dict[str, str], contig: str = "",
                  array_id: str = "") -> dict[str, object]:
    return {
        "scope": scope, "sample_id": sample_id, "hap": hap, "chr": chrom,
        "contig": contig, "array_id": array_id,
        **{key: meta.get(key, "") for key in
           ("superpopulation", "population_abbreviation", "sex", "phasing",
            "assembly_method")},
        "n_arrays": 0, "n_arrays_complete": 0, "n_arrays_truncated": 0, "n_arrays_ambiguous": 0,
        "n_units": 0, "n_units_complete": 0, "array_bp": 0,
        "canonical_units": 0, "length_shifted_units": 0,
    }


def _add(bucket: dict[str, object], row: dict[str, str]) -> None:
    bucket["n_arrays"] += 1
    complete = row["status"] == "Complete"
    bucket["n_arrays_complete"] += 1 if complete else 0
    bucket["n_arrays_truncated"] += int(row["status"] == "Truncated")
    bucket["n_arrays_ambiguous"] += int(row["status"] == "Ambiguous")
    bucket["n_units"] += int(row["n_units"])
    bucket["n_units_complete"] += int(row["n_units"]) if complete else 0
    bucket["array_bp"] += int(row["unit_bp"])
    bucket["canonical_units"] += int(row["canonical_units"])
    bucket["length_shifted_units"] += int(row["length_shifted_units"])


def cnv_rows(qc: list[dict[str, str]], run_id: str, *, cohort=True) -> list[dict[str, str]]:
    """Copy-number summaries at the array / haplotype / diploid / chromosome levels."""
    buckets: dict[tuple[str, str, str, str, str, str], dict[str, object]] = {}

    def bucket(scope: str, sample: str, hap: str, chrom: str,
               meta: dict[str, str], contig: str = "",
               array_id: str = "") -> dict[str, object]:
        """One bucket; the ``array`` scope is keyed per contiguous array, the
        aggregate scopes collapse over contig/array_id."""
        key = (scope, sample, hap, chrom, contig, array_id)
        if key not in buckets:
            buckets[key] = _empty_bucket(scope, sample, hap, chrom, meta,
                                         contig, array_id)
        return buckets[key]

    for row in qc:
        meta = {k: row.get(k, "") for k in
                ("superpopulation", "population_abbreviation", "sex", "phasing",
                 "assembly_method")}
        sample, hap, chrom = row["sample_id"], row["hap"], row["chr"]

        _add(bucket("array", sample, hap, chrom, meta, row["contig"],
                    row["array_id"]), row)
        _add(bucket("haplotype_chr", sample, hap, chrom, meta), row)
        _add(bucket("haplotype", sample, hap, "ALL", meta), row)
        if not cohort:
            continue
        _add(bucket("diploid_chr", sample, "diploid", chrom, meta), row)
        _add(bucket("diploid", sample, "diploid", "ALL", meta), row)

    observed = {}
    for row in qc:
        observed.setdefault((row["sample_id"], row["chr"]), set()).add(row["hap"])
        observed.setdefault((row["sample_id"], "ALL"), set()).add(row["hap"])
    scope_order = {"array": 0, "haplotype_chr": 1, "haplotype": 2,
                   "diploid_chr": 3, "diploid": 4}
    rows: list[dict[str, str]] = []
    for key in sorted(buckets, key=lambda k: (scope_order[k[0]], k[1], k[2], k[3],
                                              k[4], k[5])):
        data = buckets[key]
        data["n_haplotypes_observed"] = (len(observed[key[1], key[3]])
                                         if key[0].startswith("diploid") else 1)
        n_units = int(data["n_units"])
        rows.append(
            {
                "run_id": run_id,
                **{name: str(data[name]) for name in CNV_COLUMNS
                   if name not in ("run_id", "mean_unit_len")},
                "mean_unit_len": f"{(data['array_bp'] / n_units) if n_units else 0:.1f}",
            }
        )
    return rows


def write_tsv(rows: list[dict[str, str]], columns: list[str], path: Path) -> None:
    """Write a tab-separated table with a stable column order."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def validate_cohort(tasks, units, qc):
    """Reject partial cohorts, duplicated array keys and stale unit summaries."""
    expected = {r["tag"]: (r["sample_id"], r["hap"]) for r in tasks}
    samples = {sample for sample, hap in expected.values()}
    if (not tasks or len(expected) != len(tasks) or len(tasks) != 2 * len(samples)
            or set(expected.values()) != {(s, h) for s in samples for h in ("hap1", "hap2")}):
        raise ValueError("Expected one task for each hap1 and hap2 per sample")
    if set(expected) != {u["tag"] for u in units}:
        raise ValueError("Missing or unexpected unit tags. Zero-hit samples require review")
    def key(r):
        if expected.get(r["tag"]) != (r["sample_id"], r["hap"]):
            raise ValueError("Task identity mismatch")
        return r["tag"], r["contig"], r["array_id"]

    indices = {}
    for unit in units:
        indices.setdefault(key(unit), []).append(int(unit["unit_index"]))
    if any(sorted(v) != list(range(len(v))) for v in indices.values()):
        raise ValueError("Duplicated or missing unit index")
    reference = {}
    for array in collect_arrays(units):
        row = qc_rows(array.tag, [array], {}, "")[0]
        reference[key(row)] = row
    if len(qc) != len(reference) or {key(r) for r in qc} != set(reference):
        raise ValueError("Duplicate, missing or unexpected physical array")
    metadata = {}
    for row in qc:
        identity = tuple(row[k] for k in ("superpopulation", "assembly_method", "sex", "phasing"))
        if metadata.setdefault(row["sample_id"], identity) != identity:
            raise ValueError(f"Inconsistent metadata for {row['sample_id']}")
        match = reference[key(row)]
        if any(row[k] != match[k] for k in ARRAY_QC_COLUMNS[1:ARRAY_QC_COLUMNS.index("status")]):
            raise ValueError(f"Stale array summary {key(row)}")
        if row["status"] not in {"Complete", "Truncated", "Ambiguous"}:
            raise ValueError("Unknown QC status")


def merge_shards(shard_dir: Path = SHARD_DIR, out_dir: Path = config.TABLES_DIR,
                 tasks_path=config.QC_DIR / "batch_tasks.tsv",
                 units_path=config.TABLES_DIR / "units_master.tsv") -> tuple[int, int]:
    tasks = _read_tsv(tasks_path)
    tags = {r["tag"] for r in tasks}
    for suffix in (".array_qc.tsv", ".cnv_summary.tsv", ".done"):
        if {p.name for p in shard_dir.glob("*" + suffix)} != {t + suffix for t in tags}:
            raise ValueError(f"Missing or unexpected {suffix} files")
    qc_all = []
    for tag in sorted(tags):
        shard = _read_tsv(shard_dir / f"{tag}.array_qc.tsv")
        marker = _read_tsv(shard_dir / f"{tag}.done")
        if (not shard or len(marker) != 1 or marker[0]["tag"] != tag
                or marker[0]["task_exit"] != "0" or int(marker[0]["n_arrays"]) != len(shard)
                or int(marker[0]["n_units"]) != sum(int(r["n_units"]) for r in shard)
                or any(r["tag"] != tag or r.get("qc_method") != "local_flanks_v2" for r in shard)):
            raise ValueError(f"Incomplete or obsolete QC shard for {tag}")
        expected = cnv_rows(shard, shard[0]["run_id"], cohort=False)
        if expected != _read_tsv(shard_dir / f"{tag}.cnv_summary.tsv"):
            raise ValueError(f"Inconsistent CNV shard for {tag}")
        qc_all.extend(shard)
    validate_cohort(tasks, read_units(units_path), qc_all)
    cnv_all = cnv_rows(qc_all, time.strftime("%Y%m%dT%H%M%SZ", time.gmtime()))
    write_tsv(qc_all, ARRAY_QC_COLUMNS, out_dir / ARRAY_QC_TABLE.name)
    write_tsv(cnv_all, CNV_COLUMNS, out_dir / CNV_TABLE.name)
    return len(qc_all), len(cnv_all)


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def summarise(qc: list[dict[str, str]]) -> str:
    """Cohort summary of one or more ``array_qc`` shards."""
    total = len(qc)
    complete = sum(1 for r in qc if r["status"] == "Complete")
    assigned = sum(1 for r in qc if r["chr"] != config.UNASSIGNED_LABEL)
    unassigned = total - assigned
    per_chr: dict[str, int] = {}
    for row in qc:
        per_chr[row["chr"]] = per_chr.get(row["chr"], 0) + 1
    units = sum(int(r["n_units"]) for r in qc)
    units_complete = sum(int(r["n_units"]) for r in qc if r["status"] == "Complete")
    lines = [
        "Stage 3 / array_qc.tsv",
        f"  arrays                : {total:>6}",
        f"  Complete              : {complete:>6}  ({100 * complete / total if total else 0:.1f} %)",
        f"  Truncated             : {sum(r['status'] == 'Truncated' for r in qc):>6}",
        f"  Ambiguous             : {sum(r['status'] == 'Ambiguous' for r in qc):>6}",
        f"  chromosome assigned   : {assigned:>6}",
        f"  {config.UNASSIGNED_LABEL:<21} : {unassigned:>6}",
        f"  units (all/complete)  : {units:>6} / {units_complete}",
        "  arrays per chr        : " + ", ".join(
            f"{chrom}={per_chr[chrom]}" for chrom in
            sorted(per_chr, key=lambda c: (c == config.UNASSIGNED_LABEL, c))),
    ]
    return "\n".join(lines)


def _self_test() -> int:
    """Assert the classifier on synthetic alignments (run: ``--self-test``).

    Query (contig) coordinates and target (CHM13) coordinates are different
    frames: ``array.start``/``array.end``/``contig_len`` are query-side, while the
    DJ/PJ landmarks are target-side.  The helper ``q()`` converts one to the other
    by anchoring query 0 at the reference DJ start.
    """
    marks = landmarks("chr14")
    base = marks["dj_start"]

    def q(target_coord: int) -> int:
        """Reference coordinate -> synthetic query coordinate."""
        return target_coord - base

    def array(start: int, end: int, contig_len: int, n_units: int = 16) -> Array:
        return Array("T_hap1", "T", "hap1", "ctg", "+", "0", start, end, contig_len,
                     n_units, n_units * config.CANONICAL_UNIT_LEN, n_units, 0,
                     {"superpopulation": "EUR"})

    def aln(qs, qe, ts, te, mapq=60, target="CHM13#0#chr14"):
        return Alignment("ctg", qs, qe, "+", target, ts, te, te - ts, te - ts, mapq)

    array_q = (q(marks["array_start"]), q(marks["array_end"]))
    assert array_q == (config.DJ_FLANK_LEN, config.DJ_FLANK_LEN + 718_293), array_q

    # 1. Complete + unique q-arm anchor centromeric of the PJ -> chr14
    contig_len = q(marks["pj_end"] + 5_000_000)
    verdict = classify(
        array(array_q[0], array_q[1], contig_len),
        [aln(0, q(marks["pj_end"]), marks["dj_start"], marks["pj_end"]),
         aln(q(marks["pj_end"]), contig_len, marks["pj_end"],
             marks["pj_end"] + 5_000_000)],
    )
    assert verdict["status"] == "Complete", verdict
    assert verdict["chr"] == "chr14", verdict
    assert int(verdict["qarm_anchor_len"]) >= config.QARM_ANCHOR_MIN_LEN, verdict

    # 2. Complete (DJ + rDNA + PJ) but ending in the shared centromere
    contig_len = q(marks["pj_end"] + 300_000)
    verdict = classify(
        array(array_q[0], array_q[1], contig_len),
        [aln(0, contig_len, marks["dj_start"], marks["pj_end"] + 300_000, mapq=0)],
    )
    assert verdict["status"] == "Complete", verdict
    assert verdict["chr"] == config.UNASSIGNED_LABEL, verdict
    assert "shared_p_arm_centromere_only" in verdict["reason"], verdict

    # 3. Array running into the contig end -> Truncated
    verdict = classify(
        array(300_000, 1_000_000, 1_000_000),
        [aln(0, 1_000_000, marks["dj_start"], marks["dj_start"] + 1_000_000)],
    )
    assert verdict["status"] == "Truncated", verdict
    assert "contig_end_edge" in verdict["reason"], verdict

    # 4. Array flush against the contig start -> Truncated
    verdict = classify(
        array(10, array_q[1], 4_000_000),
        [aln(0, q(marks["pj_end"] + 500_000), 0, marks["pj_end"] + 500_000)],
    )
    assert verdict["status"] == "Truncated", verdict
    assert "contig_start_edge" in verdict["reason"], verdict

    # 5. No CHM13 alignment at all -> Truncated, still counted
    verdict = classify(array(array_q[0], array_q[1], 4_000_000), [])
    assert verdict["status"] == "Truncated", verdict
    assert verdict["reason"].startswith("no_chm13_alignment"), verdict

    # 6. DJ covered but PJ not -> Truncated
    verdict = classify(
        array(array_q[0], array_q[1], 4_000_000),
        [aln(0, q(marks["array_end"]), marks["dj_start"], marks["array_end"])],
    )
    assert verdict["status"] == "Truncated", verdict
    assert "pj_missing" in verdict["reason"], verdict


    # interval_cover: union of overlapping blocks must not be double counted
    assert interval_cover([aln(0, 10, 100, 200), aln(10, 20, 150, 250)], 100, 300) == 150
    assert interval_cover([], 0, 100) == 0
    assert interval_cover([aln(0, 10, 500, 600)], 0, 100) == 0

    # CNV aggregation: 2 arrays (1 complete chr14, 1 unassigned) of one haplotype
    sample_qc = [
        {"sample_id": "T", "hap": "hap1", "chr": "chr14", "status": "Complete",
         "n_units": "16", "unit_bp": "717408", "canonical_units": "15",
         "length_shifted_units": "1", "contig": "c1", "array_id": "0",
         "superpopulation": "EUR", "population_abbreviation": "GBR", "sex": "female",
         "phasing": "trio", "assembly_method": "hifiasm"},
        {"sample_id": "T", "hap": "hap2", "chr": config.UNASSIGNED_LABEL,
         "status": "Truncated", "n_units": "4", "unit_bp": "179352",
         "canonical_units": "2", "length_shifted_units": "2", "contig": "c2",
         "array_id": "0", "superpopulation": "EUR", "population_abbreviation": "GBR",
         "sex": "female", "phasing": "trio", "assembly_method": "hifiasm"},
    ]
    cnv = {(r["scope"], r["hap"], r["chr"]): r for r in cnv_rows(sample_qc, "test")}
    assert len(cnv) == 2 + 2 + 2 + 2 + 1, sorted(cnv)          # array/hap_chr/hap/dip_chr/dip
    assert cnv[("haplotype", "hap1", "ALL")]["n_units"] == "16"
    assert cnv[("diploid", "diploid", "ALL")]["n_units"] == "20"
    assert cnv[("diploid", "diploid", "ALL")]["n_arrays"] == "2"
    assert cnv[("diploid", "diploid", "ALL")]["n_units_complete"] == "16"
    assert cnv[("array", "hap1", "chr14")]["array_id"] == "0"

    # two arrays carrying the SAME chr label must stay two rows in the array scope
    twin = [dict(sample_qc[1], contig="c2b"), dict(sample_qc[1], contig="c2a")]
    arrays = [r for r in cnv_rows(twin, "test") if r["scope"] == "array"]
    assert len(arrays) == 2, arrays
    assert {r["contig"] for r in arrays} == {"c2a", "c2b"}, arrays
    agg = [r for r in cnv_rows(twin, "test") if r["scope"] == "haplotype"]
    assert len(agg) == 1 and agg[0]["n_arrays"] == "2", agg

    print("src.qc_and_assign self-test: all assertions passed")
    return 0


def run_task(tag: str, paf_path: Path, units_path: Path, shard_dir: Path,
             run_id: str) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    """Classify every array of one haplotype and return ``(qc, cnv)`` rows."""
    arrays = collect_arrays(read_units(units_path, tag))
    if not arrays:
        raise ValueError(f"No unit observations for {tag}")
    paf = read_paf(paf_path)
    qc = qc_rows(tag, arrays, paf, run_id)
    return qc, cnv_rows(qc, run_id, cohort=False)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--tag", help="haplotype tag, e.g. HG00097_hap1")
    parser.add_argument("--paf", type=Path, help="minimap2 -x asm5 PAF (query = contigs)")
    parser.add_argument("--units", type=Path,
                        default=config.TABLES_DIR / "units_master.tsv",
                        help="per-unit table from `python3 -m src.parse_bed`")
    parser.add_argument("--shard-dir", type=Path, default=SHARD_DIR,
                        help=f"per-task output directory (default: {SHARD_DIR})")
    parser.add_argument("--tasks", type=Path, default=config.QC_DIR / "batch_tasks.tsv")
    parser.add_argument("--merge", action="store_true",
                        help="merge all shards into results/tables/{array_qc,cnv_summary}.tsv")
    parser.add_argument("--out-dir", type=Path, default=config.TABLES_DIR,
                        help=f"target directory of --merge (default: {config.TABLES_DIR})")
    parser.add_argument("--summary", metavar="TSV",
                        help="print the cohort summary of an array_qc table and exit")
    parser.add_argument("--dry-run", action="store_true",
                        help="classify and print, but write no files")
    parser.add_argument("--self-test", action="store_true", help="run the logic self-test")
    args = parser.parse_args(argv)

    if args.self_test:
        return _self_test()

    if args.merge:
        n_qc, n_cnv = merge_shards(args.shard_dir, args.out_dir, args.tasks, args.units)
        print(f"merged {n_qc} array_qc rows -> {args.out_dir / ARRAY_QC_TABLE.name}")
        print(f"merged {n_cnv} cnv rows      -> {args.out_dir / CNV_TABLE.name}")
        print(summarise(_read_tsv(args.out_dir / ARRAY_QC_TABLE.name)))
        return 0

    if args.summary:
        print(summarise(_read_tsv(Path(args.summary))))
        return 0

    if not args.tag:
        parser.error("--tag is required (or use --merge / --self-test)")

    started = time.time()
    run_id = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime(started))
    qc, cnv = run_task(args.tag, args.paf or Path(f"{args.tag}.paf"), args.units,
                       args.shard_dir, run_id)
    print(summarise(qc))
    if args.dry_run:
        print("dry run: nothing written")
        return 0

    write_tsv(qc, ARRAY_QC_COLUMNS, args.shard_dir / f"{args.tag}.array_qc.tsv")
    write_tsv(cnv, CNV_COLUMNS, args.shard_dir / f"{args.tag}.cnv_summary.tsv")
    print(f"wrote {args.shard_dir / f'{args.tag}.array_qc.tsv'}")
    print(f"wrote {args.shard_dir / f'{args.tag}.cnv_summary.tsv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())






