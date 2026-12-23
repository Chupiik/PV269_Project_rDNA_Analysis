"""Reconcile revised unit calls with historical QC for a provisional local report."""
from collections import defaultdict
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from src import config, qc_and_assign as qc


def main():
    out = config.RESULTS_DIR / "review"
    units = qc.read_units(out / "units_master.tsv")
    historical = defaultdict(list)
    for row in qc.read_units(qc.ARRAY_QC_TABLE):
        if row.get("qc_method"):
            raise ValueError("This preview is only for the historical contig-based tables")
        historical[row["tag"], row["contig"]].append(row)
    rows = []
    consumed = set()
    for array in qc.collect_arrays(units):
        row = qc.qc_rows(array.tag, [array], {}, "historical_preview")[0]
        matches = [r for r in historical[array.tag, array.contig]
                   if int(r["array_start"]) >= array.start and int(r["array_end"]) <= array.end]
        if (sum(int(r["n_units"]) for r in matches) != array.n_units
                or len({r["chr"] for r in matches}) != 1
                or min(int(r["array_start"]) for r in matches) != array.start
                or max(int(r["array_end"]) for r in matches) != array.end):
            raise ValueError(f"Unmatched historical array in {array.tag} {array.contig}")
        for old in matches:
            identity = (old["tag"], old["contig"], old["strand"], old["array_id"])
            if identity in consumed:
                raise ValueError(f"Repeated historical record {identity}")
            consumed.add(identity)
        if len(matches) == 1:
            for field in qc.ARRAY_QC_COLUMNS[qc.ARRAY_QC_COLUMNS.index("status"):]:
                row[field] = matches[0].get(field, "")
        else:
            row.update(status="Ambiguous", reason="merged_strands", chr=matches[0]["chr"])
        row["qc_method"] = "PROVISIONAL_historical_contig"
        rows.append(row)
    if len(consumed) != sum(map(len, historical.values())):
        raise ValueError("Unmatched historical QC records")
    qc.validate_cohort(qc.read_units(config.QC_DIR / "batch_tasks.tsv"), units, rows)
    qc.write_tsv(rows, qc.ARRAY_QC_COLUMNS, out / "array_qc.tsv")
    qc.write_tsv(qc.cnv_rows(rows, "historical_preview"), qc.CNV_COLUMNS, out / "cnv_summary.tsv")


if __name__ == "__main__":
    main()
