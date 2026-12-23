"""Small local integration tests, with no cluster, reference files or assemblies."""
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path

from src import config, qc_and_assign as qc
from src.parse_bed import physical_arrays
from src.stats_profile import StatTable, array_key, bh_adjust, cohort_diploids
from src.cohort_report import sensitivity, matched_haplotypes
from src.merge_cohort import resolve


def unit(hap, start, strand="+"):
    return dict(sample_id="T", hap=hap, tag="T_" + hap, strand=strand, contig="c",
                start=str(start), end=str(start+44000), anchor_start=str(start),
                contig_len="5000000", len_reliable="True", length_shifted="False",
                unit_len="44000", assembly_method="hifiasm", superpopulation="EUR")


class CohortTest(unittest.TestCase):
    def setUp(self):
        self.units = physical_arrays([unit("hap1", 500000), unit("hap1", 544000, "-"),
                                      unit("hap1", 1500000, "-"), unit("hap2", 500000)])
        self.tasks = [dict(sample_id="T", hap=h, tag="T_"+h) for h in ("hap1", "hap2")]
        self.arrays = []
        for task in self.tasks:
            tag = task["tag"]
            items = qc.collect_arrays([u for u in self.units if u["tag"] == tag])
            self.arrays.extend(qc.qc_rows(tag, items, {}, "test"))

    def test_strands(self):
        self.assertEqual(len(self.arrays), 3)
        self.assertEqual(self.arrays[0]["strand"], "mixed")
        self.assertEqual(array_key(self.units[0]), array_key(self.units[1]))
        self.assertNotEqual(array_key(self.units[0]), array_key(self.units[2]))
        self.assertEqual(self.units[0]["len_reliable"], "False")
        self.assertEqual([u["unit_index"] for u in self.units], ["0","1","0","0"])

    def test_merge_and_stale_shards(self):
        with tempfile.TemporaryDirectory() as name:
            d = Path(name)
            def write(path, rows):
                qc.write_tsv(rows, list(rows[0]), d/path)
            write("tasks", self.tasks)
            write("units", self.units)
            for task in self.tasks:
                tag = task["tag"]
                shard = [r for r in self.arrays if r["tag"] == tag]
                write(tag+".array_qc.tsv", shard)
                write(tag+".cnv_summary.tsv", qc.cnv_rows(shard, "test", cohort=False))
                write(tag+".done", [dict(tag=tag, task_exit=0, n_arrays=len(shard),
                                          n_units=sum(int(r["n_units"]) for r in shard))])
            def merge():
                return qc.merge_shards(d, d/"out", d/"tasks", d/"units")
            merge()
            rows = qc.read_units(d/"out/cnv_summary.tsv")
            self.assertEqual([r["n_units"] for r in cohort_diploids(rows)], ["4"])
            self.assertEqual(sum(r["scope"] == "array" for r in rows), 3)
            with self.assertRaises(ValueError):
                cohort_diploids(rows + cohort_diploids(rows))
            (d/"extra.done").touch()
            with self.assertRaises(ValueError):
                merge()
            (d/"extra.done").unlink()
            (d/"T_hap1.cnv_summary.tsv").unlink()
            with self.assertRaises(ValueError):
                merge()

    def test_incomplete(self):
        for tasks, arrays in [(self.tasks[:1], self.arrays), (self.tasks*2, self.arrays),
                              (self.tasks, self.arrays + self.arrays[:1])]:
            with self.assertRaises(ValueError):
                qc.validate_cohort(tasks, self.units, arrays)

    def test_missing_is_not_zero(self):
        self.arrays[0]["chr"] = "chr13"
        self.arrays[-1]["chr"] = "chr13"
        self.arrays[1]["chr"] = "chr14"
        table = StatTable()
        sensitivity(table, self.arrays, qc.cnv_rows(self.arrays, "test"),
                    ["chr13", "chr14"], bh_adjust)
        self.assertEqual([r["n_a"] for r in table.rows], ["1", "0"])
        self.assertIn("missing_haplotypes=1", table.rows[1]["notes"])

    def test_paired_counts(self):
        rows = [dict(scope="haplotype_chr", sample_id=sample, hap=hap, chr=chrom,
                     n_units="3" if chrom == "chr13" else "1")
                for sample in ("A", "B", "C") for hap in ("hap1", "hap2")
                for chrom in ("chr13", "chr14")]
        rows.pop()  # C has only one observed haplotype on chr14.
        table = StatTable()
        sensitivity(table, [dict(sample_id=s) for s in "ABC"], rows,
                    ["chr13", "chr14"], bh_adjust)
        result = table.rows[-1]
        self.assertEqual(result["test"], "wilcoxon_signed_rank")
        self.assertEqual(int(result["n_a"]), 2)
        self.assertEqual(float(result["effect"]), 4)
        self.assertEqual(result["p_value"], result["p_adj_bh"])

    def test_conflicting_flanks(self):
        m = qc.landmarks("chr14")
        size = m["pj_end"] - m["dj_start"]
        a = replace(qc.collect_arrays(self.units)[0], start=config.DJ_FLANK_LEN,
                    end=size-config.PJ_FLANK_LEN, contig_len=20000000)
        aln = qc.Alignment("c", 0, size, "+", "chr14", m["dj_start"], m["pj_end"],
                           size, size, 60, f"{size}M")
        other = qc.landmarks("chr13")["pj_end"]
        anchor = qc.Alignment("c", size, size+5000000, "+", "chr13", other,
                              other+5000000, 5000000, 5000000, 60)
        result = qc.classify(a, [aln, anchor])
        self.assertEqual(result["status"], "Ambiguous")
        self.assertEqual(result["chr"], config.UNASSIGNED_LABEL)
        self.assertIn("flank_anchor_disagreement", result["reason"])

    def test_independent_recovery(self):
        raw = dict(self.arrays[0], reason="multiple_qarm_anchors", status="Ambiguous",
                   best_chr="chr14", array_best_chr="chr14", qarm_anchor_len="110000",
                   dj_covered="True", pj_covered="True")
        row = resolve(raw)
        self.assertEqual(row["status"], "Complete")
        self.assertEqual(row["mapping_status"], "Ambiguous")
        self.assertEqual(row["chr_candidate"], "chr14")
        self.assertEqual(row["chr"], config.UNASSIGNED_LABEL)
        self.assertEqual(resolve(dict(raw, reason="contig_end_edge"))["status"], "Truncated")
        self.assertEqual(resolve(dict(raw, dj_covered="False"))["status"], "Truncated")
        self.assertEqual(resolve(dict(raw, reason="missing_base_alignment"))["status"], "Ambiguous")
        self.assertEqual(resolve(dict(raw, array_best_chr="chr15"))["chr_candidate"], "")
        self.assertEqual(resolve(dict(raw, reason="multiple_qarm_anchors;flank_anchor_disagreement"))["chr_candidate"], "")
        with self.assertRaises(ValueError):
            resolve(row)

    def test_candidate_sensitivity(self):
        rows = [dict(sample_id="T", hap=h, chr=chrom, n_units=n, chr_candidate=candidate)
                for h, chrom, n, candidate in [
                    ("hap1", "chr13", 6, ""), ("hap1", "chr14", 2, ""),
                    ("hap2", "chr13", 3, ""), ("hap2", config.UNASSIGNED_LABEL, 5, "chr14")]]
        for include, expected in [(False, 4), (True, 1)]:
            table = StatTable()
            matched_haplotypes(table, rows, ["chr13", "chr14"], bh_adjust, include)
            self.assertEqual(float(table.rows[0]["effect"]), expected)
            self.assertEqual(int(table.rows[0]["n_a"]), 1)

    def test_flanks(self):
        m = qc.landmarks("chr14")
        size = m["pj_end"] - m["dj_start"]
        a = replace(qc.collect_arrays(self.units)[0], start=config.DJ_FLANK_LEN,
                    end=size-config.PJ_FLANK_LEN)
        aln = qc.Alignment("c", 0, size, "+", "chr14", m["dj_start"], m["pj_end"],
                           size-1, size, 60, f"{size}M")
        self.assertEqual(qc.classify(a, [aln])["status"], "Complete")
        self.assertEqual(qc.classify(a, [replace(aln, cigar="")])["status"], "Ambiguous")
        self.assertEqual(qc.classify(a, [aln], upper=a.end)["status"], "Truncated")
        rev = replace(a, start=size-a.end, end=size-a.start)
        self.assertEqual(qc.classify(rev, [replace(aln, strand="-")])["status"], "Complete")
        deletion = replace(aln, query_end=size-config.PJ_FLANK_LEN,
                           cigar=f"{a.end}M{config.PJ_FLANK_LEN}D")
        self.assertEqual(qc.classify(a, [deletion])["status"], "Truncated")
        with self.assertRaises(ValueError):
            qc.classify(a, [replace(aln, cigar="1M")])
