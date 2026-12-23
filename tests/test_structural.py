import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from src import structural as sv


class TestStructural(unittest.TestCase):
    def setUp(self):
        self.size = sv.IGS + 2 * sv.PAD
        self.lo = 100000

    def row(self, cigar, delta=0):
        n = self.size
        return ["q", n + delta, 0, n + delta, "+", n, 0, n, n - 100, n + 100, 60, cigar]

    def test_deletion(self):
        row = self.row(f"2100M100D{self.size - 2200}M", -100)
        status, hits = sv.call(row, self.lo, self.lo + sv.IGS - 100, "+")
        self.assertEqual(status, "pass")
        self.assertEqual(hits, [("D", 100, 100, 200, sv.END + 100, 100100, 100100)])

    def test_reverse_insertion(self):
        row = self.row(f"2200M50I{self.size - 2200}M", 50)
        high = self.lo + sv.IGS + 50
        _, hits = sv.call(row, self.lo, high, "-")
        self.assertEqual(
            hits, [("I", 50, 200, 200, sv.END + 200, high - 250, high - 200)]
        )

    def test_exclude_small_or_flank(self):
        row = self.row(f"1500M60I1500M49I{self.size - 3000}M", 109)
        self.assertEqual(
            sv.call(row, self.lo, self.lo + sv.IGS + 109, "+"), ("pass", [])
        )

    def test_wrap(self):
        row = self.row(f"31000M80D{self.size - 31080}M", -80)
        _, hits = sv.call(row, self.lo, self.lo + sv.IGS - 80, "+")
        self.assertEqual(hits[0][4], sv.END + 29000 - sv.SIZE)

    def test_rejections(self):
        for i, v in [(2, 101), (4, "-"), (8, 100), (10, 0), (10, 255)]:
            row = self.row(f"{self.size}M")
            row[i] = v
            self.assertNotEqual(sv.call(row, self.lo, self.lo + sv.IGS, "+")[0], "pass")
        with self.assertRaises(ValueError):
            sv.call(self.row("45M"), self.lo, self.lo + sv.IGS, "+")

    def test_alignment_with_known_changes(self):
        seq = sv.reference()
        ref = seq[sv.END - sv.PAD :] + seq[: sv.START + sv.PAD]
        with TemporaryDirectory() as tmp:
            fa = Path(tmp) / "ref.fa"
            fa.write_text(">ref\n" + ref + "\n")
            queries = {
                "same": ref,
                "del": ref[:5200] + ref[5400:],
                "ins": ref[:7000] + ("GATTACA" * 20) + ref[7000:],
            }
            paf = Path(tmp) / "test.paf"
            paf.write_text("\n".join(sv.align(fa, queries)))
            found = {}
            for row in sv.paf_rows(paf):
                status, hits = sv.call(row, 0, row[1] - 2 * sv.PAD, "+")
                self.assertEqual(status, "pass")
                found[row[0]] = [r[:2] for r in hits]
            self.assertEqual(
                found, {"same": [], "del": [("D", 200)], "ins": [("I", 140)]}
            )

    def test_partial_hits_inside_switch(self):
        def hit(start, end, direction):
            return [
                "q",
                9000,
                start,
                end,
                direction,
                44838,
                0,
                end - start,
                end - start,
                end - start,
                60,
                "",
            ]

        rows = [
            hit(0, 2000, "-"),
            hit(2000, 3800, "-"),
            hit(3858, 6000, "+"),
            hit(6000, 9000, "+"),
        ]
        self.assertEqual(sv.switch_bounds(rows, 1000, 3000, 7000, "-+"), (4800, 4858))
        self.assertEqual(
            sv.switch_bounds(rows[:1], 1000, 3000, 7000, "-+"), (3000, None)
        )

    def test_spacer_direction_and_boundaries(self):
        from unittest.mock import patch

        a = {
            "tag": "tag",
            "unit_index": "0",
            "strand": "-",
            "anchor_start": "0",
            "anchor_end": "3000",
            "start": "0",
            "end": "3000",
        }
        b = {
            "tag": "tag",
            "unit_index": "1",
            "strand": "-",
            "anchor_start": "4000",
            "anchor_end": "7000",
            "start": "4000",
            "end": "7000",
        }
        key = ("test", "0")
        with patch.object(
            sv, "extract", return_value={key: "A" * 3000 + "C" * 1000 + "T" * 3000}
        ):
            dna, info, mixed = sv.queries("", {key: [b, a]})
            self.assertEqual(dna["tag:test:0:0"], "A" * 2000 + "G" * 1000 + "T" * 2000)
            self.assertEqual(info["tag:test:0:0"][:3], [3000, 4000, "-"])
            b["strand"] = "+"
            dna, info, mixed = sv.queries("", {key: [a, b]})
            self.assertFalse(dna)
            self.assertEqual(len(mixed), 1)
