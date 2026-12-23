"""Audit Stage 5 positions using independent CIGAR offsets and original features."""

import csv
import gzip
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

p = Path(sys.argv[1] if len(sys.argv) > 1 else "results/structural")


def read(path):
    with Path(path).open() as f:
        yield from csv.DictReader(f, delimiter="\t")


sp = {r["pair"]: r for r in read(p / "spacers.tsv")}
pairs = defaultdict(list)
for r in read("results/tables/units_master.tsv"):
    pairs[r["tag"], r["contig"], r["array_id"]].append(r)
raw, swaps = 0, 0
for k, vs in pairs.items():
    vs.sort(key=lambda r: int(r["anchor_start"]))
    for i in range(len(vs) - 1):
        a, b = vs[i : i + 2]
        key = ":".join((*k, str(i)))
        if a["strand"] != b["strand"]:
            assert key not in sp
            swaps += 1
        else:
            r = sp[key]
            raw += 1
            assert (
                int(r["left_copy"]) == i + 1
                and r["strand"] == a["strand"]
                and r["start"] == a["anchor_end"]
                and r["end"] == b["anchor_start"]
            )
assert len(sp) == raw and swaps == 2
ev = defaultdict(list)
for e in read(p / "indels.tsv"):
    assert sp[e["pair"]]["filter"] == "pass"
    ev[e["pair"]].append(
        (
            e["op"],
            *[
                int(e[x])
                for x in (
                    "bp",
                    "igs_start",
                    "igs_end",
                    "reference_start",
                    "assembly_start",
                    "assembly_end",
                )
            ],
        )
    )
alns = Counter()
with gzip.open(p / "spacers.paf.gz", "rt") as f:
    for line in f:
        x = line.split()
        key = x[0]
        r = sp[key]
        alns[key] += 1
        if r["filter"] != "pass":
            continue
        assert x[4] == "+" and 30 <= int(x[11]) < 255 and int(x[9]) / int(x[10]) >= 0.8
        lo, hi = int(r["start"]), int(r["end"])
        assert (
            max(int(x[2]), int(x[1]) - int(x[3]), int(x[7]), 35507 - int(x[8])) <= 100
        )
        cursor = int(x[2]) - 2000
        delta = int(x[7]) - int(x[2])
        calls = []
        for n, op in re.findall(r"(\d+)([MID])", line.split("cg:Z:")[1].split()[0]):
            n = int(n)
            off = cursor + delta
            width = n if op == "D" else 0
            extra = n if op == "I" else 0
            if (
                (width + extra) >= 50
                and off > 0
                and off + width < 31507
                and cursor > 0
                and cursor + extra < hi - lo
            ):
                pos = lo + cursor if r["strand"] == "+" else hi - cursor - extra
                calls.append(
                    (op, n, off, off + width, (17075 + off) % 44838, pos, pos + extra)
                )
            delta += width - extra
            cursor += n - width
        assert cursor + 2000 == int(x[3]) and cursor + 2000 + delta == int(x[8])
        assert calls == ev[key], key
        assert int(r["insertions"]) == sum(e[0] == "I" for e in calls)
        assert int(r["deletions"]) == sum(e[0] == "D" for e in calls)
assert all(alns[k] == 1 for k, r in sp.items() if r["filter"] == "pass")
print("Audited", raw, "same-strand pairs and", swaps, "switches")
print("Verified", sum(map(len, ev.values())), "gap descriptions")
print("Passing spacers", len(ev))
for threshold in [50, 100, 500, 1000, 4000]:
    print(
        threshold,
        sum(any(e[1] >= threshold for e in v) for v in ev.values()),
        Counter(e[0] for v in ev.values() for e in v if e[1] >= threshold),
    )
