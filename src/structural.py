"""Sequence-level screen of adjacent rDNA copies. Coordinates are 0-based half-open."""

import csv
import gzip
import hashlib
import re
import shutil
import subprocess
from collections import Counter, defaultdict
from itertools import pairwise
from pathlib import Path
from tempfile import TemporaryDirectory

from . import config

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/structural"
TASKS = ROOT / "results/qc/batch_tasks.tsv"
UNITS = ROOT / "results/tables/units_master.tsv"
# KY962518-ROT 45S feature from andro. The spacer crosses the reference origin.
START, END, SIZE, PAD = 3744, 17075, 44838, 2000
IGS = SIZE - END + START


def read(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter="\t")


def command(args, data=None):
    p = subprocess.run(args, input=data, capture_output=True, text=True, check=False)
    if p.returncode:
        raise RuntimeError(p.stderr)
    return p.stdout


def reference():
    seq = "".join(config.ANDRO_REFERENCE.read_text().splitlines()[1:]).upper()
    if (
        hashlib.sha256(config.ANDRO_REFERENCE.read_bytes()).hexdigest()
        != "9223429b8499582253bbb197c159ea96409be11c2c10d4dc79ff141910591a77"
    ):
        raise ValueError("Reference differs from annotated KY962518-ROT")
    if len(seq) != SIZE:
        raise ValueError("Unexpected reference length")
    return seq


def align(ref, queries, preset="asm10"):
    if not queries:
        return []
    data = "".join(f">{name}\n{seq}\n" for name, seq in queries.items())
    output = command(
        [config.MINIMAP2_BIN, "-t1", "-cx", preset, "--secondary=no", str(ref), "-"],
        data,
    )
    return output.splitlines()


def interval(a, b):
    if a["strand"] != b["strand"]:
        return None
    return int(a["anchor_end"]), int(b["anchor_start"])


def extract(path, regions):
    for suffix in (".fai", ".gzi") if path.endswith(".gz") else (".fai",):
        if not Path(path + suffix).is_file():
            raise FileNotFoundError(path + suffix)
    if not regions:
        return {}
    args = [f"{c}:{s + 1}-{e}" for c, s, e in regions.values()]
    data = command([config.SAMTOOLS_BIN, "faidx", path, *args])
    seqs = {}
    for key, name, block in zip(regions, args, data.split(">")[1:], strict=True):
        header, *lines = block.splitlines()
        seq = "".join(lines).upper()
        _, s, e = regions[key]
        if header != name or len(seq) != e - s:
            raise ValueError((header, name, len(seq), e - s))
        seqs[key] = seq
    return seqs


def prepare():
    task_rows = list(read(TASKS))
    tasks = {r["tag"]: r["path"] for r in task_rows}
    if len(tasks) != len(task_rows) or not tasks:
        raise ValueError("Empty or duplicate assembly tasks")
    groups = defaultdict(lambda: defaultdict(list))
    for r in read(UNITS):
        groups[r["tag"]][r["contig"], r["array_id"]].append(r)
    if not groups.keys() <= tasks.keys():
        raise ValueError("Unknown task")
    return tasks, groups


def queries(path, arrays):
    regions, pairs, mixed = {}, {}, {}
    for key, members in arrays.items():
        members.sort(key=lambda r: int(r["unit_index"]))
        if any(
            int(r["unit_index"]) != i
            or r["strand"] not in ("+", "-")
            or not int(r["start"])
            <= int(r["anchor_start"])
            < int(r["anchor_end"])
            <= int(r["end"])
            for i, r in enumerate(members)
        ):
            raise ValueError(f"Invalid order or anchor in {key}")
        if len(members) < 2:
            continue
        c, aid = key
        start = min(int(r["start"]) for r in members)
        end = max(int(r["end"]) for r in members)
        regions[key] = c, start, end
        for a, b in pairwise(members):
            name = f"{a['tag']}:{c}:{aid}:{a['unit_index']}"
            if interval(a, b) is None:
                mixed[name] = (key, a, b)
            else:
                pairs[name] = (key, a, b)
    seqs = extract(path, regions)
    dna, info, junctions = {}, {}, {}
    for name, (key, a, b) in pairs.items():
        lo, hi = interval(a, b)
        _, start, end = regions[key]
        strand = a["strand"]
        info[name] = [lo, hi, strand, "pending"]
        if hi <= lo or lo - PAD < start or hi + PAD > end:
            info[name][-1] = "invalid_bounds"
            continue
        seq = seqs[key][lo - PAD - start : hi + PAD - start]
        if strand == "-":
            seq = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        if set(seq) - set("ACGT"):
            info[name][-1] = "ambiguous_bases"
            continue
        dna[name] = seq
    for name, (key, a, b) in mixed.items():
        junctions[name] = (regions[key][1], seqs[key], a, b)
    return dna, info, junctions


def map_cohort(folder):
    tasks, groups = prepare()
    seq = reference()
    ref = folder / "spacer.fa"
    ref.write_text(
        ">spacer_with_anchors\n" + seq[END - PAD :] + seq[: START + PAD] + "\n"
    )
    full = folder / "unit.fa"
    full.write_text(">unit\n" + seq + "\n")
    with (
        (folder / "spacers.paf").open("w") as paf,
        (folder / "pairs.tsv").open("w") as meta,
        (folder / "mixed.tsv").open("w") as mixed,
    ):
        print("pair", "start", "end", "strand", "status", sep="\t", file=meta)
        print(
            "pair", "offset", "left_end", "right_start", "strands", sep="\t", file=mixed
        )
        for i, (tag, path) in enumerate(tasks.items(), 1):
            dna, info, junctions = queries(path, groups[tag])
            for name, fields in info.items():
                print(name, *fields, sep="\t", file=meta)
            for line in align(ref, dna):
                print(line, file=paf)
            for name, (offset, source, a, b) in junctions.items():
                print(
                    name,
                    offset,
                    a["end"],
                    b["start"],
                    a["strand"] + b["strand"],
                    sep="\t",
                    file=mixed,
                )
                for preset in ("asm5", "asm10", "asm20"):
                    rows = align(full, {name: source}, preset)
                    (
                        folder / f"{name.split(':')[0]}.{a['array_id']}.{preset}.paf"
                    ).write_text("\n".join(rows) + "\n")
            if i % 10 == 0 or i == len(tasks):
                print(i, len(tasks), tag, flush=True)


def paf_rows(path):
    with path.open() as f:
        for line in f:
            if not line.strip():
                continue
            fields = line.rstrip().split("\t")
            (cigar,) = [v[5:] for v in fields[12:] if v.startswith("cg:Z:")]
            yield (
                fields[0],
                *map(int, fields[1:4]),
                fields[4],
                *map(int, fields[6:12]),
                cigar,
            )


def call(row, lo, hi, strand):
    """Report differences on the forward reference and original assembly axes."""
    _, length, q, qe, direction, size, t, te, matches, block, mq, cigar = row
    if length != hi - lo + 2 * PAD or size != IGS + 2 * PAD:
        raise ValueError("Inconsistent sequence lengths")
    if direction != "+" or not 30 <= mq < 255:
        return "orientation_or_mapq", []
    if max(q, length - qe, t, size - te) > 100:
        return "unspanned", []
    if matches / block < 0.80:
        return "low_identity", []
    events = []
    pos = 0
    for m in re.finditer(r"(\d+)([MID=X])", cigar):
        if m.start() != pos:
            raise ValueError(cigar)
        pos = m.end()
        n, op = int(m[1]), m[2]
        qnext = q + (n if op != "D" else 0)
        tnext = t + (n if op != "I" else 0)
        # Exclude changes touching either feature boundary on either sequence.
        if (
            op in "ID"
            and n >= 50
            and PAD < t <= tnext < size - PAD
            and PAD < q <= qnext < length - PAD
        ):
            left, right = q - PAD, qnext - PAD
            x, y = (lo + left, lo + right) if strand == "+" else (hi - right, hi - left)
            events.append((op, n, t - PAD, tnext - PAD, (END + t - PAD) % SIZE, x, y))
        q, t = qnext, tnext
    if pos != len(cigar) or (q, t) != (qe, te):
        raise ValueError("CIGAR span mismatch")
    return "pass", events


def out_table(path, fields, rows):
    with path.open("w") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def summarize(folder, out):
    alns = defaultdict(list)
    for row in paf_rows(folder / "spacers.paf"):
        alns[row[0]].append(row)
    events, details, seen = [], [], set()
    arrays = {
        (r["tag"], r["contig"], r["array_id"]): r
        for r in read(ROOT / "results/tables/array_qc.tsv")
    }
    for r in read(folder / "pairs.tsv"):
        name = r["pair"]
        if name in seen:
            raise ValueError(name)
        seen.add(name)
        tag, c, aid, i = name.split(":")
        status = arrays[tag, c, aid]["status"]
        rows = alns.pop(name, [])
        reason, found = r["status"], []
        if reason == "pending":
            if len(rows) == 1:
                reason, found = call(
                    rows[0], int(r["start"]), int(r["end"]), r["strand"]
                )
            else:
                reason = "split" if rows else "unmapped"
        key = (name, tag, c, aid, int(i) + 1, status)
        events.extend((*key, *v) for v in found)
        details.append(
            (
                *key,
                r["strand"],
                r["start"],
                r["end"],
                reason,
                sum(v[0] == "I" for v in found),
                sum(v[0] == "D" for v in found),
            )
        )
    mixed = list(read(folder / "mixed.tsv"))
    expected = {
        f"{tag}:{c}:{aid}:{i}"
        for (tag, c, aid), r in arrays.items()
        for i in range(int(r["n_units"]) - 1)
    }
    if (
        alns
        or seen | {r["pair"] for r in mixed} != expected
        or len(details) + len(mixed) != len(expected)
    ):
        raise ValueError("Incomplete pair inventory")
    common = "pair tag contig array_id left_copy array_status "
    out_table(
        out / "indels.tsv",
        common + "op bp igs_start igs_end reference_start assembly_start assembly_end",
        events,
    )
    out_table(
        out / "spacers.tsv",
        common + "strand start end filter insertions deletions",
        details,
    )
    counts = Counter(r[9] for r in details)
    lines = [
        f"Adjacent pairs: {len(details) + len(mixed)}; switches: {len(mixed)}",
        f"Same-strand filters: {dict(counts)}",
    ]
    for group in ["all", "Complete", "Truncated"]:
        passed = [
            r for r in details if r[9] == "pass" and (group == "all" or r[5] == group)
        ]
        for cutoff in [50, 1000]:
            keep = [
                r
                for r in events
                if r[7] >= cutoff and (group == "all" or r[5] == group)
            ]
            hits = {r[0] for r in keep}
            lines.append(
                f"{group} >= {cutoff} bp: {len(hits)}/{len(passed)} spacers; "
                f"events {dict(Counter(r[6] for r in keep))}"
            )
    # Do not call these allele frequencies. Multiple spacers from one
    # individual can have identical gap descriptions.
    recurring = Counter((r[6], r[7], r[8]) for r in events)
    samples = defaultdict(set)
    people = {r["tag"]: r["sample_id"] for r in read(TASKS)}
    for r in events:
        samples[r[6], r[7], r[8]].add(people[r[1]])
    out_table(
        out / "recurrence.tsv",
        "op bp igs_start count individuals",
        [(*k, v, len(samples[k])) for k, v in recurring.most_common()],
    )
    return lines, events, mixed


def switch_bounds(rows, offset, a, b, strands):
    """Bracket an orientation change on the original contig, including partial hits."""
    good = [
        (r[2] + offset, r[3] + offset, r[4])
        for r in rows
        if r[3] - r[2] >= 500 and 30 <= r[10] < 255 and r[9] and r[8] / r[9] >= 0.80
    ]
    if b < a:
        return None, None
    left = [y for x, y, d in good if d == strands[0] and x < b and y >= a - 1000]
    right = [x for x, y, d in good if d == strands[1] and y > a and x <= b + 1000]
    return max(left, default=None), min(right, default=None)


def junctions(folder, out, switches):
    blocks, brackets = [], []
    for r in switches:
        name = r["pair"]
        tag, _c, aid, _index = name.split(":")
        offset = int(r["offset"])
        a, b = int(r["left_end"]), int(r["right_start"])
        for preset in ("asm5", "asm10", "asm20"):
            rows = list(paf_rows(folder / f"{tag}.{aid}.{preset}.paf"))
            for k, ln, q, qe, d, sz, t, te, m, l, mq, cigar in rows:
                if k != name:
                    raise ValueError(k)
                blocks.append(
                    (
                        name,
                        preset,
                        q + offset,
                        qe + offset,
                        d,
                        t,
                        te,
                        mq,
                        round(m / l, 4),
                    )
                )
            le, rs = switch_bounds(rows, offset, a, b, r["strands"])
            brackets.append(
                (
                    name,
                    preset,
                    r["strands"],
                    a,
                    b,
                    le,
                    rs,
                    rs - le if le and rs else None,
                )
            )
    out_table(
        out / "blocks.tsv",
        "pair preset start end strand ref_start ref_end mapq identity",
        blocks,
    )
    out_table(
        out / "switches.tsv",
        "pair preset strands left_end right_start left_alignment_end right_alignment_start signed_gap",
        brackets,
    )
    return blocks


def plot(out, events, blocks):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.lines import Line2D
    from matplotlib.ticker import StrMethodFormatter

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), layout="constrained")
    for op, color, label in [
        ("D", "#17658A", "Deletion"),
        ("I", "#CC6327", "Insertion"),
    ]:
        group = [v for v in events if v[6] == op]
        sizes = [v[7] for v in group]
        starts = [v[8] / 1000 for v in group]
        axes[0].hist(
            sizes,
            bins=np.geomspace(50, max([100] + [v[7] for v in events]) + 1, 40),
            histtype="step",
            color=color,
            lw=2,
            label=label,
        )
        axes[1].hist(
            starts,
            bins=np.arange(0, 32.5, 0.5),
            histtype="step",
            color=color,
            lw=2,
            label=label,
        )
    axes[0].set_xscale("log")
    axes[0].set_yscale("log")
    axes[0].set_xlabel("Size in bases (log scale)")
    axes[0].set_ylabel("Candidate events (log scale)")
    axes[1].set_xlabel("Distance from spacer start (kb)")
    axes[1].set_ylabel("Candidate events per 500 bases")
    for ax, title in zip(
        axes, ["Size of each alignment gap", "Where the gaps start in the reference"]
    ):
        ax.set_title(title, loc="left", weight="bold")
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(frameon=False)
    axes[1].yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    for ext in ["pdf", "png"]:
        fig.savefig(out / f"indels.{ext}", dpi=200)
    plt.close(fig)
    names = sorted({r[0] for r in blocks})
    fig, axs = plt.subplots(
        1,
        max(1, len(names)),
        figsize=(6 * max(1, len(names)), 3.6),
        layout="constrained",
        squeeze=False,
    )
    if not names:
        axs[0, 0].set_title("No mapped switches")
    colors = {"+": "#00796F", "-": "#D68128"}
    for ax, name in zip(axs[0], names):
        tag, contig, _aid, _ = name.split(":")
        for key, preset, x, y, d, a, b, mq, identity in blocks:
            if key != name or preset != "asm10":
                continue
            if d == "-":
                a, b = b, a
            ax.plot([x / 1000, y / 1000], [a / 1000, b / 1000], lw=2.6, color=colors[d])
        ax.set_title(tag + "    /    " + contig.split("#")[-1], loc="left")
        ax.set_xlabel("Position in the assembly (kb)")
        ax.set_ylabel("Reference repeat (kb)")
        ax.set_ylim(-1, 46)
        ax.ticklabel_format(useOffset=False, axis="x")
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(
            handles=[
                Line2D([0], [0], color=colors[d], label=l, lw=3)
                for d, l in [("-", "Reverse"), ("+", "Forward")]
            ],
            frameon=False,
            loc="lower center",
            ncol=2,
            bbox_to_anchor=(0.5, -0.43),
        )
    for ext in ["pdf", "png"]:
        fig.savefig(out / f"orientation.{ext}", dpi=200)
    plt.close(fig)


def validate_examples(folder, out):
    """Repeat the spacer screen for the two forward dotplot samples."""
    tasks, groups = prepare()
    rows = []
    for tag in ["HG02559_hap1", "HG02392_hap2"]:
        if tag not in tasks:
            continue
        dna, info, _ = queries(tasks[tag], groups[tag])
        for preset in ["asm5", "asm10", "asm20"]:
            path = folder / "check.paf"
            path.write_text("\n".join(align(folder / "spacer.fa", dna, preset)))
            alns = defaultdict(list)
            for row in paf_rows(path):
                alns[row[0]].append(row)
            for name in dna:
                seqs = alns[name]
                status, events = (
                    call(seqs[0], *info[name][:3])
                    if len(seqs) == 1
                    else ("split_or_unmapped", [])
                )
                large = ",".join(f"{r[0]}{r[1]}@{r[4]}" for r in events if r[1] >= 500)
                rows.append([name, preset, status, large])
    out_table(
        out / "sensitivity.tsv",
        "pair preset filter events_ge500_at_reference_start",
        rows,
    )


def validate_inventory(out, mixed):
    tasks, groups = prepare()
    switches = {r["pair"]: r for r in mixed}
    pairs = {r["pair"]: r for r in read(out / "spacers.tsv")}
    for tag in tasks:
        for (c, aid), members in groups[tag].items():
            members.sort(key=lambda r: int(r["unit_index"]))
            for a, b in pairwise(members):
                name = f"{tag}:{c}:{aid}:{a['unit_index']}"
                if a["strand"] != b["strand"]:
                    r = switches.pop(name)
                    if (a["end"], b["start"], a["strand"] + b["strand"]) != (
                        r["left_end"],
                        r["right_start"],
                        r["strands"],
                    ):
                        raise ValueError(name)
                else:
                    r = pairs.pop(name)
                    if (a["anchor_end"], b["anchor_start"], a["strand"]) != (
                        r["start"],
                        r["end"],
                        r["strand"],
                    ):
                        raise ValueError(name)
    if switches or pairs:
        raise ValueError("Unexpected extra pairs")


def report(folder, out):
    out.mkdir(exist_ok=True, parents=True)
    lines, events, mixed = summarize(folder, out)
    # Check that both the switch and same-strand inventories agree with the
    # original per-copy annotations before publishing the summary.
    validate_inventory(out, mixed)
    blocks = junctions(folder, out, mixed)
    validate_examples(folder, out)
    plot(out, events, blocks)
    with (
        (folder / "spacers.paf").open("rb") as source,
        gzip.open(out / "spacers.paf.gz", "wb") as target,
    ):
        shutil.copyfileobj(source, target)
    lines.extend(
        [
            "minimap2 " + command([config.MINIMAP2_BIN, "--version"]).strip(),
            "samtools " + command([config.SAMTOOLS_BIN, "--version-only"]).strip(),
        ]
    )
    for file in [
        UNITS,
        TASKS,
        ROOT / "results/tables/array_qc.tsv",
        config.ANDRO_REFERENCE,
    ]:
        lines.append(
            file.name + " sha256 " + hashlib.sha256(file.read_bytes()).hexdigest()
        )
    (out / "summary.txt").write_text("\n".join(lines) + "\n")
    print(*lines, sep="\n")


if __name__ == "__main__":
    with TemporaryDirectory() as work:
        map_cohort(Path(work))
        report(Path(work), OUT)
