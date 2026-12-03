"""FASTA IO helpers: streaming reverse-complement and .fai length parsing.

Why this module exists
----------------------
``andro`` only detects rDNA units in the **forward** orientation relative to
``KY962518-ROT`` (verified: 0 rows on reverse-complemented input, even with
``--partial``). To capture arrays in the ``-`` orientation we must annotate a
reverse-complemented copy of each assembly. Doing that in pure Python with
:func:`revcomp_fasta` keeps **contig names and order identical**, so the RC BED
coordinates can be mapped back to forward coordinates unambiguously
(see :func:`src.coords.rc_interval_to_forward`).

The implementation is stdlib-only (``bytes.translate`` + slicing, both C speed)
so it runs in any job regardless of conda environment. Memory footprint is one
contig at a time (largest human contig ~250 Mb).

CLI
---
    python3 -m src.fasta_utils revcomp IN.fa OUT.fa [--width 60]
    python3 -m src.fasta_utils fai-lengths ASSEMBLY.fa.fai
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Iterator

#: IUPAC-aware complement table (uppercase + lowercase preserved).
_COMPLEMENT_TABLE = bytes.maketrans(
    b"ACGTURYSWKMBDHVNacgturyswkmbdhvn",
    b"TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn",
)


def revcomp(seq: bytes) -> bytes:
    """Return the reverse complement of a nucleotide sequence.

    >>> revcomp(b"ACGTN")
    b'NACGT'
    """
    return seq.translate(_COMPLEMENT_TABLE)[::-1]


def iter_fasta(path: str | Path) -> Iterator[tuple[bytes, bytes]]:
    """Yield ``(header, sequence)`` pairs; ``header`` excludes the ``>`` and newline."""
    path = Path(path)
    opener = open
    if path.suffix == ".gz":
        import gzip

        opener = gzip.open  # type: ignore[assignment]
    header: bytes | None = None
    chunks: list[bytes] = []
    with opener(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if header is not None:
                    yield header, b"".join(chunks)
                header = line[1:].rstrip(b"\r\n")
                chunks = []
            elif line.strip():
                chunks.append(line.strip())
    if header is not None:
        yield header, b"".join(chunks)


def revcomp_fasta(
    in_path: str | Path,
    out_path: str | Path,
    width: int = 60,
) -> dict[str, int]:
    """Write the reverse complement of every record to ``out_path``.

    Headers (and therefore contig names/order) are preserved verbatim.
    Returns ``{"records": n, "bases": total, "seconds": elapsed}``.
    """
    import time

    started = time.time()
    records = 0
    bases = 0
    with open(out_path, "wb") as out:
        for header, seq in iter_fasta(in_path):
            rc = revcomp(seq)
            out.write(b">" + header + b"\n")
            for i in range(0, len(rc), width):
                out.write(rc[i : i + width] + b"\n")
            records += 1
            bases += len(rc)
    return {"records": records, "bases": bases, "seconds": int(time.time() - started)}


def read_fai_lengths(fai_path: str | Path) -> dict[str, int]:
    """Parse a ``samtools faidx`` index into ``{contig: length}``.

    The ``.fai`` files shipped with the HPRC release are bgzf indexes and are
    valid for the *decompressed* FASTA, so they describe the same contigs that
    :func:`revcomp_fasta` emits.
    """
    lengths: dict[str, int] = {}
    with open(fai_path) as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2:
                lengths[fields[0]] = int(fields[1])
    return lengths


def write_fai_style(seq_lengths: dict[str, int], out_path: str | Path) -> None:
    """Write a minimal ``name<TAB>length`` table (used for QC bookkeeping)."""
    with open(out_path, "w") as out:
        for name, length in seq_lengths.items():
            out.write(f"{name}\t{length}\n")


def _main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="FASTA helpers for the 45S rDNA pipeline (stdlib only)."
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_rc = sub.add_parser("revcomp", help="write the reverse complement of a FASTA")
    p_rc.add_argument("input")
    p_rc.add_argument("output")
    p_rc.add_argument("--width", type=int, default=60, help="line width (default 60)")

    p_fai = sub.add_parser("fai-lengths", help="print contig lengths from a .fai")
    p_fai.add_argument("fai")

    args = parser.parse_args(argv)

    if args.command == "revcomp":
        stats = revcomp_fasta(args.input, args.output, width=args.width)
        print(
            f"revcomp: {stats['records']} records, {stats['bases']} bp "
            f"in {stats['seconds']}s -> {args.output}",
            file=sys.stderr,
        )
        return 0

    if args.command == "fai-lengths":
        lengths = read_fai_lengths(args.fai)
        print(f"contigs: {len(lengths)}  total_bp: {sum(lengths.values())}", file=sys.stderr)
        for name, length in lengths.items():
            print(f"{name}\t{length}")
        return 0

    return 2


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(_main())
