"""
Check that a junction read, or a junction consensus, really crosses a junction
between two breakpoint windows.

The softclip search only nominates reads: any read holding a softclip sequence
of each window, which in repeats includes reads of every copy of the repeat.
A read is verified when it aligns to the reference in two parts, its left part
ending in one window and its right part starting in the other, and when it
clearly switches from one to the other: the left alignment does not go on
over the right part, nor the right alignment over the left part. With BLAST,
each part must also have its best hit in the genome at that place, clearly
better than anywhere else.

Covers:
    - breakpoint windows with their reference sequence and k-mer index
    - the two-part alignment of a read (k-mer seeds, mismatches only, a few
      inserted bases allowed at the junction)
    - the BLAST check that each part is placed uniquely
"""

from __future__ import annotations

import os
import subprocess
import tempfile
from collections import Counter

K = 16
PAD = 500


def build_window(fasta, key, region: tuple, pad: int = PAD, k: int = K) -> dict:
    """Reference of the breakpoint window *region* (``(chrom, start, end)``,
    1-based, as in ``ardu junctions``) with *pad* bp on each side, so that an
    alignment can run past the window, and the index of its k-mers.
    """
    chrom, start, end = region
    start0 = max(0, start - 1 - pad)
    seq = fasta.fetch(chrom, start0, end + pad).upper()
    index: dict[str, list[int]] = {}
    for p in range(len(seq) - k + 1):
        index.setdefault(seq[p:p + k], []).append(p)
    return {"key": key, "chrom": chrom, "start0": start0, "seq": seq,
            "lo": start, "hi": end, "index": index, "k": k}


def _diagonals(read: str, window: dict, top: int = 2) -> list[int]:
    """Offsets (window index minus read index) most k-mers of *read* agree on."""
    k = window["k"]
    votes = Counter()
    for q in range(len(read) - k + 1):
        for p in window["index"].get(read[q:q + k], ()):
            votes[p - q] += 1
    return [d for d, n in votes.most_common(top) if n >= 2]


def _mismatches(read: str, window: dict, diag: int) -> list[int]:
    """1 where *read* differs from the window on *diag* (or runs off it)."""
    seq = window["seq"]
    out = []
    for q, base in enumerate(read):
        p = q + diag
        out.append(0 if 0 <= p < len(seq) and seq[p] == base else 1)
    return out


def verify_read(read: str, w1: dict, w2: dict, min_anchor: int = 30,
                max_mismatch: float = 0.1, min_switch: float = 0.25,
                max_insert: int = 10) -> dict | None:
    """Two-part alignment of *read* across windows *w1* and *w2*, or ``None``.

    The read (in reference orientation) is cut into a left part ``read[a:i]``
    aligned in one window and a right part ``read[j:b]`` aligned in the other,
    ``j - i`` inserted bases between them (at most *max_insert*); the outer
    ends ``read[:a]`` and ``read[b:]`` may stay unaligned, as in a local
    alignment (a poor read end, or a third segment). Each part is at least
    *min_anchor* bp long with at most *max_mismatch* of mismatches (the
    sample may differ from the reference), and each alignment, carried on over
    the other part, has at least *min_switch* of mismatches there. With
    microhomology the cut is placed at its leftmost possible point, so that
    all reads of a junction give the same coordinates.
    """
    read = read.upper()
    n = len(read)
    if n < 2 * min_anchor:
        return None
    mms = {}
    for w in (w1, w2):
        for d in _diagonals(read, w):
            mms[(id(w), d)] = (w, d, _mismatches(read, w, d))
    best = None
    for wl, dl, ml in mms.values():
        pl = [0]
        for x in ml:
            pl.append(pl[-1] + x)
        for wr, dr, mr in mms.values():
            if wr is wl:
                continue
            sr = [0] * (n + 1)
            for q in range(n - 1, -1, -1):
                sr[q] = sr[q + 1] + mr[q]
            for i in range(min_anchor, n - min_anchor + 1):
                for j in range(i, min(i + max_insert, n - min_anchor) + 1):
                    score = pl[i] + sr[j] + 0.5 * (j - i)
                    if best is None or score < best[0]:
                        best = (score, i, j, wl, dl, ml, pl, wr, dr, mr, sr)
    if best is None:
        return None
    _, i, j, wl, dl, ml, pl, wr, dr, mr, sr = best
    # longest anchors within the mismatch limit, trimming the outer ends
    a = next((a for a in range(0, i - min_anchor + 1)
              if pl[i] - pl[a] <= max_mismatch * (i - a)), None)
    b = next((b for b in range(n, j + min_anchor - 1, -1)
              if sr[j] - sr[b] <= max_mismatch * (b - j)), None)
    if a is None or b is None:
        return None
    if sum(ml[j:b]) < min_switch * (b - j) or sum(mr[a:i]) < min_switch * (i - a):
        return None
    if wl["chrom"] != wr["chrom"]:
        return None
    end_left = wl["start0"] + dl + i            # 1-based last base of the left part
    start_right = wr["start0"] + dr + j + 1     # 1-based first base of the right part
    if not (wl["lo"] <= end_left <= wl["hi"] and wr["lo"] <= start_right <= wr["hi"]):
        return None
    if end_left < start_right:
        sv_type, size = "deletion", start_right - end_left - 1
    else:
        sv_type, size = "duplication", end_left - start_right + 1
    return {
        "left": (wl["key"], end_left), "right": (wr["key"], start_right),
        "offsets": (i, j), "inserted": read[i:j], "sv_type": sv_type, "size": size,
        "mismatches": (pl[i] - pl[a]) + (sr[j] - sr[b]), "trimmed": (a, n - b),
        "parts": ((read[a:i], wl["chrom"], end_left - (i - a) + 1, end_left),
                  (read[j:b], wr["chrom"], start_right, start_right + (b - j) - 1)),
    }


def junction_ends(v: dict, k1) -> tuple[tuple[int, str], tuple[int, str]]:
    """The verified junction *v* as ``ardu junctions`` ends, the end in window
    *k1* first: the left part ends at a right-clipped end (``R``), the right
    part starts at a left-clipped end (``L``).
    """
    (kl, end_left), (_, start_right) = v["left"], v["right"]
    left, right = (end_left, "R"), (start_right, "L")
    return (left, right) if kl == k1 else (right, left)


def unique_hits(lines, expected: dict[str, tuple[str, int, int]], min_ratio: float = 0.9,
                slack: int = 50) -> set[str]:
    """Names among *expected* (``{name: (chrom, start, end)}``) whose best BLAST
    hit overlaps their expected place, while every hit elsewhere scores below
    *min_ratio* of it. *lines* are BLAST tabular lines with the 12 standard
    columns (sstart, send and bitscore in columns 9, 10 and 12).
    """
    at_place: dict[str, float] = {}
    elsewhere: dict[str, float] = {}
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 12 or f[0] not in expected:
            continue
        name, chrom, s, e, bits = f[0], f[1].split("|")[-1] or f[1], int(f[8]), int(f[9]), float(f[11])
        ex_chrom, ex_start, ex_end = expected[name]
        lo, hi = min(s, e), max(s, e)
        here = chrom == ex_chrom and lo <= ex_end + slack and hi >= ex_start - slack
        table = at_place if here else elsewhere
        table[name] = max(table.get(name, 0.0), bits)
    return {name for name, bits in at_place.items()
            if elsewhere.get(name, 0.0) < min_ratio * bits}


def blast_unique(parts: dict[str, tuple[str, str, int, int]], database: str,
                 min_ratio: float = 0.9) -> set[str]:
    """Names of *parts* (``{name: (sequence, chrom, start, end)}``) placed
    uniquely in the genome by BLAST against *database* (see :func:`unique_hits`).
    """
    if not parts:
        return set()
    with tempfile.TemporaryDirectory() as tmp:
        query = os.path.join(tmp, "parts.fasta")
        with open(query, "w") as fh:
            for name, (seq, *_rest) in parts.items():
                fh.write(f">{name}\n{seq}\n")
        out = subprocess.run(
            ["blastn", "-task", "blastn", "-word_size", "11", "-evalue", "1e-3",
             "-query", query, "-db", database, "-max_target_seqs", "50", "-max_hsps", "50",
             "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore"],
            check=True, capture_output=True, text=True,
        ).stdout
    return unique_hits(out.splitlines(), {n: p[1:] for n, p in parts.items()}, min_ratio)
