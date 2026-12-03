"""Tests of the positional check of junction reads (``ardu.junction_verify``).

Random reference ``chr1`` of 8 kb with breakpoint windows of +-300 bp at
2,000 (A) and 6,000 (B), and a 400 bp repeat copied at 1,800 and 5,800, so
that it sits inside both windows.
"""
from __future__ import annotations

import random
import shutil
import subprocess

import pytest

from ardu.junction_verify import (blast_unique, build_window, junction_ends, unique_hits,
                                  verify_read)

random.seed(7)
REF = [random.choice("ACGT") for _ in range(8_000)]
REPEAT = "".join(random.choice("ACGT") for _ in range(400))
for start in (1_800, 5_800):
    REF[start:start + 400] = REPEAT
REF = "".join(REF)
A, B = 2_000, 6_000
K1, K2 = ("ace-1", 1), ("ace-1", 2)


class Fasta:
    def fetch(self, chrom, start, end):
        return REF[start:end]


@pytest.fixture(scope="module")
def windows():
    fasta = Fasta()
    return (build_window(fasta, K1, ("chr1", A - 300, A + 300)),
            build_window(fasta, K2, ("chr1", B - 300, B + 300)))


def seg(start1: int, end1: int) -> str:
    """Reference bases *start1* to *end1*, 1-based inclusive."""
    return REF[start1 - 1:end1]


DUP_READ = seg(B + 250 - 79, B + 250) + seg(A + 251, A + 251 + 69)
# a junction inside the repeat: its left part could come from either copy
REPEAT_READ = seg(B - 50 - 79, B - 50) + seg(A + 251, A + 251 + 69)


def test_tandem_duplication_read(windows):
    # copy 1 ends at B + 250, copy 2 starts at A + 251: the read crosses B+250 | A+251
    v = verify_read(DUP_READ, *windows)
    assert v is not None
    assert v["sv_type"] == "duplication"
    assert v["left"] == (K2, B + 250) and v["right"] == (K1, A + 251)
    assert v["offsets"] == (80, 80) and v["inserted"] == ""
    assert junction_ends(v, K1) == ((A + 251, "L"), (B + 250, "R"))


def test_deletion_read_and_inserted_bases(windows):
    read = seg(A + 260 - 69, A + 260) + "GATTACA" + seg(B + 270, B + 270 + 69)
    v = verify_read(read, *windows)
    assert v is not None
    assert v["sv_type"] == "deletion" and v["size"] == (B + 270) - (A + 260) - 1
    assert v["left"] == (K1, A + 260) and v["right"] == (K2, B + 270)
    assert v["inserted"] == "GATTACA"


def test_read_without_switch_is_rejected(windows):
    # a read of the repeat: it aligns whole in both windows, with no junction
    assert verify_read(REPEAT[100:250], *windows) is None
    # a read of plain reference in one window
    assert verify_read(seg(A - 70, A + 79), *windows) is None


def test_read_with_too_short_anchor_is_rejected(windows):
    read = seg(B + 250 - 19, B + 250) + seg(A + 251, A + 251 + 129)
    assert verify_read(read, *windows) is None


def test_read_outside_the_windows_is_rejected(windows):
    read = seg(4_000, 4_079) + seg(A + 251, A + 320)
    assert verify_read(read, *windows) is None


def test_unique_hits():
    expected = {"r1_L": ("chr1", 1_000, 1_080), "r2_L": ("chr1", 1_000, 1_080)}
    row = "{q}\tchr1\t100\t80\t0\t0\t1\t80\t{s}\t{e}\t1e-30\t{b}"
    lines = [
        row.format(q="r1_L", s=1_000, e=1_079, b=148),
        row.format(q="r1_L", s=7_000, e=7_040, b=60),     # weaker hit elsewhere
        row.format(q="r2_L", s=1_080, e=1_001, b=148),    # reverse strand at the place
        row.format(q="r2_L", s=5_000, e=5_079, b=146),    # as good elsewhere: a repeat
    ]
    assert unique_hits(lines, expected) == {"r1_L"}


@pytest.mark.skipif(shutil.which("blastn") is None, reason="BLAST not installed")
def test_blast_unique(tmp_path, windows):
    ref = tmp_path / "ref.fasta"
    ref.write_text(f">chr1\n{REF}\n")
    subprocess.run(["makeblastdb", "-in", str(ref), "-dbtype", "nucl"], check=True,
                   capture_output=True)
    parts = {}
    for name, read in (("dup", DUP_READ), ("rep", REPEAT_READ)):
        v = verify_read(read, *windows)
        assert v is not None
        parts |= {f"{name}_{n}": p for n, p in zip("LR", v["parts"])}
    # the left part of the repeat read hits both copies equally: not placed uniquely
    assert blast_unique(parts, str(ref)) == {"dup_L", "dup_R", "rep_R"}


# ---------------------------------------------------------------------------
# Joining rule of ardu junctions
# ---------------------------------------------------------------------------

def _evidence(verified=None, junction_reads=0, contig=None, split=None):
    from ardu.cli.junctions import _pair_evidence
    windows = {
        K1: {"region": ("chr1", A - 300, A + 300), "predicted": A, "clips": [(A + 251, "L")],
             "splits": split or {}, "pairs": {}},
        K2: {"region": ("chr1", B - 300, B + 300), "predicted": B, "clips": [(B + 250, "R")],
             "splits": {}, "pairs": {}},
    }
    ev, _ = _pair_evidence("s1", "ace-1", 1, 2, windows, {}, {("ace-1", 1, 2): junction_reads},
                           None, None, "auto", 2, verified, contig)
    return ev


def _verified(windows, unique, n=2):
    v = verify_read(DUP_READ, *windows)
    return {f"r{i}": {**v, "unique": unique} for i in range(n)}


def test_junction_reads_alone_do_not_join():
    ev = _evidence(junction_reads=2_000)
    assert not ev["joined"] and ev["support"] == 0 and ev["junction_reads"] == 2_000


def test_unique_verified_reads_join(windows):
    ev = _evidence(_verified(windows, True))
    assert ev["joined"] and ev["support"] == 2 and ev["refined_by"] == "junction_reads"
    assert ev["sv_type"] == "duplication"
    assert (ev["bkp1_refined"], ev["bkp2_refined"]) == (A + 251, B + 250)
    assert ev["junction_reads_verified"] == 2 and ev["junction_reads_unique"] == 2


def test_verified_reads_in_repeats_do_not_join(windows):
    ev = _evidence(_verified(windows, False, n=50))
    assert not ev["joined"] and ev["junction_reads_verified"] == 50
    assert ev["junction_reads_unique"] == 0


def test_verified_contig_joins(windows):
    contig = verify_read(DUP_READ, *windows)
    ev = _evidence(_verified(windows, False), contig=contig)
    assert ev["joined"] and ev["refined_by"] == "junction_contig"
    assert ev["sv_type"] == "duplication"


def test_split_read_not_counted_twice(windows):
    split = {("r0", True): (A + 251, "L", [("chr1", B + 250, "R", (80, 80))], DUP_READ)}
    ev = _evidence(_verified(windows, True, n=1), split=split)
    assert ev["split_reads"] == 1 and ev["support"] == 1 and not ev["joined"]
