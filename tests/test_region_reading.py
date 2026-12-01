"""Tests of the merged reading of regions: each region gets the depth it gets when read alone."""
from __future__ import annotations

import numpy as np
import pysam

from ardu.bam import depth_array, region_depths

# overlapping, nested, adjacent, 1 kb apart, far apart, past the contig end (20 kb),
# before its start, empty, and given out of order
REGIONS = [
    ("chr1", 9000, 10000), ("chr1", 1000, 4000), ("chr1", 3500, 5500), ("chr1", 4200, 4300),
    ("chr1", 5500, 6000), ("chr1", 7000, 7200), ("chr1", 12000, 12500), ("chr1", 19900, 20500),
    ("chr1", -50, 300), ("chr1", 21000, 21500), ("chr1", 6000, 6000),
]


def test_merged_reading_matches_single_reads(synthetic):
    with pysam.AlignmentFile(str(synthetic["bam"])) as bam:
        alone = [depth_array(bam, c, s, e) for c, s, e in REGIONS]
        for gap in (0, 1000, 5000):
            merged = region_depths(bam, REGIONS, gap)
            assert all(np.array_equal(a, m) for a, m in zip(alone, merged)), gap
        assert sum(a.sum() for a in alone) > 0


def test_merged_reading_makes_fewer_reads(synthetic, monkeypatch):
    import ardu.bam
    calls = []
    real = ardu.bam.depth_array
    monkeypatch.setattr(ardu.bam, "depth_array", lambda *a: calls.append(a[1:]) or real(*a))
    with pysam.AlignmentFile(str(synthetic["bam"])) as bam:
        region_depths(bam, REGIONS, 1000)
    # 1-6 kb and 7-7.2 kb are within 1 kb; 9-10, 12-12.5 and 19.9-20 kb stand apart;
    # the region before the start joins the first group, the one past the end the last
    assert calls == [("chr1", 0, 7200), ("chr1", 9000, 10000), ("chr1", 12000, 12500),
                     ("chr1", 19900, 20000)]
