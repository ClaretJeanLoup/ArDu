import argparse
import os

import numpy as np
import pandas as pd

from ardu.cli import structures as st


def _jx(rows):
    return pd.DataFrame(rows, columns=["bam", "chrom", "sv_type", "start", "end", "support"])


def test_merge_junctions_by_both_ends_and_type():
    df = _jx([
        ("a", "c", "duplication", 1000, 5000, 5),
        ("b", "c", "duplication", 1020, 4970, 3),      # same junction within 50 bp
        ("c", "c", "duplication", 1000, 6000, 4),      # other end differs
        ("d", "c", "deletion", 1000, 5000, 2),         # same ends, other type
    ])
    merged, ids = st.merge_junctions(df, 50)
    assert len(merged) == 3
    assert ids[0] == ids[1] and len({ids[0], ids[2], ids[3]}) == 3
    j = merged.set_index("junction").loc[ids[0]]
    assert j["n_samples"] == 2 and j["spread"] == 30 and j["support"] == 8


def test_fixed_segments_merge_close_ends():
    merged = pd.DataFrame({"chrom": "c", "start": [1000, 1030, 3000], "end": [5000, 5000, 4000]})
    seg = st.fixed_segments(merged, 50, 500)
    assert seg["start"].tolist() == [500, 1000, 3000, 4000, 5000]      # 1030 merged into 1000
    assert seg["end"].tolist() == [1000, 3000, 4000, 5000, 5500]
    assert seg["segment"].tolist() == ["flank_left", "seg1", "seg2", "seg3", "flank_right"]


def test_call_structures_junctions_depth_none_unassigned():
    cols = ["flank_left", "seg1", "seg2", "flank_right"]
    depths = pd.DataFrame([
        [1, 3, 2, 1],        # s1: junction set A
        [1, 2, 1.5, 1],      # s2: no junction, same shape as s1 at a lower level
        [1, 1.05, 0.98, 1],  # s3: flat
        [1, 1, 3, 1],        # s4: other shape, no junction
        [1, 2, 2, 1],        # s5: junction set B
    ], index=["s1", "s2", "s3", "s4", "s5"], columns=cols)
    sets = {"s1": ("J1", "J2"), "s5": ("J3",)}
    shape = st.shapes(depths, 0.3)
    calls = st.call_structures(sets, shape, depths, np.ones(2), 0.3, 0.25).set_index("sample")
    assert calls.loc["s1", "evidence"] == "junctions"
    assert calls.loc["s2", "structure"] == calls.loc["s1", "structure"]
    assert calls.loc["s2", "evidence"] == "depth"
    assert calls.loc["s3", "structure"] == "none"
    assert calls.loc["s4", "structure"] == "unassigned"
    assert calls.loc["s5", "structure"] != calls.loc["s1", "structure"]


def test_run_on_synthetic_bams(synthetic, tmp_path):
    # two copies of the synthetic bam: s1 has the junction joined, s2 does not
    bams = []
    for name in ("s1", "s2"):
        b = tmp_path / f"{name}.bam"
        os.symlink(synthetic["bam"], b)
        os.symlink(str(synthetic["bam"]) + ".bai", str(b) + ".bai")
        bams.append(str(b))
    (tmp_path / "bams.txt").write_text("\n".join(bams) + "\n")
    summary = pd.DataFrame([{
        "bam": "s1", "locus": "dup", "pair": "1-2", "chrom": "chr1",
        "bkp1_predicted": 5000, "bkp2_predicted": 7000, "bkp1_refined": 5001, "bkp2_refined": 7000,
        "joined": True, "support": 20, "sv_type": "duplication", "split_reads": 20,
    }])
    summary.to_csv(tmp_path / "x_junction_summary.tsv", sep="\t", index=False)
    args = argparse.Namespace(
        bam=str(tmp_path / "bams.txt"), junctions=str(tmp_path / "x_junction_summary.tsv"), locus="dup",
        output=str(tmp_path / "out"), tolerance=50, min_split=0, flank=3000, min_excess=0.3,
        max_distance=0.25, loci=None, mutation=None, threads=1, coverage=None)
    st.run(args)
    calls = pd.read_csv(tmp_path / "out_structures.tsv", sep="\t").set_index("sample")
    depths = pd.read_csv(tmp_path / "out_segment_depths.tsv", sep="\t", index_col=0)
    assert calls.loc["s1", "structure"] == "S1" and calls.loc["s1", "evidence"] == "junctions"
    assert calls.loc["s2", "structure"] == "S1" and calls.loc["s2", "evidence"] == "depth"
    assert abs(depths.loc["s1", "seg1"] - 2) < 0.15
    assert os.path.exists(tmp_path / "out_structures.png")


def test_run_with_coverage_normaliser(synthetic, tmp_path):
    b = tmp_path / "s1.bam"
    os.symlink(synthetic["bam"], b)
    os.symlink(str(synthetic["bam"]) + ".bai", str(b) + ".bai")
    (tmp_path / "bams.txt").write_text(f"{b}\n")
    pd.DataFrame([{"bam": "s1", "locus": "dup", "chrom": "chr1", "bkp1_predicted": 5000, "bkp2_predicted": 7000,
                   "bkp1_refined": 5001, "bkp2_refined": 7000, "joined": True, "support": 20,
                   "sv_type": "duplication", "split_reads": 20}]).to_csv(tmp_path / "j.tsv", sep="\t", index=False)
    # normaliser at half the real 20x: depths come out twice those relative to the flanks
    (tmp_path / "cov.tsv").write_text(
        "# Format: uDoC;sdDoC;medDoC;CovBases;PctMinCov;RCN\n"
        "# Normalisation: 500 regions from w.bed, pooled as norm500\n"
        f"locus\t{b}\n"
        "norm500\t10;1;10.0;1000;100;1.0\n")
    args = argparse.Namespace(
        bam=str(tmp_path / "bams.txt"), junctions=str(tmp_path / "j.tsv"), locus="dup",
        output=str(tmp_path / "out"), tolerance=50, min_split=0, flank=3000, min_excess=0.3,
        max_distance=0.25, loci=None, mutation=None, threads=1, coverage=str(tmp_path / "cov.tsv"))
    st.run(args)
    d = pd.read_csv(tmp_path / "out_segment_depths.tsv", sep="\t", index_col=0)
    calls = pd.read_csv(tmp_path / "out_structures.tsv", sep="\t").set_index("sample")
    assert abs(d.loc["s1", "seg1"] - 4) < 0.3 and abs(d.loc["s1", "flank_left"] - 2) < 0.15
    assert calls.loc["s1", "flank_left"] > 1.8          # flanks away from 1 are reported
