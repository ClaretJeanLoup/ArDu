"""Tests of ``ardu coverage --resume``: a run interrupted or with failed bams, once resumed,
writes the same tables as an uninterrupted run."""
from __future__ import annotations

import glob
import os
import shutil
import subprocess
import sys

import pytest

NAMES = ("s1", "s2", "s3", "s4")


@pytest.fixture
def bams(synthetic, tmp_path):
    """Four copies of the synthetic bam, and a list of them."""
    d = tmp_path / "bams"
    d.mkdir()
    for name in NAMES:
        shutil.copy(synthetic["bam"], d / f"{name}.bam")
        shutil.copy(str(synthetic["bam"]) + ".bai", d / f"{name}.bam.bai")
    return d


def _list(bams, path, names=NAMES):
    path.write_text("".join(f"{bams / n}.bam\n" for n in names))
    return path


def _coverage(synthetic, cwd, bamlist, *extra, check=True):
    cwd.mkdir(exist_ok=True)
    cmd = [sys.executable, "-m", "ardu", "coverage", "-b", str(bamlist),
           "-r", str(synthetic["regions"]), "-o", "test", *extra]
    if "--norm-random" not in extra:
        cmd += ["-n", "norm"]
    out = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if check:
        assert out.returncode == 0, out.stderr
    runs = sorted(glob.glob(os.path.join(cwd, "ArDuRun-test-*")))
    return out, runs[-1] if runs else None


def _tables(run_dir):
    """The final tables, without the lines that change with the date and run time."""
    out = {}
    for suffix in ("coverage", "region_qc", "breakpoints", "norm_windows"):
        path = glob.glob(os.path.join(run_dir, f"test_{suffix}.*"))
        if path:
            out[suffix] = [l for l in open(path[0])
                           if not l.startswith(("# Generated on", "# Run time"))]
    return out


EXTRA = ("--plot", "png", "--plot-force", "--breakpoint", "ruptures", "--min-cov", "5")


def test_resume_after_interruption_gives_the_same_tables(synthetic, bams, tmp_path):
    full = _list(bams, tmp_path / "all.txt")
    _, ref = _coverage(synthetic, tmp_path / "ref", full, *EXTRA)

    # a run stopped after two bams leaves their checkpoints
    _, run = _coverage(synthetic, tmp_path / "cut", _list(bams, tmp_path / "two.txt", NAMES[:2]), *EXTRA)
    assert sorted(os.listdir(os.path.join(run, "checkpoints"))) == ["s1.pkl", "s2.pkl"]

    # s1 is no longer readable: a resume must take it from its checkpoint, not from the bam
    os.rename(bams / "s1.bam", bams / "s1.moved")
    out, _ = _coverage(synthetic, tmp_path / "cut", full, *EXTRA, "--resume", run)
    assert "2 bams already done, 2 to process" in out.stdout
    assert _tables(run) == _tables(ref)
    assert "breakpoints" in _tables(ref)


def test_failed_bams_are_listed_and_retried(synthetic, bams, tmp_path):
    full = _list(bams, tmp_path / "all.txt")
    _, ref = _coverage(synthetic, tmp_path / "ref", full)

    os.rename(bams / "s3.bam", bams / "s3.moved")
    out, run = _coverage(synthetic, tmp_path / "cut", full)
    failed = os.path.join(run, "test_failed_bams.txt")
    assert open(failed).read() == f"{bams / 's3.bam'}\n"
    assert "1 of 4 bams could not be read" in out.stdout
    assert "s3" not in open(os.path.join(run, "test_coverage.tsv")).read()

    os.rename(bams / "s3.moved", bams / "s3.bam")
    out, _ = _coverage(synthetic, tmp_path / "cut", full, "--resume", run)
    assert "3 bams already done, 1 to process" in out.stdout
    assert not os.path.exists(failed)
    assert _tables(run) == _tables(ref)


def test_parallel_run_writes_the_same_tables(synthetic, bams, tmp_path):
    full = _list(bams, tmp_path / "all.txt")
    _, serial = _coverage(synthetic, tmp_path / "serial", full, *EXTRA)
    _, parallel = _coverage(synthetic, tmp_path / "parallel", full, *EXTRA, "-t", "2")
    assert _tables(parallel) == _tables(serial)


def test_resume_reuses_the_random_windows(synthetic, bams, tmp_path):
    rand = ("--fasta", str(synthetic["fasta"]), "--norm-random", "12", "--norm-size", "500",
            "--norm-margin", "500", "--norm-chroms", "chr1")
    full = _list(bams, tmp_path / "all.txt")
    _, ref = _coverage(synthetic, tmp_path / "ref", full, *rand)
    _, run = _coverage(synthetic, tmp_path / "cut", _list(bams, tmp_path / "two.txt", NAMES[:2]), *rand)
    out, _ = _coverage(synthetic, tmp_path / "cut", full, *rand, "--resume", run)
    assert "Normalisation windows read from" in out.stdout
    assert _tables(run) == _tables(ref)


def test_resume_refused_when_options_differ(synthetic, bams, tmp_path):
    full = _list(bams, tmp_path / "all.txt")
    _, run = _coverage(synthetic, tmp_path / "cut", full)
    out, _ = _coverage(synthetic, tmp_path / "cut", full, "--min-mapq", "0", "--resume", run,
                       check=False)
    assert out.returncode != 0 and "min_mapq" in out.stderr

    # a changed region file is refused too, even under the same name
    regions = synthetic["regions"]
    saved = regions.read_text()
    try:
        regions.write_text(saved.replace("9001", "9002"))
        out, _ = _coverage(synthetic, tmp_path / "cut", full, "--resume", run, check=False)
        assert out.returncode != 0 and "region" in out.stderr
    finally:
        regions.write_text(saved)

    # the number of workers may change
    out, _ = _coverage(synthetic, tmp_path / "cut", full, "-t", "2", "--resume", run)
    assert "4 bams already done, 0 to process" in out.stdout


def test_resume_needs_a_run_folder(synthetic, bams, tmp_path):
    out, _ = _coverage(synthetic, tmp_path / "x", _list(bams, tmp_path / "all.txt"),
                       "--resume", str(tmp_path), check=False)
    assert out.returncode != 0 and "run_settings.json" in out.stderr
