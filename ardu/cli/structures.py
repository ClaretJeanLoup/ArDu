"""
``ardu structures`` — group samples by the structure of their duplications or deletions.

Junctions joined by ``ardu junctions`` are pooled across samples and merged
when both ends agree within a tolerance; each sample is described by the set of
junctions it carries, and each distinct set is a candidate structure. The
merged junction positions cut the locus into fixed segments, whose depth
relative to the flanks is measured in every bam; samples without a joined
junction are then assigned to the structure whose mean depth shape is closest.
"""

from __future__ import annotations

import os
import re
import sys

import numpy as np
import pandas as pd
import pysam

from ardu import bam as bam_utils


# ---------------------------------------------------------------------------
# Argparse registration
# ---------------------------------------------------------------------------

def register(subparsers) -> None:
    """Add the ``structures`` sub-command to *subparsers*."""
    parser = subparsers.add_parser(
        "structures",
        help="Group samples by their duplication or deletion structure.",
        description=(
            "ArDu structures — pool the junctions joined by ardu junctions, merge those "
            "with the same ends, group samples by their set of junctions, then assign the "
            "samples without junctions by the depth shape over the fixed segments."
        ),
    )
    parser.add_argument("-b", "--bam", required=True, help="File listing BAM paths, one per line.")
    parser.add_argument("-j", "--junctions", required=True,
                        help="Junction summary of ardu junctions (<prefix>_junction_summary.tsv).")
    parser.add_argument("-l", "--locus", required=True, help="Locus name, as in the junction summary.")
    parser.add_argument("-o", "--output", required=True, help="Output file prefix.")
    parser.add_argument("--tolerance", type=int, default=50,
                        help="Two junctions are merged when both their ends are this close (bp). Default=50.")
    parser.add_argument("--min-split", type=int, default=0,
                        help="Split reads a joined junction needs to be used. Default=0 (any joined junction).")
    parser.add_argument("--flank", type=int, default=10000,
                        help="Length of the flanks, outside the outermost junction ends, that depths "
                             "are compared with. Default=10000.")
    parser.add_argument("--min-excess", type=float, default=0.3,
                        help="A sample has an SV when some segment departs from the flanks by at least "
                             "this much (relative depth). Default=0.3.")
    parser.add_argument("--max-distance", type=float, default=0.25,
                        help="Largest shape distance (weighted RMS) at which a sample is assigned to a "
                             "structure by depth. Default=0.25.")
    parser.add_argument("--coverage", metavar="TSV",
                        help="Coverage file of ardu coverage on the same bams: segment depths are then "
                             "relative to the median depth of its normalisation locus (as the RCN), and "
                             "the flanks become a check instead of the reference.")
    parser.add_argument("--loci", metavar="BED", help="BED of the target gene, drawn on the figure.")
    parser.add_argument("--mutation", metavar="TSV", help="Positions to mark on the figure (chrom, pos, [name]).")
    parser.add_argument("-t", "--threads", type=int, default=1, help="Bams read in parallel. Default=1.")
    parser.set_defaults(func=run)


# ---------------------------------------------------------------------------
# Junctions
# ---------------------------------------------------------------------------

def read_junctions(path: str, locus: str, min_split: int = 0) -> pd.DataFrame:
    """Joined deletion and duplication junctions of *locus*, one row per sample and junction."""
    df = pd.read_csv(path, sep="\t")
    df = df[(df["locus"].astype(str) == locus)
            & (df["joined"].astype(str).str.lower() == "true")
            & (df["sv_type"].isin(["deletion", "duplication"]))].copy()
    if min_split:
        df = df[pd.to_numeric(df["split_reads"], errors="coerce").fillna(0) >= min_split]
    for k in (1, 2):
        df[f"pos{k}"] = pd.to_numeric(df[f"bkp{k}_refined"], errors="coerce").fillna(
            pd.to_numeric(df[f"bkp{k}_predicted"], errors="coerce"))
    df = df.dropna(subset=["pos1", "pos2"])
    lo, hi = df[["pos1", "pos2"]].min(axis=1), df[["pos1", "pos2"]].max(axis=1)
    df["start"], df["end"] = lo.astype(int), hi.astype(int)
    df["bam"] = df["bam"].astype(str).str.replace(r".*/|\.bam$", "", regex=True)
    return df[["bam", "chrom", "sv_type", "start", "end", "support"]].reset_index(drop=True)


def merge_junctions(df: pd.DataFrame, tolerance: int) -> tuple[pd.DataFrame, pd.Series]:
    """Merge junctions of the same type whose two ends are within *tolerance*.

    Returns the merged junctions (id, consensus ends, samples) and the junction id
    of every input row.
    """
    ids = pd.Series(index=df.index, dtype=object)
    groups: list[list[int]] = []
    for (chrom, sv), sub in df.groupby(["chrom", "sv_type"], sort=False):
        clusters: list[list[int]] = []
        for i in sub.sort_values(["start", "end"]).index:
            for c in clusters:
                ref = df.loc[c]
                if (abs(ref["start"].median() - df.at[i, "start"]) <= tolerance
                        and abs(ref["end"].median() - df.at[i, "end"]) <= tolerance):
                    c.append(i)
                    break
            else:
                clusters.append([i])
        groups.extend(clusters)
    # numbered by position, so the names stay stable when samples are added
    groups.sort(key=lambda c: (df.loc[c, "start"].median(), df.loc[c, "end"].median()))
    rows = []
    for n, c in enumerate(groups, 1):
        jid = f"J{n}"
        ids.loc[c] = jid
        sub = df.loc[c]
        rows.append({
            "junction": jid, "chrom": sub["chrom"].iloc[0], "sv_type": sub["sv_type"].iloc[0],
            "start": int(sub["start"].median()), "end": int(sub["end"].median()),
            "size": int(sub["end"].median() - sub["start"].median()),
            "spread": int(max(sub["start"].max() - sub["start"].min(), sub["end"].max() - sub["end"].min())),
            "n_samples": sub["bam"].nunique(),
            "support": int(pd.to_numeric(sub["support"], errors="coerce").fillna(0).sum()),
            "samples": ",".join(sorted(sub["bam"].unique())),
        })
    return pd.DataFrame(rows), ids


def fixed_segments(junctions: pd.DataFrame, tolerance: int, flank: int) -> pd.DataFrame:
    """Segments between the merged junction ends, with a flank on each side."""
    ends = sorted(set(junctions["start"]) | set(junctions["end"]))
    cuts: list[int] = []
    for p in ends:
        if cuts and p - cuts[-1] <= tolerance:
            continue
        cuts.append(int(p))
    bounds = [max(0, cuts[0] - flank)] + cuts + [cuts[-1] + flank]
    names = ["flank_left"] + [f"seg{i}" for i in range(1, len(cuts))] + ["flank_right"]
    chrom = junctions["chrom"].iloc[0]
    return pd.DataFrame({"segment": names, "chrom": chrom, "start": bounds[:-1], "end": bounds[1:]})


# ---------------------------------------------------------------------------
# Depth over the fixed segments
# ---------------------------------------------------------------------------

def segment_depths(bam_file: str, segments: pd.DataFrame) -> list[float]:
    """Median depth over the covered bases of each segment (zero-depth bases are mapping holes or repeats)."""
    meds = []
    with pysam.AlignmentFile(bam_file, "rb") as bam:
        for chrom, start, end in segments[["chrom", "start", "end"]].itertuples(index=False):
            depth = bam_utils.depth_array(bam, chrom, int(start), int(end))
            covered = depth[depth > 0]
            meds.append(float(np.median(covered)) if covered.size else float("nan"))
    return meds


def normaliser_depths(path: str) -> pd.Series:
    """Median depth of the normalisation locus of an ardu coverage file, per sample."""
    text = open(path).read()
    note = re.search(r"^# Normalisation: (.*)$", text, re.M)
    fields = re.search(r"^# Format: (.*)$", text, re.M).group(1).split(";")
    name = None
    if note:
        m = re.search(r"pooled as (\S+)", note.group(1)) or re.search(r"locus (\S+)", note.group(1))
        name = m.group(1) if m else None
    cov = pd.read_csv(path, sep="\t", comment="#", index_col=0)
    if name not in cov.index:
        sys.exit(f"Normalisation locus not found in {path}.")
    cov.columns = cov.columns.str.replace(r".*/|\.bam$", "", regex=True)
    return pd.to_numeric(cov.loc[name].str.split(";").str[fields.index("medDoC")], errors="coerce")


def _depths_worker(item):
    bam_file, segments = item
    try:
        return bam_file, segment_depths(bam_file, segments), None
    except Exception as exc:          # one unreadable bam must not stop the others
        return bam_file, None, str(exc)


# ---------------------------------------------------------------------------
# Structures
# ---------------------------------------------------------------------------

def shapes(depths: pd.DataFrame, min_excess: float) -> pd.DataFrame:
    """Departure from 1 (one copy per normal copy) of the inner segments, scaled to the largest one.

    The same structure can come in different copy numbers, so samples are compared on
    the shape of their profile, not its level. Rows below *min_excess* get NaN.
    """
    inner = depths.iloc[:, 1:-1] - 1
    peak = inner.abs().max(axis=1)
    out = inner.div(peak, axis=0)
    out[peak < min_excess] = np.nan
    return out


def shape_distance(a: np.ndarray, b: np.ndarray, weights: np.ndarray) -> float:
    ok = ~(np.isnan(a) | np.isnan(b))
    if not ok.any():
        return float("nan")
    return float(np.sqrt(np.sum(weights[ok] * (a[ok] - b[ok]) ** 2) / np.sum(weights[ok])))


def call_structures(sample_sets: dict[str, tuple], shape: pd.DataFrame, depths: pd.DataFrame,
                    weights: np.ndarray, min_excess: float, max_distance: float) -> pd.DataFrame:
    """One row per sample: structure from its junction set, else from the closest depth shape."""
    sets = pd.Series(sample_sets, dtype=object)
    counts = sets.value_counts()
    names = {s: f"S{i}" for i, s in enumerate(counts.index, 1)}       # S1 = most frequent set
    means = {}
    for s, name in names.items():
        members = [m for m in sets[sets == s].index if m in shape.index]
        if members:
            means[name] = shape.loc[members].mean(axis=0, skipna=True).to_numpy()
    rows = []
    for sample in depths.index:
        peak = float((depths.loc[sample].iloc[1:-1] - 1).abs().max())
        row = {"sample": sample, "max_departure": round(peak, 2)}
        vec = shape.loc[sample].to_numpy() if sample in shape.index else None
        dist = {n: shape_distance(vec, m, weights) for n, m in means.items()} if vec is not None else {}
        dist = {n: d for n, d in dist.items() if not np.isnan(d)}
        closest = min(dist, key=dist.get) if dist else None
        if sample in sets.index:
            name = names[sets[sample]]
            row.update(structure=name, evidence="junctions", junctions="+".join(sets[sample]),
                       distance=round(dist.get(name, np.nan), 3), closest_by_depth=closest)
        elif np.isnan(peak) or peak < min_excess:
            row.update(structure="none", evidence="depth", junctions="", distance=np.nan, closest_by_depth=None)
        elif closest is not None and dist[closest] <= max_distance:
            row.update(structure=closest, evidence="depth", junctions="",
                       distance=round(dist[closest], 3), closest_by_depth=closest)
        else:
            row.update(structure="unassigned", evidence="depth", junctions="",
                       distance=round(dist[closest], 3) if closest else np.nan, closest_by_depth=closest)
        rows.append(row)
    out = pd.DataFrame(rows)
    out["n_samples_with_set"] = out["structure"].map(
        {names[s]: int(c) for s, c in counts.items()}).astype("Int64")
    return out


# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------

def plot_structures(calls: pd.DataFrame, depths: pd.DataFrame, segments: pd.DataFrame,
                    junctions: pd.DataFrame, output: str, target=None, marks=None) -> None:
    """One panel per structure: the depth profile of every member over the fixed segments."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    order = [s for s in calls["structure"].value_counts().index if s not in ("none",)]
    if not order:
        return
    fig, axes = plt.subplots(len(order), 1, figsize=(12, 2.2 * len(order) + 0.6), sharex=True, squeeze=False)
    xs = np.r_[segments["start"].to_numpy(), segments["end"].iloc[-1]] / 1e6
    for ax, s in zip(axes[:, 0], order):
        sub = calls[calls["structure"] == s]
        ymax = 2.0
        for ev, colour in (("depth", "#999999"), ("junctions", "#d62728")):
            for sample in sub.loc[sub["evidence"] == ev, "sample"]:
                y = depths.loc[sample].to_numpy()
                ax.stairs(y, xs, color=colour, alpha=0.5, lw=0.8)
                ymax = max(ymax, np.nanmax(y))
        if s.startswith("S"):
            for _, j in junctions[junctions["junction"].isin(
                    set("+".join(sub["junctions"]).split("+")) - {""})].iterrows():
                ax.axvspan(j["start"] / 1e6, j["end"] / 1e6, color="#1f78b4" if j["sv_type"] == "duplication"
                           else "#ff7f00", alpha=0.08)
        if target is not None:
            for _, t in target.iterrows():
                ax.axvspan(t["start"] / 1e6, t["end"] / 1e6, color="#7b3294", alpha=0.6, ymax=0.04)
        for pos, name in (marks or []):
            ax.axvline(pos / 1e6, color="black", lw=0.6, ls=":")
        n_j, n_d = (sub["evidence"] == "junctions").sum(), (sub["evidence"] == "depth").sum()
        sets = sub.loc[sub["evidence"] == "junctions", "junctions"].iloc[0] if n_j else ""
        ax.set_title(f"{s}: {n_j} samples with junctions {sets}, {n_d} by depth", fontsize=9, loc="left")
        ax.set_ylim(0, min(ymax * 1.05, 12))
        ax.set_ylabel("relative depth", fontsize=8)
        ax.axhline(1, color="black", lw=0.4)
    axes[-1, 0].set_xlabel(f"{segments['chrom'].iloc[0]} (Mb)")
    fig.tight_layout()
    fig.savefig(output, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def run(args) -> None:
    """Entry point for ``ardu structures``."""
    for f in (args.bam, args.junctions):
        if not os.path.exists(f):
            sys.exit(f"Not found: {f}")
    with open(args.bam) as fh:
        bams = [l.strip() for l in fh if l.strip()]
    names = {os.path.basename(b).removesuffix(".bam"): b for b in bams}

    jx = read_junctions(args.junctions, args.locus, args.min_split)
    if jx.empty:
        sys.exit(f"No joined deletion or duplication junction for {args.locus} in {args.junctions}.")
    jx = jx[jx["bam"].isin(names)]
    if jx["chrom"].nunique() > 1:
        sys.exit("The junctions of the locus are on more than one chromosome.")
    merged, ids = merge_junctions(jx, args.tolerance)
    jx["junction"] = ids
    sample_sets = {s: tuple(sorted(set(g["junction"]), key=lambda x: int(x[1:])))
                   for s, g in jx.groupby("bam")}
    segments = fixed_segments(merged, args.tolerance, args.flank)
    print(f"{len(merged)} junctions in {len(sample_sets)} samples, "
          f"{len(set(sample_sets.values()))} junction sets, {len(segments) - 2} fixed segments")

    items = [(b, segments) for b in bams]
    if args.threads > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=args.threads) as ex:
            results = list(ex.map(_depths_worker, items))
    else:
        results = [_depths_worker(i) for i in items]
    failed = [(b, e) for b, d, e in results if d is None]
    for b, e in failed:
        print(f"ERROR reading {b}: {e}")
    raw = pd.DataFrame({os.path.basename(b).removesuffix(".bam"): d for b, d, _ in results if d is not None},
                       index=segments["segment"]).T
    if args.coverage:
        norm = normaliser_depths(args.coverage).reindex(raw.index)
        missing = norm[norm.isna() | (norm == 0)].index.tolist()
        if missing:
            print(f"No normaliser depth for {len(missing)} samples, left out: {', '.join(missing)}")
        depths = raw.div(norm, axis=0).drop(index=missing)
        reference = "normalisation locus of " + os.path.basename(args.coverage)
    else:
        depths = raw.div(raw[["flank_left", "flank_right"]].mean(axis=1), axis=0)
        reference = "mean of the two flanks"
    print(f"Segment depths relative to the {reference}")
    lengths = (segments["end"] - segments["start"]).to_numpy()[1:-1]
    weights = np.minimum(lengths, 20_000) / 20_000          # short segments are noisier
    shape = shapes(depths, args.min_excess)
    calls = call_structures(sample_sets, shape, depths, weights, args.min_excess, args.max_distance)
    # with the normaliser, flanks away from 1 point to a CNV beyond the junctions or a local depth bias
    calls["flank_left"] = calls["sample"].map(depths["flank_left"]).round(2)
    calls["flank_right"] = calls["sample"].map(depths["flank_right"]).round(2)

    merged.to_csv(f"{args.output}_junctions.tsv", sep="\t", index=False)
    segments.to_csv(f"{args.output}_fixed_segments.tsv", sep="\t", index=False)
    depths.round(3).rename_axis("sample").to_csv(f"{args.output}_segment_depths.tsv", sep="\t")
    calls.to_csv(f"{args.output}_structures.tsv", sep="\t", index=False, na_rep="NA")
    target = None
    if args.loci:
        t = pd.read_csv(args.loci, sep="\t", header=None, usecols=[0, 1, 2, 3], names=["chrom", "start", "end", "name"])
        target = t[t["name"] == args.locus]
    marks = []
    if args.mutation:
        for line in open(args.mutation):
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2 and p[1].isdigit():
                marks.append((int(p[1]), p[2] if len(p) > 2 else ""))
    plot_structures(calls, depths, segments, merged, f"{args.output}_structures.png", target, marks)
    print(calls["structure"].value_counts().to_string())
    if failed:
        print(f"Warning: {len(failed)} bams could not be read.")
    print(f"Outputs: {args.output}_structures.tsv, _junctions.tsv, _fixed_segments.tsv, "
          f"_segment_depths.tsv, _structures.png")
