"""
``ardu junctions`` — extract softclips, find junction reads via Aho-Corasick,
detect bridging pairs, run BLAST, and produce insert-size / softclip plots.

Corresponds to JunctionSequenceBySoftclip-Finder.py, refactored as a
subcommand with a ``register()`` / ``run()`` interface.
"""

from __future__ import annotations

import itertools
import math
import os
import re
import hashlib
import subprocess
from collections import Counter

import matplotlib
import matplotlib.colors
import matplotlib.lines
import matplotlib.patches
import matplotlib.pyplot as plt
import matplotlib.ticker
import matplotlib.transforms
import numpy as np
import pandas as pd
import pysam

matplotlib.use("Agg")

from ardu import bam as bam_utils
from ardu.bam import passes_read_filters, read_pair_info
from ardu.junction_align import (
    EXPECTED,
    align_junction,
    expected_junction,
    mafft_available,
    microhomology_split,
)
from ardu.junction_verify import blast_unique, build_window, junction_ends, verify_read
from ardu.junctionlib import (
    build_softclip_automaton,
    find_reads_with_multiple_softclips_aho,
    write_junction_reads_fasta,
    write_junction_reads_fastq,
)


# ---------------------------------------------------------------------------
# Argparse registration
# ---------------------------------------------------------------------------

def register(subparsers) -> None:
    """Add the ``junctions`` sub-command to *subparsers*."""
    parser = subparsers.add_parser(
        "junctions",
        help=(
            "Softclip extraction, junction-read detection, bridging pairs, "
            "BLAST, insert-size and softclip plots."
        ),
        description=(
            "ArDu junctions — full junction-evidence pipeline: softclip "
            "extraction, Aho-Corasick junction search, bridging read detection, "
            "optional BLAST, and diagnostic plots."
        ),
    )

    parser.add_argument("-b", "--bam_list", required=True,
                        help="File listing BAM paths, one per line.")
    parser.add_argument("-i", "--input", required=True,
                        help="Breakpoints TSV as produced by ``ardu coverage``.")
    parser.add_argument("-o", "--output", required=True,
                        help="Output file prefix.")
    parser.add_argument("-s", "--size", type=int, default=30,
                        help="Minimum soft-clip length to extract. Default=30.")
    parser.add_argument("-e", "--extension", type=int, default=30,
                        help="bp to extend around each breakpoint position. Default=30.")
    parser.add_argument("--blast", metavar="REFERENCE",
                        help="Reference genome FASTA; triggers BLAST run + filtering.")
    parser.add_argument("--pairs", nargs="+", metavar="N-M",
                        help="Allowed breakpoint pairs, e.g. --pairs 1-2 3-4")
    parser.add_argument("--junction", action="store_true",
                        help="Run Aho-Corasick junction-read search.")
    parser.add_argument("--junction-fastq", action="store_true",
                        help="Write junction reads as FASTQ (default: FASTA).")
    parser.add_argument("--plot-insert", action="store_true",
                        help="Plot insert-size distributions.")
    parser.add_argument("--sv-type", choices=["auto", "deletion", "duplication"],
                        default="auto",
                        help="SV type used for the expected insert of bridging pairs. "
                             "auto picks the type the pair orientations support "
                             "(FR: deletion, RF: tandem duplication), which assumes "
                             "the SV is longer than the library insert. Default=auto.")
    parser.add_argument("--plot-softclip", action="store_true",
                        help="Plot softclip position distributions.")
    parser.add_argument("--plot-evidence", action="store_true",
                        help="Plot, per sample and breakpoint pair, the softclips at both "
                             "breakpoints and the bridging pair inserts, with the evidence "
                             "summary in the title. With --junction and MAFFT installed, "
                             "also align the junction and split reads and add their "
                             "consensus around the junction.")
    parser.add_argument("--max-align-reads", type=int, default=200,
                        help="Reads aligned with MAFFT per breakpoint pair: all split reads first, then "
                             "junction reads, up to this number (a fixed subset above it). Repeat-rich "
                             "breakpoints can gather thousands of reads, and MAFFT time grows much faster "
                             "than their number. 0 aligns them all. Default=200.")
    parser.add_argument("--min-support", type=int, default=2,
                        help="Split reads, bridging pairs and verified junction reads needed "
                             "to join two breakpoints and call an SV. A junction read counts "
                             "only when its two parts align at the two breakpoints, switching "
                             "from one to the other, and (with --blast) each part is placed "
                             "there uniquely in the genome; the other junction reads, which "
                             "repeats at the breakpoints give in thousands, are reported but "
                             "not counted. Without split reads or bridging pairs, a pair is also "
                             "joined when the consensus of its verified junction reads passes "
                             "the same check (needs MAFFT). Default=2.")
    parser.add_argument("--segment-flank", type=int, default=10_000,
                        help="Length of the flanks, outside the first and last breakpoints, "
                             "that segment depths are compared with. Default=10000.")
    parser.add_argument("--reference", metavar="FASTA",
                        help="Indexed reference FASTA, used for the expected junction "
                             "sequence and microhomology. Defaults to the --blast reference.")
    parser.add_argument("--report", action="store_true",
                        help="Write one PDF per sample and locus, one kind of evidence per "
                             "page for every joined pair: structure, softclips, insert sizes, "
                             "junction read alignment and junction consensus (the last two "
                             "with --junction and MAFFT installed).")
    parser.add_argument("--loci", metavar="BED",
                        help="BED of the target genes (chrom, start, end, name), as in ardu "
                             "coverage: the rows named after the locus are drawn on the "
                             "structure figure (--plot-evidence and --report).")
    parser.add_argument("--gff", metavar="GFF",
                        help="gff3 or gtf (gzipped or not) whose genes are drawn under the "
                             "structure figure, the one named after the locus as target.")
    parser.add_argument("--gff-feature", default="CDS", metavar="TYPE",
                        help="Feature drawn as boxes on each gene of --gff (CDS, exon, or gene "
                             "for the whole span). Default=CDS.")
    parser.add_argument("--gff-label", choices=["name", "product"], default="name",
                        help="Label of the --gff genes: their name (falls back to the ID) or "
                             "the product of their CDS. Default=name.")
    parser.add_argument("--chrom-map", metavar="FILE",
                        help="Two columns: chromosome name in --gff, name in the bams.")
    parser.add_argument("--mutation", metavar="TSV",
                        help="Positions to mark on the structure figure: chromosome, position, "
                             "[name], as in ardu coverage --mutation.")
    parser.add_argument("--plot-mode",
                        choices=["per-bam", "pooled", "both"],
                        default="per-bam",
                        help="Plotting mode. Default=per-bam.")

    parser.set_defaults(func=run)


# ---------------------------------------------------------------------------
# Shared helpers
# ---------------------------------------------------------------------------

def _extract_breakpoint_from_qseqid(qseqid: str) -> int | None:
    match = re.search(r"_(\d+)_", qseqid)
    return int(match.group(1)) if match else None


def _parse_allowed_pairs(pairs_arg: list[str] | None) -> set[tuple[int, int]] | None:
    """Parse ``["1-2", "3-4"]`` into a set of both-direction int tuples."""
    if not pairs_arg:
        return None
    allowed: set[tuple[int, int]] = set()
    for token in pairs_arg:
        token = token.strip()
        if not token or "-" not in token:
            raise ValueError(f"Invalid --pairs value '{token}'. Use e.g. --pairs 1-2 3-4")
        i, j = map(int, token.split("-", 1))
        allowed.add((i, j))
        allowed.add((j, i))
    return allowed


def _canonical_pair_key(a: int, b: int) -> tuple[int, int]:
    return tuple(sorted((a, b)))  # type: ignore[return-value]


def _filter_blast_hits(
    blast_output: str,
    breakpoints_df: pd.DataFrame,
    extension: int,
    filtered_output: str,
    allowed_pairs: set[tuple[int, int]] | None,
) -> None:
    regions_by_bkp: dict[int, tuple] = {}
    for _, row in breakpoints_df.iterrows():
        regions_by_bkp[row["breakpoint_number"]] = (
            row["chromosome"],
            row["position"] - extension,
            row["position"] + extension,
        )

    cols = ["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
            "qstart", "qend", "sstart", "send", "evalue", "bitscore"]
    blast_df = pd.read_csv(blast_output, sep="\t", names=cols)

    filtered_hits = []
    for _, row in blast_df.iterrows():
        source_bkp = _extract_breakpoint_from_qseqid(str(row["qseqid"]))
        if source_bkp is None:
            continue
        sstart = min(row["sstart"], row["send"])
        send = max(row["sstart"], row["send"])
        sseqid = str(row["sseqid"])
        for target_bkp, (chrom, start, end) in regions_by_bkp.items():
            if target_bkp == source_bkp:
                continue
            if allowed_pairs is not None and (source_bkp, target_bkp) not in allowed_pairs:
                continue
            if sseqid == chrom and not (send < start or sstart > end):
                filtered_hits.append(row)
                break

    pd.DataFrame(filtered_hits).to_csv(filtered_output, sep="\t", index=False, header=False)
    print(f"Filtered BLAST results saved to {filtered_output}")


def _ensure_blast_db(reference: str) -> None:
    """Build the BLAST database of *reference* unless it exists (single or multi-volume)."""
    if not any(os.path.exists(f"{reference}{ext}") for ext in (".nhr", ".00.nhr", ".ndb")):
        print("Creating BLAST database...")
        subprocess.run(["makeblastdb", "-in", reference, "-dbtype", "nucl"], check=True)


def _run_blast(query_fasta: str, reference: str, blast_output: str) -> None:
    _ensure_blast_db(reference)
    print("Running BLAST...")
    subprocess.run(
        ["blastn", "-query", query_fasta, "-db", reference,
         "-out", blast_output, "-outfmt", "6"],
        check=True,
    )
    print(f"BLAST results saved in {blast_output}")


def _extract_softclips(
    bam_file: str,
    region: tuple,
    min_clip: int,
    fasta_output: str,
    tsv_output: str,
    breakpoint: int,
    window: dict,
) -> None:
    """Extract the softclips of the reads in *region* into *window*.

    Also writes to the shared FASTA / TSV outputs. *window* collects
    ``seqs`` (clip sequences), ``clips`` (``(position, side)``, side ``L`` for
    a left clip at the first aligned base, ``R`` for a right clip at the last
    one), ``pairs`` (``{read_name: (read_start, PairInfo)}``) and ``splits``
    (split reads, see :func:`_split_read`).
    """
    def _has_valid_cigar(read) -> bool:
        return read.cigar is not None and len(read.cigar) > 0

    with pysam.AlignmentFile(bam_file, "rb") as bam, \
         open(fasta_output, "a") as fasta_out, \
         open(tsv_output, "a") as tsv_out:

        for read in bam.fetch(region[0], region[1], region[2]):
            if read.query_sequence is None or not _has_valid_cigar(read):
                continue

            mapping_position = read.reference_start + 1
            chrom = read.reference_name
            cigar = read.cigarstring
            mate_position = (
                read.next_reference_start + 1
                if not read.mate_is_unmapped
                else None
            )
            pair = read_pair_info(read)
            if pair is not None:
                window["pairs"][read.query_name] = (read.reference_start, pair)
            insert_size = pair.insert if pair is not None else None
            split = _split_read(read)
            if split is not None:
                window["splits"][(read.query_name, read.is_read1)] = split

            # LEFT softclip
            if read.cigar[0][0] == 4 and read.cigar[0][1] >= min_clip:
                left_clip = read.query_sequence[: read.cigar[0][1]]
                window["seqs"].append(left_clip)
                fasta_out.write(
                    f">{chrom}:{mapping_position}_{read.query_name}_{breakpoint}_L\n"
                    f"{left_clip}\n"
                )
                tsv_out.write(
                    f"{bam_file}\t{read.query_name}\t{mapping_position}\t"
                    f"{mapping_position}\tleftmost_clip\t{cigar}\t{mate_position}\t"
                    f"{insert_size}\t{region}\t{breakpoint}\n"
                )
                window["clips"].append((mapping_position, "L"))

            # RIGHT softclip
            if read.cigar[-1][0] == 4 and read.cigar[-1][1] >= min_clip:
                right_clip = read.query_sequence[-read.cigar[-1][1]:]
                clip_position = read.reference_end
                window["seqs"].append(right_clip)
                fasta_out.write(
                    f">{chrom}:{clip_position}_{read.query_name}_{breakpoint}_R\n"
                    f"{right_clip}\n"
                )
                tsv_out.write(
                    f"{bam_file}\t{read.query_name}\t{mapping_position}\t"
                    f"{clip_position}\trightmost_clip\t{cigar}\t{mate_position}\t"
                    f"{insert_size}\t{region}\t{breakpoint}\n"
                )
                window["clips"].append((clip_position, "R"))


# ---------------------------------------------------------------------------
# Split reads and junction geometry
# ---------------------------------------------------------------------------

_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def _clipped_end(start: int, cigar: str) -> tuple[int, str] | None:
    """``(position, side)`` of the clipped end of an alignment starting at
    1-based *start*: the first aligned base for a left clip (``L``), the last
    one for a right clip (``R``). The longer clip wins; ``None`` if unclipped.
    """
    ops = [(int(n), op) for n, op in _CIGAR_RE.findall(cigar)]
    lead = trail = 0
    for n, op in ops:
        if op not in "SH":
            break
        lead += n
    for n, op in reversed(ops):
        if op not in "SH":
            break
        trail += n
    if lead == trail == 0:
        return None
    if lead >= trail:
        return start, "L"
    return start + sum(n for n, op in ops if op in "MDN=X") - 1, "R"


def _soft_clip_length(cigartuples) -> int:
    """Soft-clipped bases at the start of *cigartuples*, past any hard clip."""
    n = 0
    for op, length in cigartuples:
        if op == 5:
            continue
        if op != 4:
            break
        n += length
    return n


def _split_read(read) -> tuple | None:
    """Junction ends of a split read: ``(position, side, [(chrom, position, side,
    offsets), ...], sequence)`` for the primary alignment and each supplementary
    alignment of its SA tag. *offsets* is ``(left_end, right_start)``, the
    index in the read where its left part ends and its right part starts (the
    bases in between were inserted), or ``None`` when the two parts are on
    different strands.
    """
    if (read.is_supplementary or not read.has_tag("SA")
            or not passes_read_filters(read)):
        return None
    here = _clipped_end(read.reference_start + 1, read.cigarstring)
    if here is None:
        return None
    others = []
    for entry in read.get_tag("SA").rstrip(";").split(";"):
        chrom, pos, strand, cigar, mapq, _nm = entry.split(",")
        end = _clipped_end(int(pos), cigar)
        if end is None or int(mapq) < bam_utils.MIN_MAPPING_QUALITY:
            continue
        offsets = None
        if (strand == "-") == read.is_reverse:
            ops = [(int(n), op) for n, op in _CIGAR_RE.findall(cigar)]
            sa_lead = sum(n for n, op in itertools.takewhile(lambda o: o[1] in "SH", ops))
            sa_query = sum(n for n, op in ops if op in "MI=X")
            if here[1] == "R":       # the primary is the left part
                offsets = (read.query_length
                           - _soft_clip_length(reversed(read.cigartuples)), sa_lead)
            else:
                offsets = (sa_lead + sa_query, _soft_clip_length(read.cigartuples))
        others.append((chrom, *end, offsets))
    if not others:
        return None
    return (*here, others, read.query_sequence)


def _split_junctions(windows: dict, k1: tuple, k2: tuple) -> dict[tuple, list]:
    """Split reads joining windows *k1* and *k2*, grouped by junction
    ``(pos1, side1, pos2, side2)`` with the ends at *k1* first, as
    ``{junction: [(read_id, sequence, offsets), ...]}``. Each read counts once.
    """
    junctions: dict[tuple, list] = {}
    seen: set = set()
    for here, there in ((k1, k2), (k2, k1)):
        chrom, start, end = windows[there]["region"]
        for read_id, (pos, side, others, seq) in windows[here]["splits"].items():
            if read_id in seen:
                continue
            for o_chrom, o_pos, o_side, offsets in others:
                if o_chrom == chrom and start < o_pos <= end:
                    seen.add(read_id)
                    junction = ((pos, side, o_pos, o_side) if here == k1
                                else (o_pos, o_side, pos, side))
                    junctions.setdefault(junction, []).append((read_id, seq, offsets))
                    break
    return junctions


def _top_clip(clips: list[tuple[int, str]]) -> tuple[int, str] | None:
    """The ``(position, side)`` with the most softclips."""
    return Counter(clips).most_common(1)[0][0] if clips else None


def _sv_geometry(a: tuple[int, str], b: tuple[int, str]) -> tuple[str | None, int | None]:
    """SV type and size from the clipped ends at two breakpoints.

    A tandem duplication leaves left clips at its first base and right clips at
    its last; a deletion leaves right clips at the last base before it and left
    clips at the first base after it.
    """
    (left_pos, left_side), (right_pos, right_side) = sorted((a, b))
    if (left_side, right_side) == ("L", "R"):
        return "duplication", right_pos - left_pos + 1
    if (left_side, right_side) == ("R", "L"):
        return "deletion", right_pos - left_pos - 1
    return None, None


# ---------------------------------------------------------------------------
# Insert sizes
# ---------------------------------------------------------------------------

# Pairs further apart than library median + _DISCORDANT_SD * sd are discordant
_DISCORDANT_SD = 4
_MAD_TO_SD = 1.4826


def _median_mad(values: list[int]) -> tuple[float | None, float | None]:
    if not values:
        return None, None
    a = np.asarray(values, dtype=float)
    median = float(np.median(a))
    return median, float(np.median(np.abs(a - median)))


def _library_inserts(pairs_by_key: dict) -> list[int]:
    """Inserts of the proper FR pairs over all windows, each pair counted once."""
    seen: dict[str, int] = {}
    for pairs in pairs_by_key.values():
        for name, (_, pair) in pairs.items():
            if pair.proper and pair.orientation == "FR":
                seen[name] = pair.insert
    return list(seen.values())


def _is_discordant(pair, library_median: float | None, library_mad: float | None) -> bool:
    if pair.orientation != "FR":
        return True
    if library_median is None:
        return not pair.proper
    return pair.insert > library_median + _DISCORDANT_SD * _MAD_TO_SD * library_mad


def _bridging_pairs(pairs_by_key: dict, regions_by_key: dict,
                    library_median, library_mad) -> dict:
    """Discordant pairs with one mate in a breakpoint window and the other in
    another window of the same locus, as
    ``{(locus, b1, b2): {read_name: (read_start, PairInfo)}}`` with ``b1 < b2``.
    A pair seen from both windows is kept once. Concordant pairs are left out,
    since they bridge any two breakpoints closer than the library insert.
    """
    bridges: dict = {}
    for (locus, bkp), pairs in pairs_by_key.items():
        for (t_locus, t_bkp), (_, t_start, t_end) in regions_by_key.items():
            if t_locus != locus or t_bkp == bkp:
                continue
            key = (locus, *_canonical_pair_key(bkp, t_bkp))
            for name, (read_start, pair) in pairs.items():
                if (pair.mate_end > t_start and pair.mate_start < t_end
                        and _is_discordant(pair, library_median, library_mad)):
                    bridges.setdefault(key, {})[name] = (read_start, pair)
    return bridges


def _finish_panel(panel: dict, library_median, library_mad, sv_type: str) -> None:
    """Set the SV type and expected insert of a bridging *panel*.

    A deletion of size S joins two mates S + L apart (L, the library insert),
    in FR. A tandem duplication joins the end of the copy back to its start, so
    the mates map |L - S| apart in RF. With *sv_type* ``auto``, the type is the
    one the bridging pairs support most, which assumes S > L.
    """
    panel["library_median"] = library_median
    panel["sv_type"] = None
    panel["expected"] = None
    if panel["class"] != "bridging" or library_median is None:
        return
    if sv_type == "auto":
        rf = sum(p.orientation == "RF" for p in panel["pairs"])
        fr = sum(p.orientation == "FR" for p in panel["pairs"])
        sv_type = "duplication" if rf > fr else "deletion" if fr else None
    if sv_type is None:
        return
    panel["sv_type"] = sv_type
    size = panel["size"]
    panel["expected"] = (
        size + library_median if sv_type == "deletion" else abs(library_median - size)
    )


def _summary_rows(bam_name: str, library: list[int], library_mad, panels: list[dict]) -> list[dict]:
    def stats(values):
        a = np.asarray(values, dtype=float)
        return dict(n=len(a), median=np.median(a), q1=np.percentile(a, 25),
                    q3=np.percentile(a, 75))

    base = dict(bam=bam_name, sv_type=None, expected=None, mad=None)
    rows = []
    if library:
        rows.append({**base, "locus": None, "panel": "all", "class": "library",
                     "orientation": "FR", **stats(library), "mad": library_mad})
    for panel in panels:
        info = {**base, "locus": panel["locus"], "panel": panel["panel"],
                "class": panel["class"], "sv_type": panel["sv_type"],
                "expected": panel["expected"]}
        by_orientation: dict[str, list[int]] = {}
        for p in panel["pairs"]:
            by_orientation.setdefault(p.orientation, []).append(p.insert)
        if not by_orientation:
            rows.append({**info, "orientation": None, "n": 0})
        for orientation in sorted(by_orientation):
            rows.append({**info, "orientation": orientation,
                         **stats(by_orientation[orientation])})
    return rows


# ---------------------------------------------------------------------------
# Plot helpers
# ---------------------------------------------------------------------------

_ORIENTATION_COLOURS = {"FR": "steelblue", "RF": "darkorange", "FF": "seagreen", "RR": "mediumpurple"}
_SIDE_COLOURS = {"L": "steelblue", "R": "darkorange"}
_SIDE_LABELS = {"L": "left clips", "R": "right clips"}


def _grid(num: int):
    num = max(1, num)
    cols = min(num, 3)
    rows = math.ceil(num / cols)
    fig, axes = plt.subplots(rows, cols, figsize=(6 * cols, 4 * rows))
    return fig, np.array(axes).reshape(-1)


def _save(output_path: str) -> None:
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Saved {output_path}")


def _count_axis(ax, counts, label: str) -> None:
    # a log axis only helps when counts span orders of magnitude
    if np.max(counts) >= 20:
        ax.set_yscale("log")
        label += " (log)"
    else:
        ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    ax.set_ylabel(label, fontsize=9)


def _bp_axis(ax, label: str) -> None:
    ax.set_xlabel(label, fontsize=9)
    ax.xaxis.set_major_formatter(
        matplotlib.ticker.FuncFormatter(lambda x, _: f"{int(x):,}")
    )
    ax.tick_params(axis="x", labelrotation=30, labelsize=8)


def _draw_insert_panel(ax, panel: dict) -> None:
    """Insert sizes of *panel*, stacked by orientation, with the expected insert."""
    if not panel["pairs"]:
        ax.text(0.5, 0.5, "no pairs", ha="center", va="center", transform=ax.transAxes)
        ax.set_xticks([])
        ax.set_yticks([])
    else:
        inserts = [p.insert for p in panel["pairs"]]
        bins = np.histogram_bin_edges(
            inserts, bins=min(100, max(10, int(np.sqrt(len(inserts)))))
        )
        orientations = [o for o in _ORIENTATION_COLOURS
                        if any(p.orientation == o for p in panel["pairs"])]
        counts, _, _ = ax.hist(
            [[p.insert for p in panel["pairs"] if p.orientation == o] for o in orientations],
            bins=bins, stacked=True, edgecolor="black",
            color=[_ORIENTATION_COLOURS[o] for o in orientations],
            label=[f"{o} (n={sum(p.orientation == o for p in panel['pairs'])})"
                   for o in orientations],
        )
        _count_axis(ax, counts, "Count")
        _bp_axis(ax, "Insert size (bp)")

    if panel["expected"] is not None:
        ax.axvline(
            panel["expected"], color="red", linestyle="--", linewidth=1.5,
            label=f"expected {panel['sv_type']}: {panel['expected']:,.0f} bp",
        )
    title = f"{panel['locus']} | BKP {panel['panel']} ({panel['class']} pairs)"
    if panel["library_median"] is not None:
        title += f"\nlibrary insert {panel['library_median']:,.0f} bp"
    ax.set_title(title, fontsize=10)
    if ax.get_legend_handles_labels()[0]:
        ax.legend(fontsize=8)


def _plot_insert_sizes(panels: list[dict], output_path: str) -> None:
    """One insert panel per breakpoint pair (bridging pairs) or per breakpoint
    (discordant pairs); see :func:`_draw_insert_panel`.
    """
    _, axes = _grid(len(panels))
    for ax, panel in zip(axes, panels):
        _draw_insert_panel(ax, panel)
    for ax in axes[len(panels):]:
        ax.axis("off")
    _save(output_path)


def _draw_softclip_panel(ax, title: str, clips: list, predicted, refined) -> None:
    """Softclip positions binned over the window, stacked by clip side, with
    the breakpoint predicted from coverage and the refined junction end.
    """
    ax.set_title(title, fontsize=10)
    if not clips:
        ax.text(0.5, 0.5, "no softclips", ha="center", va="center", transform=ax.transAxes)
        ax.set_xticks([])
        ax.set_yticks([])
        return
    positions = [p for p, _ in clips]
    span = max(positions) - min(positions) + 1
    width = max(1, math.ceil(span / 100))
    bins = np.arange(min(positions), max(positions) + width + 1, width)
    sides = [side for side in _SIDE_COLOURS if any(c[1] == side for c in clips)]
    counts, _, _ = ax.hist(
        [[p for p, side_ in clips if side_ == side] for side in sides],
        bins=bins, stacked=True,
        color=[_SIDE_COLOURS[side] for side in sides],
        label=[f"{_SIDE_LABELS[side]} (n={sum(c[1] == side for c in clips)})" for side in sides],
    )
    if predicted is not None:
        ax.axvline(predicted, color="red", linewidth=1.2,
                   label=f"predicted: {predicted:,.0f}")
    if refined is not None:
        pos, side, source = refined
        offset = f", {pos - predicted:+,.0f} bp" if predicted is not None else ""
        ax.axvline(pos, color="black", linestyle="--", linewidth=1.2,
                   label=f"junction ({source}): {pos:,} {side}{offset}")
    _count_axis(ax, counts, "Softclips")
    _bp_axis(ax, f"Genomic position ({width} bp bins)")
    ax.legend(fontsize=7, loc="upper right")


def _plot_softclip_positions(windows: list[dict], output_path: str) -> None:
    """One softclip panel per breakpoint window; see :func:`_draw_softclip_panel`."""
    _, axes = _grid(len(windows))
    for ax, w in zip(axes, windows):
        _draw_softclip_panel(ax, w["title"], w["clips"], w["predicted"], w["refined"])
    for ax in axes[len(windows):]:
        ax.axis("off")
    _save(output_path)


def _evidence_text(ev: dict) -> str:
    if ev["sv_type"] and ev["size"]:
        call = (f"{ev['sv_type']} {ev['bkp1_refined']:,}-{ev['bkp2_refined']:,} "
                f"({ev['size']:,} bp)" if ev["bkp1_refined"] else
                f"{ev['sv_type']} (~{ev['size']:,} bp)")
    elif not ev.get("joined", True):
        call = f"not joined (support {ev['support']})"
    else:
        call = "no SV call"
    junction_reads = "NA" if ev["junction_reads"] is None else ev["junction_reads"]
    if ev.get("junction_reads_verified") is not None:
        junction_reads = f"{junction_reads} ({ev['junction_reads_verified']} verified"
        if ev.get("junction_reads_unique") is not None:
            junction_reads += f", {ev['junction_reads_unique']} unique"
        junction_reads += ")"
    pairs = f"{ev['bridging_pairs']} bridging pairs"
    if ev["bridging_pairs"]:
        pairs += f" ({ev['pair_orientation']}, median insert {ev['insert_median']:,.0f} bp)"
    text = (f"{ev['bam']} | {ev['locus']} BKP {ev['pair']}: {call}\n"
            f"{ev['split_reads']} split reads, {junction_reads} junction reads, {pairs}")
    if ev.get("aligned_reads"):
        text += f"\n{ev['aligned_reads']} reads aligned"
        if ev.get("junction_agreement") is not None:
            text += f", {ev['junction_agreement']:.0%} agreement at the junction"
        if ev.get("inserted_bases") is not None:
            text += f", inserted bases: {ev['inserted_bases'] or 'none'}"
        if ev.get("consensus_verified") is not None:
            text += (f", consensus verified (anchors {ev['consensus_anchors']} bp)"
                     if ev["consensus_verified"] else ", consensus not verified")
    if ev.get("microhomology") is not None:
        text += f", microhomology: {ev['microhomology'] or 'none'}"
    return text


_BASE_COLOURS = {"A": "#2ca02c", "C": "#1f77b4", "G": "#ff7f0e", "T": "#d62728"}


def _draw_alignment_panel(ax, alignment: dict, flank: int = 30, max_reads: int = 40) -> None:
    """Aligned reads around the junction: grey where a read agrees with the
    consensus, coloured by base where it does not, dark for gaps.
    """
    aligned, columns, junction_col = (
        alignment["aligned"], alignment["columns"], alignment["junction_col"]
    )
    covered = [c for c, (_, depth, _) in enumerate(columns) if depth]
    # The reads may all lie away from the junction (e.g. adapter dimers), so
    # centre on them then, and mark the junction only when it is in view.
    on_reads = junction_col is not None and covered[0] <= junction_col <= covered[-1]
    centre = junction_col if on_reads else covered[len(covered) // 2]
    lo, hi = max(covered[0], centre - flank), min(covered[-1] + 1, centre + flank)

    def first_base(row):
        return len(row) - len(row.lstrip("-"))

    reads = sorted((n for n in aligned if n != EXPECTED), key=lambda n: first_base(aligned[n]))
    names = ([EXPECTED] if EXPECTED in aligned else []) + reads[:max_reads]
    codes = np.zeros((len(names), hi - lo))
    for i, name in enumerate(names):
        row = aligned[name]
        start, end = first_base(row), len(row.rstrip("-")) - 1
        for j, c in enumerate(range(lo, hi)):
            if name != EXPECTED and not start <= c <= end:
                continue
            if row[c] == columns[c][0]:
                codes[i, j] = 1
            elif row[c] == "-":
                codes[i, j] = 2
            else:
                codes[i, j] = 3 + "ACGT".find(row[c]) if row[c] in "ACGT" else 2
    cmap = matplotlib.colors.ListedColormap(
        ["white", "#d9d9d9", "#555555", *_BASE_COLOURS.values()]
    )
    ax.imshow(codes, aspect="auto", interpolation="nearest", cmap=cmap, vmin=0, vmax=6)
    ax.set_xticks(range(hi - lo))
    ax.set_xticklabels([columns[c][0] or " " for c in range(lo, hi)], fontsize=6,
                       family="monospace")
    ax.set_xlabel("Consensus", fontsize=9)
    ax.set_yticks([0] if names and names[0] == EXPECTED else [])
    ax.set_yticklabels(["expected"] if names and names[0] == EXPECTED else [], fontsize=8)
    if on_reads:
        ax.axvline(junction_col - lo - 0.5, color="black", linewidth=1.5)
    stats = alignment["stats"]
    title = f"{stats['aligned_reads']} reads aligned (MAFFT)"
    if stats["junction_depth"] is not None:
        title += f", junction depth {stats['junction_depth']}"
        if stats["junction_agreement"] is not None:
            title += f", agreement {stats['junction_agreement']:.0%}"
    if len(reads) > max_reads:
        title += f"\nfirst {max_reads} reads shown"
    ax.set_title(title, fontsize=10)
    ax.legend(
        handles=[matplotlib.patches.Patch(color=c, label=b) for b, c in _BASE_COLOURS.items()]
        + [matplotlib.patches.Patch(color="#555555", label="gap")],
        fontsize=7, loc="upper right", ncol=5,
    )


_SEQUENCE_COLOURS = {"left": "steelblue", "right": "darkorange", "inserted": "red",
                     "microhomology": "mediumpurple"}


def _draw_sequence_panel(ax, alignment: dict, ev: dict, line_length: int = 100) -> None:
    """The consensus sequence, wrapped, coloured by side of the junction, with
    inserted bases and microhomology marked and weakly supported (lower case)
    bases faded.
    """
    seq, junction = alignment["consensus"], alignment["consensus_junction"]
    inserted = len(alignment["stats"]["inserted_bases"] or "")
    mh_left, mh_right = (len(x) for x in ev.get("_microhomology") or ("", ""))
    n_lines = math.ceil(len(seq) / line_length)

    def category(i: int) -> str:
        if junction is None:
            return "left"
        if junction - inserted <= i < junction and inserted:
            return "inserted"
        if junction - inserted - mh_left <= i < junction - inserted or junction <= i < junction + mh_right:
            return "microhomology"
        return "left" if i < junction else "right"

    for i, base in enumerate(seq):
        x, y = i % line_length, -(i // line_length)
        highlighted = category(i) in ("inserted", "microhomology")
        ax.text(x, y, base.upper(), family="monospace", fontsize=9, ha="center", va="center",
                color=_SEQUENCE_COLOURS[category(i)], alpha=0.4 if base.islower() else 1.0,
                fontweight="bold" if highlighted else None)
    for line in range(n_lines):
        ax.text(-1.5, -line, f"{line * line_length + 1}", ha="right", va="center", fontsize=7,
                color="#555555")
    if junction is not None:
        x, y = junction % line_length, -(junction // line_length)
        ax.plot([x - 0.5, x - 0.5], [y - 0.45, y + 0.45], color="black", linewidth=1.5)

    caption = ""
    junction_ends = {side: pos for pos, side in ev["_ends"]} if ev.get("_ends") else {}
    if junction is not None and set(junction_ends) == {"L", "R"}:
        left_len = junction - inserted
        right_len = len(seq) - junction
        caption = (f"left of |: {ev['chrom']}:{junction_ends['R'] - left_len + 1:,}-"
                   f"{junction_ends['R']:,}    right of |: {ev['chrom']}:"
                   f"{junction_ends['L']:,}-{junction_ends['L'] + right_len - 1:,}")
    ax.set_xlim(-6, line_length + 1)
    ax.set_ylim(-n_lines + 0.4, 0.8)
    ax.axis("off")
    ax.set_title(f"Junction consensus ({len(seq)} bp)" + (f"\n{caption}" if caption else ""),
                 fontsize=10)
    shown = {"left", "right"}
    if inserted:
        shown.add("inserted")
    if mh_left or mh_right:
        shown.add("microhomology")
    ax.legend(
        handles=[matplotlib.patches.Patch(color=c, label=label)
                 for label, c in _SEQUENCE_COLOURS.items() if label in shown]
        + [matplotlib.patches.Patch(color="grey", alpha=0.4,
                                    label="faded: fewer than 3 reads or < 80% agreement")],
        fontsize=7, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=len(shown) + 1,
        frameon=False,
    )


_SEGMENT_COLOUR = "steelblue"
_FLANK_COLOUR = "#bbbbbb"
_BREAKPOINT_COLOUR = "darkred"


def _draw_structure_panel(ax, ev: dict) -> None:
    """Schematic of the reference and the sample around a deletion or a tandem
    duplication (not to scale), with the junction and its sequence.
    """
    sv_type = ev["sv_type"]
    ends = {side: pos for pos, side in ev["_ends"]} if ev.get("_ends") else {}
    left = ev["bkp1_refined"] or ev["bkp1_predicted"]
    right = ev["bkp2_refined"] or ev["bkp2_predicted"]
    left, right = sorted((left, right))
    flank, seg, h = 1.0, 3.0, 0.3
    y_ref, y_sample = 1.0, 0.0

    def block(x, width, y, colour, label="", hatch=None):
        ax.add_patch(matplotlib.patches.FancyArrow(
            x, y, width, 0, width=h, head_width=h, head_length=0.15,
            length_includes_head=True, facecolor=colour, edgecolor="black",
            linewidth=0.8, hatch=hatch,
        ))
        if label:
            ax.text(x + width / 2 - 0.07, y, label, ha="center", va="center", fontsize=8,
                    bbox=dict(facecolor="white", edgecolor="none", pad=1) if hatch else None)

    def ribbon(x_ref, x_sample, width, colour):
        ax.add_patch(matplotlib.patches.Polygon(
            [(x_ref, y_ref - h / 2), (x_ref + width, y_ref - h / 2),
             (x_sample + width, y_sample + h / 2), (x_sample, y_sample + h / 2)],
            closed=True, facecolor=colour, alpha=0.15, edgecolor="none",
        ))

    size = f"{ev['size']:,} bp" if ev["size"] else f"~{right - left:,} bp"
    # reference
    block(0, flank, y_ref, _FLANK_COLOUR)
    if sv_type == "duplication":
        block(flank, seg, y_ref, _SEGMENT_COLOUR, f"duplicated segment ({size})")
    else:
        block(flank, seg, y_ref, "white", f"deleted segment ({size})", hatch="//")
    block(flank + seg, flank, y_ref, _FLANK_COLOUR)
    for x, pos in ((flank, left), (flank + seg, right)):
        ax.plot([x, x], [y_ref - h, y_ref + h], color=_BREAKPOINT_COLOUR, linewidth=1.5)
        ax.text(x, y_ref + h * 1.3, f"{pos:,}", ha="center", va="bottom", fontsize=8,
                color=_BREAKPOINT_COLOUR)

    # sample
    block(0, flank, y_sample, _FLANK_COLOUR)
    ribbon(0, 0, flank, _FLANK_COLOUR)
    if sv_type == "duplication":
        block(flank, seg, y_sample, _SEGMENT_COLOUR, "copy 1")
        block(flank + seg, seg, y_sample, _SEGMENT_COLOUR, "copy 2")
        ribbon(flank, flank, seg, _SEGMENT_COLOUR)
        ribbon(flank, flank + seg, seg, _SEGMENT_COLOUR)
        block(flank + 2 * seg, flank, y_sample, _FLANK_COLOUR)
        ribbon(flank + seg, flank + 2 * seg, flank, _FLANK_COLOUR)
        junction_x, x_max = flank + seg, 2 * flank + 2 * seg
    else:
        block(flank, flank, y_sample, _FLANK_COLOUR)
        ribbon(flank + seg, flank, flank, _FLANK_COLOUR)
        junction_x, x_max = flank, 2 * flank + seg

    ax.plot([junction_x, junction_x], [y_sample - h, y_sample + h],
            color=_BREAKPOINT_COLOUR, linewidth=2)
    if set(ends) == {"L", "R"}:
        inserted = ev.get("inserted_bases")
        middle = f" | {inserted} | " if inserted else " | "
        label = f"junction {ends['R']:,}{middle}{ends['L']:,}"
        if ev.get("microhomology"):
            label += f"  (microhomology {ev['microhomology']})"
        ax.text(junction_x, y_sample - h * 1.3, label, ha="center", va="top", fontsize=8,
                color=_BREAKPOINT_COLOUR)

    ax.text(-0.15, y_ref, "reference", ha="right", va="center", fontsize=9)
    ax.text(-0.15, y_sample, ev["bam"], ha="right", va="center", fontsize=9)
    ax.set_xlim(-1.6, max(x_max, 2 * flank + seg) + 0.3)
    ax.set_ylim(y_sample - 0.7, y_ref + 0.6)
    ax.axis("off")
    title = f"{ev['chrom']}: {sv_type} (not to scale)"
    if ev.get("_segments"):
        title += f"\ndepth relative to flanks, by segment between breakpoints: {ev['_segments']}"
    if ev.get("_overview"):
        title += "\nthis junction alone; all the junctions of the locus are in the overview figure"
    ax.set_title(title, fontsize=10)


_OBSERVED_COLOUR = "#E08A1E"
_LABEL_COLOUR = "#6b6a66"
_GENE_COLOUR = "#a3a199"
_GUIDE_COLOUR = "#963223"
_TARGET_COLOUR = "#8E3FBF"


def _read_target(path: str) -> list[tuple[str, int, int, str]]:
    """BED rows (chrom, 0-based start, end, name) of the --loci file."""
    rows = []
    with open(path) as fh:
        for raw in fh:
            if not raw.strip() or raw.startswith(("#", "track", "browser")):
                continue
            f = raw.rstrip("\n").split("\t")
            rows.append((f[0], int(f[1]), int(f[2]), f[3].strip() if len(f) > 3 else ""))
    return rows


def _read_marks(path: str) -> list[tuple[str, int, str]]:
    """Positions of the --mutation file: chromosome, position, [name], as in ardu coverage."""
    marks = []
    with open(path) as fh:
        for raw in fh:
            if not raw.strip() or raw.startswith("#"):
                continue
            f = raw.rstrip("\n").split("\t")
            marks.append((f[0], int(f[1]), f[2].strip() if len(f) > 2 else ""))
    return marks


def _breakpoint_order(segments: list[dict]) -> list[int]:
    """Breakpoint numbers in positional order, from the segment labels."""
    return [int(segments[1]["segment"].split("-")[0])] + [
        int(r["segment"].split("-")[1]) for r in segments[1:-1]
    ]


def _plot_overview(bam_name: str, locus, segments: list[dict], output_path: str,
                   target=None, marks=None, genes=None) -> None:
    """The depth profile of a locus; see :func:`_draw_profile`."""
    fig, ax = plt.subplots(figsize=(11, 4.6))
    _draw_profile(ax, bam_name, locus, segments, target, marks, genes)
    _save(output_path)


def _gene_lanes(genes: list[dict], span: float) -> list[int]:
    """Lane of each gene so that neither genes nor labels overlap; the target stays in lane 0."""
    char = span * 0.0082            # width of one label character at fontsize 8 on an 11 inch figure
    used: list[list[tuple[float, float]]] = []
    order = sorted(range(len(genes)), key=lambda i: (not genes[i]["target"], genes[i]["start"]))
    placed = {}
    for i in order:
        g = genes[i]
        mid = (g["start"] + g["end"]) / 2e6
        half = max((g["end"] - g["start"]) / 2e6, len(g.get("label", g["name"])) * char / 2)
        lo, hi = mid - half, mid + half
        lane = next((k for k, spans in enumerate(used)
                     if all(hi + char < a or lo - char > b for a, b in spans)), len(used))
        if lane == len(used):
            used.append([])
        used[lane].append((lo, hi))
        placed[i] = lane
    return [placed[i] for i in range(len(genes))]


_MIN_STEP = 0.2     # relative depth differences at or below this are drawn as one level
_MAX_ZERO = 30      # segments with at least this % of bases at depth 0 are drawn as unreliable


def _depth_levels(observed: list, x: list[float], reliable: list[bool] | None = None
                  ) -> list[tuple[int, int, float | None]]:
    """Runs of neighbouring segments ``(first, last, level)`` whose depth differs by at most
    :data:`_MIN_STEP` from the run, at their length-weighted mean depth. Segments of
    different *reliable* status are never merged."""
    reliable = reliable or [True] * len(observed)
    runs: list[list] = []
    for k, v in enumerate(observed):
        w = x[k + 1] - x[k]
        if (v is not None and runs and runs[-1][2] is not None and abs(v - runs[-1][2]) <= _MIN_STEP
                and reliable[runs[-1][0]] == reliable[k]):
            run = runs[-1]
            run[2] = (run[2] * run[3] + v * w) / (run[3] + w)
            run[1], run[3] = k, run[3] + w
        else:
            runs.append([k, k, v, w])
    return [(a, b, v) for a, b, v, _ in runs]


def _draw_profile(ax, bam_name: str, locus, segments: list[dict], target=None, marks=None,
                  genes=None, resize: bool = True) -> None:
    """Depth of each segment between breakpoints relative to the flanks, drawn to
    scale, with the breakpoints as numbered dashed guides; segments within
    :data:`_MIN_STEP` of each other are drawn as one level. Below: the genes of
    *genes* (a :class:`ardu.locate.GeneTrack`), numbered with their names in a
    legend, the target gene (*target*, BED rows named after the locus, or the
    --gff gene of that name) under its name, and *marks* (chromosome, position, name).
    """
    order = _breakpoint_order(segments)
    bounds = [segments[0]["start"] - 1] + [r["end"] for r in segments]
    x = [b / 1e6 for b in bounds]
    chrom = segments[0]["chrom"]
    unit = 0.5
    observed = [r["relative_depth"] for r in segments]
    top = max([v for v in observed if v is not None] + [1]) * unit + 0.35

    track_genes = genes.genes(chrom, bounds[0] + 1, bounds[-1], str(locus)) if genes else []
    exons = [r for r in (target or []) if r[0] == chrom and r[3] == str(locus)]
    if exons:   # the --loci rows replace the gff gene they fall in, whatever its name
        track_genes = [g for g in track_genes if not g["target"] and not any(
            g["start"] <= r[2] and r[1] + 1 <= g["end"] for r in exons)]
        track_genes.append({"name": str(locus), "start": min(r[1] for r in exons) + 1,
                            "end": max(r[2] for r in exons),
                            "blocks": [(r[1] + 1, r[2]) for r in exons], "target": True})
    numbered = [g for g in track_genes if not g["target"]]
    for n, g in enumerate(numbered, 1):
        g["label"] = str(n)
    lanes = _gene_lanes(track_genes, x[-1] - x[0]) if track_genes else []
    n_lanes = max(lanes) + 1 if lanes else 0
    lane_step = 0.45
    track = -0.45 if track_genes else -0.15

    zero = [r.get("pct_zero") for r in segments]
    reliable = [not (isinstance(z, (int, float)) and z >= _MAX_ZERO) for z in zero]
    xs, ys = [], []
    for a, b, v in _depth_levels(observed, x, reliable):
        if v is not None:
            if not reliable[a]:     # mostly uncovered: a thin grey dotted level, outside the line
                ax.plot([x[a], x[b + 1]], [v * unit] * 2, color=_GENE_COLOUR, lw=1.6, ls=(0, (1, 2)),
                        zorder=3)
                xs += [np.nan, np.nan]
                ys += [np.nan, np.nan]
                continue
            xs += [x[a], x[b + 1]]
            ys += [v * unit] * 2
            # levels too narrow for a label keep it in _segments.tsv only
            if x[b + 1] - x[a] < 0.03 * (x[-1] - x[0]):
                continue
            ax.text((x[a] + x[b + 1]) / 2, v * unit + 0.05, f"{v:.1f}", ha="center",
                    va="bottom", fontsize=9, color=_LABEL_COLOUR, zorder=5,
                    bbox=dict(boxstyle="square,pad=0.05", facecolor="white", edgecolor="none"))
    ax.plot(xs, ys, color=_OBSERVED_COLOUR, lw=3, zorder=3, solid_joinstyle="miter")
    ax.text(x[0], unit, "depth relative\nto the flanks  ", ha="right", va="center",
            fontsize=8.5, color=_LABEL_COLOUR)

    # breakpoint guides, numbered as in the breakpoints and junction tables
    for k in range(1, len(bounds) - 1):
        ax.plot([x[k]] * 2, [track - (n_lanes - 1) * lane_step if n_lanes else track, top - 0.12],
                color=_GUIDE_COLOUR, lw=1.6, ls=(0, (4, 3)), zorder=1)
        ax.text(x[k], top - 0.1, str(order[k - 1]), ha="center", va="bottom", fontsize=9,
                color=_GUIDE_COLOUR)

    # genes: the target in tan red, the others in grey, clipped to the window
    for g, lane in zip(track_genes, lanes):
        y = track - lane * lane_step
        colour = _TARGET_COLOUR if g["target"] else _GENE_COLOUR
        s, e = max(g["start"], bounds[0] + 1) / 1e6, min(g["end"], bounds[-1]) / 1e6
        ax.plot([s, e], [y, y], color=colour, lw=1.2, zorder=3)
        for bs, be in g["blocks"]:
            bs, be = max(bs, bounds[0] + 1), min(be, bounds[-1])
            if be >= bs:
                ax.add_patch(matplotlib.patches.Rectangle((bs / 1e6, y - 0.08), (be - bs + 1) / 1e6,
                                                          0.16, color=colour, lw=0, zorder=4))
        ax.text((s + e) / 2, y - 0.12, g.get("label", g["name"]), ha="center", va="top",
                fontsize=9, style="italic" if g["target"] else "normal",
                color="black" if g["target"] else _LABEL_COLOUR, zorder=5,
                bbox=dict(boxstyle="square,pad=0.05", facecolor="white", edgecolor="none"))
    for mchrom, pos, name in marks or []:
        if mchrom == chrom and bounds[0] < pos <= bounds[-1]:
            ax.plot(pos / 1e6, track + 0.15, marker="v", ms=6, color=_TARGET_COLOUR, zorder=5)
            if name:
                ax.text(pos / 1e6, track + 0.22, name, ha="center", va="bottom", fontsize=8)

    bottom = track - (n_lanes - 1) * lane_step - 0.4 if n_lanes else track - 0.1
    ax.set_xlim(x[0], x[-1])
    ax.set_ylim(bottom, top + 0.1)
    if n_lanes > 1 and resize:
        w, h = ax.figure.get_size_inches()
        ax.figure.set_size_inches(w, h + 0.45 * (n_lanes - 1))
    ax.set_yticks([])
    for side in ("left", "top", "right"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_linewidth(1.6)
    ax.tick_params(axis="x", labelsize=11, width=1.6, length=6)
    ax.set_xlabel(f"{chrom} position (Mb)", fontsize=11)
    title = f"{bam_name} | {locus}: depth of each segment relative to the flanks"
    if not (reliable[0] and reliable[-1]):
        title += f"\nflanks with {_MAX_ZERO}% or more of their bases at depth 0: the scale is not reliable"
    ax.set_title(title, fontsize=10)
    # legends under the axis: the breakpoint guides, then the numbered genes, at a fixed
    # distance in points below the axis whatever the figure height
    def under_axis(points):
        return ax.transAxes + matplotlib.transforms.ScaledTranslation(0, -points / 72,
                                                                      ax.figure.dpi_scale_trans)
    if len(bounds) > 2:
        keys = [matplotlib.lines.Line2D([], [], color=_GUIDE_COLOUR, lw=1.6, ls=(0, (4, 3)))]
        texts = ["breakpoints (refined from the junctions, else predicted by ruptures)"]
        if not all(reliable):
            keys.append(matplotlib.lines.Line2D([], [], color=_GENE_COLOUR, lw=1.6, ls=(0, (1, 2))))
            texts.append(f"{_MAX_ZERO}% or more of the bases at depth 0: depth not reliable")
        ax.add_artist(ax.legend(keys, texts, ncol=len(keys), loc="upper center",
                                bbox_to_anchor=(0.5, 0), bbox_transform=under_axis(40),
                                frameon=False, fontsize=8.5, handlelength=2.5, labelcolor="black"))
    if numbered:
        handles = [matplotlib.lines.Line2D([], [], lw=0) for _ in numbered]
        ax.legend(handles, [f"{g['label']}  {g['name']}" for g in numbered], loc="upper center",
                  bbox_to_anchor=(0.5, 0), bbox_transform=under_axis(58 if len(bounds) > 2 else 40),
                  ncol=min(4, len(numbered)),
                  frameon=False, fontsize=8.5, handlelength=0, handletextpad=0, columnspacing=2.5,
                  labelcolor="black")


_PAGE_WIDTH = 11.7


def _report_page(pdf, fig, title: str, subtitle: str) -> None:
    fig.suptitle(f"{title}\n{subtitle}", fontsize=11)
    fig.tight_layout()
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def _report_empty_page(pdf, title: str, subtitle: str, message: str) -> None:
    fig, ax = plt.subplots(figsize=(_PAGE_WIDTH, 2.5))
    ax.text(0.5, 0.5, message, ha="center", va="center", fontsize=10, transform=ax.transAxes)
    ax.axis("off")
    _report_page(pdf, fig, title, subtitle)


def _write_report(bam_name: str, locus, results: list[tuple], window_plots: dict,
                  segments: list[dict], output_path: str, target=None, marks=None,
                  genes=None) -> None:
    """One PDF per sample and locus with one kind of evidence per page, for
    every joined pair: the structure (:func:`_draw_profile`), the softclips at both breakpoints, the bridging pair inserts, the
    alignment of the junction reads and the junction consensus.
    """
    from matplotlib.backends.backend_pdf import PdfPages

    pairs = [(b1, b2, ev, panel, alignment)
             for b1, b2, ev, panel, alignment in results if ev["joined"]]
    if not pairs:
        return
    n = len(pairs)
    header = f"{bam_name} | {locus}"
    calls = "\n".join(_evidence_text(ev).splitlines()[0].split(" | ", 1)[1]
                       for _, _, ev, _, _ in pairs)

    with PdfPages(output_path) as pdf:
        # 1. structure
        joined = [ev for _, _, ev, _, _ in pairs]
        if len(segments) >= 3 and any(ev["sv_type"] in ("deletion", "duplication") for ev in joined):
            fig, ax = plt.subplots(figsize=(_PAGE_WIDTH, 4.6))
            _draw_profile(ax, bam_name, locus, segments, target, marks, genes)
            _report_page(pdf, fig, f"{header}: structure", calls)
        else:
            _report_empty_page(pdf, f"{header}: structure", calls,
                               "No schematic: the SV is neither a deletion nor a tandem duplication.")

        # 2. softclips at both breakpoints of each pair
        fig, axes = plt.subplots(n, 2, figsize=(_PAGE_WIDTH, 3.6 * n), squeeze=False)
        for row, (b1, b2, _, _, _) in enumerate(pairs):
            for col, bkp in enumerate((b1, b2)):
                w = window_plots[(locus, bkp)]
                _draw_softclip_panel(axes[row][col], f"pair {b1}-{b2}: BKP {bkp}", w["clips"],
                                     w["predicted"], w["refined"])
        _report_page(pdf, fig, f"{header}: softclips", calls)

        # 3. bridging pair inserts
        fig, axes = plt.subplots(n, 1, figsize=(_PAGE_WIDTH, 3.6 * n), squeeze=False)
        for row, (_, _, _, panel, _) in enumerate(pairs):
            _draw_insert_panel(axes[row][0], panel)
        _report_page(pdf, fig, f"{header}: insert sizes", calls)

        # 4. and 5. junction reads alignment and consensus
        aligned = [(b1, b2, ev, alignment) for b1, b2, ev, _, alignment in pairs if alignment]
        missing = [f"{b1}-{b2}" for b1, b2, _, _, alignment in pairs if not alignment]
        if aligned and missing:
            calls += (f"\nnot aligned (fewer than 2 reads crossing the junction): "
                      f"pair {', '.join(missing)}")
        if not aligned:
            message = ("No junction read alignment: it needs --junction, MAFFT installed and "
                       "at least 2 reads crossing the junction.")
            _report_empty_page(pdf, f"{header}: junction reads (MAFFT)", calls, message)
            _report_empty_page(pdf, f"{header}: junction consensus", calls, message)
            return
        fig, axes = plt.subplots(len(aligned), 1, figsize=(_PAGE_WIDTH, 5 * len(aligned)),
                                 squeeze=False)
        for row, (b1, b2, _, alignment) in enumerate(aligned):
            _draw_alignment_panel(axes[row][0], alignment)
            axes[row][0].set_title(f"pair {b1}-{b2}: " + axes[row][0].get_title(), fontsize=10)
        _report_page(pdf, fig, f"{header}: junction reads (MAFFT)", calls)

        heights = [0.35 * math.ceil(len(a["consensus"]) / 100) + 1.4 for *_, a in aligned]
        fig, axes = plt.subplots(len(aligned), 1, figsize=(_PAGE_WIDTH, sum(heights) + 0.5),
                                 squeeze=False, gridspec_kw={"height_ratios": heights})
        for row, (b1, b2, ev, alignment) in enumerate(aligned):
            _draw_sequence_panel(axes[row][0], alignment, ev)
            axes[row][0].set_title(f"pair {b1}-{b2}: " + axes[row][0].get_title(), fontsize=10)
        _report_page(pdf, fig, f"{header}: junction consensus", calls)


def _plot_evidence(ev: dict, windows: tuple[dict, dict], panel: dict, output_path: str,
                   alignment: dict | None = None, profile: dict | None = None) -> None:
    """The SV structure (for a deletion or a tandem duplication), softclips at
    both breakpoints, bridging pair inserts and, when the junction reads were
    aligned, the alignment around the junction and the consensus sequence, with
    the evidence summarised in the title. The structure is the depth profile of
    the locus (:func:`_draw_profile`, keyword arguments in *profile*) when it
    has one, else a sketch of this junction alone.
    """
    structure = ev["sv_type"] in ("deletion", "duplication")
    if structure and profile:
        # an empty row under the profile: room for its x label and legends, which
        # tight_layout does not count
        top = [3.2, 0.05]
    else:
        top = [1.6] if structure else []
    n_lines = math.ceil(len(alignment["consensus"]) / 100) if alignment else 0
    heights = top + [4.5, 4.5] + ([0.35 * n_lines + 1] if alignment else [])
    fig = plt.figure(figsize=(14, sum(heights)))
    grid = fig.add_gridspec(len(heights), 2, height_ratios=heights)
    row = len(top)
    if structure and profile:
        _draw_profile(fig.add_subplot(grid[0, :]), resize=False, **profile)
    elif structure:
        _draw_structure_panel(fig.add_subplot(grid[0, :]), ev)
    for col, w in enumerate(windows):
        _draw_softclip_panel(fig.add_subplot(grid[row, col]), w["title"], w["clips"],
                             w["predicted"], w["refined"])
    if alignment is None:
        _draw_insert_panel(fig.add_subplot(grid[row + 1, :]), panel)
    else:
        _draw_insert_panel(fig.add_subplot(grid[row + 1, 0]), panel)
        _draw_alignment_panel(fig.add_subplot(grid[row + 1, 1]), alignment)
        _draw_sequence_panel(fig.add_subplot(grid[row + 2, :]), alignment, ev)
    fig.suptitle(_evidence_text(ev), fontsize=11, y=1.02)
    _save(output_path)


# ---------------------------------------------------------------------------
# Evidence per breakpoint pair
# ---------------------------------------------------------------------------

def _locus_pairs(windows: dict, canonical_pairs: list) -> list[tuple]:
    """``(locus, b1, b2)`` for the --pairs present in each locus, or every pair
    of breakpoints within a locus without --pairs.
    """
    out = []
    for locus in dict.fromkeys(k[0] for k in windows):
        bkps = sorted(b for l, b in windows if l == locus)
        candidates = canonical_pairs or [
            (a, b) for i, a in enumerate(bkps) for b in bkps[i + 1:]
        ]
        out += [(locus, b1, b2) for b1, b2 in candidates if b1 in bkps and b2 in bkps]
    return out


def _junction_search(bam_file: str, windows: dict, locus_pairs: list) -> tuple[list, dict]:
    """Reads containing softclips from both breakpoints of a pair, and their
    number per ``(locus, b1, b2)``.
    """
    allowed = set()
    for locus, b1, b2 in locus_pairs:
        allowed |= {((locus, b1), (locus, b2)), ((locus, b2), (locus, b1))}
    keys = sorted({k for pair in allowed for k in pair})
    if not any(windows[k]["seqs"] for k in keys):
        return [], {}
    automaton = build_softclip_automaton({k: windows[k]["seqs"] for k in keys})

    # one fetch over the span of each locus when its windows share a chromosome
    search_regions = []
    for locus in dict.fromkeys(k[0] for k in keys):
        regions = [windows[k]["region"] for k in keys if k[0] == locus]
        if len({r[0] for r in regions}) == 1:
            search_regions.append((regions[0][0], min(r[1] for r in regions),
                                   max(r[2] for r in regions)))
        else:
            search_regions.extend(regions)

    matches, seen = [], set()
    for i, region in enumerate(search_regions):
        # unplaced unmapped reads are scanned once, with the first region
        for m in find_reads_with_multiple_softclips_aho(
            bam_file, automaton, region, allowed, include_unplaced=(i == 0),
        ):
            key = (m["read_name"], m["breakpoints"])
            if key not in seen:
                seen.add(key)
                matches.append(m)

    names: dict[tuple, set] = {}
    for m in matches:
        (locus, a), (_, b) = m["breakpoints"]
        names.setdefault((locus, *_canonical_pair_key(a, b)), set()).add(m["read_name"])
    return matches, {k: len(v) for k, v in names.items()}


def _pair_evidence(
    bam_name: str, locus, b1: int, b2: int, windows: dict, bridges: dict,
    junction_counts: dict | None, library_median, library_mad, sv_type: str,
    min_support: int, verified: dict | None = None, contig: dict | None = None,
) -> tuple[dict, dict]:
    """Evidence row and bridging insert panel for breakpoints *b1*, *b2* of *locus*.

    The two breakpoints are joined when split reads, bridging pairs and
    verified junction reads reach *min_support*; only then is an SV called.
    *verified* is ``{read_name: verification}`` for the junction reads of the
    pair that pass :func:`ardu.junction_verify.verify_read`; those also placed
    uniquely by BLAST (``unique``) count, once per read and not when the read
    is already a split read. Other junction reads are reported, not counted:
    at breakpoints in repeats the other copies of the repeat give thousands.
    *contig* is a verified junction consensus, which joins a pair the reads
    left unjoined. The junction is the one most split reads support, else the
    one most counted junction reads give, else the contig's, else the top
    softclip of each window. The SV type is, in order: --sv-type, the junction
    geometry, the bridging pair orientation, the softclip geometry.
    """
    k1, k2 = (locus, b1), (locus, b2)
    w1, w2 = windows[k1], windows[k2]
    junctions = _split_junctions(windows, k1, k2)
    pairs = [p for _, p in bridges.get((locus, b1, b2), {}).values()]
    n_split = sum(len(v) for v in junctions.values())
    n_junction = None if junction_counts is None else junction_counts.get((locus, b1, b2), 0)
    split_names = {read_id[0] for reads in junctions.values() for read_id, _, _ in reads}
    ver = verified or {}
    counted = [v for name, v in ver.items() if v.get("unique") and name not in split_names]
    support = n_split + len(pairs) + len(counted)
    joined = support >= min_support

    ends, refined_by, split_reads = (None, None), None, []
    if joined and junctions:
        (p1, s1, p2, s2), split_reads = max(junctions.items(), key=lambda j: len(j[1]))
        ends, refined_by = ((p1, s1), (p2, s2)), "split_reads"
    elif joined and counted:
        ends = Counter(junction_ends(v, k1) for v in counted).most_common(1)[0][0]
        refined_by = "junction_reads"
    elif not joined and contig is not None:
        joined, ends, refined_by = True, junction_ends(contig, k1), "junction_contig"
    elif joined and w1["clips"] and w2["clips"]:
        ends, refined_by = (_top_clip(w1["clips"]), _top_clip(w2["clips"])), "softclips"
    geometry_type, size = _sv_geometry(*ends) if refined_by else (None, None)

    chosen = sv_type if sv_type != "auto" else (
        geometry_type if refined_by in ("split_reads", "junction_reads", "junction_contig")
        else None
    )
    panel = {
        "locus": locus, "panel": f"{b1}-{b2}", "class": "bridging", "pairs": pairs,
        "size": size if size is not None else abs(w2["predicted"] - w1["predicted"]),
    }
    _finish_panel(panel, library_median, library_mad, chosen or "auto")
    if not joined:
        panel["sv_type"] = panel["expected"] = None

    ev = {
        "bam": bam_name, "locus": locus, "pair": f"{b1}-{b2}", "chrom": w1["region"][0],
        "bkp1_predicted": w1["predicted"], "bkp2_predicted": w2["predicted"],
        "bkp1_refined": ends[0][0] if ends[0] else None,
        "bkp1_side": ends[0][1] if ends[0] else None,
        "bkp2_refined": ends[1][0] if ends[1] else None,
        "bkp2_side": ends[1][1] if ends[1] else None,
        "refined_by": refined_by,
        "joined": joined,
        "support": support,
        "sv_type": (chosen or panel["sv_type"] or geometry_type) if joined else None,
        "size": size,
        "split_reads": n_split,
        "split_reads_at_junction": len(split_reads),
        "junction_reads": n_junction,
        "junction_reads_verified": None if verified is None else len(ver),
        "junction_reads_unique": (None if verified is None
                                  else sum(1 for v in ver.values() if v.get("unique"))),
        "softclips_bkp1": len(w1["clips"]),
        "softclips_bkp2": len(w2["clips"]),
        "bridging_pairs": len(pairs),
        "pair_orientation": (Counter(p.orientation for p in pairs).most_common(1)[0][0]
                             if pairs else None),
        "insert_median": float(np.median([p.insert for p in pairs])) if pairs else None,
        "insert_expected": panel["expected"],
        # kept for the junction alignment, not written to the summary
        "_ends": ends if refined_by else None,
        "_split_reads": split_reads,
        "_verified": verified,
    }
    return ev, panel


def _verify_junction_reads(matches: list, windows: dict, fasta, database: str | None
                           ) -> tuple[dict, dict]:
    """Junction reads that cross the junction of their pair, as
    ``{(locus, b1, b2): {read_name: verification}}`` (see
    :func:`ardu.junction_verify.verify_read`), each with ``unique`` true when
    BLAST against *database* places both its parts there uniquely (``None``
    without a database); and the reference windows built for the check.
    """
    built: dict = {}
    out: dict = {}
    for m in matches:
        ka, kb = m["breakpoints"]
        key = (ka[0], *_canonical_pair_key(ka[1], kb[1]))
        if m["read_name"] in out.get(key, {}):
            continue
        for k in (ka, kb):
            if k not in built:
                built[k] = build_window(fasta, k, windows[k]["region"])
        v = verify_read(m["sequence"], built[ka], built[kb])
        if v is not None:
            v["sequence"], v["unique"] = m["sequence"], None
            out.setdefault(key, {})[m["read_name"]] = v
    if database:
        parts, owner = {}, {}
        for key, reads in out.items():
            for name, v in reads.items():
                for side, part in zip("LR", v["parts"]):
                    pid = f"part{len(parts)}"
                    parts[pid], owner[pid] = part, v
        placed = blast_unique(parts, database)
        for v in {id(v): v for v in owner.values()}.values():
            v["unique"] = True
        for pid, v in owner.items():
            if pid not in placed:
                v["unique"] = False
    return out, built


def _verify_contig(consensus: str, k1: tuple, k2: tuple, built: dict,
                   database: str | None) -> dict | None:
    """The junction consensus *consensus* checked like a junction read, with
    both parts placed uniquely by BLAST when there is a database; ``None`` if
    it fails.
    """
    if not consensus or k1 not in built or k2 not in built:
        return None
    v = verify_read(consensus.upper(), built[k1], built[k2])
    if v is None:
        return None
    if database:
        placed = blast_unique({"left": v["parts"][0], "right": v["parts"][1]}, database)
        if placed != {"left", "right"}:
            return None
    v["anchors"] = f"{len(v['parts'][0][0])}/{len(v['parts'][1][0])}"
    return v


def _junction_alignment(ev: dict, matches: list, k1: tuple, k2: tuple, fasta,
                        prefix: str, max_reads: int = 0, built: dict | None = None,
                        database: str | None = None) -> dict | None:
    """Align the split reads and junction reads of one breakpoint pair with
    MAFFT, write the alignment, and add its statistics to *ev*. When the
    junction reads were verified (``ev["_verified"]``), only the verified ones
    are aligned, with their junction offsets, and the consensus is checked
    like a junction read (``consensus_verified``; the verified consensus is
    ``alignment["contig"]``).
    """
    reads: dict[str, str] = {}
    split_offsets: dict[str, tuple[int, int]] = {}
    for (name, is_read1), seq, offsets in ev["_split_reads"]:
        read_id = f"{name}/{1 if is_read1 else 2}"
        reads[read_id] = seq
        if offsets is not None:
            split_offsets[read_id] = offsets
    known = set(reads.values())
    if ev.get("_verified") is not None:
        candidates = [(name, v["sequence"], v["offsets"]) for name, v in ev["_verified"].items()]
    else:
        candidates = [(m["read_name"], m["sequence"], None) for m in matches
                      if set(m["breakpoints"]) == {k1, k2}]
    for name, seq, offsets in candidates:
        if seq in known:
            continue
        while name in reads:
            name += "'"
        reads[name] = seq
        known.add(seq)
        if offsets is not None:
            split_offsets[name] = offsets
    if len(reads) < 2:
        return None
    ev["reads_for_alignment"] = len(reads)
    if max_reads and len(reads) > max_reads:
        # split reads kept first; the rest is a subset fixed by read name, so reruns give the same one
        split_ids = [r for r in reads if r in split_offsets]
        others = sorted((r for r in reads if r not in split_offsets),
                        key=lambda r: hashlib.md5(r.encode()).hexdigest())
        keep = (split_ids + others)[:max_reads]
        reads = {r: reads[r] for r in keep}
        split_offsets = {r: o for r, o in split_offsets.items() if r in reads}
        print(f"{len(reads)} of {ev['reads_for_alignment']} reads aligned for {k1[1]}-{k2[1]} "
              f"(--max-align-reads {max_reads})")

    expected = (expected_junction(fasta, ev["chrom"], ev["_ends"])
                if fasta is not None and ev["_ends"] else None)
    alignment = align_junction(reads, split_offsets, expected)
    ev.update(alignment["stats"])
    alignment["contig"] = None
    if built is not None:
        alignment["contig"] = _verify_contig(alignment["consensus"], k1, k2, built, database)
        ev["consensus_verified"] = alignment["contig"] is not None
        ev["consensus_anchors"] = alignment["contig"]["anchors"] if alignment["contig"] else None

    with open(f"{prefix}_junction_alignment.txt", "w") as fh:
        fh.writelines(f"# {line}\n" for line in _evidence_text(ev).splitlines())
        fh.write(f"# consensus: {alignment['consensus']}\n")
        fh.write(alignment["text"])
    with open(f"{prefix}_junction_msa.fasta", "w") as fh:
        consensus_row = "".join(symbol or "-" for symbol, _, _ in alignment["columns"])
        fh.write(f">consensus\n{consensus_row}\n")
        for name, row in alignment["aligned"].items():
            fh.write(f">{name}\n{row}\n")
    print(f"Saved {prefix}_junction_alignment.txt")
    return alignment


def _segment_depths(bam_file: str, bam_name: str, windows: dict, refined_by_key: dict,
                    flank: int) -> list[dict]:
    """Median depth over the covered bases of each segment between consecutive
    breakpoints of a locus, and of the flanks outside them, relative to the mean
    of the two flanks, with the percentage of bases at depth 0. Zero-depth bases
    (mapping holes, repeats) are left out of the medians, otherwise they pull a
    segment with many of them towards 0. Breakpoints refined by a joined pair are
    used, else the predicted ones.
    """
    rows = []
    with pysam.AlignmentFile(bam_file, "rb") as bam:
        for locus in dict.fromkeys(k[0] for k in windows):
            keys = [k for k in windows if k[0] == locus]
            chrom = windows[keys[0]]["region"][0]
            if len(keys) < 2 or any(windows[k]["region"][0] != chrom for k in keys):
                continue
            positions = sorted(
                (refined_by_key[k][0] if k in refined_by_key else windows[k]["predicted"], k[1])
                for k in keys
            )
            bounds = ([max(0, positions[0][0] - flank)] + [p for p, _ in positions]
                      + [positions[-1][0] + flank])
            labels = (["flank"] + [f"{a}-{b}" for (_, a), (_, b) in zip(positions, positions[1:])]
                      + ["flank"])
            medians, zeros = [], []
            for start, end in zip(bounds, bounds[1:]):
                depth = bam_utils.depth_array(bam, chrom, start, end)
                covered = depth[depth > 0]
                medians.append(float(np.median(covered)) if covered.size else float("nan"))
                zeros.append(round(100 * float(np.mean(depth == 0)), 1) if len(depth) else float("nan"))
            base = np.nanmean([medians[0], medians[-1]])
            for label, start, end, median, zero in zip(labels, bounds, bounds[1:], medians, zeros):
                rows.append({
                    "bam": bam_name, "locus": locus, "segment": label, "chrom": chrom,
                    "start": start + 1, "end": end, "median_depth": median,
                    "relative_depth": round(median / base, 2) if base and not np.isnan(median) else None,
                    "pct_zero": zero,
                })
    return rows


# ---------------------------------------------------------------------------
# Main orchestration
# ---------------------------------------------------------------------------

def run(args) -> None:
    """Entry point for ``ardu junctions``."""
    fasta_output = f"{args.output}_soft_clipped_sequences.fasta"
    tsv_output = f"{args.output}.tsv"
    blast_output = f"{args.output}_BLAST_results.txt"
    bridges_output = f"{args.output}_bridging_pairs.tsv"
    summary_output = f"{args.output}_insert_summary.tsv"
    evidence_output = f"{args.output}_junction_summary.tsv"
    segments_output = f"{args.output}_segments.tsv"

    for path in (fasta_output, tsv_output):
        if os.path.exists(path):
            os.remove(path)

    allowed_pairs = _parse_allowed_pairs(getattr(args, "pairs", None))
    target = _read_target(args.loci) if getattr(args, "loci", None) else None
    marks = _read_marks(args.mutation) if getattr(args, "mutation", None) else None
    genes = None
    if getattr(args, "gff", None):
        from ardu.cli.regions import _read_chrom_map
        from ardu.locate import GeneTrack
        genes = GeneTrack(args.gff, args.gff_feature, args.gff_label, _read_chrom_map(args.chrom_map))
    canonical_pairs: list[tuple[int, int]] = []
    if allowed_pairs:
        seen: set = set()
        for a, b in allowed_pairs:
            key = _canonical_pair_key(a, b)
            if key not in seen:
                canonical_pairs.append(key)
                seen.add(key)

    bam_mapping: dict[str, str] = {}
    with open(args.bam_list) as fh:
        for line in fh:
            full = line.strip()
            if not full:
                continue
            base = os.path.basename(full)
            if base.endswith(".bam"):
                bam_mapping[base] = full

    # Accept either a direct path to a breakpoints TSV or an ArDuRun directory
    import glob as _glob
    if os.path.isdir(args.input):
        candidates = _glob.glob(os.path.join(args.input, "*_breakpoints.tsv"))
        if len(candidates) == 0:
            raise FileNotFoundError(
                f"No *_breakpoints.tsv found in {args.input}. "
                "Run 'ardu coverage' with --breakpoint first."
            )
        if len(candidates) > 1:
            raise ValueError(
                f"Multiple breakpoints files found in {args.input}:\n"
                + "\n".join(candidates)
                + "\nPlease specify one directly with -i."
            )
        breakpoints_path = candidates[0]
        print(f"Using breakpoints file: {breakpoints_path}")
    else:
        breakpoints_path = args.input

    breakpoints_df = pd.read_csv(breakpoints_path, sep="\t")
    breakpoints_df["bam_file"] = breakpoints_df["bam_file"].apply(
        lambda x: os.path.basename(x) + ".bam"
    )
    if (breakpoints_df["bam_file"] == "pooled.bam").any():
        print("Warning: pooled breakpoints (ardu coverage --plot-pooled) are not analysed by "
              "ardu junctions yet; only the per-sample breakpoints are used.")
    if args.plot_mode in ("pooled", "both") and (args.plot_evidence or args.report):
        print("Warning: --plot-evidence and --report are per sample; --plot-mode pooled "
              "only applies to the insert and softclip plots.")

    with open(tsv_output, "w") as out:
        out.write(
            "bam_file\tRead_name\tPosition\tClipping_position\t"
            "Clipping_end\tCIGAR\tMate_position\tInsert_size\tRegion\tBreakpoint\n"
        )
    with open(bridges_output, "w") as bf:
        bf.write("bam_file\tlocus\tread_name\tread_pos\tmate_pos\tinsert_size\t"
                 "orientation\tproper_pair\tbreakpoint_bridge\n")

    summary_rows: list[dict] = []
    evidence_rows: list[dict] = []
    segment_rows: list[dict] = []
    pooled_library: list[int] = []
    pooled_panels: dict = {}
    pooled_windows: dict = {}
    output_dir = os.path.dirname(args.output) or "."
    reference = getattr(args, "reference", None) or args.blast
    fasta = pysam.FastaFile(reference) if reference else None
    if args.blast:
        _ensure_blast_db(args.blast)
    align_reads = args.junction and (args.plot_evidence or args.report)
    if align_reads and not mafft_available():
        print("Warning: mafft not found; junction reads will not be aligned.")
        align_reads = False

    # ------------------------------------------------------------------
    # Per-BAM processing
    # ------------------------------------------------------------------
    for bam_basename, bam_file in bam_mapping.items():
        print(f"\n=== PROCESSING BAM: {bam_basename} ===")
        bam_name = bam_basename.removesuffix(".bam")

        # Breakpoint numbers restart for each sample and locus, so windows are
        # keyed by (locus, breakpoint) within this BAM.
        windows: dict[tuple, dict] = {}
        bkp_subset = breakpoints_df[breakpoints_df["bam_file"] == bam_basename]
        for _, row in bkp_subset.iterrows():
            bkp = row["breakpoint_number"]
            pos = row["position"]
            key = (row.get("locus", ""), bkp)
            windows[key] = {
                "region": (row["chromosome"], pos - args.extension, pos + args.extension),
                "predicted": pos, "seqs": [], "clips": [], "pairs": {}, "splits": {},
            }
            _extract_softclips(bam_file, windows[key]["region"], args.size,
                               fasta_output, tsv_output, bkp, windows[key])

        # ---- Insert sizes ----
        pairs_by_key = {k: w["pairs"] for k, w in windows.items()}
        library = _library_inserts(pairs_by_key)
        library_median, library_mad = _median_mad(library)
        if library_median is None:
            print(f"No proper FR pairs in the windows of {bam_name}; "
                  "discordant pairs are those not flagged proper by the aligner.")
        elif 2 * args.extension < library_median:
            print(f"Warning: windows of {2 * args.extension} bp are shorter than the "
                  f"library insert ({library_median:,.0f} bp) of {bam_name}; few pairs "
                  "will bridge two breakpoints. Consider a larger -e.")

        bridges = _bridging_pairs(
            pairs_by_key, {k: w["region"] for k, w in windows.items()},
            library_median, library_mad,
        )
        with open(bridges_output, "a") as bf:
            for (locus, b1, b2), pairs in bridges.items():
                chrom = windows[(locus, b1)]["region"][0]
                for name, (read_start, pair) in pairs.items():
                    bf.write(
                        f"{bam_basename}\t{locus}\t{name}\t{chrom}:{read_start + 1}\t"
                        f"{chrom}:{pair.mate_start + 1}\t{pair.insert}\t"
                        f"{pair.orientation}\t{pair.proper}\t{b1}-{b2}\n"
                    )

        # ---- Junction search ----
        locus_pairs = _locus_pairs(windows, canonical_pairs)
        junction_counts = None
        matches: list = []
        if args.junction:
            print(f"Searching junction reads for {bam_name}...")
            matches, junction_counts = _junction_search(bam_file, windows, locus_pairs)
            if getattr(args, "junction_fastq", False):
                write_junction_reads_fastq(bam_file, matches, output_dir, bam_name)
            else:
                write_junction_reads_fasta(matches, output_dir, bam_name)
        # junction reads count only once verified against the reference (and BLAST)
        verified_by_pair, built = None, None
        if args.junction and fasta is not None:
            verified_by_pair, built = _verify_junction_reads(matches, windows, fasta, args.blast)
            n_ver = sum(len(v) for v in verified_by_pair.values())
            n_uni = sum(bool(x["unique"]) for v in verified_by_pair.values() for x in v.values())
            print(f"Junction reads of {bam_name}: {len(matches)} found, {n_ver} cross a junction"
                  + (f", {n_uni} placed uniquely" if args.blast else ""))
        contig_route = args.junction and built is not None and mafft_available()

        # ---- Evidence per breakpoint pair ----
        pair_results = []
        for locus, b1, b2 in locus_pairs:
            verified = (None if verified_by_pair is None
                        else verified_by_pair.get((locus, b1, b2), {}))
            ev, panel = _pair_evidence(
                bam_name, locus, b1, b2, windows, bridges, junction_counts,
                library_median, library_mad, args.sv_type, args.min_support, verified,
            )
            contig_alignment = None
            if not ev["joined"] and contig_route and len(verified) >= args.min_support:
                # junction inside a repeat: the consensus of the verified reads may reach
                # unique sequence on both sides where no single read does
                contig_alignment = _junction_alignment(
                    ev, matches, (locus, b1), (locus, b2), None,
                    f"{args.output}_{bam_name}_{locus}_{b1}-{b2}",
                    getattr(args, "max_align_reads", 0), built, args.blast,
                )
                if contig_alignment is not None and contig_alignment["contig"] is not None:
                    stats = {k: ev[k] for k in ("aligned_reads", "consensus_length",
                                                "junction_depth", "junction_agreement",
                                                "inserted_bases", "expected_identity",
                                                "reads_for_alignment", "consensus_verified",
                                                "consensus_anchors") if k in ev}
                    ev, panel = _pair_evidence(
                        bam_name, locus, b1, b2, windows, bridges, junction_counts,
                        library_median, library_mad, args.sv_type, args.min_support, verified,
                        contig_alignment["contig"],
                    )
                    ev.update(stats)
                else:
                    contig_alignment = None
            if not ev["joined"]:
                if canonical_pairs:
                    print(f"Warning: {bam_name} {locus} BKP {b1}-{b2} not joined "
                          f"(support {ev['support']}, --min-support {args.min_support}).")
                    evidence_rows.append(ev)
                    pair_results.append((locus, b1, b2, ev, panel, None))
                continue
            alignment = contig_alignment
            if fasta is not None and ev["_ends"]:
                ev["_microhomology"] = microhomology_split(fasta, ev["chrom"], ev["_ends"])
                if ev["_microhomology"] is not None:
                    ev["microhomology"] = "".join(ev["_microhomology"])
            if (align_reads or contig_route) and alignment is None:
                alignment = _junction_alignment(
                    ev, matches, (locus, b1), (locus, b2), fasta,
                    f"{args.output}_{bam_name}_{locus}_{b1}-{b2}",
                    getattr(args, "max_align_reads", 0), built, args.blast,
                )
            evidence_rows.append(ev)
            pair_results.append((locus, b1, b2, ev, panel, alignment))

        joined = [(locus, b1, b2, ev) for locus, b1, b2, ev, *_ in pair_results if ev["joined"]]
        if not canonical_pairs:
            found = " ".join(f"{b1}-{b2}" for _, b1, b2, _ in joined)
            print(f"Joined breakpoint pairs in {bam_name}: "
                  + (f"--pairs {found}" if found else "none"))
        # breakpoints are refined by the joined pairs, split reads first
        refined_by_key: dict[tuple, tuple] = {}
        for locus, b1, b2, ev in sorted(joined, key=lambda j: j[3]["refined_by"] != "split_reads"):
            for bkp, n in ((b1, 1), (b2, 2)):
                if ev[f"bkp{n}_refined"] is not None:
                    refined_by_key.setdefault((locus, bkp), (
                        ev[f"bkp{n}_refined"], ev[f"bkp{n}_side"], ev["refined_by"]
                    ))
        segments = _segment_depths(bam_file, bam_name, windows, refined_by_key,
                                   args.segment_flank)
        segment_rows.extend(segments)
        segment_text = {
            locus: " | ".join(f"{r['segment']} {r['relative_depth']:.1f}"
                              for r in segments if r["locus"] == locus
                              and r["relative_depth"] is not None)
            for locus in {r["locus"] for r in segments}
        }
        for key, w in windows.items():
            if key not in refined_by_key and w["clips"]:
                refined_by_key[key] = (*_top_clip(w["clips"]), "softclips")
        window_plots = {
            key: {"title": f"{bam_name} | {key[0]} BKP {key[1]}", "clips": w["clips"],
                  "predicted": w["predicted"], "refined": refined_by_key.get(key)}
            for key, w in windows.items()
        }

        if canonical_pairs:
            panels = [panel for *_, panel, _ in pair_results]
        else:
            panels = []
            for (locus, bkp), pairs in pairs_by_key.items():
                panel = {
                    "locus": locus, "panel": str(bkp), "class": "discordant",
                    "pairs": [p for _, p in pairs.values()
                              if _is_discordant(p, library_median, library_mad)],
                    "size": None,
                }
                _finish_panel(panel, library_median, library_mad, args.sv_type)
                panels.append(panel)
        summary_rows.extend(_summary_rows(bam_name, library, library_mad, panels))

        # ---- Per-BAM plots ----
        if args.plot_insert and args.plot_mode in ("per-bam", "both") and panels:
            _plot_insert_sizes(panels, f"{args.output}_{bam_name}_insert_dist.png")
        if args.plot_softclip and args.plot_mode in ("per-bam", "both") and windows:
            _plot_softclip_positions(list(window_plots.values()),
                                     f"{args.output}_{bam_name}_softclip_dist.png")
        if args.plot_evidence:
            for locus in dict.fromkeys(k[0] for k in windows):
                rows = [r for r in segments if r["locus"] == locus]
                locus_joined = [ev for _, _, _, ev in joined if ev["locus"] == locus]
                if len(rows) >= 3 and any(ev["sv_type"] in ("deletion", "duplication")
                                          for ev in locus_joined):
                    _plot_overview(bam_name, locus, rows,
                                   f"{args.output}_{bam_name}_{locus}_overview.png",
                                   target, marks, genes)
            for locus, b1, b2, ev, panel, alignment in pair_results:
                if not ev["joined"]:
                    continue
                ev["_segments"] = segment_text.get(locus)
                rows = [r for r in segments if r["locus"] == locus]
                profile = (dict(bam_name=bam_name, locus=locus, segments=rows, target=target,
                                marks=marks, genes=genes) if len(rows) >= 3 else None)
                ev["_overview"] = len(rows) >= 4
                _plot_evidence(
                    ev, (window_plots[(locus, b1)], window_plots[(locus, b2)]), panel,
                    f"{args.output}_{bam_name}_{locus}_{b1}-{b2}_evidence.png",
                    alignment, profile,
                )

        if args.report:
            for locus in dict.fromkeys(k[0] for k in windows):
                results = [(b1, b2, ev, panel, alignment)
                           for l, b1, b2, ev, panel, alignment in pair_results if l == locus]
                for _, _, ev, _, _ in results:
                    ev["_segments"] = segment_text.get(locus)
                path = f"{args.output}_{bam_name}_{locus}_report.pdf"
                _write_report(bam_name, locus, results, window_plots,
                              [r for r in segments if r["locus"] == locus], path, target, marks,
                              genes)
                if any(ev["joined"] for _, _, ev, _, _ in results):
                    print(f"Saved {path}")

        # Pooled accumulation
        if args.plot_mode in ("pooled", "both"):
            pooled_library.extend(library)
            for panel in panels:
                pooled = pooled_panels.setdefault(
                    (panel["locus"], panel["panel"]),
                    {**panel, "pairs": [], "sizes": []},
                )
                pooled["pairs"].extend(panel["pairs"])
                pooled["sizes"].append(panel["size"])
            for key, w in window_plots.items():
                pooled = pooled_windows.setdefault(
                    key, {"clips": [], "predicted": [], "refined": []}
                )
                pooled["clips"].extend(w["clips"])
                pooled["predicted"].append(w["predicted"])
                if w["refined"] is not None:
                    pooled["refined"].append(w["refined"])

    # ------------------------------------------------------------------
    # BLAST
    # ------------------------------------------------------------------
    if args.blast:
        print("\n=== RUNNING BLAST ON ALL SOFTCLIPS ===")
        _run_blast(fasta_output, args.blast, blast_output)
        filtered_output = f"{args.output}_BLAST_filtered_pairs.txt"
        _filter_blast_hits(blast_output, breakpoints_df, args.extension,
                           filtered_output, allowed_pairs)

    # ------------------------------------------------------------------
    # Pooled plots
    # ------------------------------------------------------------------
    if args.plot_mode in ("pooled", "both") and pooled_panels:
        library_median, library_mad = _median_mad(pooled_library)
        panels = list(pooled_panels.values())
        for panel in panels:
            if panel["class"] == "bridging":
                panel["size"] = float(np.median(panel["sizes"]))
            _finish_panel(panel, library_median, library_mad, args.sv_type)
        summary_rows.extend(_summary_rows("pooled", pooled_library, library_mad, panels))
        if args.plot_insert:
            print("Plotting pooled insert-size distributions by pair...")
            _plot_insert_sizes(panels, f"{args.output}_pooled_insert_dist_by_pair.png")
    if args.plot_mode in ("pooled", "both") and args.plot_softclip and pooled_windows:
        print("Plotting pooled softclip distributions...")
        _plot_softclip_positions(
            [{"title": f"pooled | {locus} BKP {bkp}", "clips": w["clips"],
              "predicted": float(np.median(w["predicted"])),
              "refined": Counter(w["refined"]).most_common(1)[0][0] if w["refined"] else None}
             for (locus, bkp), w in pooled_windows.items()],
            f"{args.output}_pooled_softclip_dist.png",
        )

    summary_columns = ["bam", "locus", "panel", "class", "orientation", "n", "median",
                       "q1", "q3", "mad", "sv_type", "expected"]
    pd.DataFrame(summary_rows, columns=summary_columns).to_csv(
        summary_output, sep="\t", index=False, na_rep="NA", float_format="%.1f"
    )
    evidence_columns = [
        "bam", "locus", "pair", "chrom", "bkp1_predicted", "bkp2_predicted",
        "bkp1_refined", "bkp1_side", "bkp2_refined", "bkp2_side", "refined_by",
        "joined", "support", "sv_type", "size", "split_reads", "split_reads_at_junction", "junction_reads",
        "junction_reads_verified", "junction_reads_unique",
        "softclips_bkp1", "softclips_bkp2", "bridging_pairs", "pair_orientation",
        "insert_median", "insert_expected", "microhomology", "aligned_reads",
        "consensus_length", "junction_depth", "junction_agreement", "inserted_bases",
        "expected_identity", "reads_for_alignment", "consensus_verified", "consensus_anchors",
    ]
    pd.DataFrame(evidence_rows, columns=evidence_columns).astype(
        {c: "Int64" for c in ("bkp1_refined", "bkp2_refined", "size", "junction_reads",
                              "junction_reads_verified", "junction_reads_unique",
                              "aligned_reads", "consensus_length", "junction_depth")}
        | {c: "Float64" for c in ("insert_median", "insert_expected")}
    ).round({"insert_median": 0, "insert_expected": 0}).astype(
        {"insert_median": "Int64", "insert_expected": "Int64"}
    ).to_csv(evidence_output, sep="\t", index=False, na_rep="NA")
    print(f"\nBridging pairs saved to {bridges_output}")
    print(f"Insert size summary saved to {summary_output}")
    print(f"Junction evidence saved to {evidence_output}")
    pd.DataFrame(segment_rows, columns=[
        "bam", "locus", "segment", "chrom", "start", "end", "median_depth", "relative_depth",
        "pct_zero",
    ]).to_csv(segments_output, sep="\t", index=False, na_rep="NA")
    print(f"Segment depths saved to {segments_output}")
    print("Done.")
