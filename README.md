# Introducing Ar(chitecture of)Du(plications)
**Please bear with me as this readme -like ArDu- is still a Work In Progress**

ArDu is a tool designed to screen target loci for genomic duplications, provide estimates of their copy number, and identify their genetic architecture (i.e. breakpoints, copy numbers, secondary rearrangements). As it is entirely written in Python, it should be modular and easy enough to modify to accommodate the user's specific needs.

ArDu is now a proper Python package with six subcommands:

| Subcommand | Description |
|---|---|
| `ardu regions` | Build the region file from gene names and a gff/gtf, or by blast |
| `ardu coverage` | Depth-of-coverage analysis, normalisation, copy number estimation, breakpoint detection |
| `ardu genotype` | Amino acids at known codons, and their copies in duplicated loci |
| `ardu softclips` | Extract soft-clipped sequences around breakpoints, run BLAST |
| `ardu junctions` | Junction evidence (split reads, bridging pairs, verified junction reads), junction sequence, insert-size and softclip plots |
| `ardu parse` | Extract individual metric columns from a coverage tsv |

## Table of contents

- [Quick start](#quick-start)
- [Example run](#example-run-anopheles-gambiae-ace-1-duplication)
- [Installation](#installation)
- [ardu regions](#ardu-regions)
- [ardu coverage](#ardu-coverage)
- [ardu genotype](#ardu-genotype)
- [ardu softclips](#ardu-softclips)
- [ardu junctions](#ardu-junctions)
- [ardu parse](#ardu-parse)
- [Output files](#output-files)
- [Milesi's lab addendum](#milesis-lab-addendum)
- [Debugging](#debugging)
- [Gene copy number estimates, word of caution and best practices](#gene-copy-number-estimates-word-of-caution-and-best-practises)
- [Reference](#reference)

## Quick start

### Minimal run:
```bash
ardu coverage -b bamlist.txt -r regions.txt -n Reference -o output_prefix
```

### With a GC check and random normalisation windows on the autosomes:
```bash
ardu coverage -b bamlist.txt -r regions.txt -o run1 --fasta genome.fa \
  --norm-random 1000 --norm-chroms 2L 2R 3L 3R

# later runs reuse the same windows
ardu coverage -b bamlist2.txt -r regions.txt -o run2 --fasta genome.fa \
  -n ArDuRun-run1-DATE/run1_norm_windows.bed
```

### With plotting and breakpoint detection:
```bash
ardu coverage -b bamlist.txt -r regions.txt -n Reference -o output_prefix \
  --plot png --plot-threshold 1.4 --breakpoint ruptures --bkp-model l2 --bkp-pen 10
```

### Full junction evidence pipeline:
```bash
ardu coverage -b bamlist.txt -r regions.bed -n reference -o run1 \
  --plot png --breakpoint ruptures

ardu junctions -b bamlist.txt -i ArDuRun-run1-DATE/run1_breakpoints.tsv \
  -s 30 -e 1000 --pairs 1-2 --junction \
  --blast reference.fa --plot-insert --plot-softclip \
  -o JunctionTest
```

## Example run: *Anopheles gambiae* ace-1 duplication

The ace-1 locus is known to be involved in insecticide resistance due to a gene duplication in *Anopheles gambiae* mosquitoes. Using a wild-caught sample from Yopougon (Ivory Coast) we identified the same large tandem duplication spanning ~203 kb overlapping the ace-1 locus and 9 other genes.

The inputs are in `examples/ace1/`: the reads of this sample over AgamP4_2R:3.30-3.80 Mb (the duplication and its flanks) and AgamP4_X:8.040-8.065 Mb (the normalisation region), the region and plot beds, and AgamP4_2R up to 3.8 Mb as reference (original coordinates). Run the commands from that folder. The outputs shown below are in `docs/ExampleRun/ArDuRun-ArduExampleRun-2026-10-15/`.

### Step 1: Coverage analysis and breakpoint detection

```bash
cd examples/ace1
ardu coverage -b bamlist.txt -n reference -r ace1.bed -o ArduExampleRun \
  --plot png --plot-interval ace1plot.bed --plot-slw 2500 --plot-bin 500 \
  --plot-target --plot-doclim 0.5 20 --plot-ylim 0 10 --plot-param \
  --breakpoint ruptures
```

The normalised depth of coverage rises from ~1 to ~2.2 at breakpoint 1 (AgamP4_2R:3,437,249) and drops back at breakpoint 2 (AgamP4_2R:3,640,152), consistent with a tandem duplication. The two predicted breakpoints are numbered in the same order as the `_breakpoints.tsv` output.

<p align="center">
  <img src="docs/ExampleRun/ArDuRun-ArduExampleRun-2026-10-15/ace-1-plots/Yop16-60_ace-1_plot.png" width="800">
</p>

### Step 2: Junction evidence

```bash
mkdir -p ArDuRun-ArduExampleRun-DATE/junctions
ardu junctions -b bamlist.txt -i ArDuRun-ArduExampleRun-DATE \
  -s 30 -e 1000 --pairs 1-2 --junction \
  --blast AgamP4_2R_1-3800000.fa --plot-insert --plot-softclip --plot-evidence --report \
  -o ArDuRun-ArduExampleRun-DATE/junctions/JunctionTest
```

Fifteen split reads join the two breakpoints at the same junction, which refines them to AgamP4_2R:3,436,927 (left clips, first base of the duplicated segment, 322 bp upstream of the coverage prediction) and 3,639,835 (right clips, last base, 317 bp upstream). Both match the breakpoints confirmed by Assogba et al. (2016) within 1 bp. The clip sides make it a tandem duplication of 202,909 bp. Seven read pairs bridge the junction, all in RF orientation, and 13 reads contain the softclips sequences of both breakpoints.

Aligned with MAFFT, the 15 reads crossing the junction reconstruct a 213 bp sequence: the end of the copy is joined to its start through a single inserted G, next to 1 bp of microhomology (C). The full evidence is in `JunctionTest_junction_summary.tsv` and shown below:

<p align="center">
  <img src="docs/ExampleRun/ArDuRun-ArduExampleRun-2026-10-15/junctions/JunctionTest_Yop16-60_ace-1_1-2_evidence.png" width="900">
</p>

---

## Installation

### From GitHub (recommended):
```bash
git clone https://github.com/ClaretJeanLoup/ArDu.git
cd ArDu
pip install -e .
```

Or directly without cloning:
```bash
pip install git+https://github.com/ClaretJeanLoup/ArDu.git
```

Both install the latest code on `main`. To install a given release, add its tag:
```bash
pip install git+https://github.com/ClaretJeanLoup/ArDu.git@v2.1.0
```

### With conda:
`environment.yml` holds a minimal environment (the dependencies below, plus BLAST for `--blast` and pytest for the tests) and installs ArDu from the clone:
```bash
git clone https://github.com/ClaretJeanLoup/ArDu.git
cd ArDu
conda env create -f environment.yml
conda activate ardu
```

This installs all dependencies automatically and registers the `ardu` command.

### Dependencies
All dependencies are resolved automatically by pip:
`pysam`, `numpy`, `pandas`, `matplotlib`, `seaborn`, `ruptures`, `tqdm`, `pyahocorasick`, `scikit-learn`, `biopython`

### Verify installation:
```bash
ardu --help
```

### Run the tests:
The tests build small synthetic bams with known duplications and specifications (copy number, low MAPQ reads, junction reads, homopolymer lengths), so no data is needed:
```bash
pip install -e ".[test]"   # or use the conda environment above
pytest
```

---

## ardu regions

Builds the `-r` region file of `ardu coverage`, either from gene names and a gff3 or gtf annotation, or from sequences blasted against the reference. Coordinates are 1 based, as in gff and blast.

### From gene names and an annotation
```bash
ardu regions -g genes.gff3.gz -l loci.txt -o run1 --feature exon \
  --chrom-map chroms.txt --fasta genome.fa --plot-margin 100000
```
`loci.txt` has one gene or transcript per line, optionally followed by the locus name to use in -r file. Lines sharing a locus name are pooled, and a line can also be a region:
```
AGAP001356   ace-1
AGAP000002
AgamP4_2R:3400000-3410000   flank
```
A name is searched, ignoring case, in the `ID`, `Name`, `Alias`, `gene`, `gene_name`, `gene_id`, `locus_tag`, `locus`, `sequence_name`, `transcript_id` and `transcript_name` fields, and in `Dbxref` with or without its database prefix (i.e. `VectorBase:AGAP001356`). Exons or CDS are merged across isoforms, so the user should give a transcript ID to keep one isoform. A name that is not found or that matches several genes stops the run.

### From sequences, by blast
```bash
ardu regions -q loci.fa --reference genome.fa -o run1
```
Each sequence of `loci.fa` (cDNA, CDS or genomic) is a locus, named by the first word of its header. Its hits are called into the best collinear set (same chromosome and strand, in query order, at most `--max-intron` bp apart), so a cDNA query gives one interval per exon. Use `--task dc-megablast` for sequences from another species. The run warns, and flags the locus `second_copy` in `<prefix>_hits.tsv`, when the reference holds another copy of the locus or of part of it with at least `--second-ratio` of the chosen hits: copies close together can otherwise be mixed in one, so check these loci. Hit edges can extend a few bases past exon boundaries, and exons shorter than the blast word size (28 bp with megablast, 11 with blastn) can be missed.

### Arguments

| Argument | Description | Default |
|---|---|---|
| `-g, --gff` | gff3 or gtf annotation, can be gzipped. Needs `-l`. Give either `-g` or `-q`. | |
| `-l, --loci` | With `-g`: genes, transcripts or regions, one per line, optionally followed by a locus name in which case it will be reported to the output file. | |
| `-q, --query` | Multifasta of target locus sequences, one per locus. Needs `--reference`. | |
| `--reference` | With `-q`: reference fasta of the bams. | |
| `-o, --outfile` | Prefix of the output files. | |
| `--feature` | `exon`, `CDS` or `gene` (whole span). With `-q`, `exon` and `CDS` keep the hits and `gene` their span. | `exon` |
| `--pad` | Bases added on each side of every interval. | `0` |
| `--chrom-map` | Two columns: chromosome name in the annotation, name in the bams (e.g. `NT_078266.2 AgamP4_2R` for the RefSeq AgamP4 gff). | `None` |
| `--fasta` | Reference fasta of the bams: checks the chromosome names and clips padded intervals to the chromosome ends. With `-q` the `--reference` is used. | `None` |
| `--plot-margin` | Also write `<prefix>_plot.bed` for coverage's `--plot-interval`, each locus span extended by this many bases on each side. | `None` |
| `--task` | blastn task: `megablast`, `dc-megablast` or `blastn`. | `megablast` |
| `--evalue`, `--threads` | blastn e-value and threads. | `1e-10`, `1` |
| `--max-intron` | Largest gap (bp) on the reference between two hits of one series. | `50000` |
| `--min-intron` | Hits are cut where the reference has a run of at least this many bases missing from the query, an intron bridged by a gapped hit (frequent with `--task blastn` on species with smaller introns like C.elegans). | `20` |
| `--hit-overlap` | Overlap (bp) allowed between consecutive hits. | `30` |
| `--min-cover` | Warn when the chosen hits cover less of the query than this. | `0.8` |
| `--second-ratio` | Warn when another copy scores at least this fraction of the chosen hits, i.e. multiple copies or homeologues.| `0.9` |

### Output files

| File | Content |
|---|---|
| `<prefix>_regions.bed` | The region file for `-r`. |
| `<prefix>_plot.bed` | Plot intervals for `--plot-interval` (if `--plot-margin` used). |
| `<prefix>_blast.tsv` | Raw blast hits (`-q`), tabular with columns `qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen btop`. |
| `<prefix>_hits.tsv` | Chosen hits per locus (`-q`): position, strand, number of hits, query cover, identity, chain score, best second chain outside the locus and its score ratio, number of hits with another placement, flags (`low_cover`, `second_copy`). |

---

## ardu coverage

Depth-of-coverage analysis across target loci, normalisation by a reference region, optional plotting and breakpoint detection.

### Example run: *Anopheles gambiae* ace-1 gene duplication
```bash
ardu coverage -b bamlist.txt -n reference -r ace1.bed -o AgambR \
  --plot png --plot-interval ace1plot.bed --plot-slw 2500 --plot-bin 500 \
  --plot-target --plot-doclim 0.5 20 --plot-ylim 0 10 --plot-param \
  --breakpoint ruptures
```

### Resuming an interrupted run
The result of each bam is saved in `checkpoints/` of the run folder as soon as it is done. If the run is killed, or some bams could not be read (they are listed in `<prefix>_failed_bams.txt` and in a warning at the end), run the same command with `--resume` and the run folder:
```bash
ardu coverage -b bamlist.txt -n reference -r ace1.bed -o AgambR --resume ArDuRun-AgambR-2026-11-18
```
Bams with a checkpoint are not read again; the others are processed, then all tables and figures are written as in a single run (same tables, in the order of the bam list). The options are saved in `run_settings.json` (input files by content), and a resume is refused if any option that changes the result of a bam differs; `-t`, `--warn-zero`, `--gc-warn` and `--mutation` may change. With `--norm-random`, the windows of `_norm_windows.bed` are reused. `--mutation` counts are read again from every bam at the end of each run.

### Arguments

| Argument | Description | Default |
|---|---|---|
| **Mandatory** | | |
| `-b, --bam` | File listing bam paths, one per line. All bams must be indexed (`samtools index`). | |
| `-r, --region` | 4-column tab-delimited bed-like file: `chromosome start stop locus_name`, 1-based and inclusive as in gff (a 0-based bed from bedtools needs 1 added to its starts). Regions sharing a name are pooled. [`ardu regions`](#ardu-regions) builds it from gene names or sequences. | |
| `-n, --norm` | Name of the normalisation locus in the region file, or a region file of its own (e.g. the `_norm_windows.bed` of an earlier run). Give either `-n` or `--norm-random`. | |
| `-o, --outfile` | Prefix for output file names. | |
| **GC check and random normalisation windows** | | |
| `--fasta` | Reference fasta (indexed) of the bams. Writes `_gc.tsv` with the GC of each locus and of the normalisation, and warns when they differ by more than `--gc-warn` points. | `None` |
| `--gc-warn` | GC difference (percentage points) above which a locus is flagged. At 55-60% GC, depth changes by about 0.5% per point in a typical library and up to 5% in a steep one. | `3` |
| `--norm-random` | Normalise on N random windows instead of a locus (needs `--fasta`). The windows are written to `_norm_windows.bed`; pass that file to `-n` to reuse them. | `None` |
| `--norm-size` | Size (bp) of the random windows. | `1000` |
| `--norm-gc` | `match`: keep windows within 2 GC points of the median GC of the loci; `any`: no GC selection. | `match` |
| `--norm-chroms` | Contigs to draw windows from, e.g. the autosomes. | contigs of at least 1 Mb |
| `--norm-ignore` | Loci of the region file left out of the GC the windows match, e.g. an old reference locus. They are still reported and kept at `--norm-margin`. | `None` |
| `--norm-exclude` | bed of regions the windows must avoid (known CNVs, repeats). | `None` |
| `--norm-margin` | Distance (bp) kept between the windows and every locus of the region file. | `50000` |
| `--norm-seed` | Random seed of the window draw. | `1` |
| **Read filters** | | |
| `--min-mapq` | Minimum mapping quality of reads counted in depth and mutation counts. Lower it for loci with identical paralog copies in the reference, whose reads get MAPQ 0. | `20` |
| `--min-baseq` | Minimum base quality counted in depth and mutation counts. | `13` |
| `--exclude-zero-depth` | Leave bases with depth 0 out of the mean, median, sd, RCN and its interval. By default they count as 0, so a locus with more than half of its bases uncovered gets a median, and an RCN, of 0. CovBases is the same in both modes. | `False` |
| **Coverage QC** | | |
| `--min-cov` | Depth of the `PctMinCov` field (percentage of the locus bases at this depth or more) and of `_region_qc.tsv`. | `3` |
| `--warn-zero` | Flag a region of `_region_qc.tsv` with at least this percentage of its bases at depth 0, and warn when a locus of several regions has one: an uncovered exon is hidden in the median of the whole locus. | `50` |
| **RCN uncertainty** | | |
| `--rcn-ci` | Add a 95% interval to each RCN from N block bootstrap replicates (two extra fields per cell). | `0` (off) |
| `--ci-block` | Block size (bp) of the bootstrap; bases are resampled in blocks because neighbouring bases share reads. | `500` |
| `--ci-seed` | Random seed of the bootstrap. | `1` |
| **Parallelism** | | |
| `-t, --threads` | Number of parallel bam processing workers. | `1` |
| `--resume` | Run folder of an interrupted run to complete (see above). | `None` |
| **Plotting** | | |
| `--plot` | Produce per-sample plots. Accepts: png, jpeg, jpg, pdf, svg, eps. | `None` |
| `--plot-threshold` | Minimum normalised coverage to trigger plotting. | `1.4` |
| `--plot-interval` | Tab-delimited file of custom plot intervals: `locus_name\tchrom:start-stop`. | `None` |
| `--plot-proportion` | Extend plot window to X times the locus span. | `2` |
| `--plot-auto` | Automatically expand the plot interval by probing coverage outward. | `False` |
| `--probe-size` | Probe window size (bp). | `500` |
| `--probe-threshold` | Coverage ratio threshold for probe evaluation. | `0.8` |
| `--probe-number` | Number of probes per extension round. | `20` |
| `--probe-spacing` | Distance between probe starts (bp). | `1000` |
| `--probe-drops` | Consecutive low-coverage probes required to stop extension. | `10` |
| `--max-extension` | Maximum extension on each side of the target (bp). | `5000000` |
| `--plot-slw` | Sliding window size (bp) for coverage smoothing. | `1000` |
| `--plot-ylim` | Y-axis limits: two numbers, e.g. `0 4`. | `None` |
| `--plot-doclim` | Min and max normalised DoC for plotting. Supports `min`/`max`. | `None` |
| `--plot-target` | Highlight the target region on the plot. | `False` |
| `--plot-force` | Force plotting regardless of coverage threshold. | `False` |
| `--plot-covar` | Overlay covariance and variance tracks. | `False` |
| `--plot-bin` | Genomic bin size (bp) applied on top of sliding window. | `None` |
| `--plot-dpi` | Plot resolution (DPI). | `300` |
| `--plot-param` | Print run parameters on the plot. | `False` |
| `--plot-pooled` | Produce an additional pooled plot per locus with one line per sample. Combined with `--breakpoint ruptures`, runs multivariate ruptures across all samples jointly. | `False` |
| `--plot-pooled-raw` | Show per-base normalised scatter on pooled plots. | `False` |
| **Probe profiling** | | |
| `--probe-profile` | Build per-sample probe profiles around each locus. Combined with `--plot-pooled`, groups samples by structural similarity before running pooled ruptures. | `False` |
| `--probe-cluster-dist` | Maximum Hamming distance for probe-profile clustering. Lower = stricter grouping. | `0.15` |
| `--probe-n-each-side` | Number of probes on each side of the target. | `20` |
| `--probe-profile-out` | Write `_probe_profiles.tsv` with per-sample profile strings. | `False` |
| **Breakpoint detection** | | |
| `-bkp, --breakpoint` | Breakpoint detection method: `ruptures` or `rollingaverage`. | `None` |
| `--bkp-slw` | Window size for rolling-average detection (bp). | `1000` |
| `--bkp-nb` | Expected number of breakpoints (ruptures). | `2` |
| `--bkp-pen` | Find the number of breakpoints with a penalty instead of `--bkp-nb` (also for the pooled breakpoints of `--plot-pooled`, each sample scaled by its own noise). ruptures then runs on the mean normalised depth per bin (`--plot-bin`, else 500 bp), keeping a breakpoint when it lowers the cost by more than this value times the noise variance times log(number of bins), so the same value works whatever the depth, noise and region length. Each breakpoint is then placed at base level within 5 bins. About 10 suits depth data (both ace-1 examples: 2 and 4 breakpoints within 300 bp of their junctions); lower values find smaller steps. | `None` |
| `--bkp-model` | ruptures cost model. | `l2` |
| `--bkp-algo` | ruptures algorithm. | `BottomUp` |
| `--bkp-threshold` | Shift threshold for rolling-average method. | `0.5` |
| `--bkp-passes` | Smoothing passes for rolling-average method. | `1` |
| **Genotyping** | | |
| `--mutation` | Tab-delimited file: `chromosome position [mutation_name]`. Returns per-nucleotide read counts at each position. | `None` |
| `--mutation-indels` | With `--mutation`, also count reads with an insertion or a deletion right after each position (vcf-style anchor) and the length of the homopolymer run that follows it in each read. | `False` |

---

## ardu genotype

Reads the codon of known mutations in each read (or read pair), translates it, and with the coverage output of `ardu coverage` shares the copies of the locus between the susceptible (S, reference), resistant (R, named in the mutation) and other (O) amino acids, e.g. `2S2R` for a duplicated heterozygote. The three bases come from the same molecule, which the per-position counts of `ardu coverage --mutation` cannot tell.

```bash
ardu genotype -b bams.txt -m mutations.tsv -f reference.fa -o run1 \
    -c ArDuRun-run1-2026-10-29/run1_coverage.tsv
```

The mutation file has six tab-separated columns: chromosome, start, stop (1-based, inclusive, the three bases of the codon), gene, mutation name and strand of the gene (`forward`/`reverse` or `+`/`-`). The gene must match a locus of the coverage file. Mutation names are of the form `G119S`, or `L1014S/F` for several resistant amino acids; the run stops when the reference codon does not translate to the first amino acid of the name.

```
AgamP4_2R	3492074	3492076	ace-1	G119S	forward
```

How the copies are shared:
- The locus has RCN x 2 copies (RCN x 1 with `--haploid all`). It counts as duplicated above `--dup-rcn` copies per expected copy; below that, it keeps its ploidy, so an RCN of 1.3 gives 2 copies, not 3. Without `-c`, every locus is taken as not duplicated.
- An amino acid gets copies when it has at least `--min-reads` reads and at least half a copy's share of them, 0.5 / copies (or `--min-frac` if higher). This keeps a single resistant copy in a highly amplified sample (12.5% of the reads at 4 copies) while leaving out sequencing errors.
- The copies are shared in proportion to the sum of reads by largest reminder, so they always add up to the total.

### Arguments

| Argument | Description | Default |
|---|---|---|
| `-b` / `--bam` | File listing bam paths, one per line. | required |
| `-m` / `--mutation` | Mutation file (see above). | required |
| `-f` / `--fasta` | Reference fasta (indexed) of the bams. | required |
| `-o` / `--outfile` | Prefix of the output file `<prefix>_codons.tsv`. | required |
| `-c` / `--coverage` | Coverage output of `ardu coverage`, for the RCN of each gene. | `None` |
| `--translation-table` | NCBI translation table. | `1` |
| `--min-mapq` | Minimum mapping quality of the reads. | `40` |
| `--min-baseq` | Minimum base quality of each base of the codon. | `20` |
| `--min-depth` | Minimum codons read; below it the genotype is NA. | `10` |
| `--min-reads` | Minimum reads for an amino acid to get a copy. | `3` |
| `--min-frac` | Minimum share of the reads for an amino acid to get a copy (half a copy applies when higher). | `0.05` |
| `--dup-rcn` | Copies per expected copy above which a locus counts as duplicated. | `1.4` |
| `--haploid` | Chromosomes with one copy (e.g. X in males), or `all`. The normalisation locus is taken as diploid unless `all`. | none |

### Output

`<prefix>_codons.tsv` has one row per mutation and one column per sample, like the coverage output. Format: `Genotype;ReadsS;ReadsR;ReadsO;Depth;RCN;Codons;Flags`, e.g. `2S2R;26;26;0;52;2.2;AGC:26:S,GGC:26:G;.` for Yop16-60 at ace-1 G119S. `Codons` lists `codon:reads:amino acid` on the coding strand. Flags: `low_depth`, `rcn_NA`, `R_below_threshold` (resistant reads present but under the threshold), `unplaced_<aa>` (kept, but no copy left for it) and `indel_reads_<n>` (reads with an indel in the codon, left out).

---

## ardu softclips

Extracts soft-clipped sequences from bam files around each breakpoint, writes them to fasta, and optionally runs BLAST against a reference genome to identify cross-mapping between breakpoints.

```bash
ardu softclips -b bamlist.txt -i run1_breakpoints.tsv -o run1 \
  -s 30 -e 30 --blast reference.fa --plot
```

### Arguments

| Argument | Description | Default |
|---|---|---|
| `-b, --bam_list` | File listing bam paths, one per line. | |
| `-i, --input` | Breakpoints tsv from `ardu coverage`. | |
| `-o, --output` | Output file prefix. | |
| `-s, --size` | Minimum soft-clip length to extract (bp). | `30` |
| `-e, --extension` | Region to search around each breakpoint (bp). | `30` |
| `--blast` | Reference genome fasta; triggers BLAST run and hit filtering. | `None` |
| `--pairs` | Allowed breakpoint pairs, e.g. `--pairs 1-2 3-4`. | `None` |
| `--plot` | Plot softclip density per sample per breakpoint. | `False` |

---

## ardu junctions

Full junction-evidence pipeline. Uses the breakpoints tsv from `ardu coverage` to:
1. Extract soft-clipped sequences around each breakpoint
2. Detect bridging read pairs (mates mapping at different breakpoints)
3. Optionally find junction reads (reads holding softclip sequences of two breakpoints, by Aho-Corasick string search) and verify that they cross the junction
4. Optionally run BLAST on all extracted softclips
5. Summarise and plot the insert size of read pairs, and plot softclip pileups

#### Insert sizes

Pairs are taken from the reads overlapping each breakpoint window (`-e`), keeping primary alignments that pass the mapping quality and flag filters, with the mate on the same chromosome. Each pair is counted once. The insert is the distance between the 5' ends of the two mates (the fragment length for a normal pair), computed from the mate CIGAR (`MC` tag, or `TLEN` without it), and the orientation is FR, RF, FF or RR.

The library insert is the median of the proper FR pairs. A pair is discordant when it is not FR or is more than 4 SD (from the MAD) above the library insert. With `--pairs`, the discordant pairs joining two breakpoints are compared with the insert expected for the SV: `S + L` in FR for a deletion of size `S`, `|L - S|` in RF for a tandem duplication (`L`, the library insert). Bridging pairs need windows wider than the library insert, so use a large `-e` (e.g. 1000).

#### Kinds of evidence

A deletion or a tandem duplication fuses two places of the reference. That fusion point is the **junction**: its sequence is not in the reference, so the reads that cross it align in pieces, or not at all. For a tandem duplication, the end of copy 1 (breakpoint B) is fused to the start of copy 2 (breakpoint A):

```
reference:     ----A==========B----
duplication:   ----A==========B|A==========B----
                               ^ junction (B fused to A)
```

ArDu looks for four kinds of evidence in a window of `-e` bp on each side of each predicted breakpoint:

| Evidence | What it is | What it shows |
|---|---|---|
| **Softclip** | The end of a read that the aligner could not place (`S` in the CIGAR), at least `-s` bp long. | Something happens at this position, but not where the other side of the junction is. |
| **Split read** | A read the aligner placed in two pieces: its primary alignment clipped in one window, its supplementary alignment (`SA` tag, passing the mapping quality filter) clipped in the other. | The two breakpoints are joined, and where, to the base. |
| **Bridging pair** | A discordant pair with one mate in each window, whose orientation or insert does not fit the reference: RF for a tandem duplication, FR with an insert longer than the library for a deletion. | The two breakpoints are joined, but not the junction sequence. Needs windows wider than the library insert. |
| **Junction read** (`--junction`) | A read that holds a softclip sequence from each of the two windows, found by exact string search (Aho-Corasick) among the reads of the region and the unmapped reads. | Nominates reads that cross the junction, including those the aligner left unplaced or unsplit. Counted only once verified (below). |

The softclip sequences collected at each breakpoint are the sequence of the other side of the junction: a read aligned at A and clipped there carries, in its clip, the sequence that precedes the junction, which comes from B. So in a junction read the part that matches a clip collected at A aligns near B, and the other way round:

```
junction read:   BBBBBBB[ clip from A ][ clip from B ]AAAAAAA
                 aligns upstream of B  |  aligns downstream of A
                                junction point
```

**Why junction reads are checked.** The string search has no position and no mapping quality: any read holding the two sequences counts, wherever it comes from. When a breakpoint lies in or next to a repeat (a transposable element, say), its softclips are mostly repeat sequence, and reads from every other copy of the repeat match them; a pair can then gather thousands of junction reads with no split read and no bridging pair. A junction read only counts when it passes two checks:

1. **Position.** Its two parts align in the two windows, the left part ending in one and the right part starting in the other, each at least 30 bp with at most 10% mismatches (the sample may differ from the reference), and the read switches from one to the other at one point: each alignment, carried on over the other part, has at least 25% mismatches there. A read of a repeat copy matches one window along its whole length and fails. The outer ends of the read may stay unaligned, as in a local alignment, and up to 10 bases may be inserted at the junction. With microhomology the junction is placed at its leftmost possible point, so all reads of a junction give the same coordinates. The geometry also gives the SV type: a left part ending before the start of the right part is a deletion, after it a tandem duplication.
2. **Unique placement** (with `--blast`). BLAST against the genome puts the best hit of each part at that place, and every hit elsewhere scores below 90% of it.

`junction_reads` counts the reads found by the search, `junction_reads_verified` those that pass the position check and `junction_reads_unique` those that also pass BLAST.

#### Joining breakpoints

Two breakpoints are **joined** when their split reads, bridging pairs and unique verified junction reads reach `--min-support` (default 2); each read counts once, so a split read that is also a junction read is not counted twice. A pair that falls short is still joined when the **consensus** of its verified junction reads passes the same two checks (with MAFFT, see below): a junction inside a repeat that no single read crosses may still be crossed by the consensus, which is longer than a read. Only joined pairs are refined, called and plotted, so with more than two breakpoints (complex rearrangements, or a duplication with a deletion inside a copy) the steps in depth that are not junctions are not reported as SVs.

- Without `--pairs`, every pair of breakpoints within a locus is tested and only the joined ones are reported; ArDu prints them as `--pairs` to reuse.
- With `--pairs`, every requested pair is reported, with `joined` and `support` columns, and a warning for those not joined.

The refined breakpoints come, in this order, from the junction most split reads support, the junction most unique verified junction reads give, the verified consensus, or the position with the most softclips in each window; `refined_by` says which (`split_reads`, `junction_reads`, `junction_contig`, `softclips`). The **SV type and size** come from the side of the clips at the refined breakpoints: left clips at the left breakpoint and right clips at the right one make a tandem duplication (size from first to last duplicated base), the opposite a deletion (size of the deleted segment). `--sv-type` overrides it; with softclips only, the bridging pair orientation decides.

When no read evidence joins two breakpoints that the depth puts at the edges of a duplication, the junction may lie in sequence that short reads cannot cross (a repeat longer than the reads and the library insert); such a structure rests on the depth alone.

For each pair, the evidence is gathered in `*_junction_summary.tsv`: split reads, junction reads (found, verified, unique), softclips per window and bridging pairs with their orientation, median and expected insert, the expected insert using the refined size.

`*_segments.tsv` gives, for each locus with two breakpoints or more, the median depth of each segment between consecutive breakpoints (refined ones when joined, else predicted) and of the flanks outside them (`--segment-flank`, default 10 kb), relative to the mean of the two flanks, and the percentage of its bases at depth 0. The medians are taken over the covered bases only: mapping holes and repeats inside a duplication would otherwise pull it towards 0 (in the Culex strain Ducos, 24% of the duplicated segment is at depth 0, and the median over all bases gave 1.8 instead of 2.6). Wider flanks (e.g. `--segment-flank 150000`) give a steadier scale.

With `--plot-evidence`, every locus with a joined deletion or tandem duplication also gets an **overview** figure: the depth of each segment between breakpoints relative to the flanks, drawn to scale on the genome axis, with the breakpoints as dashed guides numbered as in the breakpoint and junction tables. Neighbouring segments within 0.2 of each other are drawn as one level (their values stay in `_segments.tsv`). Segments with 30% or more of their bases at depth 0 are drawn as a grey dotted line, their depth being unreliable, and the title says so when the flanks themselves are. With `--loci` (the BED of `ardu coverage`) the target gene named after the locus is drawn below, and with `--mutation` (chromosome, position, [name]) the marked positions. With `--gff`, every gene of the annotation in the window is drawn too, with its `--gff-feature` (CDS by default) as boxes and a number, named in a legend under the figure (by its name or, with `--gff-label product`, the product of its CDS); genes are stacked on extra rows when they or their labels would overlap, and the gene named after the locus (or under the `--loci` rows) is the target, in red. `--chrom-map` renames the gff chromosomes to those of the bams, as in `ardu regions`. The junctions joining the breakpoints are in `*_junction_summary.tsv` and the evidence figures; the overview does not try to rebuild haplotypes from them.

`--report` gathers the same evidence in one pdf per sample and locus, one kind of evidence per page for every joined pair: structure (the overview figure), softclips at both breakpoints, bridging pair inserts, junction read alignment and junction consensus.

`--plot-evidence` also draws one figure per sample and joined breakpoint pair: for a deletion or a tandem duplication, a schematic of the reference and the sample (not to scale) with the junction, its sequence and the segment depths; the softclips at both breakpoints (left and right clips stacked, with the predicted and refined positions) and the bridging pair inserts, with the call and its evidence in the title.

#### Junction sequence

With `--junction` and [MAFFT](https://mafft.cbrc.jp/alignment/software/) installed, the split reads and the verified junction reads of each breakpoint pair are aligned with MAFFT (L-INS-i) and their consensus reconstructs the junction sequence; junction reads that fail the position check are left out, since in a repeat they would turn the consensus into that of the repeat. The junction is placed from the split reads and the verified reads, whose junction point in each read is known. The consensus is then checked like a junction read (`consensus_verified`, with the length of its two anchors in `consensus_anchors`). `--max-align-reads` (default 200) caps the reads aligned per pair, split reads first, since MAFFT time grows much faster than the number of reads.

Given a reference (`--reference`, or the `--blast` one), the reads are added onto the junction expected from the refined breakpoints (`--addfragments`), which gives the bases inserted at the junction, the identity of the consensus with the expected junction, and the microhomology (bases found on both sides, which leave the exact breakpoint ambiguous within them). Long inserted sequences show only as far as the reads cover them.

The alignment is written as a text view (reads stacked under the consensus, `.` for agreement, `|` at the junction) and as an aligned fasta, and drawn in the evidence figure: the reads around the junction, and the consensus sequence coloured by side of the junction, with inserted bases and microhomology highlighted, weakly supported bases faded, and the coordinates of each side.

All outputs are written to a `junctions/` subdirectory inside the existing `ArDuRun-*` output folder.

```bash
ardu junctions -b bamlist.txt -i ArDuRun-run1-DATE/run1_breakpoints.tsv \
  -s 30 -e 1000 --pairs 1-2 --junction \
  --blast reference.fa --plot-insert --plot-softclip \
  -o JunctionTest
```

### Arguments

| Argument | Description | Default |
|---|---|---|
| `-b, --bam_list` | File listing bam paths, one per line. | |
| `-i, --input` | Breakpoints tsv from `ardu coverage`. | |
| `-o, --output` | Output prefix (written inside `junctions/` in the ArDuRun directory). | |
| `-s, --size` | Minimum soft-clip length to extract (bp). | `30` |
| `-e, --extension` | Region to search around each breakpoint (bp). | `30` |
| `--blast` | Reference genome fasta; triggers BLAST of the softclips and hit filtering, and the unique placement check of the junction reads. | `None` |
| `--pairs` | Restrict analysis to specific breakpoint pairs, e.g. `--pairs 1-2 3-4`. | `None` |
| `--junction` | Search the junction reads (reads holding a softclip sequence of each window) and verify them against the reference; with MAFFT, align them with the split reads. | `False` |
| `--junction-fastq` | Write junction reads as fastq instead of fasta. | `False` |
| `--sv-type` | SV type used for the expected insert of bridging pairs: `auto`, `deletion` or `duplication`. `auto` picks the type the pair orientations support (FR: deletion, RF: tandem duplication), which assumes the SV is longer than the library insert. | `auto` |
| `--plot-insert` | Plot insert-size distributions. | `False` |
| `--plot-softclip` | Plot softclip pileup per breakpoint, left and right clips stacked, with predicted and refined positions. | `False` |
| `--plot-evidence` | Plot softclips at both breakpoints and the bridging pair inserts of each breakpoint pair, with the evidence summary and, with `--junction` and MAFFT, the junction read alignment. | `False` |
| `--min-support` | Split reads, bridging pairs and unique verified junction reads needed to join two breakpoints and call an SV (see Joining breakpoints). | `2` |
| `--max-align-reads` | Reads aligned with MAFFT per breakpoint pair, split reads first, then a fixed subset of the verified junction reads; 0 aligns them all. | `200` |
| `--segment-flank` | Length of the flanks outside the first and last breakpoints that segment depths are compared with (bp). | `10000` |
| `--reference` | Indexed reference fasta for the expected junction and microhomology. Defaults to the `--blast` reference. | `None` |
| `--report` | Write one pdf per sample and locus with one kind of evidence per page (structure, softclips, insert sizes, junction read alignment, junction consensus). | `False` |
| `--loci` | BED of the target genes, as in `ardu coverage`; the rows named after the locus are drawn on the overview. | `None` |
| `--mutation` | Positions to mark on the overview: chromosome, position, [name]. | `None` |
| `--gff` | gff3 or gtf whose genes in the window are drawn on the overview. | `None` |
| `--gff-feature` | Feature drawn as boxes on each `--gff` gene (`CDS`, `exon`, or `gene` for the whole span). | `CDS` |
| `--gff-label` | `name` (falls back to the ID) or `product` (of the CDS). | `name` |
| `--chrom-map` | Two columns: chromosome name in `--gff`, name in the bams. | `None` |
| `--plot-mode` | `per-bam`, `pooled`, or `both`. | `per-bam` |

### Output files

| File | Description |
|---|---|
| `*_bridging_pairs.tsv` | Discordant read pairs with one mate in each of two breakpoint windows of the same locus, each pair listed once. Contains bam file, locus, read name, positions of both mates, insert size, orientation, proper pair flag and breakpoint bridge. |
| `*_junction_summary.tsv` | One row per sample and breakpoint pair: predicted and refined breakpoints (with clip side and source), SV type and size, split reads, junction reads (found, verified, unique), softclips per breakpoint, bridging pairs with orientation, median and expected insert; with a reference, the microhomology; with the alignment, reads aligned, consensus length, depth and lowest agreement around the junction, inserted bases, identity with the expected junction, and whether the consensus passes the junction check (`consensus_verified`, `consensus_anchors`). |
| `*_{sample}_{locus}_1-2_junction_alignment.txt` | Split reads and verified junction reads stacked under their consensus, with the junction marked. |
| `*_{sample}_{locus}_1-2_junction_msa.fasta` | The MAFFT alignment, with the consensus (and the expected junction with a reference). |
| `*_segments.tsv` | Median depth over the covered bases of each segment between consecutive breakpoints and of the flanks, relative to the flanks, and the % of bases at depth 0. |
| `*_insert_summary.tsv` | Per bam (and `pooled`): the library insert (median, quartiles and MAD of proper FR pairs), then n, median and quartiles of the bridging pairs per breakpoint pair (with `--pairs`) or of the discordant pairs per breakpoint, by orientation, with the SV type and expected insert. |
| `*_soft_clipped_sequences.fasta` | All extracted soft-clipped sequences. |
| `*.tsv` | Per-read softclip details (position, CIGAR, mate position, insert size). |
| `*_BLAST_results.txt` | Raw BLAST output (if `--blast` used). |
| `*_BLAST_filtered_pairs.txt` | BLAST hits filtered to cross-breakpoint mappings. |
| `{sample}_{locus}_1-2_junction_reads.fasta` | Junction reads found by the softclip search, before verification (if `--junction` used). |
| `*_{sample}_insert_dist.png` | Insert sizes of the bridging (or discordant) pairs, stacked by orientation, with the expected insert. |
| `*_{sample}_softclip_dist.png` | Softclip pileups, left and right clips stacked, with predicted and refined breakpoint positions. |
| `*_{sample}_{locus}_report.pdf` | Evidence report, one page per kind of evidence (if `--report` used). |
| `*_{sample}_{locus}_overview.png` | For a locus with a joined deletion or tandem duplication: depth of each segment relative to the flanks, to scale, with numbered breakpoints, the target gene and marked positions (if `--plot-evidence` used). |
| `*_{sample}_{locus}_1-2_evidence.png` | Softclips at both breakpoints and bridging pair inserts, with the SV call and its evidence (if `--plot-evidence` used). |

---

## ardu parse

Extracts individual metric columns from the semicolon-separated `coverage.tsv` columns, into a more user-friendly matrix. At least one field flag must be provided. Missing or malformed entries are converted to `NA`. Output is a wide-format matrix: first column is `locus`, each additional column is tagged with a `sample_field` combination.

Optionally, columns can be filtered by the value at a specific locus row, and the output can be written as a simple header list (e.g. to generate a bam file list for downstream ArDu runs).

### Basic usage

```bash
ardu parse -i run1_coverage.tsv -o run1_rcn.tsv --RCN --medDOC
```

### Filter columns by value at a specific locus

Keep only samples where RCN > 1.4 at locus `ace1`, output as tsv:
```bash
ardu parse -i run1_coverage.tsv -o run1_rcn_filtered.tsv --RCN \
  --filter "ace1:>:1.4"
```
Alternatively, you can use the explicit flags:
```bash
ardu parse -i run1_coverage.tsv -o out.tsv --RCN \
  --filter-locus "ace1" --filter-op ">=" --filter-value 1.4
```

### Output as a header list (e.g. for bam lists)

Write one column name per line instead of a tsv file, optionally appending a suffix for downstram ArDu run:
```bash
ardu parse -i run1_coverage.tsv -o bam_list.txt --RCN \
  --filter "ace1:>:1.4" --format list --suffix .bam
```

This produces a file ready to pass to `-b` in `ardu coverage` or `ardu junctions`.

### Arguments

| Argument | Description | Default |
|---|---|---|
| **Mandatory** | | |
| `-i, --input` | Input ArDu coverage tsv. | |
| `-o, --output` | Output file (tsv matrix or header list). | |
| **Metric selection** | | |
| `--uDOC` | Extract mean depth of coverage. | |
| `--sdDOC` | Extract standard deviation. | |
| `--medDOC` | Extract median depth of coverage. | |
| `--CovBases` | Extract covered bases. | |
| `--RCN` | Extract relative copy number. | |
| `--RCNlow`, `--RCNhigh` | Extract the bounds of the RCN interval (coverage run with `--rcn-ci`). | |
| `--PctMinCov` | Extract the percentage of bases at `--min-cov` or more. Field positions are read from the `# Format:` line of the coverage file. | |
| **Filtering** | | |
| `--filter` | Filter columns by value at a locus. Format: `LOCUS:OP:VALUE`, e.g. `ace1:>:1.4`. Loci containing colons are supported (split from the right). | `None` |
| `--filter-locus` | Locus row to filter on (use with `--filter-op` and `--filter-value`). | `None` |
| `--filter-op` | Comparison operator: `>`, `<`, `>=`, `<=`, `==`, `!=`. | `None` |
| `--filter-value` | Numeric threshold for the filter. | `None` |
| **Output format** | | |
| `--format` | `tsv`: full filtered matrix (default); `list`: one column header per line. | `tsv` |
| `--suffix` | Suffix appended to each header in `list` mode, e.g. `.bam`. | `""` |

---

## Output files

### `ArDuRun-{prefix}-{date}/`

All outputs from `ardu coverage` are written to a timestamped directory. A second run with the same prefix on the same day goes to `ArDuRun-{prefix}-{date}_2`, `_3`, ... instead of overwriting the first.

| File | Description |
|---|---|
| `*_coverage.tsv` | Per-locus coverage statistics, one semicolon-packed field per sample. Format: `uDoC;sdDoC;medDoC;CovBases;PctMinCov;RCN`, followed by `;RCN_low;RCN_high` with `--rcn-ci`. PctMinCov is the percentage of the locus bases at `--min-cov` or more. The `# Format:` header line names the fields; `ardu parse` and `ardu genotype` find them by name, so files from before PctMinCov still work. RCN is written with 4 decimals. The header gives the date and the run time. |
| `*_qc_zero_depth.png` | Per locus, the % of bases at depth 0 in each sample (dot, with the median) and the number of samples with more than 0, 10 and 50% at depth 0. Made with two samples or more; random normalisation windows left out. |
| `*_failed_bams.txt` | Bams that could not be read in this run (missing from the tables); `--resume` retries them. |
| `checkpoints/`, `run_settings.json` | The result of each bam and the options of the run, read by `--resume`. |
| `*_qc_gc.png` | Per locus, the GC difference from the normalisation against the spread of RCN across samples (SD of log2 RCN): a locus far in GC tends to have a noisier RCN, as does a real CNV. Made with `--fasta` and two samples or more. |
| `*_region_qc.tsv` | One row per sample and region of each locus, the normalisation locus included but not the random windows of `--norm-random`: length, percentage of bases at depth 0 and at `--min-cov` or more, and the `uncovered` flag (`--warn-zero`). |
| `*_gc.tsv` | GC of each locus (regions padded by 100 bp) and its difference with the normalisation, in GC points (if `--fasta` used). |
| `*_norm_windows.bed` | The random normalisation windows (if `--norm-random` used), in the region file format, for reuse with `-n`. |
| `*_breakpoints.tsv` | Predicted breakpoint positions (if `--breakpoint` used). Numbered in the same order as the plot. |
| `*_mutations.tsv` | Per-position nucleotide counts (if `--mutation` used). Format: `A=;T=;C=;G=;depth=`, followed by `;ins=;del=;runs=` with `--mutation-indels` (e.g. `runs=T8:12,T9:3,T10:5`). |
| `{locus}-plots/` | Per-locus plot directory. Contains per-sample and pooled plots. |
| `junctions/` | All outputs from `ardu junctions` (created automatically). |

---

*Now go out there and hunt some duplications!*

---

## Milesi's lab addendum

ArDu is now installed for the whole lab on Pelle. There is nothing to install, and you don't need `conda activate` or `module load`. Put these two lines in your terminal, or at the top of any script:

```bash
export PATH=/gorilla/proj/cnvrule/snic2020-6-185/software/envs/ardu_shared/bin:$PATH
export PYTHONNOUSERSITE=1
```

Check that it works with `ardu --help`.

Example job (save it as `run_ardu.sh`, then run `sbatch run_ardu.sh`):

```bash
#!/bin/bash
#SBATCH -A PROJECTNUMBER
#SBATCH -J ardu
#SBATCH -t 04:00:00
#SBATCH -N 1
#SBATCH -n 8
export PATH=/gorilla/proj/cnvrule/snic2020-6-185/software/envs/ardu_shared/bin:$PATH
export PYTHONNOUSERSITE=1
ardu coverage -b bamlist.txt -r regions.tsv -n ace-2 -o run1 --fasta reference.fna -t 8
```

`-t 8` runs 8 bams at once, so keep it the same as `-n 8`. Replace `PROJECTNUMBER` with your own project account. Please don't install your own copy; tell me if something is missing or needs updating.

---

## Debugging

```
Error processing BAM file TestRun.bam: no index available for pileup
```
→ No index found. Check for `.bai` files in the .bam directory and make sure their names match the bam files.

```
Error processing BAM file TestRun.bam: invalid literal for int() with base 10: 'st'
```
→ Invalid line in the `-r` region file. Make sure the file doesn't have a header.

---

## Gene Copy Number Estimates, word of caution and best practises

ArDu uses depth of coverage from bam alignment files to estimate copy number at target loci, normalised by a user-provided reference. Depending on the reference used, this normalised depth can be directly used as a copy-number proxy (Claret et al. 2023).

The choice of reference is critical. A wide range of genomic intervals can be used, from whole chromosome to a single gene, but we have seen consistent improvement in precision when using exonic sequences of a few housekeeping genes. Be aware that really large copy number variations (e.g. in the hundreds) will produce noisy epth of coverage profiles and wil lresults in poor CN estimates. 

RCN is the median depth of the locus divided by the median depth of the normalisation locus, so it counts copies per copy of the normalisation locus. With a single copy gene of a diploid genome as reference, RCN = 1 means two copies per cell; multiply by two for copies per diploid cell. Use `--rcn-ci` to judge whether a value differs from 1.

**GC content.** PCR during library preparation makes depth depend on the GC of the fragments, and the shape of that dependence differs between libraries: some lose depth in GC-rich sequence, others gain. When a locus and its reference differ in GC, RCN carries that bias, and it differs between samples. Exons are GC-rich (in AgamP4, median 53% GC against 45% for the genome), so a GC-rich reference gene can be off for typical targets. Give `--fasta` to get the GC of every locus in `_gc.tsv`, with a warning above `--gc-warn` points. GC is measured on the regions padded by 100 bp, since the fragments covering a base mostly overlap its close neighbours. Small differences can matter in a strongly biased library: in the most biased of 55 *An. gambiae* libraries, ace-1 and its reference differ by 3.6 points, and the RCN was 50% higher than with random windows matched to ace-1 (2.25 against 1.50).

**Random windows as reference.** `--norm-random 1000` replaces the reference locus by 1,000 windows of 1 kb drawn at random, away from the loci (`--norm-margin`) and from `--norm-exclude`, and matched to the median GC of the loci. A window falling in a duplication or deletion barely moves the median over 1,000 windows. Restrict them with `--norm-chroms` to the autosomes: a reference on a sex chromosome halves its depth in the heterogametic sex and doubles every RCN (in *An. gambiae* males, the ace-1 RCN against an X-linked gene came out at 3.5 to 4.8, against 1.4 to 2.3 with autosomal windows). The windows cost about 5 s per bam. To compare runs, reuse the same windows: `-n ArDuRun-run1-<date>/run1_norm_windows.bed`.

Reads in identical paralog copies present in the reference get MAPQ 0 and are dropped by the default `--min-mapq 20`, which flattens the depth of such duplications. Lower `--min-mapq` (e.g. to 0) when the reference contains both copies.

ArDu is specifically designed around a candidate locus approach. While it can handle large numbers of targets, it is not its intended use, so expect long run times and reduced usability at genome wide scale.

---

## Reference
If you use ArDu, please cite:
Claret Jean-Loup, Mestre Camille, Milesi Pascal and Labbé Pierrick, *in prep*.
**DOI (all versions, resolves to the latest):** [10.5281/zenodo.14922763](https://doi.org/10.5281/zenodo.14922763)

To cite the exact version you used, take its own DOI from the Zenodo record ("Versions" panel), and give the version number in your methods (`pip show ardu`).
