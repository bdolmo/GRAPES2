import hashlib
import logging
import math
import os
from multiprocessing import Pool

import numpy as np
import pandas as pd
import pybedtools
import pysam
from natsort import natsorted

from modules.gc_content import annotation_is_current
from modules.utils import atomic_write_dataframe, replace_if_changed, sort_bed_file, autosome_mask

# Off-target windows are named "pwindow_<n>;piece_<m>"; downstream code
# (HMM noise model, PCA eligibility, calling) recognises them by this prefix.
WINDOW_PREFIX = "pwindow"
# Only reads with at least this MAPQ are counted in off-target windows. This
# handles mappability per read; a mappability average over a ~1 Mb window is
# not informative, so windows carry map = 100 ("uniquely mapped reads only").
OFFTARGET_MIN_MAPQ = 20
OFFTARGET_PADDING = 1000
# Windows with almost no reads (sequence gaps, centromeres, heterochromatin,
# female-only chrY) would turn into false deep deletions: windows whose median
# count across samples is below this fraction of the typical autosomal window
# (or below MIN_WINDOW_READS) are dropped.
MIN_WINDOW_FRACTION = 0.1
MIN_WINDOW_READS = 50

DEFAULT_BIN_SIZE = 100_000
# Bins are merged per run so that the run's 25th-percentile sample gets about
# this many reads per window (noise ~0.08 log2 incl. a ~0.05 technical floor;
# more reads barely help), within [MIN_WINDOW_BP, MAX_WINDOW_BP].
READS_PER_WINDOW = 500
MIN_WINDOW_BP = 100_000
MAX_WINDOW_BP = 5_000_000
BIN_COUNTS_NAME = "GRAPES2.offtarget.bins.counts.bed"
WINDOW_COUNTS_NAME = "GRAPES2.offtarget.raw.counts.bed"
META = ["chr", "start", "end", "exon", "gc", "map"]


def read_pieces(pieces_bed):
    """
    Off-target pieces (chr, start, end, name, gc, map) with their bin id.

    :param pieces_bed: Off-target piece BED path or its identity digest, as named.
    :type pieces_bed: str

    :returns: Off-target pieces (chr, start, end, name, gc, map) with their bin id.
    :rtype: pandas.DataFrame
    """
    pieces = pd.read_csv(
        pieces_bed, sep="\t", header=None, names=["chr", "start", "end", "name", "gc", "map"]
    )
    pieces = pieces[pieces["chr"] != "chrM"].reset_index(drop=True)
    pieces["bin"] = pieces["name"].astype(str).str.split(";").str[0]
    return pieces


def pieces_md5(pieces_bed):
    """
    Checksum of the bin definition (piece coordinates and bin names).

    :param pieces_bed: Off-target piece BED path or its identity digest, as named.
    :type pieces_bed: str

    :returns: Checksum of the bin definition (piece coordinates and bin names).
    :rtype: str
    """
    digest = hashlib.md5()
    with open(pieces_bed) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 4:
                digest.update("\t".join(fields[:4]).encode() + b"\n")
    return digest.hexdigest()


def count_pieces_worker(job):
    """
    Reads (primary, non-duplicate, MAPQ >= mapq) starting in each piece.

    :param job: Worker inputs, including the BAM path and extraction settings.
    :type job: tuple

    :returns: Reads (primary, non-duplicate, MAPQ >= mapq) starting in each piece.
    :rtype: numpy.ndarray
    """

    bam_path, regions, mapq = job
    counts = np.zeros(len(regions), dtype=np.int64)
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        contigs = set(bam.references)
        for i, (chrom, start, end) in enumerate(regions):
            if chrom in contigs:
                contig = chrom
            else:
                contig = str(chrom).replace("chr", "", 1)
            if contig not in contigs:
                continue
            n = 0
            for read in bam.fetch(contig, start, end):
                if (
                    read.is_unmapped
                    or read.is_secondary
                    or read.is_supplementary
                    or read.is_duplicate
                    or read.is_qcfail
                    or read.mapping_quality < mapq
                    or not start <= read.reference_start < end
                ):
                    continue
                n += 1
            counts[i] = n
    return counts


def count_bins(sample_pairs, pieces_bed, threads=1, mapq=OFFTARGET_MIN_MAPQ):
    """
    Count off-target reads per bin for ``sample_pairs`` [(name, bam), ...].
    Returns a DataFrame: chr, start, end, exon (bin id), gc, map, bases and one
    count column per sample, in genome order.

    :param sample_pairs: Alignment inputs and their sample identifiers.
    :type sample_pairs: sequence[tuple]
    :param pieces_bed: Off-target piece BED path or its identity digest, as named.
    :type pieces_bed: str
    :param threads: Maximum number of concurrent workers or external threads. Defaults to
        ``1``.
    :type threads: int
    :param mapq: Minimum or assigned read mapping quality, according to the operation.
        Defaults to ``OFFTARGET_MIN_MAPQ``.
    :type mapq: int

    :returns: Count off-target reads per bin for ``sample_pairs`` [(name, bam), ...].
        Returns a DataFrame: chr, start, end, exon (bin id), gc, map, bases and one count
        column per sample, in genome order.
    :rtype: pandas.DataFrame
    """

    pieces = read_pieces(pieces_bed)
    regions = list(zip(pieces["chr"], pieces["start"].astype(int), pieces["end"].astype(int)))
    jobs = []
    for _, bam in sample_pairs:
        jobs.append((bam, regions, mapq))
    workers = max(1, min(int(threads or 1), len(jobs)))
    if workers > 1:
        with Pool(processes=workers) as pool:
            results = pool.map(count_pieces_worker, jobs)
    else:
        results = []
        for job in jobs:
            results.append(count_pieces_worker(job))

    pieces["length"] = pieces["end"] - pieces["start"]
    pieces["gc_bases"] = pieces["gc"].astype(float) * pieces["length"]
    for (name, _), counts in zip(sample_pairs, results):
        pieces[name] = counts
    grouped = pieces.groupby("bin", sort=False)
    bins = pd.DataFrame({
        "chr": grouped["chr"].first(),
        "start": grouped["start"].min(),
        "end": grouped["end"].max(),
        "exon": grouped["bin"].first(),
        "gc": (grouped["gc_bases"].sum() / grouped["length"].sum()).round(3),
        "map": 100,
        "bases": grouped["length"].sum(),
    })
    for name, _ in sample_pairs:
        bins[name] = grouped[name].sum()
    return bins.reset_index(drop=True)


def bin_counts_current(counts_bed, pieces_bed, sample_names):
    """
    Reuse bin counts only when they are at least as new as the bin
    definition, carry the current MAPQ marker and exactly the current samples.

    :param counts_bed: TargetDepth count table containing coordinate and sample columns.
    :type counts_bed: str or pathlib.Path
    :param pieces_bed: Off-target piece BED path or its identity digest, as named.
    :type pieces_bed: str
    :param sample_names: Sample identifiers in the order of the associated matrix columns.
    :type sample_names: sequence[str]

    :returns: Reuse bin counts only when they are at least as new as the bin definition,
        carry the current MAPQ marker and exactly the current samples.
    :rtype: bool
    """
    marker = f"{counts_bed}.q{OFFTARGET_MIN_MAPQ}"
    if not (os.path.isfile(counts_bed) and os.path.isfile(pieces_bed) and os.path.isfile(marker)):
        return False
    if os.path.getmtime(counts_bed) < os.path.getmtime(pieces_bed):
        return False
    if os.path.getsize(counts_bed) == 0:
        return False
    header = pd.read_csv(counts_bed, sep="\t", nrows=1)
    return (
        list(header.columns[:7]) == META + ["bases"]
        and list(header.columns[7:]) == list(sample_names)
        and str(header["exon"].iloc[0]).startswith(WINDOW_PREFIX)
    )


def aggregate_bins(
    bins,
    count_columns,
    depth_columns,
    bin_size=DEFAULT_BIN_SIZE,
    reads_per_window=READS_PER_WINDOW,
    min_window_bp=MIN_WINDOW_BP,
    max_window_bp=MAX_WINDOW_BP,
):
    """
    Merge consecutive bins (within a chromosome) into windows of k bins, with
    k chosen so that the 25th-percentile sample among ``depth_columns`` (the
    run's samples) gets about ``reads_per_window`` reads per window. A short
    last chunk (< k/2 bins) joins the previous window. Counts are summed and
    GC is weighted by off-target bases. Returns (windows, info).

    :param bins: Off-target bins or windows with coordinates and associated depth metadata.
    :type bins: pandas.DataFrame
    :param count_columns: Sample read-count columns used by the off-target calculation.
    :type count_columns: sequence[str]
    :param depth_columns: Normalized sample-depth columns used by the off-target
        calculation.
    :type depth_columns: sequence[str]
    :param bin_size: Width of off-target bins in bases. Defaults to ``DEFAULT_BIN_SIZE``.
    :type bin_size: int
    :param reads_per_window: Target number of reads used to assemble an off-target window.
        Defaults to ``READS_PER_WINDOW``.
    :type reads_per_window: int
    :param min_window_bp: Minimum or maximum interval size in bases, as named. Defaults to
        ``MIN_WINDOW_BP``.
    :type min_window_bp: int
    :param max_window_bp: Minimum or maximum interval size in bases, as named. Defaults to
        ``MAX_WINDOW_BP``.
    :type max_window_bp: int

    :returns: Merge consecutive bins (within a chromosome) into windows of k bins, with k
        chosen so that the 25th-percentile sample among ``depth_columns`` (the run's
        samples) gets about ``reads_per_window`` reads per window. A short last chunk (< k/2
        bins) joins the previous window. Counts are summed and GC is weighted by off-target
        bases. Returns (windows, info).
    :rtype: tuple[pandas.DataFrame, dict]
    """
    autosomal = autosome_mask(bins["chr"])
    per_sample = []
    for c in depth_columns:
        # Autosomal bins when there are any, else all bins
        if autosomal.any():
            per_sample.append(float(np.median(bins.loc[autosomal, c])))
        else:
            per_sample.append(float(np.median(bins[c])))
    if per_sample:
        reads_per_bin = float(np.percentile(per_sample, 25))
    else:
        reads_per_bin = 0.0
    k_min = max(1, int(math.ceil(min_window_bp / bin_size)))
    k_max = max(k_min, int(max_window_bp // bin_size))
    if reads_per_bin > 0:
        k = int(math.ceil(reads_per_window / reads_per_bin))
    else:
        k = k_max
    k = min(max(k, k_min), k_max)

    window_ids = np.empty(len(bins), dtype=np.int64)
    next_id = 0
    chroms = bins["chr"].to_numpy()
    for chrom in bins["chr"].unique():
        rows = np.flatnonzero(chroms == chrom)          # this chromosome's bins
        n_windows = max(1, int(len(rows) / k + 0.5))    # round to the nearest whole window
        # chunks of k bins; the last window absorbs a short remainder
        window_ids[rows] = next_id + np.minimum(np.arange(len(rows)) // k, n_windows - 1)
        next_id += n_windows

    frame = bins.copy()
    frame["window"] = window_ids
    frame["gc_bases"] = frame["gc"].astype(float) * frame["bases"]
    grouped = frame.groupby("window", sort=False)
    windows_items = []
    for i in range(grouped.ngroups):
        windows_items.append(f"{WINDOW_PREFIX}_{i + 1}")
    windows = pd.DataFrame({
        "chr": grouped["chr"].first(),
        "start": grouped["start"].min(),
        "end": grouped["end"].max(),
        "exon": windows_items,
        "gc": (grouped["gc_bases"].sum() / grouped["bases"].sum()).round(3).to_numpy(),
        "map": 100,
    })
    for column in count_columns:
        windows[column] = grouped[column].sum().to_numpy()
    info = {
        "bin_size": int(bin_size),
        "bins_per_window": int(k),
        "window_offtarget_bp": int(k * bin_size),
        "reads_per_bin_q25": round(reads_per_bin, 2),
        "expected_reads_per_window_q25": round(reads_per_bin * k, 1),
        "n_windows": int(len(windows)),
    }
    return windows.reset_index(drop=True), info


def drop_empty_windows(windows, sample_names):
    """
    Remove windows with too few reads to give a meaningful ratio.

    :param windows: Off-target bins or windows with coordinates and associated depth
        metadata.
    :type windows: pandas.DataFrame
    :param sample_names: Sample identifiers in the order of the associated matrix columns.
    :type sample_names: sequence[str]

    :returns: Remove windows with too few reads to give a meaningful ratio.
    :rtype: pandas.DataFrame
    """
    if windows.empty or not sample_names:
        return windows
    median_reads = windows[sample_names].median(axis=1)
    autosomal = autosome_mask(windows["chr"])
    if autosomal.any():
        typical = float(median_reads[autosomal].median())
    else:
        typical = float(median_reads.median())
    limit = max(MIN_WINDOW_READS, MIN_WINDOW_FRACTION * typical)
    keep = (median_reads >= limit).to_numpy()
    dropped = windows.loc[~keep]
    if len(dropped):
        by_chrom = dropped["chr"].value_counts().head(6).to_dict()
        n_dropped = len(dropped)
        n_windows = len(windows)
        msg = (
            f" INFO: Dropped {n_dropped} of {n_windows} off-target windows with median reads < {limit:.0f} "
            f"(gaps/centromeres/absent chrY); most affected: {by_chrom}"
        )
        logging.info(msg)
    return windows.loc[keep].reset_index(drop=True)


def extract_offtarget(sample_list, genome_fasta, ngs_utils_dict, analysis_dict, panel_bins=None):
    """
    Count the run's off-target reads in fixed bins, add the reference panel's
    bin counts when given (``panel_bins``: chr/start/end/exon + panel:NAME
    columns), merge bins into windows sized for the run's depth and write the
    window count matrix used by normalization.

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param genome_fasta: Indexed reference FASTA matching the alignments and selected genome
        build.
    :type genome_fasta: str or pathlib.Path
    :param ngs_utils_dict: Configured paths to external analysis executables.
    :type ngs_utils_dict: dict[str, str]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict
    :param panel_bins: Raw off-target counts stored in the reference panel. Defaults to
        ``None``.
    :type panel_bins: pandas.DataFrame or None

    :returns: Count the run's off-target reads in fixed bins, add the reference panel's bin
        counts when given (``panel_bins``: chr/start/end/exon + panel:NAME columns), merge
        bins into windows sized for the run's depth and write the window count matrix used
        by normalization.
    :rtype: dict
    :raises ValueError: Reference panel off-target bins do not match this analysis; rebuild
        the panel with the same BED, genome annotations and --offtarget_bin_size.
    """
    msg = " INFO: Extracting off-target read depth information"
    logging.info(msg)
    pairs_items = []
    for sample in sample_list:
        pairs_items.append((sample.name, sample.bam))
    pairs = natsorted(pairs_items, key=lambda p: p[0])
    sample_names = []
    for name, _ in pairs:
        sample_names.append(name)
    output_dir = analysis_dict["output_dir"]
    pieces_bed = analysis_dict["offtarget_gc_map"]

    bins_path = os.path.join(output_dir, BIN_COUNTS_NAME)
    if bin_counts_current(bins_path, pieces_bed, sample_names):
        msg = f" INFO: Reusing off-target bin counts {bins_path}"
        logging.info(msg)
        bins = pd.read_csv(bins_path, sep="\t")
    else:
        bins = count_bins(pairs, pieces_bed, threads=analysis_dict.get("threads", 1))
        atomic_write_dataframe(bins, bins_path, sep="\t", index=False)
        with open(f"{bins_path}.q{OFFTARGET_MIN_MAPQ}", "w") as marker:
            marker.write(f"off-target counts: MAPQ >= {OFFTARGET_MIN_MAPQ}\n")

    count_columns = list(sample_names)
    panel_columns = []
    if panel_bins is not None:
        keys = ["chr", "start", "end", "exon"]
        panel_columns = []
        for c in panel_bins.columns:
            if c not in keys:
                panel_columns.append(c)
        merged = bins.merge(panel_bins, on=keys, how="left", validate="one_to_one")
        if merged[panel_columns].isna().any().any():
            raise ValueError(
                "Reference panel off-target bins do not match this analysis; rebuild the panel "
                "with the same BED, genome annotations and --offtarget_bin_size"
            )
        bins = merged
        count_columns += panel_columns

    windows, info = aggregate_bins(
        bins,
        count_columns,
        sample_names,
        bin_size=int(analysis_dict.get("offtarget_bin_size") or DEFAULT_BIN_SIZE),
    )
    windows = drop_empty_windows(windows, count_columns)
    info["n_windows_kept"] = int(len(windows))
    info["panel_samples"] = len(panel_columns)
    bins_per_window = int(info["bins_per_window"])
    bin_size = int(info["bin_size"])
    expected_reads = info["expected_reads_per_window_q25"]
    n_windows_kept = int(info["n_windows_kept"])
    msg = (
        f" INFO: Off-target windows: {bins_per_window} bins of {bin_size} bp per window (~{expected_reads:.0f} reads for the "
        f"25th-percentile sample), {n_windows_kept} windows kept"
    )
    logging.info(msg)

    windows_path = os.path.join(output_dir, WINDOW_COUNTS_NAME)
    tmp_path = f"{windows_path}.tmp"
    windows.to_csv(tmp_path, sep="\t", index=False)
    replace_if_changed(tmp_path, windows_path)

    analysis_dict["offtarget_raw_counts"] = windows_path
    analysis_dict["offtarget_windows"] = info
    analysis_dict["offtarget_panel_samples"] = panel_columns
    return analysis_dict


def pad_targets(bed, chrom_sizes, padding=OFFTARGET_PADDING):
    """
    Targets padded by ``padding`` bp on both sides, clipped to the chromosome
    (a target near position 0, e.g. on chrM, used to get a negative start and
    crash). Targets on contigs missing from ``chrom_sizes`` are skipped.
    Returns BED lines.

    :param bed: Path to the BED intervals used by this operation.
    :type bed: str or pathlib.Path
    :param chrom_sizes: Chromosome lengths keyed by contig name.
    :type chrom_sizes: dict[str, int]
    :param padding: Number of bases added around the relevant intervals. Defaults to
        ``OFFTARGET_PADDING``.
    :type padding: int

    :returns: Targets padded by ``padding`` bp on both sides, clipped to the chromosome (a
        target near position 0, e.g. on chrM, used to get a negative start and crash).
        Targets on contigs missing from ``chrom_sizes`` are skipped. Returns BED lines.
    :rtype: list
    """
    padded = []
    with open(bed) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            chrom, start, end = fields[0], int(fields[1]), int(fields[2])
            if chrom not in chrom_sizes:
                continue
            new_start = max(0, min(start, end) - padding)
            new_end = min(chrom_sizes[chrom], max(start, end) + padding)
            if new_end > new_start:
                padded.append(f"{chrom}\t{new_start}\t{new_end}\tpadded_target\n")
    return padded


def annotate_pieces_gc(pieces_bed, genome_fasta, output_bed):
    """
    Write pieces with GC (%) and map = 100 using one ``bedtools nuc`` call
    over all pieces (calling it per chunk of lines was ~2x slower). Reused
    when ``output_bed`` is newer than the pieces and lists the same pieces.

    :param pieces_bed: Off-target piece BED path or its identity digest, as named.
    :type pieces_bed: str
    :param genome_fasta: Indexed reference FASTA matching the alignments and selected genome
        build.
    :type genome_fasta: str or pathlib.Path
    :param output_bed: Destination path for the generated output.
    :type output_bed: str or pathlib.Path

    :returns: Write pieces with GC (%) and map = 100 using one ``bedtools nuc`` call over
        all pieces (calling it per chunk of lines was ~2x slower). Reused when
        ``output_bed`` is newer than the pieces and lists the same pieces.
    :rtype: str or pathlib.Path
    """

    if annotation_is_current(output_bed, pieces_bed, key_columns=4):
        msg = f" INFO: Reusing off-target GC annotation {output_bed}"
        logging.info(msg)
        return output_bed
    msg = " INFO: Computing GC content of off-target pieces"
    logging.info(msg)
    nuc = pybedtools.BedTool(pieces_bed).nucleotide_content(fi=genome_fasta)
    with open(f"{output_bed}.tmp", "w") as out:
        for interval in nuc:
            fields = interval.fields
            # 4 input columns, then pct_at, pct_gc, ...
            gc = round(100 * float(fields[5]), 2)
            out.write(f"{fields[0]}\t{fields[1]}\t{fields[2]}\t{fields[3]}\t{gc}\t100\n")
    replace_if_changed(f"{output_bed}.tmp", output_bed)
    return output_bed


def create_offtarget_bed(bed, output_dir, genome_fasta, analysis_dict, mappability_bed, chromosomes_file, blacklist, bin_size=DEFAULT_BIN_SIZE):
    """
    Build the off-target pieces: genome minus padded targets and blacklist,
    grouped into bins of ``bin_size`` bp of off-target sequence (piece names
    ``pwindow_<bin>;piece_<n>``), with GC from a single ``bedtools nuc`` call.
    Mappability is not computed (map = 100; reads are MAPQ-filtered instead),
    so ``mappability_bed`` is unused. Output files are only replaced when
    their content changes, so GC and counts can be reused.

    :param bed: Path to the BED intervals used by this operation.
    :type bed: str or pathlib.Path
    :param output_dir: Directory containing the operation's inputs or outputs.
    :type output_dir: str or pathlib.Path
    :param genome_fasta: Indexed reference FASTA matching the alignments and selected genome
        build.
    :type genome_fasta: str or pathlib.Path
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict
    :param mappability_bed: Mappability intervals or compressed uniquely mappable blocks.
    :type mappability_bed: str or pathlib.Path
    :param chromosomes_file: Genome chromosome-size table.
    :type chromosomes_file: str or pathlib.Path
    :param blacklist: BED intervals excluded from discovery or counting.
    :type blacklist: str or pathlib.Path
    :param bin_size: Width of off-target bins in bases. Defaults to ``DEFAULT_BIN_SIZE``.
    :type bin_size: int

    :returns: Constructed the off-target pieces: genome minus padded targets and blacklist,
        grouped into bins of ``bin_size`` bp of off-target sequence (piece names
        ``pwindow_<bin>;piece_<n>``), with GC from a single ``bedtools nuc`` call.
    :rtype: dict
    """

    chrom_sizes = {}
    with open(chromosomes_file) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2:
                chrom_sizes[fields[0]] = int(fields[1])

    bedtool = pybedtools.BedTool("".join(pad_targets(bed, chrom_sizes)), from_string=True)

    # Save padded bed file
    padded_bed_path = f"{output_dir}/ontarget_paded_400bp.bed"
    bedtool.saveas(padded_bed_path)

    # Concatenate blacklist file to the padded bed file
    concat_bed_path = f"{output_dir}/ontarget_paded_400bp_centromers_patches.bed"
    bedtool = pybedtools.BedTool(padded_bed_path)\
        .cat(pybedtools.BedTool(blacklist), postmerge=False)
    
    # Exclude intervals with "_" in their name
    bedtool = bedtool.filter(lambda interval: '_' not in interval.chrom)

    # Save concatenated bed file
    bedtool.saveas(concat_bed_path)
    sort_bed_file(concat_bed_path)

    bedtool = pybedtools.BedTool(concat_bed_path)

    # Complementary file generation for the peak detection step
    complement_bedtool = bedtool.complement(g=chromosomes_file)
    
    # Filter intervals by length and add "Complement" as name
    complement_bedtool = complement_bedtool.filter(lambda interval: interval.length >= 1)
    complement_bedtool = complement_bedtool.each(lambda interval: pybedtools.create_interval_from_list([interval.chrom, str(interval.start), str(interval.end), "Complement"]))
    
    # Save off-target bed file
    complement_bedtool.saveas(f"{output_dir}/offtarget_unprocessed.bed")
    sort_bed_file(f"{output_dir}/offtarget_unprocessed.bed")

    # Pseudo offtargets
    offtarget_windows_bed = create_pseudowindows(output_dir, int(bin_size), chromosomes_file)

    map_bed = offtarget_windows_bed.replace(".bed", ".gc.map.bed")
    annotate_pieces_gc(offtarget_windows_bed, genome_fasta, map_bed)

    analysis_dict["offtarget_gc_map"] = map_bed
    analysis_dict["offtarget_bin_size"] = int(bin_size)
    return analysis_dict


def read_chromosome_sizes(chromosomes_file):
    """
    Length of every chromosome of a two-column file (name, length).

    :param chromosomes_file: Genome chromosome-size table.
    :type chromosomes_file: str or pathlib.Path

    :returns: Length of every chromosome of a two-column file (name, length).
    :rtype: dict
    """
    sizes = {}
    with open(chromosomes_file) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            sizes[fields[0]] = int(fields[1])
    return sizes


def window_pieces(region_lines, binsize, chromosome_sizes):
    """
    Cut the off-target regions (BED lines, sorted) into windows of ``binsize``
    bp of off-target sequence. Returns the pieces as (chrom, start, end,
    window number, piece number); a window is made of consecutive pieces and
    never spans two chromosomes. Pieces are clipped to the chromosome length,
    so some may be empty.

    :param region_lines: BED lines selecting genomic regions for extraction.
    :type region_lines: sequence[str]
    :param binsize: Width of off-target bins in bases.
    :type binsize: int
    :param chromosome_sizes: Reference contig lengths keyed by chromosome name.
    :type chromosome_sizes: dict[str, int]

    :returns: Cut the off-target regions (BED lines, sorted) into windows of ``binsize`` bp
        of off-target sequence. Returns the pieces as (chrom, start, end, window number,
        piece number); a window is made of consecutive pieces and never spans two
        chromosomes. Pieces are clipped to the chromosome length, so some may be empty.
    :rtype: list
    """
    pieces = []
    total = 0            # bp of the current window, this region included
    previous_total = 0   # bp of the current window before this region
    window = 1
    piece = 1
    previous_chrom = ""
    previous_end = 0
    line_number = 0

    for line in region_lines:
        line_number += 1
        fields = line.rstrip().split("\t")
        chrom = fields[0]
        start = int(fields[1])
        end = int(fields[2])

        # Empty regions (0-0) are skipped
        if start == 0 and end == 0:
            continue
        if line_number == 1:
            previous_chrom = chrom

        chrom_size = chromosome_sizes.get(chrom, 0)
        length = end - start
        total += length

        # A new chromosome starts a new window
        if chrom != previous_chrom:
            previous_chrom = chrom
            window += 1
            piece = 1
            total = length
            previous_total = 0

        # A zero-length region right after a full window
        if previous_total == total and total == binsize:
            previous_end = start
            previous_total = 0
            continue

        # The region fits in the current window: it is one piece
        if total <= binsize:
            if end > chrom_size:
                end = chrom_size
            pieces.append((chrom, start, end, window, piece))
            if total == binsize:
                piece = 1
                window += 1
            else:
                piece += 1
            previous_end = end
            previous_total = total
            continue

        # The region is longer than the room left: it completes the current
        # window, then fills whole windows, and its rest opens the next one
        first_piece_length = binsize - previous_total
        n_steps = round(total / binsize)
        for step in range(n_steps):
            if step == 0:
                piece_start = start
                piece_end = start + first_piece_length
                total = binsize
                if piece_start >= chrom_size:
                    continue
                if piece_end >= chrom_size:
                    piece_end = chrom_size
                pieces.append((chrom, piece_start, piece_end, window, piece))
                piece = 1
                window += 1
                previous_end = piece_end
                previous_total = total

                remaining = end - previous_end
                if remaining <= binsize:
                    total = remaining
                    piece_start = previous_end + 1
                    piece_end = end
                    if piece_end > chrom_size:
                        piece_end = chrom_size
                    pieces.append((chrom, piece_start, piece_end, window, piece))
                    piece += 1
                    previous_total = total
                    break

                total = binsize
                piece_start = previous_end + 1
                piece_end = piece_start + binsize
                if piece_end > chrom_size:
                    piece_end = chrom_size
                pieces.append((chrom, piece_start, piece_end, window, piece))
                piece = 1
                window += 1
                previous_end = piece_end
                continue

            remaining = end - previous_end
            if remaining <= binsize:
                total = remaining
                piece_start = previous_end + 1
                piece_end = end
                if piece_start >= chrom_size:
                    continue
                if piece_end > chrom_size:
                    piece_end = chrom_size
                pieces.append((chrom, piece_start, piece_end, window, piece))
                piece += 1
                previous_end = piece_end
                previous_total = total
                break

            piece_start = previous_end + 1
            piece_end = piece_start + binsize
            total = binsize
            if piece_start >= chrom_size:
                continue
            if piece_end > chrom_size:
                piece_end = chrom_size
            pieces.append((chrom, piece_start, piece_end, window, piece))
            piece = 1
            window += 1
            previous_end = piece_end

    return pieces


def create_pseudowindows(output_dir, binsize, chromosomes_file):
    """
    Cut the off-target regions (offtarget_unprocessed.bed) into windows of
    ``binsize`` bp of off-target sequence and write them as
    offTarget.pseudowindowed.bed, one line per piece named pwindow_N;piece_M.
    Returns the file path, or None without the input regions.

    :param output_dir: Directory containing the operation's inputs or outputs.
    :type output_dir: str or pathlib.Path
    :param binsize: Width of off-target bins in bases.
    :type binsize: int
    :param chromosomes_file: Genome chromosome-size table.
    :type chromosomes_file: str or pathlib.Path

    :returns: Cut the off-target regions (offtarget_unprocessed.bed) into windows of
        ``binsize`` bp of off-target sequence and write them as
        offTarget.pseudowindowed.bed, one line per piece named pwindow_N;piece_M. Returns
        the file path, or None without the input regions.
    :rtype: str or None
    """
    regions_bed = os.path.join(output_dir, "offtarget_unprocessed.bed")
    windows_bed = os.path.join(output_dir, "offTarget.pseudowindowed.bed")
    temporary_bed = f"{windows_bed}.tmp"

    if not os.path.isfile(regions_bed):
        msg = f" WARNING: Cannot open {regions_bed}"
        logging.warning(msg)
        return None

    chromosome_sizes = read_chromosome_sizes(chromosomes_file)
    with (
        open(regions_bed) as regions,
        open(temporary_bed, "w") as out,
    ):
        pieces = window_pieces(regions, binsize, chromosome_sizes)
        for chrom, piece_start, piece_end, window, piece in pieces:
            # Clipping at the chromosome end can leave empty pieces, which bedtools rejects
            if piece_end <= piece_start:
                continue
            out.write(f"{chrom}\t{piece_start}\t{piece_end}\tpwindow_{window};piece_{piece}\n")

    # Unchanged windows keep their file date, so later stages can reuse their outputs
    replace_if_changed(temporary_bed, windows_bed)
    return windows_bed
