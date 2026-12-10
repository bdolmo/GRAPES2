"""Breakpoint (SV) benchmark. Every event is injected by BAMulator into real BAMs.

Steps, for each sample:
  1. design    choose the events, with at least one cut inside a captured target
  2. inject    BAMulator, small events first and then the large ones
  3. call      grapes_sv2 on the original BAM and on the injected BAM
  4. evaluate  compare the calls with the truth

Events shorter than a read use the small-variant mode of BAMulator, where a
tandem duplication is an insertion of a second copy. The rest use its SV mode.

--event_set inversions designs only short inversions (30-150 bases) and
inversions with deleted bases at both ends (DEL_INV), shorter than a read, so
that a contig crosses both junctions. Each is one BAMulator delins: the
reference interval is replaced by the reverse complement of the inverted piece.

Works with any panel or exome: the BED, reference and BAMs come from the
command line or a JSON config (keys = option names; see benchmarks/config_file.py).

    python3 benchmarks/sv/sv_benchmark.py --bed panel.bed --fasta hg19.fa --output OUT SAMPLE.bam [...]
    python3 benchmarks/sv/sv_benchmark.py --config benchmarks/sv/configs/globalv2.json --output OUT
"""

import argparse
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pysam

from sv_report import write_report

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "benchmarks"))
from config_file import parse_with_config  # noqa: E402

BAMULATOR = str(REPO.parent / "BAMulator")
# Options whose relative paths in a config file are relative to that file
PATH_OPTIONS = ("bed", "fasta", "bamulator", "caller", "blacklist", "mask", "bam_dir")


def blacklist_path(genome_version):
    """
    Resolve the build-specific exclusion BED used by the SV benchmark.

    :param genome_version: Reference build used to select PAR coordinates: hg19 or hg38.
    :type genome_version: str

    :returns: Resolve the build-specific exclusion BED used by the SV benchmark.
    :rtype: float
    """
    return REPO / f"annotations/blacklist/consensusBlacklist.{genome_version}.bed"


def mask_path(genome_version):
    """
    Resolve the build-specific difficult-region mask used by the SV benchmark.

    :param genome_version: Reference build used to select PAR coordinates: hg19 or hg38.
    :type genome_version: str

    :returns: Resolve the build-specific difficult-region mask used by the SV benchmark.
    :rtype: float
    """
    return REPO / f"annotations/mask/GIAB_v3.3_alldifficultregions.{genome_version}.bed.gz"

SMALL_SIZES = (15, 20, 30, 45, 60, 90)
# --event_set inversions: inverted pieces of short inversions, and the shape
# (inverted piece, bases deleted before it, bases deleted after it) of DEL_INV
INVERSION_CORES = (30, 45, 60, 90, 120, 150)
DEL_INV_SHAPES = ((45, 20, 30), (90, 30, 20), (60, 100, 50), (120, 50, 100))
EVENT_SETS = ("standard", "inversions")
LARGE_SIZES = (300, 1000, 5000, 20000)
INSERTED_BASES = 6      # random bases between the copies of some duplications
TARGET_MARGIN = 40      # a covered cut is at least this far inside its target
MIN_DEPTH = 60          # reads with MAPQ 20 or more over a covered cut
OFF_TARGET = 500        # an uncovered cut is at least this far from any target
PADDING = 3000          # free space around each event
ATTEMPTS = 3000
# All the events are heterozygous. A named haplotype is needed: with a numeric one, or
# with 0/1, a clonal proportion of 1 changes all the reads of some event types.
HAPLOTYPE = "hap1"
TOLERANCE = 20          # a call must be this near both cuts

SMALL_HEADER = ["SAMPLE", "CHROM", "POS", "REF", "ALT", "TYPE", "CLONE", "CLONAL_PROPORTION",
                "GENOTYPE", "ADDITIONAL_INFO", "HAPLOTYPE"]
LARGE_HEADER = ["SAMPLE", "CHR1", "START1", "END1", "CHR2", "START2", "END2", "SVTYPE", "SVID",
                "PLOIDY", "SV_MECHANISM", "NTINS", "HOMOLOGY", "CLONE", "CLONAL_PROPORTION",
                "ADDITIONAL_INFO", "HAPLOTYPE"]


def read_targets(path):
    """
    Autosomal targets, as a list of (chrom, start, end).

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: Autosomal targets, as a list of (chrom, start, end).
    :rtype: list
    """
    targets = []
    for line in open(path):
        fields = line.split()
        if len(fields) < 3:
            continue
        if not fields[0].replace("chr", "").isdigit():
            continue
        targets.append((fields[0], int(fields[1]), int(fields[2])))
    return targets


class Designer:
    """Chooses where to put the events of one sample.

    Cuts are 0-based: the first is the first base of the event, and the second
    is the base after its last one.
    """

    def __init__(self, sample, bam, targets, fasta, seed):
        """
        Initialize reproducible event placement for one BAM and capture design.

        :param sample: Sample identifier used in benchmark records and output filenames.
        :type sample: str
        :param bam: Path to the sample's BAM or CRAM alignment file.
        :type bam: str or pathlib.Path
        :param targets: Target intervals and annotations used by this operation.
        :type targets: sequence or pandas.DataFrame
        :param fasta: Indexed reference FASTA matching the alignments and selected genome build.
        :type fasta: str or pathlib.Path
        :param seed: Random seed making sampling or model fitting reproducible.
        :type seed: int

        :returns: None.
        :rtype: None
        """
        self.sample = sample
        self.bam = pysam.AlignmentFile(str(bam))
        self.targets = targets
        self.fasta = fasta
        self.random = random.Random(f"{seed}-{sample}")
        self.used = []
        self.events = []

    def is_free(self, chrom, start, end):
        """
        Test whether a proposed span avoids previously placed benchmark events.

        :param chrom: Chromosome name, with or without the chr prefix where supported.
        :type chrom: str
        :param start: Start coordinate of the genomic interval.
        :type start: int
        :param end: End coordinate of the genomic interval.
        :type end: int

        :returns: Test whether a proposed span avoids previously placed benchmark events.
        :rtype: bool
        """
        for used_chrom, used_start, used_end in self.used:
            if chrom != used_chrom:
                continue
            if start < used_end + PADDING and end > used_start - PADDING:
                return False
        return True

    def has_depth(self, chrom, position):
        """
        Test whether the BAM has usable read coverage at a proposed breakpoint.

        :param chrom: Chromosome name, with or without the chr prefix where supported.
        :type chrom: str
        :param position: Genomic position used to inspect the reference or alignments.
        :type position: int

        :returns: Test whether the BAM has usable read coverage at a proposed breakpoint.
        :rtype: bool
        """
        count = 0
        for read in self.bam.fetch(chrom, position, position + 1):
            if read.mapping_quality >= 20 and not read.is_duplicate:
                count += 1
        return count >= MIN_DEPTH

    def is_in_target(self, chrom, position):
        """
        Test whether a proposed breakpoint lies inside a capture target.

        :param chrom: Chromosome name, with or without the chr prefix where supported.
        :type chrom: str
        :param position: Genomic position used to inspect the reference or alignments.
        :type position: int

        :returns: Test whether a proposed breakpoint lies inside a capture target.
        :rtype: bool
        """
        for target_chrom, start, end in self.targets:
            if chrom == target_chrom and start + TARGET_MARGIN <= position <= end - TARGET_MARGIN:
                return True
        return False

    def is_off_target(self, chrom, position):
        """
        Test whether a proposed breakpoint lies outside the capture targets.

        :param chrom: Chromosome name, with or without the chr prefix where supported.
        :type chrom: str
        :param position: Genomic position used to inspect the reference or alignments.
        :type position: int

        :returns: Test whether a proposed breakpoint lies outside the capture targets.
        :rtype: bool
        """
        for target_chrom, start, end in self.targets:
            if chrom == target_chrom and start - OFF_TARGET <= position <= end + OFF_TARGET:
                return False
        return True

    def pick_covered_cut(self):
        """
        A position inside a random target, or None.

        :returns: A position inside a random target, or None.
        :rtype: tuple[str, int] or None
        """
        chrom, start, end = self.random.choice(self.targets)
        if end - start < 2 * TARGET_MARGIN + 2:
            return None
        position = self.random.randint(start + TARGET_MARGIN, end - TARGET_MARGIN)
        if not self.has_depth(chrom, position):
            return None
        return chrom, position

    def add(self, mode, svtype, size, covered, chrom1, cut1, chrom2, cut2, inserted,
            inner1=None, inner2=None):
        """
        Append a simulated event and reserve its breakpoint neighbourhoods.

        :param mode: Benchmark or event-placement mode.
        :type mode: str
        :param svtype: Variant direction, usually DEL or DUP.
        :type svtype: str
        :param size: Variant or interval length in bases.
        :type size: int
        :param covered: Required number of event breakpoints covered by targets.
        :type covered: int
        :param chrom1: Chromosome of the first or second breakpoint.
        :type chrom1: str
        :param cut1: Zero-based interbase coordinate of the first or second breakpoint.
        :type cut1: int
        :param chrom2: Chromosome of the first or second breakpoint.
        :type chrom2: str
        :param cut2: Zero-based interbase coordinate of the first or second breakpoint.
        :type cut2: int
        :param inserted: Novel sequence inserted at the breakpoint junction.
        :type inserted: str
        :param inner1: First base of the inverted piece of an inversion. Defaults to ``None``.
        :type inner1: int or None
        :param inner2: Base after the inverted piece of an inversion. Defaults to ``None``.
        :type inner2: int or None

        :returns: None.
        :rtype: None
        """
        start_base = self.fasta.fetch(chrom1, cut1 - 100, cut1 + 100)
        end_base = self.fasta.fetch(chrom2, cut2 - 100, cut2 + 100)
        event = {
            "sample": self.sample,
            "event": f"{self.sample}_{len(self.events) + 1:02d}_{svtype}_{size}",
            "mode": mode, "svtype": svtype, "size": size, "covered": covered,
            "chrom1": chrom1, "cut1": cut1, "chrom2": chrom2, "cut2": cut2,
            "inserted": inserted,
            "in_repeat": start_base[100].islower() or end_base[100].islower(),
        }
        # Only the inversions of --event_set inversions have an inverted piece
        if inner1 is not None:
            event["inner1"] = inner1
            event["inner2"] = inner2
        self.events.append(event)
        if chrom1 == chrom2:
            self.used.append((chrom1, cut1, cut2))
        else:
            self.used.append((chrom1, cut1, cut1))
            self.used.append((chrom2, cut2, cut2))

    def place_small(self, svtype, size, inserted_length=0):
        """
        Place a small deletion, insertion or replacement near covered targets.

        :param svtype: Variant direction, usually DEL or DUP.
        :type svtype: str
        :param size: Variant or interval length in bases.
        :type size: int
        :param inserted_length: Number of novel bases to insert at the junction. Defaults to
            ``0``.
        :type inserted_length: int

        :returns: None.
        :rtype: None
        """
        for _ in range(ATTEMPTS):
            cut = self.pick_covered_cut()
            if cut is None:
                continue
            chrom, start = cut
            end = start + size
            if not self.is_in_target(chrom, end) or not self.is_free(chrom, start, end):
                continue
            inserted = "".join(self.random.choices("ACGT", k=inserted_length))
            self.add("small", svtype, size, "both", chrom, start, chrom, end, inserted)
            return
        print(f"  {self.sample}: no place for a {size} bp {svtype}")

    def place_inversion(self, core, deleted_before, deleted_after):
        """
        Place a short inversion, or an inversion with deleted bases at its ends
        (DEL_INV), with both outer breakpoints in targets.

        Cuts: a (first deleted base), c and d (the inverted piece) and e (base
        after the last deleted one). The event is cut1 = a, cut2 = e, with the
        inverted piece in inner1 = c and inner2 = d.

        :param core: Length of the inverted piece.
        :type core: int
        :param deleted_before: Bases deleted before the inverted piece.
        :type deleted_before: int
        :param deleted_after: Bases deleted after the inverted piece.
        :type deleted_after: int

        :returns: None.
        :rtype: None
        """
        svtype = "DEL_INV"
        if deleted_before == 0 and deleted_after == 0:
            svtype = "INV"
        for _ in range(ATTEMPTS):
            cut = self.pick_covered_cut()
            if cut is None:
                continue
            chrom, start = cut
            inner_start = start + deleted_before
            inner_end = inner_start + core
            end = inner_end + deleted_after
            if not self.is_in_target(chrom, end):
                continue
            if not self.is_free(chrom, start, end):
                continue
            if "N" in self.fasta.fetch(chrom, start, end).upper():
                continue
            self.add("small", svtype, core, "both", chrom, start, chrom, end, "",
                     inner1=inner_start, inner2=inner_end)
            return
        print(f"  {self.sample}: no place for a {core} bp {svtype}")

    def design_inversions(self):
        """
        Events of --event_set inversions: short inversions and DEL_INV.

        :returns: The events of the sample.
        :rtype: list[dict]
        """
        for core in INVERSION_CORES:
            self.place_inversion(core, 0, 0)
        for core, deleted_before, deleted_after in DEL_INV_SHAPES:
            self.place_inversion(core, deleted_before, deleted_after)
        return self.events

    def place_large(self, svtype, size, covered):
        """
        Place a large event with the requested breakpoint coverage and size.

        :param svtype: Variant direction, usually DEL or DUP.
        :type svtype: str
        :param size: Variant or interval length in bases.
        :type size: int
        :param covered: Required number of event breakpoints covered by targets.
        :type covered: int

        :returns: None.
        :rtype: None
        """
        for _ in range(ATTEMPTS):
            cut = self.pick_covered_cut()
            if cut is None:
                continue
            chrom, start = cut
            if covered == "both":
                end = self.covered_partner(chrom, start, size)
            else:
                end = start + size
                if not self.is_off_target(chrom, end):
                    continue
            if end is None or not self.is_free(chrom, start, end):
                continue
            if "N" in self.fasta.fetch(chrom, start, end + 1000).upper():
                continue
            self.add("large", svtype, size, covered, chrom, start, chrom, end, "")
            return
        print(f"  {self.sample}: no place for a {size} bp {svtype} with {covered} cut(s) covered")

    def covered_partner(self, chrom, start, size):
        """
        A second covered breakpoint, between 0.6 and 1.6 times the size away, or None.

        :param chrom: Chromosome name, with or without the chr prefix where supported.
        :type chrom: str
        :param start: Start coordinate of the genomic interval.
        :type start: int
        :param size: Variant or interval length in bases.
        :type size: int

        :returns: A second covered breakpoint, between 0.6 and 1.6 times the size away, or None.
        :rtype: int or None
        """
        positions = []
        for target_chrom, target_start, target_end in self.targets:
            if target_chrom != chrom:
                continue
            low = max(target_start + TARGET_MARGIN, start + int(0.6 * size))
            high = min(target_end - TARGET_MARGIN, start + int(1.6 * size))
            if low <= high:
                positions.append(self.random.randint(low, high))
        if not positions:
            return None
        end = self.random.choice(positions)
        if not self.has_depth(chrom, end):
            return None
        return end

    def place_translocation(self):
        """
        Place a translocation joining covered breakpoints on different chromosomes.

        :returns: None.
        :rtype: None
        """
        for _ in range(ATTEMPTS):
            first = self.pick_covered_cut()
            second = self.pick_covered_cut()
            if first is None or second is None or first[0] == second[0]:
                continue
            first, second = sorted((first, second), key=lambda cut: int(cut[0][3:]))
            if not self.is_free(first[0], first[1], first[1]):
                continue
            if not self.is_free(second[0], second[1], second[1]):
                continue
            self.add("large", "BND", 0, "both", first[0], first[1], second[0], second[1], "")
            return
        print(f"  {self.sample}: no place for a translocation")

    def design(self):
        # Largest first, as they are the hardest to place
        """
        Build the reproducible structural-variant event plan for this sample.

        :returns: Constructed the reproducible structural-variant event plan for this sample.
        :rtype: list[dict]
        """
        for size in sorted(LARGE_SIZES, reverse=True):
            for svtype in ("DEL", "DUP", "INV"):
                self.place_large(svtype, size, "both")
                if size > OFF_TARGET:
                    self.place_large(svtype, size, "one")
        for _ in range(3):
            self.place_translocation()
        for size in SMALL_SIZES:
            self.place_small("DEL", size)
            self.place_small("DUP", size)
        for size in (30, 45, 60):
            self.place_small("DUP", size, INSERTED_BASES)
        return self.events


def small_row(event, bam, fasta):
    """
    A small event as a VCF-like row: anchor base, then the changed bases.

    :param event: Record being inspected or transformed; its schema is described above.
    :type event: dict or sequence
    :param bam: Path to the sample's BAM or CRAM alignment file.
    :type bam: str or pathlib.Path
    :param fasta: Indexed reference FASTA matching the alignments and selected genome build.
    :type fasta: str or pathlib.Path

    :returns: A small event as a VCF-like row: anchor base, then the changed bases.
    :rtype: list
    """
    anchor = fasta.fetch(event["chrom1"], event["cut1"] - 1, event["cut1"]).upper()
    bases = fasta.fetch(event["chrom1"], event["cut1"], event["cut2"]).upper()
    position = event["cut1"]
    if event["svtype"] == "DEL":
        ref, alt, kind = anchor + bases, anchor, "deletion"
    elif event["svtype"] in ("INV", "DEL_INV"):
        # The whole interval is replaced by the inverted piece, reverse complemented
        inverted = fasta.fetch(event["chrom1"], event["inner1"], event["inner2"]).upper()
        ref, alt, kind = anchor + bases, anchor + reverse_complement(inverted), "delins"
    else:
        # The second copy goes after the first one, so that the reads over the
        # insertion point, which are the ones BAMulator changes, see the junction
        position = event["cut2"]
        anchor = fasta.fetch(event["chrom1"], position - 1, position).upper()
        ref, alt, kind = anchor, anchor + event["inserted"] + bases, "insertion"
    # POS is 1-based, so it is the base before the 0-based cut
    return [bam, event["chrom1"], position, ref, alt, kind, "germline", "1.0",
            "0|1", event["event"], HAPLOTYPE]


def reverse_complement(sequence):
    """
    Reverse complement of an uppercase DNA sequence.

    :param sequence: Bases A, C, G, T or N.
    :type sequence: str

    :returns: The reverse complement.
    :rtype: str
    """
    complement = sequence.translate(str.maketrans("ACGTN", "TGCAN"))
    reverse = complement[::-1]
    return reverse


def large_row(event, bam):
    """
    Represent a large simulated event in the BAMulator configuration table.

    :param event: Record being inspected or transformed; its schema is described above.
    :type event: dict or sequence
    :param bam: Path to the sample's BAM or CRAM alignment file.
    :type bam: str or pathlib.Path

    :returns: Represent a large simulated event in the BAMulator configuration table.
    :rtype: list
    """
    ploidy = {"DEL": 1, "DUP": 3, "INV": 2, "BND": 2}[event["svtype"]]
    if event["svtype"] == "BND":
        position1 = event["cut1"] + 1
        position2 = event["cut2"] + 1
        place = [event["chrom1"], position1, position1, event["chrom2"], position2, position2]
        svtype = "BALANCED_TRANSLOCATION"
    else:
        place = [event["chrom1"], event["cut1"] + 1, event["cut2"], ".", ".", "."]
        svtype = event["svtype"]
    return [bam, *place, svtype, event["event"], ploidy, "random", ".", ".", "germline", "1.0", ".",
            HAPLOTYPE]


def write_table(path, header, rows):
    """
    Write a tab-separated table with the supplied header and row order.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path
    :param header: VCF or table header entries in file order.
    :type header: sequence[str]
    :param rows: Input records in the order used by the operation.
    :type rows: sequence

    :returns: None.
    :rtype: None
    """
    with open(path, "w") as output:
        output.write("\t".join(header) + "\n")
        for row in rows:
            parts = []
            for value in row:
                parts.append(str(value))
            output.write("\t".join(parts) + "\n")


def run_bamulator(config, folder, args):
    """
    Run BAMulator in an empty folder and return its merged BAM.

    :param config: Settings controlling filtering, normalization or the current operation.
    :type config: dict
    :param folder: Directory containing the operation's inputs or outputs.
    :type folder: str or pathlib.Path
    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace

    :returns: Run BAMulator in an empty folder and return its merged BAM.
    :rtype: pathlib.Path
    """
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)
    command = [sys.executable, f"{args.bamulator}/bamulator.py", "--variants", str(config),
               "--reference", args.fasta, "--output", str(folder), "--threads", str(args.threads),
               "--seed", str(args.seed), "--sort_memory_mb", "768", "--sort_compression_level", "1"]
    with open(folder / "bamulator.log", "w") as log:
        subprocess.run(command, cwd=args.bamulator, stdout=log, stderr=subprocess.STDOUT, check=True)
    return next(folder.glob("*_merged.bam"))


def work_dir(out):
    """
    Everything bulky: raw/ (calls on the original BAMs), simulated/bams,
    simulated/calls and bamulator/ (its scratch files). The top of OUT keeps
    only report.html and the tables.

    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path

    :returns: Everything bulky: raw/ (calls on the original BAMs), simulated/bams,
        simulated/calls and bamulator/ (its scratch files). The top of OUT keeps only
        report.html and the tables.
    :rtype: float
    """
    return Path(out) / "work"


def raw_calls_dir(out):
    """
    Caller output on the original BAMs.

    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path

    :returns: Caller output on the original BAMs.
    :rtype: float
    """
    return work_dir(out) / "raw"


def simulated_bams_dir(out):
    """
    The BAMs with the variants inserted by BAMulator.

    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path

    :returns: The BAMs with the variants inserted by BAMulator.
    :rtype: float
    """
    return work_dir(out) / "simulated" / "bams"


def simulated_calls_dir(out):
    """
    Caller output on the simulated BAMs.

    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path

    :returns: Caller output on the simulated BAMs.
    :rtype: float
    """
    return work_dir(out) / "simulated" / "calls"


def inject(sample, bam, events, fasta, out, args):
    """
    Inject all the events of a sample. Returns the final BAM.

    :param sample: Sample identifier used in benchmark records and output filenames.
    :type sample: str
    :param bam: Path to the sample's BAM or CRAM alignment file.
    :type bam: str or pathlib.Path
    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]
    :param fasta: Indexed reference FASTA matching the alignments and selected genome build.
    :type fasta: str or pathlib.Path
    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path
    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace

    :returns: Inject all the events of a sample. Returns the final BAM.
    :rtype: float
    :raises ValueError: ``sample``: expected one read group, found ``len(groups)``.
    """
    final = simulated_bams_dir(out) / f"{sample}.bam"
    if (simulated_bams_dir(out) / f"{sample}.done").exists():
        return final
    final.parent.mkdir(parents=True, exist_ok=True)
    work = work_dir(out) / "bamulator" / sample
    work.mkdir(parents=True, exist_ok=True)

    rows = []
    for event in events:
        if event["mode"] == "small":
            rows.append(small_row(event, str(bam), fasta))
    config = work / "small.tsv"
    write_table(config, SMALL_HEADER, rows)
    small_bam = run_bamulator(config, work / "small", args)
    pysam.index(str(small_bam))

    rows = []
    for event in events:
        if event["mode"] == "large":
            rows.append(large_row(event, str(small_bam)))
    steps = ["small"]
    # --event_set inversions has no large events
    if rows:
        config = work / "large.tsv"
        write_table(config, LARGE_HEADER, rows)
        large_bam = run_bamulator(config, work / "large", args)
        steps.append("large")
    else:
        large_bam = small_bam

    # BAMulator can change the read groups: give all reads the original one
    with pysam.AlignmentFile(str(bam)) as source:
        groups = source.header.to_dict().get("RG", [])
    if len(groups) != 1:
        raise ValueError(f"{sample}: expected one read group, found {len(groups)}")
    fields = []
    for key, value in groups[0].items():
        fields.append(f"{key}:{value}")
    with pysam.AlignmentFile(str(large_bam)) as edited:
        known = []
        for group in edited.header.to_dict().get("RG", []):
            known.append(group["ID"])
    if groups[0]["ID"] in known:
        group_option = ["-R", groups[0]["ID"]]
    else:
        group_option = ["-r", "@RG\\t" + "\\t".join(fields)]
    samtools = f"{args.bamulator}/samtools/samtools"
    subprocess.run([samtools, "addreplacerg", *group_option, "-m", "overwrite_all",
                    "-o", str(final), str(large_bam)], check=True)
    pysam.index(str(final))

    for step in steps:
        shutil.copy(work / f"{step}.tsv", final.parent / f"{sample}.{step}.tsv")
        shutil.copy(work / step / "bamulator.log", final.parent / f"{sample}.{step}.log")
    shutil.rmtree(work)
    (simulated_bams_dir(out) / f"{sample}.done").touch()
    return final


def write_event_targets(path, events, targets):
    """
    BED with the targets near the events, as the whole panel takes long.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path
    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]
    :param targets: Target intervals and annotations used by this operation.
    :type targets: sequence or pandas.DataFrame

    :returns: None.
    :rtype: None
    """
    with open(path, "w") as output:
        for chrom, start, end in targets:
            for event in events:
                near_first = chrom == event["chrom1"] and start - 1500 < event["cut1"] < end + 1500
                near_second = chrom == event["chrom2"] and start - 1500 < event["cut2"] < end + 1500
                if near_first or near_second:
                    output.write(f"{chrom}\t{start}\t{end}\n")
                    break


def call(sample, bam, bed, folder, args):
    """
    Run grapes_sv2 and return its candidates.

    :param sample: Sample identifier used in benchmark records and output filenames.
    :type sample: str
    :param bam: Path to the sample's BAM or CRAM alignment file.
    :type bam: str or pathlib.Path
    :param bed: Path to the BED intervals used by this operation.
    :type bed: str or pathlib.Path
    :param folder: Directory containing the operation's inputs or outputs.
    :type folder: str or pathlib.Path
    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace or sequence[str]

    :returns: Run grapes_sv2 and return its candidates.
    :rtype: pandas.DataFrame
    """
    run_caller(sample, bam, bed, folder, args)
    return load_calls(folder / sample)


def run_caller(sample, bam, bed, folder, args):
    """
    Run grapes_sv2 into FOLDER/SAMPLE.*

    :param sample: Sample identifier used in benchmark records and output filenames.
    :type sample: str
    :param bam: Path to the sample's BAM or CRAM alignment file.
    :type bam: str or pathlib.Path
    :param bed: Path to the BED intervals used by this operation.
    :type bed: str or pathlib.Path
    :param folder: Directory containing the operation's inputs or outputs.
    :type folder: str or pathlib.Path
    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace

    :returns: None.
    :rtype: None
    """
    folder.mkdir(parents=True, exist_ok=True)
    prefix = folder / sample
    command = [args.caller, "--bam", str(bam), "--reference", args.fasta, "--bed", str(bed),
               "--sample", sample, "--output-prefix", str(prefix), "--threads", str(args.threads)]
    # As in the pipeline: grapes2.py passes both when they exist
    if args.blacklist:
        command += ["--blacklist", args.blacklist]
    if args.mask:
        command += ["--mask", args.mask]
    command += args.caller_args.split()
    with open(f"{prefix}.log", "w") as log:
        subprocess.run(command, stdout=log, stderr=log, check=True)


def load_calls(prefix):
    """
    The candidates of one caller run, with what the VCF says about each junction.

    :param prefix: Output filename prefix, excluding the per-output suffix.
    :type prefix: str or pathlib.Path

    :returns: The candidates of one caller run, with what the VCF says about each junction.
    :rtype: pandas.DataFrame
    """
    table = pd.read_csv(f"{prefix}.candidates.tsv", sep="\t", dtype={"chrom1": str, "chrom2": str})
    for column in ("cut1", "cut2"):
        table[column] = pd.to_numeric(table[column], errors="coerce")
    junctions = read_vcf(f"{prefix}.vcf")
    # Both junctions of an inversion are one INV line, under the ID of one of
    # them: the other one finds it by its EVENT
    info = []
    for _, row in table.iterrows():
        info.append(junctions.get(row["candidate"], junctions.get(f'event:{row["event"]}', {})))
    for column in ("genotype", "vaf", "split_reads", "pairs"):
        table[column] = [item.get(column) for item in info]
    table["masked"] = [item.get("masked", False) for item in info]
    return table


def read_vcf(path):
    """
    For each junction of the VCF: genotype, MASKED flag, altered fraction (FORMAT AF),
    split reads (SR) and pairs (PE). Both lines of a breakend pair have the same,
    and both junctions of an INV line too.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: For each junction of the VCF: genotype, MASKED flag, altered fraction (FORMAT
        AF), split reads (SR) and pairs (PE). Both lines of a breakend pair have the same,
        and both junctions of an INV line too.
    :rtype: dict
    """
    junctions = {}
    with pysam.VariantFile(str(path)) as vcf:
        for record in vcf:
            alleles = record.samples[0]["GT"]
            genotype = "."
            if None not in alleles:
                genotype = f"{alleles[0]}/{alleles[1]}"
            # An INV line holds both junctions of an inversion: it is found by its EVENT
            key = junction_id(record.id)
            if record.info.get("SVTYPE") == "INV":
                key = f'event:{record.info["EVENT"]}'
            junctions[key] = {
                "genotype": genotype,
                "masked": "MASKED" in record.info,
                "vaf": record.samples[0].get("AF"),
                "split_reads": record.info.get("SR"),
                "pairs": record.info.get("PE"),
            }
    return junctions


def junction_id(record_id):
    """
    The candidate of a VCF record: its ID, without the a/b of a breakend pair
    (VCFs written before one line per junction).

    :param record_id: VCF record identifier to normalize to a junction identifier.
    :type record_id: str

    :returns: The candidate of a VCF record: its ID, without the a/b of a breakend pair
        (VCFs written before one line per junction).
    :rtype: str
    """
    if record_id[-1] in "ab" and record_id[-2].isdigit():
        return record_id[:-1]
    return record_id


def same_place(calls, chrom1, cut1, chrom2, cut2, tolerance):
    """
    Calls with both breakpoints near those given.

    :param calls: Caller results or unmatched calls used to calculate benchmark metrics.
    :type calls: pandas.DataFrame or sequence[dict]
    :param chrom1: Chromosome of the first or second breakpoint.
    :type chrom1: str
    :param cut1: Zero-based interbase coordinate of the first or second breakpoint.
    :type cut1: int
    :param chrom2: Chromosome of the first or second breakpoint.
    :type chrom2: str
    :param cut2: Zero-based interbase coordinate of the first or second breakpoint.
    :type cut2: int
    :param tolerance: Allowed deviation from the expected signal used in scoring.
    :type tolerance: float

    :returns: Calls with both breakpoints near those given.
    :rtype: pandas.DataFrame
    """
    return calls[(calls["chrom1"] == chrom1) & (calls["chrom2"] == chrom2)
                 & ((calls["cut1"] - cut1).abs() <= tolerance)
                 & ((calls["cut2"] - cut2).abs() <= tolerance)]


# Columns that evaluation adds to each event of truth.tsv
RESULT_COLUMNS = ["status", "call_id", "call_ids", "genotype", "masked", "support", "vaf", "split_reads",
                  "pairs", "cut1_error", "cut2_error"]


def evaluate_event(event, calls):
    """
    What was found for one event, and the rows of the calls that match it.

    :param event: Record being inspected or transformed; its schema is described above.
    :type event: dict or sequence
    :param calls: Caller results or unmatched calls used to calculate benchmark metrics.
    :type calls: pandas.DataFrame or sequence[dict]

    :returns: What was found for one event, and the rows of the calls that match it.
    :rtype: tuple[dict, set]
    """
    if event["svtype"] == "DEL_INV":
        return evaluate_del_inv(event, calls)
    near = same_place(calls, event["chrom1"], event["cut1"], event["chrom2"], event["cut2"], TOLERANCE)
    # A large event without an exact junction can still be found by its pairs
    if len(near) == 0 and event["mode"] == "large":
        near = same_place(calls, event["chrom1"], event["cut1"], event["chrom2"], event["cut2"], 700)
    same_type = near[near["svtype"] == event["svtype"]]
    passing = same_type[same_type["filters"] == "PASS"]
    if len(passing) > 0:
        if (passing["precision"] == "PRECISE").any():
            status = "PASS precise"
        else:
            status = "PASS imprecise"
    elif (near["filters"] == "PASS").any():
        status = f'other type: {near[near["filters"] == "PASS"]["svtype"].iloc[0]}'
    elif len(same_type) > 0:
        status = f'filtered: {same_type["filters"].iloc[0]}'
    else:
        status = "no candidate"
    result = {}
    for column in RESULT_COLUMNS:
        result[column] = None
    result["status"] = status
    result["genotype"] = "."
    result["masked"] = False
    if len(passing) > 0:
        # The precise call with most support, if there are several
        best = passing.assign(precise=passing["precision"] == "PRECISE")
        best = best.sort_values(["precise", "support"], ascending=False).iloc[0]
        # Every passing call at the event: the other junction of an inversion, for example
        near_passing = near[near["filters"] == "PASS"]
        result.update({
            "call_id": best["candidate"],
            "call_ids": ";".join(near_passing["candidate"].astype(str)),
            "genotype": best["genotype"],
            "masked": bool(best["masked"]),
            "support": best["support"],
            "vaf": best["vaf"],
            "split_reads": best["split_reads"],
            "pairs": best["pairs"],
            "cut1_error": abs(best["cut1"] - event["cut1"]),
            "cut2_error": abs(best["cut2"] - event["cut2"]),
        })
    return result, set(near.index)


def passing_junctions(calls):
    """
    The passing calls of an inversion junction (svtype INV in candidates.tsv).

    :param calls: Candidates near one junction.
    :type calls: pandas.DataFrame

    :returns: Those that pass, with the most supported first.
    :rtype: pandas.DataFrame
    """
    passing = calls[(calls["filters"] == "PASS") & (calls["svtype"] == "INV")]
    passing = passing.sort_values("support", ascending=False)
    return passing


def evaluate_del_inv(event, calls):
    """
    What was found for an inversion with deleted bases at its ends. It has two
    junctions, each a breakend line: ++ joins a and d, -- joins c and e. It is
    found when both pass ("PASS precise" if they are one event, "PASS precise,
    unlinked" if not), and called when only one passes.

    :param event: Event of truth.tsv, with the inverted piece in inner1 and inner2.
    :type event: dict
    :param calls: Candidates of the sample.
    :type calls: pandas.DataFrame

    :returns: What was found for the event, and the rows of the calls that match it.
    :rtype: tuple[dict, set]
    """
    chrom = event["chrom1"]
    first = same_place(calls, chrom, event["cut1"], chrom, event["inner2"], TOLERANCE)
    second = same_place(calls, chrom, event["inner1"], chrom, event["cut2"], TOLERANCE)
    # Without the inversion, the contig can be a deletion of the whole interval
    whole = same_place(calls, chrom, event["cut1"], chrom, event["cut2"], TOLERANCE)
    first_passing = passing_junctions(first)
    second_passing = passing_junctions(second)

    result = {}
    for column in RESULT_COLUMNS:
        result[column] = None
    result["genotype"] = "."
    result["masked"] = False
    rows = set(first.index) | set(second.index) | set(whole.index)

    if len(first_passing) > 0 and len(second_passing) > 0:
        best_first = first_passing.iloc[0]
        best_second = second_passing.iloc[0]
        status = "PASS precise"
        if best_first["event"] != best_second["event"]:
            status = "PASS precise, unlinked"
        call_ids = [str(best_first["candidate"]), str(best_second["candidate"])]
        result.update({
            "call_id": best_first["candidate"],
            "call_ids": ";".join(call_ids),
            "genotype": best_first["genotype"],
            "masked": bool(best_first["masked"]),
            "support": best_first["support"],
            "vaf": best_first["vaf"],
            "split_reads": best_first["split_reads"],
            "pairs": best_first["pairs"],
            "cut1_error": abs(best_first["cut1"] - event["cut1"]),
            "cut2_error": abs(best_second["cut2"] - event["cut2"]),
        })
    elif len(first_passing) > 0 or len(second_passing) > 0:
        status = "one junction passes"
    else:
        nearby = pd.concat([first, second, whole])
        nearby_passing = nearby[nearby["filters"] == "PASS"]
        if len(nearby_passing) > 0:
            status = f'other type: {nearby_passing["svtype"].iloc[0]}'
        elif len(nearby) > 0:
            status = f'filtered: {nearby["filters"].iloc[0]}'
        else:
            status = "no candidate"
    result["status"] = status
    return result, rows


def evaluate(sample, events, calls, baseline):
    """
    Adds the status to the events, and lists the other calls that pass.

    :param sample: Sample identifier used in benchmark records and output filenames.
    :type sample: str
    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]
    :param calls: Caller results or unmatched calls used to calculate benchmark metrics.
    :type calls: pandas.DataFrame or sequence[dict]
    :param baseline: Calls observed in the original, unmodified BAMs for this sample.
    :type baseline: pandas.DataFrame

    :returns: Adds the status to the events, and lists the other calls that pass.
    :rtype: list
    """
    matched = set()
    for event in events:
        result, rows = evaluate_event(event, calls)
        event.update(result)
        matched |= rows
    others = []
    for index, row in calls[calls["filters"] == "PASS"].iterrows():
        if index in matched:
            continue
        known = same_place(baseline[baseline["filters"] == "PASS"],
                           row["chrom1"], row["cut1"], row["chrom2"], row["cut2"], TOLERANCE)
        origin = "new"
        if len(known) > 0:
            origin = "also before injection"
        others.append({"sample": sample, "call_id": row["candidate"], "origin": origin,
                       "svtype": row["svtype"],
                       "precision": row["precision"], "support": row["support"],
                       "masked": row["masked"],
                       "chrom1": row["chrom1"], "cut1": row["cut1"],
                       "chrom2": row["chrom2"], "cut2": row["cut2"]})
    return others


def main():
    """
    Parse settings and run or resume the structural-variant injection benchmark.

    :returns: None.
    :rtype: None
    """
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("bams", nargs="*", help="Original BAMs")
    parser.add_argument("--config", help="JSON file of options (keys = option names); "
                                         "the command line overrides it")
    parser.add_argument("--output", help="results folder (required), e.g. benchmarks/sv/DATE_WHAT")
    parser.add_argument("--bam_dir", help="use every *.bam of this folder (instead of listing the BAMs)")
    parser.add_argument("--dataset", default="real", help='what the BAMs are, for the report (e.g. "CREv4 exome")')
    parser.add_argument("--bed", help="targets BED (required to run)")
    parser.add_argument("--fasta", help="reference FASTA (required to run)")
    parser.add_argument("--bamulator", default=BAMULATOR)
    parser.add_argument("--caller", default=str(REPO / "bin/grapes_sv/grapes_sv2"))
    parser.add_argument("--caller_args", default="", help="More options for grapes_sv2")
    parser.add_argument("--genome_version", choices=["hg19", "hg38"], default="hg19",
                        help="Genome of --fasta: it chooses the blacklist and the mask")
    parser.add_argument("--blacklist", default=None,
                        help="Excluded regions (default: that of the genome; empty for none)")
    parser.add_argument("--mask", default=None,
                        help="Regions whose calls are flagged MASKED "
                             "(default: that of the genome, if downloaded; empty for none)")
    parser.add_argument("--full_panel", action="store_true", help="Call all the targets")
    parser.add_argument("--evaluate_only", action="store_true",
                        help="Evaluate again the caller outputs in OUT/work, then write the report")
    parser.add_argument("--report_only", action="store_true",
                        help="Only write report.html again, from truth.tsv and other_calls.tsv")
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument("--seed", type=int, default=20261201)
    parser.add_argument("--event_set", choices=EVENT_SETS, default="standard",
                        help="standard: deletions, duplications, inversions and translocations of "
                             "all sizes; inversions: only short inversions and DEL_INV")
    args, _ = parse_with_config(parser, PATH_OPTIONS)
    if not args.output:
        parser.error("--output is required (on the command line or in the config)")
    if not args.bams and args.bam_dir:
        args.bams = [str(path) for path in sorted(Path(args.bam_dir).glob("*.bam"))]
    if args.blacklist is None:
        args.blacklist = str(blacklist_path(args.genome_version))
    if args.mask is None:
        mask = mask_path(args.genome_version)
        if mask.is_file():
            args.mask = str(mask)
        else:
            args.mask = ""

    out = Path(args.output).resolve()
    if args.report_only:
        report(out, args)
        return
    if args.evaluate_only:
        evaluate_again(out, args)
        return
    if not args.bams:
        parser.error("give the original BAMs (or --bam_dir), or --report_only")
    if not args.bed or not args.fasta:
        parser.error("--bed and --fasta are required to run")
    out.mkdir(parents=True, exist_ok=True)
    targets = read_targets(args.bed)
    fasta = pysam.FastaFile(args.fasta)

    write_samples(out, [Path(path).resolve() for path in args.bams])
    all_events = []
    all_others = []
    for path in args.bams:
        bam = Path(path).resolve()
        sample = bam.stem
        print(f"{sample}", flush=True)
        designer = Designer(sample, bam, targets, fasta, args.seed)
        if args.event_set == "inversions":
            events = designer.design_inversions()
        else:
            events = designer.design()
        injected = inject(sample, bam, events, fasta, out, args)
        bed = args.bed
        if not args.full_panel:
            bed = simulated_bams_dir(out) / f"{sample}.bed"
            write_event_targets(bed, events, targets)
        baseline = call(sample, bam, bed, raw_calls_dir(out), args)
        calls = call(sample, injected, bed, simulated_calls_dir(out), args)
        all_others += evaluate(sample, events, calls, baseline)
        all_events += events
    write_tables(out, all_events, all_others, args)


def write_samples(out, bams):
    """
    OUT/samples.tsv: each sample, its sequencing run and its original BAM.

    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path
    :param bams: Sample identifiers mapped to alignment paths.
    :type bams: dict[str, str]

    :returns: None.
    :rtype: None
    """
    rows = []
    for bam in bams:
        rows.append({"sample": bam.stem, "run_id": bam.parent.name, "bam": str(bam)})
    pd.DataFrame(rows).to_csv(out / "samples.tsv", sep="\t", index=False)


def read_samples(out, events):
    """
    OUT/samples.tsv (written when the run starts), or the sample names of the events.

    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path
    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: OUT/samples.tsv (written when the run starts), or the sample names of the
        events.
    :rtype: pandas.DataFrame
    """
    path = out / "samples.tsv"
    if path.exists():
        return pd.read_csv(path, sep="\t", dtype=str)
    return pd.DataFrame({"sample": events["sample"].unique(), "run_id": "", "bam": ""})


def read_vcf_records(path):
    """
    Every record of a grapes_sv2 VCF, as dicts for the calls table of the report.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: Every record of a grapes_sv2 VCF, as dicts for the calls table of the report.
    :rtype: list
    """
    records = []
    with pysam.VariantFile(str(path)) as vcf:
        for record in vcf:
            # A plain dict: fields missing from older VCF headers (e.g. CHR2) read as None
            info = dict(record.info)
            sample = record.samples[0]
            alleles = sample.get("GT")
            genotype = "."
            if alleles and None not in alleles:
                genotype = f"{alleles[0]}/{alleles[1]}"
            depth = sample.get("AD")

            def pair(key):
                """
                Read the first available value for a paired breakpoint annotation.

                :param key: Field or column name to retrieve or update.
                :type key: str

                :returns: Read the first available value for a paired breakpoint annotation.
                :rtype: str
                """
                value = info.get(key)
                if value:
                    parts = []
                    for x in value:
                        parts.append(str(x))
                    return ",".join(parts)
                else:
                    return ""

            parts = []
            for a in record.alts or []:
                parts.append(str(a))
            records.append({
                "call_id": junction_id(record.id),
                "CHROM": record.chrom,
                "POS": record.pos,
                "ID": record.id,
                "ALT": ",".join(parts),
                "FILTER": ";".join(record.filter.keys()) or "PASS",
                "SVTYPE": info.get("SVTYPE"),
                "SVLEN": info.get("SVLEN"),
                # pysam keeps END as the stop of the record, not in INFO
                "END": record.stop if info.get("SVTYPE") != "BND" else None,
                "CIPOS": pair("CIPOS"),
                "CIEND": pair("CIEND"),
                "IMPRECISE": "yes" if "IMPRECISE" in info else "",
                # The second cut of a BND line (one line per junction, as in Delly)
                "CHR2": info.get("CHR2"),
                "POS2": info.get("POS2"),
                "HOMLEN": info.get("HOMLEN"),
                "SUPPORT": info.get("SUPPORT"),
                "SR": info.get("SR"),
                "SC": info.get("SC"),
                "PE": info.get("PE"),
                "AF": round(sample.get("AF"), 3) if sample.get("AF") is not None else None,
                "MASKED": "yes" if "MASKED" in info else "",
                "GT": genotype,
                "GQ": sample.get("GQ"),
                "AD": ",".join(str(x) for x in depth) if depth else "",
            })
    return records


def call_outcome(filter_value, found_event, origin):
    """
    TP, FP, Pre-existing or Filtered, as the metrics of the report count them.

    :param filter_value: VCF FILTER value, including PASS or a missing-value marker.
    :type filter_value: str
    :param found_event: Identifier of the truth event matched by the call.
    :type found_event: str
    :param origin: Whether the call comes from original or simulated alignments.
    :type origin: str

    :returns: TP, FP, Pre-existing or Filtered, as the metrics of the report count them.
    :rtype: str
    """
    if filter_value != "PASS":
        return "Filtered"
    if found_event:
        return "TP"
    if origin == "new":
        return "FP"
    if origin:
        return "Pre-existing"
    return ""


def caller_version(path):
    """
    The ##source line of a VCF, such as GRAPES-SV2-2.13.0.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: The ##source line of a VCF, such as GRAPES-SV2-2.13.0.
    :rtype: str
    """
    with pysam.VariantFile(str(path)) as vcf:
        for record in vcf.header.records:
            if record.key == "source":
                return record.value
    return ""


def evaluate_again(out, args):
    """
    Evaluate the caller outputs already in OUT/work, with the events of truth.tsv.

    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path
    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace or sequence[str]

    :returns: None.
    :rtype: None
    """
    truth = pd.read_csv(out / "truth.tsv", sep="\t", dtype={"chrom1": str, "chrom2": str})
    truth_columns = []
    for c in RESULT_COLUMNS:
        if c in truth.columns:
            truth_columns.append(c)
    truth = truth.drop(columns=truth_columns)
    all_events = []
    all_others = []
    for sample, group in truth.groupby("sample", sort=False):
        events = group.to_dict("records")
        baseline = load_calls(raw_calls_dir(out) / sample)
        calls = load_calls(simulated_calls_dir(out) / sample)
        all_others += evaluate(sample, events, calls, baseline)
        all_events += events
    write_tables(out, all_events, all_others, args)


def write_tables(out, all_events, all_others, args):
    """
    Write truth.tsv, other_calls.tsv and summary.tsv, print a summary and the report.

    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path
    :param all_events: Evaluated truth events accumulated across samples.
    :type all_events: sequence[dict]
    :param all_others: Caller results or unmatched calls used to calculate benchmark
        metrics.
    :type all_others: pandas.DataFrame or sequence[dict]
    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace or sequence[str]

    :returns: None.
    :rtype: None
    """
    events = pd.DataFrame(all_events)
    events.to_csv(out / "truth.tsv", sep="\t", index=False)
    others = pd.DataFrame(all_others, columns=["sample", "call_id", "origin", "svtype", "precision",
                                               "support", "masked", "chrom1", "cut1", "chrom2", "cut2"])
    others.to_csv(out / "other_calls.tsv", sep="\t", index=False)

    events["detected"] = events["status"].str.startswith("PASS")
    summary = events.groupby(["mode", "svtype", "size", "covered"])["detected"].agg(["sum", "count"])
    summary.to_csv(out / "summary.tsv", sep="\t")
    print(summary.to_string())
    print(events.groupby(["svtype", "status"]).size().to_string())
    print(events.groupby(["covered", "svtype", "genotype"]).size().to_string())
    print("Detected events flagged MASKED:")
    print(events[events["detected"]].groupby(["svtype", "masked"]).size().to_string())
    print("Other calls that pass:")
    print(others.groupby(["origin", "svtype", "precision", "masked"]).size().to_string())
    report(out, args)


def report(out, args):
    """
    Write OUT/report.html from the tables of the run.

    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path
    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace

    :returns: None.
    :rtype: None
    """
    events = pd.read_csv(out / "truth.tsv", sep="\t")
    others = pd.read_csv(out / "other_calls.tsv", sep="\t")
    samples = read_samples(out, events)

    # Every VCF record of the simulated BAMs, with what it matches
    events_found = {}
    for _, event in events.iterrows():
        ids = event.get("call_ids")
        if not isinstance(ids, str):
            ids = event.get("call_id")
        if isinstance(ids, str):
            for call_id in ids.split(";"):
                events_found[(event["sample"], call_id)] = event["event"]
    origins = {}
    for _, call in others.iterrows():
        if isinstance(call.get("call_id"), str):
            origins[(call["sample"], call["call_id"])] = call["origin"]
    calls = {}
    version = ""
    for sample in samples["sample"]:
        path = simulated_calls_dir(out) / f"{sample}.vcf"
        if not path.exists():
            continue
        version = version or caller_version(path)
        rows = read_vcf_records(path)
        for row in rows:
            key = (sample, row["call_id"])
            row["match"] = events_found.get(key, "")
            row["outcome"] = call_outcome(row["FILTER"], key in events_found, origins.get(key))
        calls[sample] = rows

    info = {
        "Caller version": version.replace("GRAPES-SV2-", "GRAPES-SV2 ") or "unknown",
        "Caller": args.caller,
        "Extra caller options": args.caller_args or "none",
        "Genome": args.genome_version,
        "Reference": args.fasta or "not given",
        "Targets": args.bed or "not given",
        "Called targets": "the whole panel" if args.full_panel else "only those near the events",
        "Blacklist": args.blacklist or "none",
        "Mask": args.mask or "none",
        "Seed": args.seed,
        "Output": str(out),
    }
    write_report(out / "report.html", events, others, samples, calls, info, args.dataset)
    print(f"Report: {out / 'report.html'}")


if __name__ == "__main__":
    main()
