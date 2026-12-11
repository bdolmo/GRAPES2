import logging
import os
import re
from collections import defaultdict
from datetime import datetime
from operator import itemgetter
from pathlib import Path

import pysam

from modules.sample import Sample
from modules.utils import get_bam_files, check_executable, replace_if_changed, safe_name

main_dir = Path(__file__).resolve().parents[1]
bin_dir = os.path.join(main_dir, "bin")
ann_dir = os.path.join(main_dir, "annotations")


def load_ngs_utils_config(require_breakpoint=False):
    """
    Paths of the external tools; checks that each one can be executed
    (the breakpoint caller only when ``require_breakpoint``).

    :param require_breakpoint: Require discovery of the native breakpoint executable.
        Defaults to ``False``.
    :type require_breakpoint: bool

    :returns: Paths of the external tools; checks that each one can be executed (the
        breakpoint caller only when ``require_breakpoint``).
    :rtype: dict
    """
    ngs_utils_dict = {
        # "megadepth": os.path.join(bin_dir, "megadepth"),
        # "mosdepth": os.path.join(bin_dir, "mosdepth"),
        "grapes_sv": os.path.join(bin_dir, "grapes_sv", "grapes_sv2"),
        "targetdepth": os.path.join(bin_dir, "TargetDepth", "target_depth.py"),
        # "targetdepth": os.path.join(bin_dir, "TargetDepth", "targetDepth.pl"),
    }
    for soft in ngs_utils_dict:
        if soft == "grapes_sv" and not require_breakpoint:
            continue
        check_executable(ngs_utils_dict[soft], dump_messages=True)

    return ngs_utils_dict


def load_annotation_config(genome_version: str):
    """
    Paths of the annotation files of ``genome_version`` (mappability, blacklist,
    chromosomes, mask); warns when the optional mask is missing.

    :param genome_version: Reference build used to select PAR coordinates: hg19 or hg38.
    :type genome_version: str

    :returns: Paths of the annotation files of ``genome_version`` (mappability, blacklist,
        chromosomes, mask); warns when the optional mask is missing.
    :rtype: dict
    :raises FileNotFoundError: If an input or intermediate result violates the requirements
        described above.
    """
    ann_dict = {
        "mappability": os.path.join(
            ann_dir, "mappability", "wgEncodeCrgMapabilityAlign100mer.chr.bedgraph.gz"
        ),
        "blacklist": os.path.join(
            ann_dir, "blacklist", "consensusBlacklist.hg19.bed"
        ),
        "chromosomes": os.path.join(
            ann_dir, "chromosomes", "hg19.chromosomes.txt"
        )
    }
    if genome_version == "hg38":
        ann_dict = {
            "mappability": os.path.join(
                ann_dir, "mappability", "GRCh38.mappability.100mer.bedGraph.gz"
            ),
            "blacklist": os.path.join(
                ann_dir, "blacklist", "consensusBlacklist.hg38.bed"
            ),
            "chromosomes": os.path.join(
                ann_dir, "chromosomes", "hg38.chromosomes.txt"
            )
        }

    for item in ann_dict:
        if not os.path.isfile(ann_dict[item]):
            raise FileNotFoundError(ann_dict[item])
        else:
            msg = f" INFO: Found annotation {item}"
            logging.info(msg)

    # Optional: breakpoint calls with a cut in these regions get the MASKED flag
    mask = os.path.join(ann_dir, "mask", f"GIAB_v3.3_alldifficultregions.{genome_version}.bed.gz")
    if os.path.isfile(mask):
        ann_dict["mask"] = mask
        msg = " INFO: Found annotation mask"
        logging.info(msg)
    else:
        msg = (
            f" WARNING: No mask of difficult regions ({mask}). Run install.py "
            "to download it; breakpoint calls will not be flagged MASKED"
        )
        logging.warning(msg)
    return ann_dict


def initialize(args):
    """
    Set up a run from the command-line arguments: tool and annotation paths,
    analysis_dict, the split target BED and one Sample (with its folder) per BAM.
    Returns (sample_list, analysis_dict, ngs_utils_dict, annotation_dict).

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace

    :returns: Set up a run from the command-line arguments: tool and annotation paths,
        analysis_dict, the split target BED and one Sample (with its folder) per BAM.
        Returns (sample_list, analysis_dict, ngs_utils_dict, annotation_dict).
    :rtype: tuple[list[Sample], dict, dict, dict]
    """
    ngs_utils_dict = load_ngs_utils_config(require_breakpoint=getattr(args, "breakpoint", False))
    annotation_dict = load_annotation_config(args.genome_version)
    analysis_dict = vars(args)

    analysis_dict["output_name"] = os.path.basename(analysis_dict["output_dir"])
    analysis_dict["list_genes_to_plot"] = []

    if args.plot_gene is not None:
        analysis_dict["list_genes_to_plot"] = args.plot_gene.replace(" ", "").split(",")
    analysis_dict["force"] = args.force

    analysis_dict["upper_del_cutoff"] = args.upper_del_cutoff
    analysis_dict["upper_del_cutoff"] = args.upper_del_cutoff
    analysis_dict["lower_dup_cutoff"] = args.lower_dup_cutoff

    # load bam files from input directory
    bam_list = []
    if os.path.isdir(args.bam_dir):
        bam_list = get_bam_files(args.bam_dir)
    else:
        with open(args.bam_dir) as f:
            for line in f:
                line = line.rstrip("\n")
                bam_list.append(line)
        f.close()

    now = datetime.now()
    date_time = now.strftime("%Y%m%d")

    splitted_bed = args.bed.replace(".bed", ".splitted.bed")
    split_large_exons(args.bed, splitted_bed)
    analysis_dict["bed"] = splitted_bed
    analysis_dict["target_count"] = count_bed_targets(splitted_bed)

    # Iterate through bam list and create sample objects
    sample_list = list()
    names = resolve_sample_names(sorted(bam_list))
    for bam_file in sorted(bam_list):
        sample_name = names[bam_file]

        analysis_json = defaultdict(dict)
        analysis_json["analysis_date"] = date_time
        analysis_json["sample_name"] = sample_name

        # Now create a sample object
        sample = Sample(sample_name)
        sample_folder = Path(args.output_dir) / sample_name
        sample_folder.mkdir(parents=True, exist_ok=True)
        sample.add("sample_folder", str(sample_folder))
        sample.add("bam", bam_file)
        sample.add("file_stem", bam_stem(bam_file))
        analysis_json["bam"] = os.path.abspath(bam_file)
        sample.add("analysis_json", analysis_json)
        sample_list.append(sample)

    return sample_list, analysis_dict, ngs_utils_dict, annotation_dict


def bam_stem(bam_file):
    """
    BAM file name without the folder and the .bam extension.

    :param bam_file: Path to the sample's BAM or CRAM alignment file.
    :type bam_file: str or pathlib.Path

    :returns: BAM file name without the folder and the .bam extension.
    :rtype: str
    """
    name = os.path.basename(bam_file)
    if name.endswith(".bam"):
        return name[:-4]
    else:
        return name


def sample_name_from_bam(bam_file):
    """
    Sample name from the BAM read groups (single, non-empty SM tag), e.g.
    ``RB44292`` for ``RB44292.rmdup.bam``; falls back to the file name stem.

    :param bam_file: Path to the sample's BAM or CRAM alignment file.
    :type bam_file: str or pathlib.Path

    :returns: Sample name from the BAM read groups (single, non-empty SM tag), e.g.
        ``RB44292`` for ``RB44292.rmdup.bam``; falls back to the file name stem.
    :rtype: str
    """
    file_name_sample = safe_name(bam_stem(bam_file))
    if not os.path.isfile(bam_file):
        return file_name_sample

    with pysam.AlignmentFile(bam_file, "rb", check_sq=False) as bam:
        tags_items = set()
        for rg in bam.header.to_dict().get("RG", []):
            tags_items.add(safe_name(rg.get("SM", "")))
        tags = tags_items - {""}
    if len(tags) == 1:
        return tags.pop()
    if len(tags) > 1:
        tags_text = ", ".join(sorted(tags))
        msg = f" WARNING: {bam_file} has several SM tags ({tags_text}); using the file name"
        logging.warning(msg)
    return file_name_sample


def resolve_sample_names(bam_files):
    """
    {bam: unique sample name}. SM-derived names that collide (e.g. two
    libraries of the same individual) fall back to the file name stem;
    remaining collisions get a numeric suffix.

    :param bam_files: Input files in the requested sample order.
    :type bam_files: sequence[str or pathlib.Path]

    :returns: {bam: unique sample name}. SM-derived names that collide (e.g. two libraries
        of the same individual) fall back to the file name stem; remaining collisions get a
        numeric suffix.
    :rtype: dict
    """
    names = {}
    for bam in bam_files:
        names[bam] = sample_name_from_bam(bam)
    counts = defaultdict(int)
    for name in names.values():
        counts[name] += 1
    for bam, name in names.items():
        if counts[name] > 1:
            stem = safe_name(bam_stem(bam))
            msg = f" WARNING: sample name {name} is shared by several BAMs; using {stem} for {bam}"
            logging.warning(msg)
            names[bam] = stem
    seen = defaultdict(int)
    for bam in bam_files:
        seen[names[bam]] += 1
        if seen[names[bam]] > 1:
            names[bam] = f"{names[bam]}_{seen[names[bam]]}"
    return names


def count_bed_targets(input_bed):
    """
    Count non-header target intervals in a BED file.

    :param input_bed: Path to the BED intervals used by this operation.
    :type input_bed: str or pathlib.Path

    :returns: Count non-header target intervals in a BED file.
    :rtype: int
    """
    count = 0
    with open(input_bed, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(("#", "track", "browser", "chr\tstart")):
                continue
            count += 1
    return count


ACCESSION_PATTERN = re.compile(r"^(NM_|NR_|XM_|XR_|NC_|NG_|ENST|ENSG|ENSP|CCDS|uc\d)", re.IGNORECASE)
MAX_TARGET_NAME = 60


def clean_target_name(name, max_length=MAX_TARGET_NAME):
    """
    Short, stable target name: gene symbols only.

    Vendor BEDs (e.g. Agilent) list every transcript per target, as in
    ``ref|SRRM1,ref|NM_005839,ens|ENST00000323848,...`` (sometimes > 1000
    characters, which broke bedtools-based steps and VCF fields). Such names
    become the unique gene symbols joined by "/" (``SRRM1``); accessions
    (NM_, NR_, ENST, ...) are dropped. Plain names (``BRCA1_ex2``) are kept.
    Whitespace and ';' are replaced by '_'; overlong names keep the symbols
    that fit plus "+N".

    :param name: Identifier used for the sample, field or output.
    :type name: str
    :param max_length: Minimum or maximum interval size in bases, as named. Defaults to
        ``MAX_TARGET_NAME``.
    :type max_length: int

    :returns: Short, stable target name: gene symbols only.
    :rtype: str
    """
    name = re.sub(r"[\s;]+", "_", str(name).strip()) or "."
    if "|" in name or "," in name:
        symbols = []
        for token in name.split(","):
            value = token.split("|")[-1].strip()
            if value and not ACCESSION_PATTERN.match(value) and value not in symbols:
                symbols.append(value)
        if not symbols:
            symbols = [name.split(",")[0].split("|")[-1] or "."]
        name = "/".join(symbols)
        if len(name) > max_length:
            kept = []
            for symbol in symbols:
                if len("/".join(kept + [symbol])) + 4 > max_length:
                    break
                kept.append(symbol)
            if not kept:
                kept = [symbols[0][: max_length - 4]]
            hidden = len(symbols) - len(kept)
            kept_text = "/".join(kept)
            name = f"{kept_text}+{hidden}"
    if len(name) > max_length:
        return name[:max_length]
    else:
        return name


def split_large_exons(input_bed, output_bed):
    """
    Write the analysis BED. The file is only replaced when its content changes,
    so its mtime stays stable and downstream cached stages can be reused.

    :param input_bed: Path to the BED intervals used by this operation.
    :type input_bed: str or pathlib.Path
    :param output_bed: Destination path for the generated output.
    :type output_bed: str or pathlib.Path

    :returns: None.
    :rtype: None
    """
    tmp_bed = f"{output_bed}.tmp"
    write_split_targets(input_bed, tmp_bed)
    replace_if_changed(tmp_bed, output_bed)


def read_targets(input_bed):
    """
    Targets of a BED file as (chrom, start, end, name) tuples, in file order.

    Blank, comment and UCSC browser/track lines are skipped. Names are cleaned
    with ``clean_target_name``; a BED with 3 columns gets ``chrom:start-end``.

    :param input_bed: Path to the BED intervals used by this operation.
    :type input_bed: str or pathlib.Path

    :returns: Targets of the BED file, in file order.
    :rtype: list[tuple[str, int, int, str]]
    """
    targets = []
    with open(input_bed, "r") as handle:
        for line in handle:
            if not line.strip():
                continue
            if line.startswith(("#", "track", "browser")):
                continue
            fields = line.strip().split("\t")
            chrom = fields[0]
            start = int(fields[1])
            end = int(fields[2])
            if len(fields) > 3:
                name = clean_target_name(fields[3])
            else:
                name = f"{chrom}:{start}-{end}"
            targets.append((chrom, start, end, name))
    return targets


def targets_by_chromosome(targets):
    """
    Targets grouped by chromosome, each group sorted by start and end.

    Chromosomes keep the order in which they first appear in the BED.

    :param targets: Targets as (chrom, start, end, name) tuples.
    :type targets: list[tuple[str, int, int, str]]

    :returns: Chromosome names in BED order, and the sorted targets of each one.
    :rtype: tuple[list[str], dict[str, list[tuple[str, int, int, str]]]]
    """
    chromosome_order = []
    grouped = {}
    for target in targets:
        chrom = target[0]
        if chrom not in grouped:
            chromosome_order.append(chrom)
            grouped[chrom] = []
        grouped[chrom].append(target)
    for chrom in chromosome_order:
        # Stable sort: identical intervals keep their BED order
        grouped[chrom].sort(key=itemgetter(1, 2))
    chromosome_groups = (chromosome_order, grouped)
    return chromosome_groups


def count_overlapping_targets(targets):
    """
    Number of targets that overlap an earlier target of the same chromosome.

    Book-ended targets (one ends where the next starts) do not overlap.

    :param targets: Targets as (chrom, start, end, name) tuples.
    :type targets: list[tuple[str, int, int, str]]

    :returns: Number of duplicated or overlapping targets.
    :rtype: int
    """
    chromosome_order, grouped = targets_by_chromosome(targets)
    overlapping = 0
    for chrom in chromosome_order:
        current_end = None
        for target in grouped[chrom]:
            start = target[1]
            end = target[2]
            if current_end is None:
                current_end = end
                continue
            if start < current_end:
                overlapping += 1
            if end > current_end:
                current_end = end
    return overlapping


def collapse_overlapping_targets(targets):
    """
    Targets with duplicated and overlapping intervals merged into one.

    A merged target spans all the intervals it replaces and keeps the name of
    the first one (lowest start; for identical intervals, the first in the
    BED). Targets come out sorted within each chromosome, with chromosomes in
    BED order.

    The same exon listed twice (e.g. once per transcript, or once as ROI)
    would otherwise give two rows with the same coordinates: their depth is
    counted twice and reference panels cannot match targets one to one.

    :param targets: Targets as (chrom, start, end, name) tuples.
    :type targets: list[tuple[str, int, int, str]]

    :returns: Targets without duplicated or overlapping intervals.
    :rtype: list[tuple[str, int, int, str]]
    """
    chromosome_order, grouped = targets_by_chromosome(targets)
    collapsed = []
    for chrom in chromosome_order:
        current = None
        for target in grouped[chrom]:
            if current is None:
                current = list(target)
                continue
            start = target[1]
            end = target[2]
            if start < current[2]:
                if end > current[2]:
                    current[2] = end
                continue
            collapsed.append(tuple(current))
            current = list(target)
        if current is not None:
            collapsed.append(tuple(current))
    return collapsed


def write_split_targets(input_bed, output_bed):
    """
    Write the targets as 4 clean columns: targets under 10 bp are widened to 25 bp
    and targets over 250 bp are split into pieces of at least 50 bp.

    Duplicated and overlapping targets are first merged
    (``collapse_overlapping_targets``). A BED without them is written in its
    own order, so its split BED, and the panels built from it, do not change.

    :param input_bed: Path to the BED intervals used by this operation.
    :type input_bed: str or pathlib.Path
    :param output_bed: Destination path for the generated output.
    :type output_bed: str or pathlib.Path

    :returns: None.
    :rtype: None
    """
    targets = read_targets(input_bed)
    overlapping = count_overlapping_targets(targets)
    if overlapping > 0:
        targets = collapse_overlapping_targets(targets)
        n_targets = len(targets)
        msg = (
            f" WARNING: {input_bed} has {overlapping} duplicated or overlapping targets;"
            f" they were merged into the targets they overlap ({n_targets} targets remain)"
        )
        logging.warning(msg)

    with open(output_bed, "w") as o:
        for chrom, start, end, exon in targets:
            # Always write 4 clean columns (also for unchanged targets)
            line = f"{chrom}\t{start}\t{end}\t{exon}\n"
            size = end - start

            # If the exon is smaller than 10 bp, extend it to at least 25 bp.
            if size < 10:
                # Calculate total extension required so that length becomes at least 25 bp.
                total_extension = 25 - size
                # Extend approximately equally on both sides.
                ext_left = total_extension // 2
                ext_right = total_extension - ext_left
                new_start = max(start - ext_left, 0)  # avoid negative start
                new_end = end + ext_right
                o.write(f"{chrom}\t{new_start}\t{new_end}\t{exon}\n")
                msg = f" INFO: Extended short exon interval: {line.rstrip()}"
                print(msg)
            # If the exon is larger than 250 bp, consider splitting it.
            elif size > 250:
                # Compute the number of segments if using 250 bp segments.
                num_segments = size // 250
                # Only split if more than one segment is generated.
                if num_segments > 1:
                    segment_size = size // num_segments
                    # Check that the segment size is at least 50 bp.
                    if segment_size < 50:
                        # If the segments would be too small, do not split the exon.
                        o.write(line)
                    else:
                        # Write the segments.
                        for i in range(num_segments):
                            segment_start = start + i * segment_size
                            segment_end = segment_start + segment_size
                            o.write(f"{chrom}\t{segment_start}\t{segment_end}\t{exon}\n")
                        # Write any remaining portion as a segment if it is at least 50 bp;
                        remaining_size = size % num_segments
                        if remaining_size >= 50:
                            segment_start = start + num_segments * segment_size
                            segment_end = end
                            o.write(f"{chrom}\t{segment_start}\t{segment_end}\t{exon}\n")
                else:
                    # If only one segment would be produced, output the exon as is.
                    o.write(line)
            else:
                # For exons that are between 10 and 250 bp, output them as is.
                o.write(line)
