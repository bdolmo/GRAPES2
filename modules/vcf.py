import os
from datetime import datetime

import numpy as np
import pybedtools
import pysam
from natsort import natsorted

from modules.call import CNV_QUALITY_MODEL
from modules.call_quality import LOW_QUALITY_FILTER, MIN_QUALITY, call_quality, is_low_quality
from modules.identity import vcf_header_lines
from modules.ploidy import expected_copy_number, region
from modules.snv_evidence import (
    INCOMPATIBLE_BAF_FILTER,
    encode_snvs,
    is_baf_incompatible,
    make_snv_source,
    prefetch_pileup_snvs,
    snv_evidence,
    snv_source_label,
)
from modules.utils import atomic_output_path, bed_records, info_fields_to_dict, safe_float, safe_int

# Flags that start the INFO of a CNV call; they are moved after CIEND so that
# every record starts with SVTYPE, SVLEN and END
PRECISION_FLAGS = ("PRECISE", "IMPRECISE")


def precision_flag_after_intervals(info_fields):
    """
    The INFO fields with the PRECISE / IMPRECISE flag moved from the start to
    right after CIEND, so that the record starts with SVTYPE, SVLEN and END,
    as the breakpoint calls do.

    :param info_fields: INFO items of one CNV call, in order.
    :type info_fields: list[str]

    :returns: The same items, reordered.
    :rtype: list[str]
    """
    if not info_fields:
        return info_fields
    if info_fields[0] not in PRECISION_FLAGS:
        return info_fields

    precision_flag = info_fields[0]
    reordered = []
    for field in info_fields[1:]:
        reordered.append(field)
        if field.startswith("CIEND="):
            reordered.append(precision_flag)
    if precision_flag not in reordered:
        reordered.append(precision_flag)
    return reordered


class ReferenceBases:
    """The reference base at a VCF position, or N without a readable FASTA."""

    def __init__(self, path):
        """
        Open the indexed FASTA at ``path``; without a file every base is N.

        :param path: Path to the file read or written by this operation.
        :type path: str or pathlib.Path

        :returns: None.
        :rtype: None
        """
        self.fasta = None
        if path and os.path.isfile(path):
            self.fasta = pysam.FastaFile(path)

    def base(self, chrom, position):
        """
        Base at a 1-based position.

        :param chrom: Chromosome name, with or without the chr prefix where supported.
        :type chrom: str
        :param position: Genomic position used to inspect the reference or alignments.
        :type position: int

        :returns: Base at a 1-based position.
        :rtype: str
        """
        if self.fasta is None or position < 1:
            return "N"
        if chrom not in self.fasta.references:
            return "N"
        if position > self.fasta.get_reference_length(chrom):
            return "N"
        base = self.fasta.fetch(chrom, position - 1, position).upper()
        if base in ("A", "C", "G", "T"):
            return base
        else:
            return "N"


def breakpoint_intervals(targets, chrom, pos, end):
    """
    CIPOS and CIEND of a depth call. The call starts at its first target and ends
    at its last one; the true start can be anywhere after the end of the previous
    target, and the true end anywhere before the start of the next target. Without
    a previous or next target on the chromosome, the interval is 0.
    targets: {chrom: sorted list of (start, end)}, 0-based half-open.

    :param targets: Target intervals and annotations used by this operation.
    :type targets: sequence or pandas.DataFrame
    :param chrom: Chromosome name, with or without the chr prefix where supported.
    :type chrom: str
    :param pos: Genomic position used to inspect the reference or alignments.
    :type pos: int
    :param end: End coordinate of the genomic interval.
    :type end: int

    :returns: CIPOS and CIEND of a depth call.
    :rtype: tuple[list[int], list[int]]
    """
    previous_end = None
    next_start = None
    for target_start, target_end in targets.get(chrom, []):
        if target_end <= pos:
            previous_end = target_end
        elif target_start >= end and next_start is None:
            next_start = target_start
    # How far each breakpoint can move: up to the previous or next target
    left_margin = 0
    if previous_end is not None:
        left_margin = previous_end - pos
    right_margin = 0
    if next_start is not None:
        right_margin = next_start - end
    ci_pos = (left_margin, 0)
    ci_end = (0, right_margin)
    return ci_pos, ci_end


def get_reference_contigs_from_bam(bam_file_path):
    """
    Retrieve a list of reference contigs from the header of a BAM file.

    :param bam_file_path: input bam file
    :type bam_file_path: str or pathlib.Path

    :returns: VCF contig-header fragments and the reference URI recorded in the BAM header.
    :rtype: tuple[list[str], str]
    """
    full_contigs = []
    with pysam.AlignmentFile(bam_file_path, "rb") as bam_file:
        contigs = []
        for ref in bam_file.references:
            contigs.append(ref)
        header = dict(bam_file.header)
        reference_genome = header.get('SQ', [{}])[0].get('UR', 'Unknown')

        for contig in contigs:
            contig_length = bam_file.get_reference_length(contig)
            full_contigs.append(f"{contig},length={contig_length}")

    return full_contigs, reference_genome


def define_genotype_based_on_cn(cn: int, expected_cn=2):
    """
    Return a germline GT using the regional baseline and biological CN.

    :param cn: Biological copy number assigned to the variant.
    :type cn: int
    :param expected_cn: Expected biological copy number for the sample's genomic region.
        Defaults to ``2``.
    :type expected_cn: float

    :returns: A germline GT using the regional baseline and biological CN.
    :rtype: str
    """
    if cn < 0:
        return "."
    if expected_cn == 1:
        if cn == 1:
            return "0"
        else:
            return "1"
    if not np.isfinite(expected_cn) or expected_cn <= 0:
        return "."

    if cn == 0:
        return '1/1'  # Homozygous deletion
    elif cn == 1:
        return '0/1'  # Heterozygous deletion
    elif cn == 2:
        return '0/0'  # Homozygous reference
    elif cn == 3:
        return '0/1'  # Heterozygous duplication
    elif cn >= 4:
        # For CN=4, it could be considered a homozygous duplication in some contexts
        # For CN > 4, the representation might depend on the interpretation and the specific variant caller
        return '1/1'  # Homozygous duplication or higher copy gain
    else:
        return '.'  # Undefined or invalid CN


def define_genotype_based_on_af(af: float):
    """
    Genotype from an allele fraction: 1/1 at 0.9 or more, otherwise 0/1.

    :param af: Allele fraction, compatibility fraction or probability used by the
        calculation.
    :type af: float

    :returns: Genotype from an allele fraction: 1/1 at 0.9 or more, otherwise 0/1.
    :rtype: str
    """
    if af >= 0.9:
        return '1/1'
    else:
        return '0/1'


def coordinate_bedtool(rows):
    """
    BedTool with the chromosome, start and end of each row and the row index as
    the name. Long records never go through bedtools: it truncates them at ~1000
    characters.

    :param rows: Input records in the order used by the operation.
    :type rows: sequence

    :returns: BedTool with the chromosome, start and end of each row and the row index as
        the name. Long records never go through bedtools: it truncates them at ~1000
        characters.
    :rtype: pybedtools.BedTool
    """
    coordinate_lines = []
    for i, row in enumerate(rows):
        coordinate_lines.append(f"{row[0]}\t{row[1]}\t{row[2]}\t{i}\n")
    coordinates = "".join(coordinate_lines)
    return pybedtools.BedTool(coordinates, from_string=True)


def annotate_ontarget_overlaps(bed, roi_bed):
    """
    Append ON_TARGET=1 (the record overlaps a target of ``roi_bed``) or
    ON_TARGET=0 to the INFO field (4th column) of every record of ``bed``, in
    place. Identical records are written once.

    Only coordinates go through bedtools: whole records were truncated at ~1000
    characters, and calls spanning many genes lost the end of their INFO.

    :param bed: Path to the BED intervals used by this operation.
    :type bed: str or pathlib.Path
    :param roi_bed: Path to the BED intervals used by this operation.
    :type roi_bed: str or pathlib.Path

    :returns: None.
    :rtype: None
    """
    rows = bed_records(bed)
    target_rows = bed_records(roi_bed)

    calls = coordinate_bedtool(rows)
    targets = coordinate_bedtool(target_rows)
    on_target_rows = set()
    for interval in calls.intersect(targets, u=True, stream=True):
        on_target_rows.add(int(interval.name))

    seen_records = set()
    with (
        atomic_output_path(bed) as bed_tmp,
        open(bed_tmp, "w") as out,
    ):
        for i, row in enumerate(rows):
            output_line = "\t".join(row[0:4])
            if "ON_TARGET" in output_line:
                annotated_record = f"{output_line}\n"
            elif i in on_target_rows:
                annotated_record = f"{output_line};ON_TARGET=1\n"
            else:
                annotated_record = f"{output_line};ON_TARGET=0\n"

            if annotated_record in seen_records:
                continue
            out.write(annotated_record)
            seen_records.add(annotated_record)
    

def add_filter(filter_tag, name):
    """
    Add a filter name to a FILTER value ("." means no filters).

    :param filter_tag: VCF FILTER value before appending the requested label.
    :type filter_tag: str
    :param name: Identifier used for the sample, field or output.
    :type name: str

    :returns: Add a filter name to a FILTER value ("." means no filters).
    :rtype: str
    """
    if filter_tag in (".", "PASS", ""):
        return name
    return f"{filter_tag};{name}"


def export_vcf_calls_to_bed(vcf_file, output_bed, passing_only=False):
    """
    Export VCF records to a BED-like file used by export_all_calls:
    chr, start(POS), end(END), info

    :param vcf_file: Path to the VCF records processed by this operation.
    :type vcf_file: str or pathlib.Path
    :param output_bed: Destination path for the generated output.
    :type output_bed: str or pathlib.Path
    :param passing_only: Export only VCF records whose FILTER passes. Defaults to ``False``.
    :type passing_only: bool

    :returns: Export VCF records to a BED-like file used by export_all_calls: chr,
        start(POS), end(END), info.
    :rtype: str or pathlib.Path
    """
    with open(vcf_file, "r") as invcf, open(output_bed, "w") as outbed:
        for line in invcf:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            if passing_only and fields[6] not in ("PASS", "."):
                continue

            chrom = fields[0]
            pos = fields[1]
            info = fields[7]

            end = pos
            for token in info.split(";"):
                if token.startswith("END="):
                    end = token.split("=", 1)[1]
                    break

            outbed.write(f"{chrom}\t{pos}\t{end}\t{info}\n")

    return output_bed


def bed_to_vcf(
    bed,
    roi_bed,
    bam,
    ref_fasta,
    output_vcf,
    sample,
    min_gc,
    max_gc,
    min_map,
    min_size,
    genome_version="hg19",
    snv_source=None,
):
    """
    Convert a BED file to a VCF file, using reference contigs extracted from the given BAM
    file to populate the VCF header.

    This function processes each line of the BED file, creating VCF entries with the structural variant information provided. 
    It writes a VCF file with appropriate headers and formatted entries.


    QUAL and the LowQual filter come from modules/call_quality.py. Records
    without other filters are marked PASS. The SNVs inside each call come from
    ``snv_source`` (see modules/snv_evidence.py; the BAM pileup when None).

    :param bed: input bed with all merged CNV and SV calls
    :type bed: str or pathlib.Path
    :param roi_bed: Path to the BED intervals used by this operation.
    :type roi_bed: str or pathlib.Path
    :param bam: input bam file
    :type bam: str or pathlib.Path
    :param ref_fasta: Indexed reference FASTA matching the alignments and selected genome
        build.
    :type ref_fasta: str or pathlib.Path
    :param output_vcf: exported vcf
    :type output_vcf: str or pathlib.Path
    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample
    :param min_gc: Lower or upper accepted GC percentage.
    :type min_gc: float
    :param max_gc: Lower or upper accepted GC percentage.
    :type max_gc: float
    :param min_map: Minimum accepted mappability percentage.
    :type min_map: float
    :param min_size: Variant or interval length in bases.
    :type min_size: int
    :param genome_version: Reference build used to select PAR coordinates: hg19 or hg38.
        Defaults to ``'hg19'``.
    :type genome_version: str
    :param snv_source: Sample-specific SNV source, including BAM/reference or VCF/sample
        metadata and optional cached pileups. Defaults to ``None``.
    :type snv_source: dict or None

    :returns: The sample with exported calls added to its analysis JSON.
    :rtype: Sample
    """
    if snv_source is None:
        snv_source = make_snv_source(bam, ref_fasta, None, sample.name)

    now = datetime.now()
    date_time = now.strftime("%Y%m%d")

    reference_contigs, reference_genome = get_reference_contigs_from_bam(bam)
    vcf_header = [
        '##fileformat=VCFv4.3',
        '##source=GRAPES2',
        f'##reference={reference_genome}',
        f'##fileDate={date_time}',
        f'##GRAPES2_snv_source={snv_source_label(snv_source)}',
        f'##GRAPES2_quality_model={CNV_QUALITY_MODEL}',
    ]

    sample.analysis_json["calls"] = []

    # Add the reference genome contig information to the header
    for contig in reference_contigs:
        vcf_header.append(f'##contig=<ID={contig}>')

    # Add the column header
    info_fields = [
        f'##FILTER=<ID={INCOMPATIBLE_BAF_FILTER},Description="Too few SNVs inside the deletion have an allele fraction that fits it">',
        f'##FILTER=<ID={LOW_QUALITY_FILTER},Description="QUAL below {MIN_QUALITY}: low confidence in the call">',
        '##FILTER=<ID=Recurrent,Description="Single-exon call whose target shows the same event in more than 10% (and at least 2) of the other run/panel samples; often an artefact">',
        '##INFO=<ID=TARGET_Z,Number=1,Type=Float,Description="Single-exon log2 ratio z-score against the target\'s own reference spread">',
        '##INFO=<ID=TARGET_SD,Number=1,Type=Float,Description="Per-target log2 SD of the references (shrunk towards the sample-typical SD)">',
        '##INFO=<ID=TARGET_REFS,Number=1,Type=Integer,Description="References with depth at the target">',
        '##INFO=<ID=CN_POSTERIOR,Number=1,Type=Float,Description="Posterior probability that the copy number changed in the direction of the call (single-exon calls: target test; multi-exon calls: HMM, mean over the targets)">',
        '##INFO=<ID=SE_SCORE,Number=1,Type=Float,Description="Single-exon random-forest score (ml_models/single_exon_rf.pkl); it decides which single-exon candidates are reported">',
        '##INFO=<ID=RECURRENCE,Number=1,Type=String,Description="Other run/panel samples with the same single-exon event / samples assessed">',
        '##INFO=<ID=RECURRENT,Number=1,Type=Integer,Description="1 if the single-exon event is recurrent (see FILTER Recurrent)">',
        '##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise structural variation">',
        '##INFO=<ID=PRECISE,Number=0,Type=Flag,Description="Precise structural variation">',
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
        '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length difference between ALT and REF: negative for deletions, positive for duplications">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of structural variant">',
        '##INFO=<ID=CIPOS,Number=2,Type=Integer,Description="Confidence interval around POS: the start lies after the end of the previous target">',
        '##INFO=<ID=CIEND,Number=2,Type=Integer,Description="Confidence interval around END: the end lies before the start of the next target">',
        '##INFO=<ID=MAPQ,Number=1,Type=Integer,Description="Mapping quality of SV">',
        '##INFO=<ID=KDIV,Number=1,Type=Float,Description="K-mer divergence">',
        '##INFO=<ID=REGION,Number=1,Type=String,Description="Name region of the 4th field in the BED file">',
        '##INFO=<ID=NREGIONS,Number=1,Type=Integer,Description="Total number of baits affected">',
        '##INFO=<ID=LOG2RATIO,Number=1,Type=Float,Description="Log2 CNV ratio">',
        '##INFO=<ID=GC,Number=1,Type=Float,Description="Mean GC-content of the affected region">',
        '##INFO=<ID=MAP,Number=1,Type=Float,Description="Mean mappability of the affected region">',
        '##INFO=<ID=CN,Number=1,Type=Integer,Description="Copy number (also in FORMAT/CN)">',
        '##INFO=<ID=BREAKREADS,Number=1,Type=Integer,Description="Number of reads supporting the breakpoint">',
        '##INFO=<ID=ASSEMBLED,Number=1,Type=Integer,Description="Number of reads assembled at breakpoints">',
        '##INFO=<ID=PE,Number=1,Type=Integer,Description="Number of paired-end reads supporting the SV">',
        '##INFO=<ID=ZSCORE,Number=1,Type=Float,Description="Z-score of the CNV call">',
        '##INFO=<ID=CV,Number=1,Type=Float,Description="Coefficient of variation of the CNV call">',
        '##INFO=<ID=HMM_POSTERIOR,Number=1,Type=Float,Description="Posterior probability of the assigned HMM copy-number state">',
        '##INFO=<ID=SIGNAL_FIT,Number=1,Type=Float,Description="Agreement between observed log2 ratio and assigned copy number, scaled to 0-1">',
        '##INFO=<ID=DISPERSION_SCORE,Number=1,Type=Float,Description="Dispersion quality component scaled to 0-1">',
        '##INFO=<ID=SAMPLE_QUALITY,Number=1,Type=Float,Description="Sample-level quality component scaled to 0-1">',
        '##INFO=<ID=ROI_SUPPORT,Number=1,Type=Float,Description="Target-count support component scaled to 0-1">',
        '##INFO=<ID=PERBASE_SUPPORT,Number=1,Type=Float,Description="Single-exon per-base support component scaled to 0-1">',
        '##INFO=<ID=EVENT_STD,Number=1,Type=Float,Description="Standard deviation of target log2 ratios within the event">',
        '##INFO=<ID=CONTROL_CV,Number=1,Type=Float,Description="Per-base control coverage coefficient of variation for single-exon calls">',
        '##INFO=<ID=CNV_QUALITY,Number=1,Type=Float,Description="Uncalibrated GRAPES2 CNV quality score scaled to 0-1">',
        '##INFO=<ID=CNV_SCORE,Number=1,Type=Float,Description="Deprecated alias of CNV_QUALITY retained for compatibility">',
        '##INFO=<ID=MBQ,Number=1,Type=Integer,Description="Mean Base Quality in phred scale">',
        '##INFO=<ID=MBAF,Number=1,Type=Float,Description="Mean B-Allele Frequency for overlapping SNV">',
        '##INFO=<ID=SNV,Number=.,Type=String,Description="SNVs inside the call (POS to END) as POS_REF_ALT_REFDEPTH_ALTDEPTH_COMPATIBLE (COMPATIBLE: 1 if the allele fraction fits the copy number)">',
        '##INFO=<ID=BAF_COMPAT_SNV,Number=1,Type=String,Description="Ratio of BAF-compatible SNVs with an overlapping CNV">',
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Total depth">',
        '##INFO=<ID=CALLER,Number=1,Type=String,Description="Caller name">',
        '##INFO=<ID=SOURCE,Number=1,Type=String,Description="Source program">',
        '##INFO=<ID=ON_TARGET,Number=1,Type=Integer,Description="On-target call(1) or off-target(0)">',
        '##INFO=<ID=AF,Number=1,Type=Float,Description="Variant Allele Frequency">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">'
    ]
    for field in info_fields:
        vcf_header.append(field)

    annotate_ontarget_overlaps(bed, roi_bed)

    bed_records = []

    # Read the BED file and process each line
    with open(bed, 'r') as bed_file:
        for line in bed_file:
            line = line.rstrip("\n")
            bed_records.append(line)      
    bed_file.close()

    targets = {}
    with open(roi_bed, "r") as f:
        for line in f:
            tmp = line.rstrip("\n").split("\t")
            if len(tmp) < 3:
                continue
            targets.setdefault(tmp[0], []).append((int(tmp[1]), int(tmp[2])))
    for intervals in targets.values():
        intervals.sort()
    reference_bases = ReferenceBases(ref_fasta)

    tmp_input_bed = bed.replace(".bed", ".tmp.bed")
    newo = open(tmp_input_bed, "w")

    # Write the header to the VCF file
    bed_records = natsorted(bed_records)

    vcf_header.extend(vcf_header_lines(sample))
    vcf_header.extend([
        '##INFO=<ID=EXPECTED_CN,Number=1,Type=Integer,Description="Regional reference copy number for the sample">',
        '##INFO=<ID=PLOIDY_REGION,Number=1,Type=String,Description="Build-specific autosome, non-PAR or PAR interval">',
    ])
    vcf_header.append(f'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample.name}')
    # The SNVs of every call are piled up in one SnvPileup run
    snv_regions = []
    for line in bed_records:
        fields = line.strip().split("\t")
        snv_regions.append((fields[0], int(fields[1]), int(fields[2])))
    prefetch_pileup_snvs(snv_source, snv_regions)

    with open(output_vcf, 'w') as vcf_file:
        header_text = "\n".join(vcf_header)
        vcf_file.write(f"{header_text}\n")
        for line in bed_records:

            fields = line.strip().split('\t')
            chrom = fields[0]
            pos = fields[1]
            end = fields[2]
            filter_tag = "."

            info_fields = fields[3].split(';')
            if len(info_fields) < 1:
                continue

            # print(bed, line, info_fields)
            svtype_items = []
            for f in info_fields:
                if "SVTYPE=" in f:
                    svtype_items.append(f)
            # Calls without an SVTYPE are not CNVs
            if not svtype_items:
                continue
            svtype = svtype_items[0].split('=')[1]
            baseline = expected_copy_number(chrom, int(pos), int(end), getattr(sample, "gender", "Undefined"), genome_version)
            label = region(chrom, int(pos), int(end), genome_version)
            genotype = "./."
            baf_compat_snv = "."
            cn = ""
            for field in info_fields:
                if field.startswith("CN="):
                    cn = safe_int(field.replace("CN=", ""))
                    if cn is not None:
                        genotype = define_genotype_based_on_cn(cn, baseline)
                if field.startswith("AF="):
                    af = safe_float(field.replace("AF=", ""))
                    if af is not None:
                        genotype = define_genotype_based_on_af(af)

            if cn is not None and cn != "":
                # CN-derived GT takes precedence over diploid allele-fraction
                # heuristics on haploid regions. CNV gains remain CN annotated.
                if baseline == 1:
                    genotype = define_genotype_based_on_cn(cn, baseline)
                if np.isfinite(baseline):
                    info_fields.append(f"EXPECTED_CN={int(baseline)}")
                info_fields.append(f"PLOIDY_REGION={label}")
            snv_list = []
            baf = "."
            if cn:
                # Only the SNVs from POS to END of the call
                snv_list, baf, baf_compat_snv = snv_evidence(snv_source, chrom, int(pos), int(end), svtype, cn)
                if is_baf_incompatible(baseline, cn, snv_list, baf_compat_snv):
                    filter_tag = INCOMPATIBLE_BAF_FILTER
            if "RECURRENT=1" in info_fields:
                if filter_tag == ".":
                    filter_tag = "Recurrent"
                else:
                    filter_tag = f"{filter_tag};Recurrent"

            out_snv = encode_snvs(snv_list)

            ci_pos, ci_end = breakpoint_intervals(targets, chrom, int(pos), int(end))
            if fields[3].startswith("PRECISE"):
                ci_pos = (-10, 10)
                ci_end = (-10, 10)
            if fields[3].startswith("IMPRECISE"):
                for idx,field in enumerate(info_fields):
                    if field.startswith("KDIV="):
                        info_fields[idx] = "KDIV=."
                    if field.startswith("MBQ="):
                        info_fields[idx] = "MBQ=."
            size = int(end) - int(pos)
            if size < min_size:
                continue
            # VCF 4.3: the length difference, negative for a deletion
            if svtype == "DEL":
                svlen = -size
            else:
                svlen = size
            
            # Construct the INFO field for VCF
            info_fields.insert(2, f"BAF_COMPAT_SNV={str(baf_compat_snv)}")
            info_fields.insert(2, f"SNV={str(out_snv)}")
            info_fields.insert(2, f"MBAF={str(baf)}")
            info_fields.insert(2, "CALLER=GRAPES2")
            info_fields.insert(2, "SOURCE=GRAPES2")
            info_fields.insert(2, f"CIEND={ci_end[0]},{ci_end[1]}")
            info_fields.insert(2, f"CIPOS={ci_pos[0]},{ci_pos[1]}")
            # Inserted in reverse: the INFO reads SVTYPE, SVLEN, END
            info_fields.insert(2, f"END={end}")
            info_fields.insert(2, f"SVLEN={svlen}")
            info_fields = precision_flag_after_intervals(info_fields)

            call_dict = {
                "coordinates": f"{chrom}:{pos}-{end}",          
            }
            filter_by_gc = False
            filter_by_map = False

            for idx,field in enumerate(info_fields):
                tmp_field = field.split("=")
                field_name = tmp_field[0]
                if len(tmp_field) > 1:
                    field_value = tmp_field[1]
                else:
                    field_value = None
                sanitized_field = field.replace(";", "_")
                
                if "PRECISE" in field:
                    call_dict["precision"] = field
                else:
                    if field_value is not None:
                        call_dict[field_name] = field_value.replace(";", "_")

                if field_name == "GC":
                    gc_value = safe_float(field_value)
                    if gc_value is None and field_value not in (None, "."):
                        sanitized_field = "GC=."
                    elif gc_value is not None:
                        if min_gc is not None and gc_value < min_gc:
                            filter_by_gc = True
                        if max_gc is not None and gc_value > max_gc:
                            filter_by_gc = True

                info_fields[idx] = sanitized_field

            if filter_by_gc:
                continue
            if filter_by_map:
                continue

            call_dict["GENOTYPE"] = genotype
            sample.analysis_json["calls"].append(call_dict)

            info = ';'.join(info_fields)

            if filter_tag == ".":
                newo.write(f"{chrom}\t{pos}\t{end}\t{info}\n")

            # QUAL (Phred-scaled confidence) and the LowQual filter. Records
            # without filters are PASS.
            quality = call_quality(info_fields_to_dict(info_fields))
            call_dict["QUAL"] = quality
            if is_low_quality(quality):
                filter_tag = add_filter(filter_tag, LOW_QUALITY_FILTER)
            if filter_tag == ".":
                filter_tag = "PASS"
            if quality is not None:
                quality_text = str(quality)
            else:
                quality_text = "."

            # Create the VCF entry
            alt = f'<{svtype}>'
            ref = reference_bases.base(chrom, int(pos))
            if cn not in (None, ""):
                copy_number = cn
            else:
                copy_number = "."
            vcf_entry = (f'{chrom}\t{pos}\t.\t{ref}\t{alt}\t{quality_text}\t{filter_tag}\t{info}\tGT:CN\t'
                         f'{genotype}:{copy_number}\n')
            vcf_file.write(vcf_entry)
    vcf_file.close()
    newo.close()

    os.remove(bed)
    os.replace(tmp_input_bed, bed)

    # The PASS calls, for the cohort table (call.export_all_calls)
    pass_calls_bed = bed.replace(".bed", ".pass.bed")
    export_vcf_calls_to_bed(output_vcf, pass_calls_bed, passing_only=True)
    sample.calls_bed = pass_calls_bed

    # Files of the random-forest filter used before QUAL
    legacy_files = [
        output_vcf.replace(".vcf", ".rf.vcf"),
        bed.replace(".bed", ".rf.bed"),
    ]
    for legacy_file in legacy_files:
        if os.path.isfile(legacy_file):
            os.remove(legacy_file)

    return sample
