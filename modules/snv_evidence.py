"""
SNVs inside a CNV call and how well their allele fractions fit its copy number.

The SNVs come from a VCF of the sample (--snv_vcf: genotypes and allele depths
of a germline caller such as GATK, DeepVariant or bcftools) or, without one,
from a pileup of the BAM. Only SNVs between the call's POS and END count:
SNVs that flank a call say nothing about it.

A deletion leaves one allele at each SNV it covers, so the allele fraction is
close to 0 or 1; a heterozygous SNV that stays near 0.5 means the call is
probably not a real deletion (FILTER Incompatible_BAF).
"""
import logging
import os
import subprocess
import tempfile
from pathlib import Path

import pysam


# BAM pileup (without --snv_vcf)
PILEUP_MIN_MAPPING_QUALITY = 50
PILEUP_MIN_BASE_QUALITY = 20
PILEUP_MIN_DEPTH = 30          # more good reads than this at the position
PILEUP_MIN_ALT_READS = 10      # more reads with the alternative base than this
PILEUP_MAX_INSERTION = 1       # longer insertions at a position leave it out

# SNV VCF (--snv_vcf)
VCF_MIN_DEPTH = 10             # reads in FORMAT/AD at the position

# Both sources
MIN_ALLELE_FRACTION = 0.2      # lower fractions are usually sequencing errors
DELETION_MIN_ALLELE_FRACTION = 0.8
ALLELE_FRACTION_TOLERANCE = 0.125
MIN_COMPATIBLE_FRACTION = 0.8  # below it a deletion gets FILTER Incompatible_BAF
INCOMPATIBLE_BAF_FILTER = "Incompatible_BAF"

DNA_BASES = ("A", "C", "G", "T")
VCF_EXTENSIONS = (".vcf.gz", ".vcf.bgz", ".bcf")
INDEX_EXTENSIONS = (".tbi", ".csi")
PILEUP_SOURCE_LABEL = "BAM pileup"

# C++ pileup of the SNVs inside the calls (bin/TargetDepth/src/SnvPileup.cpp)
SNV_PILEUP_PROGRAM = Path(__file__).resolve().parents[1] / "bin" / "TargetDepth" / "SnvPileup"


def is_vaf_compatible_with_cnv(vaf, cnv_type, copy_number=2):
    """
    True when an allele fraction fits the copy number of the call: at least
    0.8 for a deletion, 1/3 or 2/3 for CN3, 1/2 for CN4 and any k/CN for
    larger gains (a heterozygous SNV may sit on any number of the copies).

    :param vaf: Allele fraction, compatibility fraction or probability used by the
        calculation.
    :type vaf: float
    :param cnv_type: Variant direction, usually DEL or DUP.
    :type cnv_type: str
    :param copy_number: Biological copy number assigned to the variant. Defaults to ``2``.
    :type copy_number: int

    :returns: True when an allele fraction fits the copy number of the call: at least 0.8
        for a deletion, 1/3 or 2/3 for CN3, 1/2 for CN4 and any k/CN for larger gains (a
        heterozygous SNV may sit on any number of the copies).
    :rtype: bool
    """
    if cnv_type == "DEL":
        return vaf >= DELETION_MIN_ALLELE_FRACTION

    if cnv_type != "DUP":
        return False

    if copy_number == 3:
        expected_fractions = [1 / 3, 2 / 3]
    elif copy_number == 4:
        expected_fractions = [2 / 4]
    elif copy_number is not None and copy_number >= 5:
        expected_fractions = []
        for alt_copies in range(1, copy_number):
            expected_fractions.append(alt_copies / copy_number)
    else:
        return False

    for expected_vaf in expected_fractions:
        if abs(vaf - expected_vaf) <= ALLELE_FRACTION_TOLERANCE:
            return True
    return False


def snv_record(position, ref, alt, ref_depth, alt_depth, depth, cnv_type, copy_number):
    """
    One SNV inside a call as a dict (``pos`` is 0-based), or None when its
    allele fraction is too low to be a germline SNV. A duplication ignores
    SNVs at fraction 1: every copy has the allele, so they say nothing.

    :param position: Zero-based SNV reference position stored in the returned evidence
        record.
    :type position: int
    :param ref: Reference or alternative allele sequence.
    :type ref: str
    :param alt: Reference or alternative allele sequence.
    :type alt: str
    :param ref_depth: Read depth used by the calculation.
    :type ref_depth: int or numpy.ndarray
    :param alt_depth: Read depth used by the calculation.
    :type alt_depth: int or numpy.ndarray
    :param depth: Total read depth used as the allele-fraction denominator.
    :type depth: int
    :param cnv_type: Variant direction, usually DEL or DUP.
    :type cnv_type: str
    :param copy_number: Biological copy number assigned to the variant.
    :type copy_number: int

    :returns: One SNV inside a call as a dict (``pos`` is 0-based), or None when its allele
        fraction is too low to be a germline SNV. A duplication ignores SNVs at fraction 1:
        every copy has the allele, so they say nothing.
    :rtype: dict or None
    """
    allele_fraction = round(alt_depth / depth, 3)
    if cnv_type == "DUP" and allele_fraction == 1:
        return None
    if allele_fraction < MIN_ALLELE_FRACTION:
        return None

    snv = {
        "pos": position,
        "ref": ref,
        "alt": alt,
        "depth": depth,
        "ref_depth": ref_depth,
        "alt_depth": alt_depth,
        "allele_fraction": allele_fraction,
        "compatible": is_vaf_compatible_with_cnv(allele_fraction, cnv_type, copy_number),
    }
    return snv


def snv_pileup_regions_bed(regions, bed_path):
    """
    Write ``regions`` ((chromosome, start, end), 1-based inclusive) as a BED
    for SnvPileup, named by their index in the list.

    :param regions: Genomic intervals; the coordinate convention is given in the function
        description.
    :type regions: sequence[tuple]
    :param bed_path: Destination path for the generated output.
    :type bed_path: str or pathlib.Path

    :returns: None.
    :rtype: None
    """
    with open(bed_path, "w", encoding="utf-8") as handle:
        for index, (chrom, start, end) in enumerate(regions):
            handle.write(f"{chrom}\t{start - 1}\t{end}\t{index}\n")


def run_snv_pileup(bam, ref_fasta, regions):
    """
    SNV rows of each region from the BAM, found by SnvPileup in one pass over
    all of them: (chromosome, start, end) -> list of (position 0-based,
    reference base, alternative base, reference reads, alternative reads,
    reads at the position).

    SnvPileup piles up the reads with the settings that pysam's pileup used
    before (samtools stepper), at C++ speed; GRAPES2 keeps the thresholds here.

    :param bam: Path to the sample's BAM or CRAM alignment file.
    :type bam: str or pathlib.Path
    :param ref_fasta: Indexed reference FASTA matching the alignments and selected genome
        build.
    :type ref_fasta: str or pathlib.Path
    :param regions: Genomic intervals; the coordinate convention is given in the function
        description.
    :type regions: sequence[tuple]

    :returns: SNV rows of each region from the BAM, found by SnvPileup in one pass over all
        of them: (chromosome, start, end) -> list of (position 0-based, reference base,
        alternative base, reference reads, alternative reads, reads at the position).
    :rtype: dict[tuple, list[tuple]]
    """
    rows_by_region = {}
    for region in regions:
        rows_by_region[region] = []
    if not regions:
        return rows_by_region

    with tempfile.TemporaryDirectory(prefix="grapes2-snv-") as folder:
        bed_path = os.path.join(folder, "regions.bed")
        output_path = os.path.join(folder, "snvs.tsv")
        snv_pileup_regions_bed(regions, bed_path)
        command = [
            str(SNV_PILEUP_PROGRAM),
            "-i", bam,
            "-g", ref_fasta,
            "-b", bed_path,
            "-o", output_path,
            "--min_mapping_quality", str(PILEUP_MIN_MAPPING_QUALITY),
            "--min_base_quality", str(PILEUP_MIN_BASE_QUALITY),
            "--min_depth", str(PILEUP_MIN_DEPTH),
            "--min_alt_reads", str(PILEUP_MIN_ALT_READS),
            "--max_insertion", str(PILEUP_MAX_INSERTION),
        ]
        subprocess.run(command, check=True)

        with open(output_path, encoding="utf-8") as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                region = regions[int(fields[0])]
                row = (int(fields[1]), fields[2], fields[3], int(fields[4]), int(fields[5]), int(fields[6]))
                rows_by_region[region].append(row)
    return rows_by_region


def prefetch_pileup_snvs(snv_source, regions):
    """
    Pile up the SNVs of all ``regions`` of a sample at once and keep them in
    ``snv_source``, so each call does not start SnvPileup again. Nothing to
    do when the SNVs come from a VCF.

    :param snv_source: Sample-specific SNV source, including BAM/reference or VCF/sample
        metadata and optional cached pileups.
    :type snv_source: dict
    :param regions: Genomic intervals; the coordinate convention is given in the function
        description.
    :type regions: sequence[tuple]

    :returns: None.
    :rtype: None
    """
    if snv_source.get("vcf"):
        return
    missing_regions = []
    for region in regions:
        if region not in snv_source["pileup_cache"]:
            missing_regions.append(region)
    rows_by_region = run_snv_pileup(snv_source["bam"], snv_source["fasta"], missing_regions)
    snv_source["pileup_cache"].update(rows_by_region)


def pileup_snvs(snv_source, chrom, start, end, cnv_type, copy_number):
    """
    SNVs from ``start`` to ``end`` (1-based, inclusive) found in a pileup of the
    BAM: a base other than the reference in more than PILEUP_MIN_ALT_READS of
    more than PILEUP_MIN_DEPTH good reads. Returns a list of snv_record dicts.

    :param snv_source: Sample-specific SNV source, including BAM/reference or VCF/sample
        metadata and optional cached pileups.
    :type snv_source: dict
    :param chrom: Chromosome name, with or without the chr prefix where supported.
    :type chrom: str
    :param start: Start coordinate of the call, 1-based and inclusive.
    :type start: int
    :param end: End coordinate of the call, 1-based and inclusive.
    :type end: int
    :param cnv_type: Variant direction, usually DEL or DUP.
    :type cnv_type: str
    :param copy_number: Biological copy number assigned to the variant.
    :type copy_number: int

    :returns: SNVs from ``start`` to ``end`` (1-based, inclusive) found in a pileup of the
        BAM: a base other than the reference in more than PILEUP_MIN_ALT_READS of more than
        PILEUP_MIN_DEPTH good reads. Returns a list of snv_record dicts.
    :rtype: list
    """
    region = (chrom, start, end)
    prefetch_pileup_snvs(snv_source, [region])

    snvs = []
    for position, ref_base, alt_base, ref_depth, alt_depth, depth in snv_source["pileup_cache"][region]:
        snv = snv_record(position, ref_base, alt_base, ref_depth, alt_depth, depth, cnv_type, copy_number)
        if snv is not None:
            snvs.append(snv)
    return snvs


def passes_vcf_filters(record):
    """
    True for a VCF record with FILTER PASS or no filter (".").

    :param record: Candidate or analysis record being inspected or updated.
    :type record: dict

    :returns: True for a VCF record with FILTER PASS or no filter (".").
    :rtype: bool
    """
    filter_names = list(record.filter.keys())
    if not filter_names:
        return True
    return filter_names == ["PASS"]


def is_snv(ref, alt):
    """
    True when REF and ALT are single DNA bases.

    :param ref: Reference or alternative allele sequence.
    :type ref: str
    :param alt: Reference or alternative allele sequence.
    :type alt: str

    :returns: True when REF and ALT are single DNA bases.
    :rtype: bool
    """
    if alt is None:
        return False
    if len(ref) != 1 or len(alt) != 1:
        return False
    return ref.upper() in DNA_BASES and alt.upper() in DNA_BASES


def total_depth(allele_depths):
    """
    Sum of FORMAT/AD, leaving out missing values.

    :param allele_depths: FORMAT/AD depths, including missing allele depths when present.
    :type allele_depths: sequence[int or None]

    :returns: Sum of FORMAT/AD, leaving out missing values.
    :rtype: int
    """
    depth = 0
    for allele_depth in allele_depths:
        if allele_depth is not None:
            depth += allele_depth
    return depth


def record_snvs(record, vcf_sample, cnv_type, copy_number):
    """
    The SNVs of one VCF record that the sample carries (an ALT in its GT), with
    the depths of FORMAT/AD. Records without GT or AD give none.

    :param record: Candidate or analysis record being inspected or updated.
    :type record: dict
    :param vcf_sample: Sample column to read from the SNV VCF.
    :type vcf_sample: str
    :param cnv_type: Variant direction, usually DEL or DUP.
    :type cnv_type: str
    :param copy_number: Biological copy number assigned to the variant.
    :type copy_number: int

    :returns: The SNVs of one VCF record that the sample carries (an ALT in its GT), with
        the depths of FORMAT/AD. Records without GT or AD give none.
    :rtype: list
    """
    snvs = []
    call = record.samples[vcf_sample]
    genotype = call.get("GT")
    allele_depths = call.get("AD")
    if genotype is None or allele_depths is None:
        return snvs
    if len(allele_depths) != len(record.alleles):
        return snvs

    depth = total_depth(allele_depths)
    if depth < VCF_MIN_DEPTH:
        return snvs
    ref_depth = allele_depths[0]
    if ref_depth is None:
        ref_depth = 0

    for allele_index in range(1, len(record.alleles)):
        alt = record.alleles[allele_index]
        if not is_snv(record.ref, alt):
            continue
        # Only the alleles the sample was genotyped with
        if allele_index not in genotype:
            continue
        alt_depth = allele_depths[allele_index]
        if alt_depth is None:
            continue
        snv = snv_record(record.pos - 1, record.ref.upper(), alt.upper(), ref_depth, alt_depth,
                         depth, cnv_type, copy_number)
        if snv is not None:
            snvs.append(snv)
    return snvs


def vcf_snvs(vcf_path, vcf_sample, chrom, start, end, cnv_type, copy_number):
    """
    SNVs from ``start`` to ``end`` (1-based, inclusive) in the indexed VCF,
    for its sample column ``vcf_sample``: PASS records whose genotype carries
    the ALT. Returns a list of snv_record dicts.

    :param vcf_path: Path to the VCF records processed by this operation.
    :type vcf_path: str or pathlib.Path
    :param vcf_sample: Sample column to read from the SNV VCF.
    :type vcf_sample: str
    :param chrom: Chromosome name, with or without the chr prefix where supported.
    :type chrom: str
    :param start: Start coordinate of the call, 1-based and inclusive.
    :type start: int
    :param end: End coordinate of the call, 1-based and inclusive.
    :type end: int
    :param cnv_type: Variant direction, usually DEL or DUP.
    :type cnv_type: str
    :param copy_number: Biological copy number assigned to the variant.
    :type copy_number: int

    :returns: SNVs from ``start`` to ``end`` (1-based, inclusive) in the indexed VCF, for
        its sample column ``vcf_sample``: PASS records whose genotype carries the ALT.
        Returns a list of snv_record dicts.
    :rtype: list
    """
    snvs = []
    variants = pysam.VariantFile(vcf_path)
    # A contig with no records is not in the index
    if chrom not in variants.index:
        variants.close()
        return snvs

    for record in variants.fetch(chrom, start - 1, end):
        if record.pos < start or record.pos > end:
            continue
        if not passes_vcf_filters(record):
            continue
        record_list = record_snvs(record, vcf_sample, cnv_type, copy_number)
        snvs.extend(record_list)

    variants.close()
    return snvs


def mean_allele_fraction(snvs):
    """
    Mean allele fraction of the SNVs, rounded to 3 decimals; 0 without SNVs.

    :param snvs: SNVs with allele depths, allele fractions and compatibility annotations.
    :type snvs: sequence[dict]

    :returns: Mean allele fraction of the SNVs, rounded to 3 decimals; 0 without SNVs.
    :rtype: float
    """
    if not snvs:
        return 0
    fractions = []
    for snv in snvs:
        fractions.append(snv["allele_fraction"])
    return round(sum(fractions) / len(fractions), 3)


def compatible_fraction(snvs):
    """
    Fraction of the SNVs whose allele fraction fits the copy number; 0 without SNVs.

    :param snvs: SNVs with allele depths, allele fractions and compatibility annotations.
    :type snvs: sequence[dict]

    :returns: Fraction of the SNVs whose allele fraction fits the copy number; 0 without
        SNVs.
    :rtype: float
    """
    if not snvs:
        return 0
    n_compatible = 0
    for snv in snvs:
        if snv["compatible"]:
            n_compatible += 1
    return round(n_compatible / len(snvs), 3)


def snv_evidence(snv_source, chrom, start, end, cnv_type, copy_number):
    """
    SNVs from ``start`` to ``end`` (1-based, inclusive) of a call: returns
    (SNV list, mean allele fraction, fraction of compatible SNVs). They come
    from the sample's VCF when ``snv_source`` has one, else from the BAM.

    :param snv_source: Sample-specific SNV source, including BAM/reference or VCF/sample
        metadata and optional cached pileups.
    :type snv_source: dict
    :param chrom: Chromosome name, with or without the chr prefix where supported.
    :type chrom: str
    :param start: Start coordinate of the call, 1-based and inclusive.
    :type start: int
    :param end: End coordinate of the call, 1-based and inclusive.
    :type end: int
    :param cnv_type: Variant direction, usually DEL or DUP.
    :type cnv_type: str
    :param copy_number: Biological copy number assigned to the variant.
    :type copy_number: int

    :returns: SNVs from ``start`` to ``end`` (1-based, inclusive) of a call: returns (SNV
        list, mean allele fraction, fraction of compatible SNVs). They come from the
        sample's VCF when ``snv_source`` has one, else from the BAM.
    :rtype: tuple[list[dict], float, float]
    """
    if snv_source.get("vcf"):
        snvs = vcf_snvs(snv_source["vcf"], snv_source["vcf_sample"], chrom, start, end,
                        cnv_type, copy_number)
    else:
        snvs = pileup_snvs(snv_source, chrom, start, end, cnv_type, copy_number)
    return snvs, mean_allele_fraction(snvs), compatible_fraction(snvs)


def is_baf_incompatible(expected_copies, copy_number, snvs, compatible):
    """
    True when a one-copy deletion of a diploid region has SNVs and too few of
    them fit it (FILTER Incompatible_BAF). Gains are reported, not filtered.

    :param expected_copies: Expected biological copy number for the sample's genomic region.
    :type expected_copies: float
    :param copy_number: Biological copy number assigned to the variant.
    :type copy_number: int
    :param snvs: SNVs with allele depths, allele fractions and compatibility annotations.
    :type snvs: sequence[dict]
    :param compatible: Allele fraction, compatibility fraction or probability used by the
        calculation.
    :type compatible: float

    :returns: True when a one-copy deletion of a diploid region has SNVs and too few of them
        fit it (FILTER Incompatible_BAF). Gains are reported, not filtered.
    :rtype: bool
    """
    if expected_copies != 2 or copy_number != 1:
        return False
    if not snvs:
        return False
    return compatible < MIN_COMPATIBLE_FRACTION


def encode_snvs(snvs):
    """
    The SNVs inside a call as one INFO list: POS_REF_ALT_REFDEPTH_ALTDEPTH_COMPATIBLE
    per SNV, with a 1-based POS and COMPATIBLE 1 or 0. "." when there are none.

    :param snvs: SNVs with allele depths, allele fractions and compatibility annotations.
    :type snvs: sequence[dict]

    :returns: The SNVs inside a call as one INFO list:
        POS_REF_ALT_REFDEPTH_ALTDEPTH_COMPATIBLE per SNV, with a 1-based POS and COMPATIBLE
        1 or 0. "." when there are none.
    :rtype: str
    """
    items = []
    for snv in snvs:
        if snv["compatible"]:
            compatible = 1
        else:
            compatible = 0
        position = int(snv["pos"]) + 1
        items.append(f'{position}_{snv["ref"]}_{snv["alt"]}_{snv["ref_depth"]}_{snv["alt_depth"]}_{compatible}')
    if items:
        return ",".join(items)
    else:
        return "."


def is_vcf_path(path):
    """
    True when ``path`` names a bgzipped VCF or a BCF (an index can exist for it).

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: True when ``path`` names a bgzipped VCF or a BCF (an index can exist for it).
    :rtype: bool
    """
    return str(path).endswith(VCF_EXTENSIONS)


def vcf_index_exists(vcf_path):
    """
    True when the VCF has a .tbi or .csi index next to it.

    :param vcf_path: Path to the VCF records processed by this operation.
    :type vcf_path: str or pathlib.Path

    :returns: True when the VCF has a .tbi or .csi index next to it.
    :rtype: bool
    """
    for extension in INDEX_EXTENSIONS:
        if os.path.isfile(f"{vcf_path}{extension}"):
            return True
    return False


def read_snv_vcf_table(table_path):
    """
    {sample: VCF path} from a TSV of ``sample<TAB>vcf``. Relative VCF paths
    are relative to the TSV. Empty and # lines are skipped.

    :param table_path: Destination path for the generated output.
    :type table_path: str or pathlib.Path

    :returns: {sample: VCF path} from a TSV of ``sample<TAB>vcf``. Relative VCF paths are
        relative to the TSV. Empty and # lines are skipped.
    :rtype: dict
    :raises ValueError: Invalid --snv_vcf line (expected sample<TAB>vcf): ``line``.
    """
    table = {}
    table_folder = os.path.dirname(os.path.abspath(table_path))
    with open(table_path, encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                raise ValueError(f"Invalid --snv_vcf line (expected sample<TAB>vcf): {line!r}")
            vcf_path = fields[1].strip()
            if not os.path.isabs(vcf_path):
                vcf_path = os.path.join(table_folder, vcf_path)
            table[fields[0].strip()] = vcf_path
    return table


def vcf_file_problem(vcf_path):
    """
    Why a VCF cannot be used for --snv_vcf, or None when it can.

    :param vcf_path: Path to the VCF records processed by this operation.
    :type vcf_path: str or pathlib.Path

    :returns: Why a VCF cannot be used for --snv_vcf, or None when it can.
    :rtype: None or str
    """
    if not os.path.isfile(vcf_path):
        return f"{vcf_path} not found"
    if not is_vcf_path(vcf_path):
        return f"{vcf_path} is not a bgzipped VCF (.vcf.gz) or a BCF"
    if not vcf_index_exists(vcf_path):
        return f"{vcf_path} has no .tbi or .csi index"
    return None


def snv_vcf_problems(option_path):
    """
    Problems of the --snv_vcf value (one VCF, or a TSV of sample<TAB>vcf) as a
    list of messages; empty when every VCF is usable.

    :param option_path: SNV VCF or sample-to-VCF mapping supplied through --snv_vcf.
    :type option_path: str or pathlib.Path

    :returns: Problems of the --snv_vcf value (one VCF, or a TSV of sample<TAB>vcf) as a
        list of messages; empty when every VCF is usable.
    :rtype: list
    """
    if not os.path.isfile(option_path):
        return [f"{option_path} not found"]
    # A plain VCF would otherwise be read as an empty TSV
    if str(option_path).endswith(".vcf"):
        return [f"{option_path} is not bgzipped: bgzip and index it (tabix -p vcf)"]
    if is_vcf_path(option_path):
        vcf_paths = [option_path]
    else:
        vcf_paths = list(read_snv_vcf_table(option_path).values())
        if not vcf_paths:
            return [f"{option_path} lists no VCF (expected sample<TAB>vcf lines)"]

    problems = []
    for vcf_path in vcf_paths:
        problem = vcf_file_problem(vcf_path)
        if problem is not None:
            problems.append(problem)
    return problems


def vcf_samples(vcf_path):
    """
    Sample column names of a VCF.

    :param vcf_path: Path to the VCF records processed by this operation.
    :type vcf_path: str or pathlib.Path

    :returns: Sample column names of a VCF.
    :rtype: list[str]
    """
    variants = pysam.VariantFile(vcf_path)
    samples = list(variants.header.samples)
    variants.close()
    return samples


def snv_vcf_for_sample(option_path, sample_name):
    """
    (VCF path, sample column) holding the SNVs of ``sample_name``, or
    (None, None) to use the BAM pileup. A single VCF needs a column with the
    sample name; a VCF listed for the sample in the TSV may also have a single
    column with another name.

    :param option_path: SNV VCF or sample-to-VCF mapping supplied through --snv_vcf.
    :type option_path: str or pathlib.Path
    :param sample_name: Sample identifier used in table columns and output names.
    :type sample_name: str

    :returns: (VCF path, sample column) holding the SNVs of ``sample_name``, or (None, None)
        to use the BAM pileup. A single VCF needs a column with the sample name; a VCF
        listed for the sample in the TSV may also have a single column with another name.
    :rtype: tuple[str or None, str or None]
    """
    if not option_path:
        return None, None

    if is_vcf_path(option_path):
        vcf_path = option_path
        samples = vcf_samples(vcf_path)
        if sample_name in samples:
            return vcf_path, sample_name
        msg = f" WARNING: {sample_name} has no column in {vcf_path}; its SNVs come from the BAM"
        logging.warning(msg)
        return None, None

    table = read_snv_vcf_table(option_path)
    if sample_name not in table:
        msg = f" WARNING: {sample_name} is not listed in {option_path}; its SNVs come from the BAM"
        logging.warning(msg)
        return None, None

    vcf_path = table[sample_name]
    samples = vcf_samples(vcf_path)
    if sample_name in samples:
        return vcf_path, sample_name
    if len(samples) == 1:
        return vcf_path, samples[0]
    msg = f" WARNING: {sample_name} has no column in {vcf_path}; its SNVs come from the BAM"
    logging.warning(msg)
    return None, None


def make_snv_source(bam, ref_fasta, snv_vcf_option, sample_name):
    """
    Where the SNVs of a sample come from, as a dict for snv_evidence: its BAM
    and reference, plus its VCF and sample column when --snv_vcf has one.

    :param bam: Path to the sample's BAM or CRAM alignment file.
    :type bam: str or pathlib.Path
    :param ref_fasta: Indexed reference FASTA matching the alignments and selected genome
        build.
    :type ref_fasta: str or pathlib.Path
    :param snv_vcf_option: SNV VCF or sample-to-VCF mapping supplied through --snv_vcf.
    :type snv_vcf_option: str or pathlib.Path
    :param sample_name: Sample identifier used in table columns and output names.
    :type sample_name: str

    :returns: Where the SNVs of a sample come from, as a dict for snv_evidence: its BAM and
        reference, plus its VCF and sample column when --snv_vcf has one.
    :rtype: dict
    """
    vcf_path, vcf_sample = snv_vcf_for_sample(snv_vcf_option, sample_name)
    snv_source = {
        "bam": bam,
        "fasta": ref_fasta,
        "vcf": vcf_path,
        "vcf_sample": vcf_sample,
        # SNV rows piled up from the BAM, by region (see prefetch_pileup_snvs)
        "pileup_cache": {},
    }
    return snv_source


def snv_source_label(snv_source):
    """
    Text for the VCF header: the SNV VCF and its column, or the BAM pileup.

    :param snv_source: Sample-specific SNV source, including BAM/reference or VCF/sample
        metadata and optional cached pileups.
    :type snv_source: dict

    :returns: Text for the VCF header: the SNV VCF and its column, or the BAM pileup.
    :rtype: str
    """
    if snv_source.get("vcf"):
        vcf_name = os.path.basename(snv_source["vcf"])
        return f"{vcf_name}:{snv_source['vcf_sample']}"
    else:
        return PILEUP_SOURCE_LABEL
