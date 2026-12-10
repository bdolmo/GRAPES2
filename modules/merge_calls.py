#!/usr/bin/env python3
"""
Final call set of a sample: the CNV calls (read depth) and, with --breakpoint,
the breakpoint calls of GRAPES-SV2, in one VCF.

A breakpoint DEL/DUP and a CNV of the same type that overlap reciprocally by
at least --sv_min_cnv_overlap are one event: one record with the evidence of
both. Every other record of either caller is kept as it is. The source of
each record is in INFO ALGORITHMS (depth, breakpoint) and EVIDENCE (RD, SR,
PE), as in GATK-SV, and the QUAL of each caller in INFO DEPTH_QUAL and
BREAKPOINT_QUAL.

A merged record takes the coordinates of the breakpoint call when that call
is clear: it passes every filter. A call refined by an assembled contig is
flagged PRECISE; one from discordant pairs only keeps IMPRECISE with its own
CIPOS and CIEND, which are still closer to the event than the CNV call,
whose ends are the targets around it. A filtered breakpoint call would move
a CNV to less reliable boundaries, so the record keeps the CNV coordinates
(IMPRECISE, with their CIPOS and CIEND).

QUAL of a merged event. Read depth and junction or pair reads are
independent evidence, so with a clear breakpoint call the event is wrong
only if both calls are: 1 - P = (1 - P_depth) * (1 - P_breakpoint), which in
Phred is the sum of the two QUALs (capped at 999). LowQual is then decided
again from that sum, and the other filters of the depth call stay. With a
filtered breakpoint call the two may share an artefact (a paralog or a
repeat moves depth and creates discordant pairs at once), so QUAL is the
higher of the two and the event passes if either call passes.

With the breakpoint coordinates, the SNV evidence of the event (INFO MBAF,
SNV, BAF_COMPAT_SNV and FILTER Incompatible_BAF) is measured again between
the breakpoints: the CNV call ends at targets, so it can reach past the real
event and test SNVs outside it.

A female sample has no chrY, so a breakpoint call with a breakend on chrY
(reads of chrX mapped to its homologous sequence) is left out, as the depth
calls leave out chrY (modules/ploidy.py: no copies expected).
"""
import logging
import os

import pandas as pd

from modules.call_quality import LOW_QUALITY_FILTER, MAX_QUALITY, MIN_QUALITY
from modules.snv_evidence import (
    INCOMPATIBLE_BAF_FILTER,
    encode_snvs,
    is_baf_incompatible,
    snv_evidence,
)
from modules.utils import bare_chromosome, safe_int


DEFAULT_MIN_CNV_OVERLAP = 0.5

# Types that both callers report, and so can be the same event
MERGEABLE_TYPES = ("DEL", "DUP")

# Coordinates of a merged record come from one caller only: the breakpoint
# call when it is clear, the CNV call otherwise
COORDINATE_KEYS = ("END", "SVLEN", "CIPOS", "CIEND", "IMPRECISE", "PRECISE")

# Bases at the junction of a breakpoint call: they only describe its own
# coordinates, so a record with the CNV coordinates leaves them out
JUNCTION_KEYS = ("HOMLEN", "HOMSEQ", "SVINSLEN", "SVINSSEQ")

# A breakpoint call is clear when it passes and has no other FILTER
CLEAR_BREAKPOINT_FILTER = "PASS"

# Sex labels of a sample without chrY: the sex of sex_inference, or its karyotype
FEMALE_SEX_LABELS = ("Female", "XX")
Y_CHROMOSOME = "Y"

# INFO keys with the QUAL of each caller
DEPTH_QUALITY_KEY = "DEPTH_QUAL"
BREAKPOINT_QUALITY_KEY = "BREAKPOINT_QUAL"

# FORMAT of a merged record: genotype from the breakpoint call, copy number from depth
MERGED_FORMAT_KEYS = ("GT", "CN", "GQ", "DP", "AD", "AF", "PL")

SOURCE_HEADER_LINES = [
    '##INFO=<ID=ALGORITHMS,Number=.,Type=String,Description="Callers that report the event: depth (CNV) and/or breakpoint (GRAPES-SV2)">',
    '##INFO=<ID=EVIDENCE,Number=.,Type=String,Description="Classes of evidence for the event: RD (read depth), SR (split, clipped or CIGAR reads), PE (discordant pairs)">',
    f'##INFO=<ID={DEPTH_QUALITY_KEY},Number=1,Type=Float,Description="QUAL of the read-depth (CNV) call of the event">',
    f'##INFO=<ID={BREAKPOINT_QUALITY_KEY},Number=1,Type=Float,Description="QUAL of the breakpoint (GRAPES-SV2) call of the event">',
]

# Header lines of the breakpoint VCF that the depth VCF already has its own version of
SKIPPED_BREAKPOINT_META = ("##fileformat=", "##fileDate=", "##reference=", "##contig=")


def write_sorted_cnv_calls(cnv_file, output_file):
    """
    Write the CNV calls of ``cnv_file`` sorted by position, without repeated
    intervals. An empty ``output_file`` is written when there are no calls, so
    an earlier run's calls are never kept.

    :param cnv_file: BED-like table of candidate or final CNV calls.
    :type cnv_file: str or pathlib.Path
    :param output_file: Destination path for the generated output.
    :type output_file: str or pathlib.Path

    :returns: Write the CNV calls of ``cnv_file`` sorted by position, without repeated
        intervals. An empty ``output_file`` is written when there are no calls, so an
        earlier run's calls are never kept.
    :rtype: str or pathlib.Path
    """
    has_calls = os.path.isfile(cnv_file) and os.path.getsize(cnv_file) > 0
    if not has_calls:
        with open(output_file, "w"):
            pass
        return output_file

    calls = pd.read_csv(cnv_file, sep="\t", names=["chr", "start", "end", "info"])
    calls = sorted_calls(calls)
    calls.drop_duplicates(subset=["chr", "start", "end"], keep="first", inplace=True)
    calls.to_csv(output_file, sep="\t", header=False, index=False)
    return output_file


def sorted_calls(df):
    """
    BED rows sorted by chromosome (1-22, X, Y) and position.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame

    :returns: BED rows sorted by chromosome (1-22, X, Y) and position.
    :rtype: pandas.DataFrame
    """
    if df.empty:
        return df

    # chrX and chrY sort after the autosomes as 23 and 24
    df["chr"] = df["chr"].replace({"chrX": "chr23", "chrY": "chr24"})
    df["chr_num"] = df["chr"].str.replace("chr", "").astype(int)
    df = df.sort_values(["chr_num", "start", "end"])
    df = df.drop(columns=["chr_num"])
    df["chr"] = df["chr"].replace({"chr23": "chrX", "chr24": "chrY"})
    return df


def read_vcf(path):
    """
    Header lines (with the #CHROM line last) and records (lists of fields) of a VCF.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: Header lines (with the #CHROM line last) and records (lists of fields) of a
        VCF.
    :rtype: tuple[list, list]
    """
    header = []
    records = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("#"):
                header.append(line)
            else:
                records.append(line.split("\t"))
    return header, records


def info_items(info_text):
    """
    INFO as a list of (key, value) in their order; flags have the value None.

    :param info_text: Semicolon-separated VCF INFO text.
    :type info_text: str

    :returns: INFO as a list of (key, value) in their order; flags have the value None.
    :rtype: list
    """
    items = []
    if info_text in ("", "."):
        return items
    for token in info_text.split(";"):
        if "=" in token:
            key, value = token.split("=", 1)
            items.append((key, value))
        else:
            items.append((token, None))
    return items


def info_text(items):
    """
    INFO text from (key, value) pairs; flags are written as their key alone.

    :param items: Ordered INFO key/value pairs; None represents an INFO flag.
    :type items: sequence[tuple[str, str or None]]

    :returns: INFO text from (key, value) pairs; flags are written as their key alone.
    :rtype: str
    """
    tokens = []
    for key, value in items:
        if value is None:
            tokens.append(key)
        else:
            tokens.append(f"{key}={value}")
    if not tokens:
        return "."
    return ";".join(tokens)


def info_value(record, key):
    """
    Value of an INFO key of a record, None when it is missing (or a flag).

    :param record: VCF columns, including INFO at index 7 and FORMAT/sample columns when
        present.
    :type record: list[str]
    :param key: Field or column name to retrieve or update.
    :type key: str

    :returns: Value of an INFO key of a record, None when it is missing (or a flag).
    :rtype: str or None
    """
    for item_key, value in info_items(record[7]):
        if item_key == key:
            return value
    return None


def has_flag(record, key):
    """
    True when the record's INFO has the flag ``key``.

    :param record: VCF columns, including INFO at index 7 and FORMAT/sample columns when
        present.
    :type record: list[str]
    :param key: Field or column name to retrieve or update.
    :type key: str

    :returns: True when the record's INFO has the flag ``key``.
    :rtype: bool
    """
    for item_key, value in info_items(record[7]):
        if item_key == key and value is None:
            return True
    return False


def record_interval(record):
    """
    (chrom, start, end) of a record: POS to INFO END (POS when there is no END).

    :param record: VCF columns, including INFO at index 7 and FORMAT/sample columns when
        present.
    :type record: list[str]

    :returns: (chrom, start, end) of a record: POS to INFO END (POS when there is no END).
    :rtype: tuple[str, int, int]
    """
    start = int(record[1])
    end_text = info_value(record, "END")
    end = start
    if end_text is not None:
        end = int(end_text)
    return record[0], start, end


def reciprocal_overlap(a_start, a_end, b_start, b_end):
    """
    Overlap of two intervals as a fraction of the longer one (0 when they do not overlap).

    :param a_start: Start of the first or second interval in the coordinate system of its
        caller.
    :type a_start: int
    :param a_end: End of the first or second interval in the coordinate system of its
        caller.
    :type a_end: int
    :param b_start: Start of the first or second interval in the coordinate system of its
        caller.
    :type b_start: int
    :param b_end: End of the first or second interval in the coordinate system of its
        caller.
    :type b_end: int

    :returns: Overlap of two intervals as a fraction of the longer one (0 when they do not
        overlap).
    :rtype: float
    """
    overlap = min(a_end, b_end) - max(a_start, b_start)
    if overlap <= 0:
        return 0.0
    longest = max(a_end - a_start, b_end - b_start)
    return overlap / longest


def match_events(depth_records, breakpoint_records, min_overlap):
    """
    Pairs (depth index, breakpoint index) that are the same event: same type
    (DEL or DUP), same chromosome and a reciprocal overlap of at least
    ``min_overlap``. Each record is used once; best overlaps are paired first.

    :param depth_records: VCF records from the read-depth or breakpoint caller.
    :type depth_records: sequence[list[str]]
    :param breakpoint_records: VCF records from the read-depth or breakpoint caller.
    :type breakpoint_records: sequence[list[str]]
    :param min_overlap: Minimum required overlap fraction.
    :type min_overlap: float

    :returns: Pairs (depth index, breakpoint index) that are the same event: same type (DEL
        or DUP), same chromosome and a reciprocal overlap of at least ``min_overlap``. Each
        record is used once; best overlaps are paired first.
    :rtype: dict
    """
    candidates = []
    for depth_index, depth_record in enumerate(depth_records):
        depth_type = info_value(depth_record, "SVTYPE")
        if depth_type not in MERGEABLE_TYPES:
            continue
        depth_chrom, depth_start, depth_end = record_interval(depth_record)
        for breakpoint_index, breakpoint_record in enumerate(breakpoint_records):
            if info_value(breakpoint_record, "SVTYPE") != depth_type:
                continue
            breakpoint_chrom, breakpoint_start, breakpoint_end = record_interval(breakpoint_record)
            if breakpoint_chrom != depth_chrom:
                continue
            overlap = reciprocal_overlap(depth_start, depth_end, breakpoint_start, breakpoint_end)
            if overlap >= min_overlap:
                candidates.append((overlap, depth_index, breakpoint_index))

    candidates.sort(key=lambda candidate: candidate[0], reverse=True)
    pairs = {}
    used_breakpoints = set()
    for overlap, depth_index, breakpoint_index in candidates:
        if depth_index in pairs or breakpoint_index in used_breakpoints:
            continue
        pairs[depth_index] = breakpoint_index
        used_breakpoints.add(breakpoint_index)
    return pairs


def merged_quality(depth_qual, breakpoint_qual):
    """
    The higher QUAL of the two records; "." when neither has one.

    :param depth_qual: VCF QUAL value, or a missing-value marker.
    :type depth_qual: str or float
    :param breakpoint_qual: VCF QUAL value, or a missing-value marker.
    :type breakpoint_qual: str or float

    :returns: The higher QUAL of the two records; "." when neither has one.
    :rtype: str
    """
    values = []
    for qual in (depth_qual, breakpoint_qual):
        if qual not in (".", ""):
            values.append(float(qual))
    if not values:
        return "."
    best = max(values)
    text = quality_text(best)
    return text


def quality_text(quality):
    """
    QUAL as VCF text: whole numbers without decimals.

    :param quality: Phred-scaled quality.
    :type quality: float

    :returns: The QUAL column text.
    :rtype: str
    """
    if quality == int(quality):
        text = str(int(quality))
    else:
        text = str(quality)
    return text


def summed_quality(depth_qual, breakpoint_qual):
    """
    QUAL of an event confirmed by a clear breakpoint call: the sum of the two
    QUALs, capped at MAX_QUALITY. For independent evidence the event is wrong
    only if both calls are, 1 - P = (1 - P_depth) * (1 - P_breakpoint), and a
    product of error probabilities is a sum in Phred. A missing QUAL adds
    nothing; "." when neither record has one.

    :param depth_qual: QUAL of the read-depth call, or ".".
    :type depth_qual: str
    :param breakpoint_qual: QUAL of the breakpoint call, or ".".
    :type breakpoint_qual: str

    :returns: The summed QUAL as VCF text.
    :rtype: str
    """
    values = []
    for qual in (depth_qual, breakpoint_qual):
        if qual not in (".", ""):
            values.append(float(qual))
    if not values:
        return "."
    total = min(sum(values), MAX_QUALITY)
    text = quality_text(total)
    return text


def summed_filter(depth_filter, quality):
    """
    FILTER of an event with a summed QUAL (see summed_quality): the filters of
    the depth call other than LowQual, which is decided again from the summed
    QUAL. The breakpoint call is clear, so it has no filter to add. PASS when
    no filter is left.

    :param depth_filter: FILTER of the read-depth call.
    :type depth_filter: str
    :param quality: Summed QUAL as VCF text, or ".".
    :type quality: str

    :returns: The FILTER of the merged event.
    :rtype: str
    """
    filters = []
    for name in depth_filter.split(";"):
        if name in ("PASS", ".", "", LOW_QUALITY_FILTER):
            continue
        if name in filters:
            continue
        filters.append(name)
    if quality not in (".", ""):
        if float(quality) < MIN_QUALITY:
            filters.append(LOW_QUALITY_FILTER)
    if not filters:
        return "PASS"
    return ";".join(filters)


def merged_filter(depth_filter, breakpoint_filter):
    """
    PASS when either caller passes the event; otherwise the filters of both
    callers, without repeats.

    :param depth_filter: VCF FILTER value, including PASS or a missing-value marker.
    :type depth_filter: str
    :param breakpoint_filter: VCF FILTER value, including PASS or a missing-value marker.
    :type breakpoint_filter: str

    :returns: PASS when either caller passes the event; otherwise the filters of both
        callers, without repeats.
    :rtype: str
    """
    if depth_filter == "PASS" or breakpoint_filter == "PASS":
        return "PASS"
    filters = []
    for filter_value in (depth_filter, breakpoint_filter):
        for name in filter_value.split(";"):
            if name in (".", "") or name in filters:
                continue
            filters.append(name)
    if not filters:
        return "."
    return ";".join(filters)


def breakpoint_evidence(record):
    """
    Evidence classes of a breakpoint record: SR (split, clipped or CIGAR reads), PE.

    :param record: VCF columns, including INFO at index 7 and FORMAT/sample columns when
        present.
    :type record: list[str]

    :returns: Evidence classes of a breakpoint record: SR (split, clipped or CIGAR reads),
        PE.
    :rtype: list
    """
    evidence = []
    split_reads = 0
    for key in ("SR", "SC", "INDEL"):
        value = info_value(record, key)
        if value not in (None, "."):
            split_reads += int(value)
    if split_reads > 0:
        evidence.append("SR")
    pairs = info_value(record, "PE")
    if pairs not in (None, ".") and int(pairs) > 0:
        evidence.append("PE")
    return evidence


def format_values(record):
    """
    FORMAT of a record as {key: value} of its sample.

    :param record: VCF columns, including INFO at index 7 and FORMAT/sample columns when
        present.
    :type record: list[str]

    :returns: FORMAT of a record as {key: value} of its sample.
    :rtype: dict
    """
    keys = record[8].split(":")
    values = record[9].split(":")
    result = {}
    for key, value in zip(keys, values):
        result[key] = value
    return result


def depth_filters_with_baf(depth_filter, incompatible):
    """
    FILTER of a depth record with Incompatible_BAF set again from new SNV
    evidence; the other filters are kept. PASS when none is left.

    :param depth_filter: VCF FILTER value, including PASS or a missing-value marker.
    :type depth_filter: str
    :param incompatible: Whether the updated SNV evidence contradicts the depth call.
    :type incompatible: bool

    :returns: FILTER of a depth record with Incompatible_BAF set again from new SNV
        evidence; the other filters are kept. PASS when none is left.
    :rtype: str
    """
    filters = []
    if incompatible:
        filters.append(INCOMPATIBLE_BAF_FILTER)
    for name in depth_filter.split(";"):
        if name in ("PASS", ".", "", INCOMPATIBLE_BAF_FILTER):
            continue
        filters.append(name)
    if not filters:
        return "PASS"
    return ";".join(filters)


def depth_record_at_breakpoints(depth_record, breakpoint_record, snv_source):
    """
    The depth record with its SNV evidence measured from the breakpoint call's
    POS to END instead of its own span. As in bed_to_vcf, calls without a copy
    number (or with CN 0, no reads left) are returned unchanged.

    :param depth_record: VCF fields for the read-depth or breakpoint record.
    :type depth_record: list[str]
    :param breakpoint_record: VCF fields for the read-depth or breakpoint record.
    :type breakpoint_record: list[str]
    :param snv_source: Sample-specific SNV source, including BAM/reference or VCF/sample
        metadata and optional cached pileups.
    :type snv_source: dict

    :returns: The depth record with its SNV evidence measured from the breakpoint call's POS
        to END instead of its own span. As in bed_to_vcf, calls without a copy number (or
        with CN 0, no reads left) are returned unchanged.
    :rtype: list[str]
    """
    copy_number = safe_int(info_value(depth_record, "CN"))
    if not copy_number:
        return depth_record

    svtype = info_value(depth_record, "SVTYPE")
    expected_copies = safe_int(info_value(depth_record, "EXPECTED_CN"))
    chrom, start, end = record_interval(breakpoint_record)
    snvs, mean_fraction, compatible = snv_evidence(snv_source, chrom, start, end, svtype, copy_number)

    new_values = {
        "MBAF": str(mean_fraction),
        "SNV": encode_snvs(snvs),
        "BAF_COMPAT_SNV": str(compatible),
    }
    items = []
    replaced_keys = set()
    for key, value in info_items(depth_record[7]):
        if key in new_values:
            items.append((key, new_values[key]))
            replaced_keys.add(key)
        else:
            items.append((key, value))
    for key, value in new_values.items():
        if key not in replaced_keys:
            items.append((key, value))

    incompatible = is_baf_incompatible(expected_copies, copy_number, snvs, compatible)
    updated = list(depth_record)
    updated[6] = depth_filters_with_baf(depth_record[6], incompatible)
    updated[7] = info_text(items)
    return updated


def has_clear_breakpoints(breakpoint_record):
    """
    True when a breakpoint call is clear enough to give the coordinates of a
    merged event: it passes every filter. An IMPRECISE call (discordant pairs
    only) is clear too: on simulated events its breakpoints were within a few
    hundred bases, and the CNV call's ends up to kilobases away.

    :param breakpoint_record: VCF fields of the breakpoint call.
    :type breakpoint_record: list[str]

    :returns: True when the breakpoint call passes; otherwise false.
    :rtype: bool
    """
    if breakpoint_record[6] != CLEAR_BREAKPOINT_FILTER:
        return False
    return True


def quality_items(record, key):
    """
    The QUAL of a record as an INFO item (``key``, QUAL); no item when the
    record has no QUAL.

    :param record: VCF columns, including QUAL at index 5.
    :type record: list[str]
    :param key: INFO key that holds the QUAL of this caller.
    :type key: str

    :returns: A list with one (key, QUAL) item, or an empty list.
    :rtype: list
    """
    items = []
    quality = record[5]
    if quality in (".", ""):
        return items
    items.append((key, quality))
    return items


def merged_info_items(depth_record, breakpoint_record, use_breakpoint_coordinates):
    """
    INFO items of a merged event. Keys that both callers report come from the
    breakpoint call (the header keeps its definitions, see merged_header),
    except the coordinate keys, which all come from the caller that gives the
    coordinates. With the CNV coordinates the junction keys of the breakpoint
    call are left out, because they describe its own breakpoints.

    :param depth_record: VCF fields of the read-depth call.
    :type depth_record: list[str]
    :param breakpoint_record: VCF fields of the breakpoint call.
    :type breakpoint_record: list[str]
    :param use_breakpoint_coordinates: True when the record takes the breakpoint
        coordinates (see has_clear_breakpoints).
    :type use_breakpoint_coordinates: bool

    :returns: INFO items as (key, value) pairs; flags have the value None.
    :rtype: list
    """
    items = []
    present_keys = set()
    for key, value in info_items(breakpoint_record[7]):
        if not use_breakpoint_coordinates:
            if key in COORDINATE_KEYS:
                continue
            if key in JUNCTION_KEYS:
                continue
        items.append((key, value))
        present_keys.add(key)

    # The caller writes only IMPRECISE; a call without it was refined by an
    # assembled contig, and the merged record says so with PRECISE
    if use_breakpoint_coordinates:
        if not has_flag(breakpoint_record, "IMPRECISE"):
            items.append(("PRECISE", None))
            present_keys.add("PRECISE")

    for key, value in info_items(depth_record[7]):
        if use_breakpoint_coordinates:
            if key in COORDINATE_KEYS:
                continue
        if key in present_keys:
            continue
        items.append((key, value))
        present_keys.add(key)
    return items


def merge_records(depth_record, breakpoint_record):
    """
    One record for an event found by both callers: ID, genotype and
    breakpoint evidence from the breakpoint call, read-depth annotations and
    copy number from the CNV call. Position, alleles, END, SVLEN, CIPOS,
    CIEND and the precision flag come from the breakpoint call when it is
    clear (see has_clear_breakpoints), and from the CNV call otherwise. QUAL
    and FILTER: summed_quality and summed_filter with a clear breakpoint
    call, merged_quality and merged_filter otherwise.

    :param depth_record: VCF fields of the read-depth call.
    :type depth_record: list[str]
    :param breakpoint_record: VCF fields of the breakpoint call.
    :type breakpoint_record: list[str]

    :returns: One record for an event found by both callers.
    :rtype: list[str]
    """
    use_breakpoint_coordinates = has_clear_breakpoints(breakpoint_record)
    if use_breakpoint_coordinates:
        coordinate_record = breakpoint_record
    else:
        coordinate_record = depth_record

    items = merged_info_items(depth_record, breakpoint_record, use_breakpoint_coordinates)

    evidence = ["RD"] + breakpoint_evidence(breakpoint_record)
    items.append(("ALGORITHMS", "depth,breakpoint"))
    items.append(("EVIDENCE", ",".join(evidence)))
    items.extend(quality_items(depth_record, DEPTH_QUALITY_KEY))
    items.extend(quality_items(breakpoint_record, BREAKPOINT_QUALITY_KEY))

    depth_format = format_values(depth_record)
    breakpoint_format = format_values(breakpoint_record)
    format_keys = []
    sample_values = []
    for key in MERGED_FORMAT_KEYS:
        if key == "CN":
            value = depth_format.get("CN")
        else:
            value = breakpoint_format.get(key)
        if value is None:
            continue
        format_keys.append(key)
        sample_values.append(value)

    # The ID stays the breakpoint call's, so the event can be found in the
    # breakpoint VCF and tables, whichever caller gives the coordinates
    chrom = coordinate_record[0]
    position = coordinate_record[1]
    record_id = breakpoint_record[2]
    reference_allele = coordinate_record[3]
    alternate_allele = coordinate_record[4]

    # Independent evidence adds up only with a clear breakpoint call; a
    # filtered one may come from the same artefact as the depth change
    if use_breakpoint_coordinates:
        quality = summed_quality(depth_record[5], breakpoint_record[5])
        filter_value = summed_filter(depth_record[6], quality)
    else:
        quality = merged_quality(depth_record[5], breakpoint_record[5])
        filter_value = merged_filter(depth_record[6], breakpoint_record[6])
    merged = [chrom, position, record_id, reference_allele, alternate_allele, quality, filter_value,
              info_text(items), ":".join(format_keys), ":".join(sample_values)]
    return merged


def with_sources(record, algorithm, evidence, quality_key):
    """
    A record of one caller, with its ALGORITHMS, EVIDENCE and QUAL (in
    ``quality_key``) added to INFO.

    :param record: VCF columns, including INFO at index 7 and FORMAT/sample columns when
        present.
    :type record: list[str]
    :param algorithm: Caller identifier to add to the merged record.
    :type algorithm: str
    :param evidence: Evidence labels associated with the variant.
    :type evidence: str or sequence[str]
    :param quality_key: INFO key for the QUAL of this caller (DEPTH_QUAL or BREAKPOINT_QUAL).
    :type quality_key: str

    :returns: A record of one caller, with its ALGORITHMS, EVIDENCE and QUAL added to INFO.
    :rtype: list
    """
    items = info_items(record[7])
    items.append(("ALGORITHMS", algorithm))
    if evidence:
        items.append(("EVIDENCE", ",".join(evidence)))
    items.extend(quality_items(record, quality_key))
    labelled = list(record)
    labelled[7] = info_text(items)
    return labelled


def header_id(line):
    """
    ID of an ##INFO/##FILTER/##FORMAT/##ALT header line.

    :param line: One input line, including VCF or table header syntax when present.
    :type line: str

    :returns: ID of an ##INFO/##FILTER/##FORMAT/##ALT header line.
    :rtype: str or None
    """
    start = line.index("ID=") + 3
    end = start
    while end < len(line) and line[end] not in ",>":
        end += 1
    return line[start:end]


def merged_header(depth_header, breakpoint_header):
    """
    Header of the merged VCF. The depth VCF provides the file metadata, contigs
    and sample line. INFO, FILTER, FORMAT and ALT definitions are the union of
    both; for an INFO key in both, the breakpoint definition is kept because
    merged records take those values (MAPQ, MBQ, PE) from it. The coordinate
    keys (END, SVLEN, CIPOS, CIEND) have the same type in both VCFs.

    :param depth_header: VCF or table header entries in file order.
    :type depth_header: sequence[str]
    :param breakpoint_header: VCF or table header entries in file order.
    :type breakpoint_header: sequence[str]

    :returns: Header of the merged VCF. The depth VCF provides the file metadata, contigs
        and sample line. INFO, FILTER, FORMAT and ALT definitions are the union of both; for
        an INFO key in both, the breakpoint definition is kept because merged records take
        those values (MAPQ, MBQ, PE, coordinates) from it.
    :rtype: list
    """
    breakpoint_info = {}
    for line in breakpoint_header:
        if line.startswith("##INFO="):
            breakpoint_info[header_id(line)] = line

    meta = []
    definitions = {"##ALT=": [], "##FILTER=": [], "##INFO=": [], "##FORMAT=": []}
    seen = set()
    sample_line = depth_header[-1]

    for line in depth_header[:-1]:
        prefix = None
        for kind in definitions:
            if line.startswith(kind):
                prefix = kind
        if prefix is None:
            meta.append(line)
            continue
        key = (prefix, header_id(line))
        if key in seen:
            continue
        seen.add(key)
        if prefix == "##INFO=" and key[1] in breakpoint_info:
            definitions[prefix].append(breakpoint_info[key[1]])
        else:
            definitions[prefix].append(line)

    for line in breakpoint_header[:-1]:
        prefix = None
        for kind in definitions:
            if line.startswith(kind):
                prefix = kind
        if prefix is None:
            if line.startswith(SKIPPED_BREAKPOINT_META) or line in meta:
                continue
            meta.append(line)
            continue
        key = (prefix, header_id(line))
        if key in seen:
            continue
        seen.add(key)
        definitions[prefix].append(line)

    definitions["##INFO="].extend(SOURCE_HEADER_LINES)

    header = list(meta)
    for kind in ("##ALT=", "##FILTER=", "##INFO=", "##FORMAT="):
        header.extend(definitions[kind])
    header.append(sample_line)
    return header


def contig_order(header):
    """
    Position of every ##contig in the header, to sort records in the same order.

    :param header: VCF or table header entries in file order.
    :type header: sequence[str]

    :returns: Position of every ##contig in the header, to sort records in the same order.
    :rtype: dict
    """
    order = {}
    for line in header:
        if line.startswith("##contig="):
            order[header_id(line)] = len(order)
    return order


def has_y_breakend(record):
    """
    True when a breakpoint call has a breakend on chrY: at POS, or at its
    partner (INFO CHR2, as in Delly) for a translocation.

    :param record: VCF fields of the breakpoint call.
    :type record: list[str]

    :returns: True when either breakend is on chrY; otherwise false.
    :rtype: bool
    """
    if bare_chromosome(record[0]) == Y_CHROMOSOME:
        return True
    partner_chromosome = info_value(record, "CHR2")
    if partner_chromosome is None:
        return False
    if bare_chromosome(partner_chromosome) == Y_CHROMOSOME:
        return True
    return False


def breakpoint_records_for_sex(breakpoint_records, sex):
    """
    The breakpoint calls that a sample of ``sex`` can carry. A female has no
    chrY, so her calls with a breakend on chrY are left out; any other sex
    (Male, or Undefined when sex inference failed) keeps every call.

    :param breakpoint_records: VCF records of the breakpoint caller.
    :type breakpoint_records: list[list[str]]
    :param sex: Sex of the sample (sample.gender: Female, Male or Undefined), or None.
    :type sex: str or None

    :returns: The breakpoint records to merge, in their order.
    :rtype: list[list[str]]
    """
    if sex not in FEMALE_SEX_LABELS:
        return breakpoint_records

    kept_records = []
    for record in breakpoint_records:
        if has_y_breakend(record):
            continue
        kept_records.append(record)
    return kept_records


def merge_breakpoint_calls(depth_vcf, breakpoint_vcf, output_vcf, min_overlap=DEFAULT_MIN_CNV_OVERLAP,
                           snv_source=None, sex=None):
    """
    Write ``output_vcf`` with the CNV records of ``depth_vcf`` and every record
    of ``breakpoint_vcf``; events found by both are one record (see
    merge_records). With ``snv_source`` (modules/snv_evidence.py), the SNVs of
    a merged event with the breakpoint coordinates are those between its
    breakpoints. A female ``sex`` leaves out the breakpoint calls on chrY
    (see breakpoint_records_for_sex). Records are sorted by contig and
    position. Returns the number of merged events.

    :param depth_vcf: Path to the VCF records processed by this operation.
    :type depth_vcf: str or pathlib.Path
    :param breakpoint_vcf: Path to the VCF records processed by this operation.
    :type breakpoint_vcf: str or pathlib.Path
    :param output_vcf: Destination path for the generated output.
    :type output_vcf: str or pathlib.Path
    :param min_overlap: Minimum required overlap fraction. Defaults to
        ``DEFAULT_MIN_CNV_OVERLAP``.
    :type min_overlap: float
    :param snv_source: Sample-specific SNV source, including BAM/reference or VCF/sample
        metadata and optional cached pileups. Defaults to ``None``.
    :type snv_source: dict or None
    :param sex: Sex of the sample (sample.gender). Defaults to ``None`` (every
        breakpoint call is kept).
    :type sex: str or None

    :returns: Write ``output_vcf`` with the CNV records of ``depth_vcf`` and every record of
        ``breakpoint_vcf``; events found by both are one record (see merge_records).
        Returns the number of merged events.
    :rtype: int
    """
    depth_header, depth_records = read_vcf(depth_vcf)
    breakpoint_header, all_breakpoint_records = read_vcf(breakpoint_vcf)
    breakpoint_records = breakpoint_records_for_sex(all_breakpoint_records, sex)
    n_left_out = len(all_breakpoint_records) - len(breakpoint_records)
    if n_left_out > 0:
        msg = f" INFO: {n_left_out} breakpoint calls on chrY left out of the final VCF: the sample is female"
        logging.info(msg)
    pairs = match_events(depth_records, breakpoint_records, min_overlap)
    merged_breakpoints = set(pairs.values())

    records = []
    for depth_index, depth_record in enumerate(depth_records):
        if depth_index in pairs:
            breakpoint_record = breakpoint_records[pairs[depth_index]]
            # The SNVs are measured again only when the record moves to the
            # breakpoints; with the CNV coordinates they are already the right ones
            if snv_source is not None:
                if has_clear_breakpoints(breakpoint_record):
                    depth_record = depth_record_at_breakpoints(depth_record, breakpoint_record, snv_source)
            records.append(merge_records(depth_record, breakpoint_record))
        else:
            records.append(with_sources(depth_record, "depth", ["RD"], DEPTH_QUALITY_KEY))
    for breakpoint_index, breakpoint_record in enumerate(breakpoint_records):
        if breakpoint_index in merged_breakpoints:
            continue
        evidence = breakpoint_evidence(breakpoint_record)
        records.append(with_sources(breakpoint_record, "breakpoint", evidence, BREAKPOINT_QUALITY_KEY))

    header = merged_header(depth_header, breakpoint_header)
    order = contig_order(header)
    unknown_contig = len(order)
    sort_keys = []
    for record in records:
        rank = order.get(record[0], unknown_contig)
        sort_keys.append((rank, record[0], int(record[1])))
    sorted_records = []
    for position in sorted(range(len(records)), key=lambda k: sort_keys[k]):
        sorted_records.append(records[position])

    with open(output_vcf, "w", encoding="utf-8") as handle:
        for line in header:
            handle.write(f"{line}\n")
        for record in sorted_records:
            record_line = "\t".join(record)
            handle.write(f"{record_line}\n")
    return len(pairs)
