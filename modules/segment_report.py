"""
Readable HMM segmentation outputs in the sample folder.

``<sample>.GRAPES2.segments.bed`` lists every HMM segment, neutral ones
included, with its copy number, posterior, copy-number probabilities and the
genes it overlaps. ``<sample>.GRAPES2.targets.bed`` gives the same values for
every target, with the segment it belongs to. Both are written from the HMM
results of the segmentation stage; the working files in ``<sample>/tmp`` keep
their own format, which the calling stage reads.

HMM states are given as copy numbers (ploidy.state_copy_number), so in
haploid regions (chrX of a male) the state probabilities are reported under
the copy number they stand for.
"""
import re

import numpy as np

from modules.ploidy import region_block, state_copy_number

# Copy numbers with a probability column (p_cn0 ... p_cn4)
REPORT_COPY_NUMBERS = (0, 1, 2, 3, 4)

# Target names written by the pipeline: transcript, exon numbers and gene
# (ENST00000432791.7_1_2_KANSL1, or NM_000138.5_3_4_FBN1)
TRANSCRIPT_TARGET_PATTERN = re.compile(
    r"(?:ENS[A-Z]*T\d+(?:\.\d+)?|[NX][MR]_\d+(?:\.\d+)?)_\d+_\d+_(.+)"
)

# Target names that do not name a gene
GENERIC_TARGET_NAMES = ("ROI", ".", "")

# Value written when a field does not apply (no expected copies, e.g. chrY of a female)
MISSING_VALUE = "."

POSTERIOR_DECIMALS = 4
LOG2_DECIMALS = 4

SEGMENT_HEADER_FIELDS = [
    "#chr", "start", "end", "segment_id", "n_targets", "genes", "expected_cn", "cn",
    "call", "log2_ratio", "posterior", "min_posterior",
]
TARGET_HEADER_FIELDS = [
    "#chr", "start", "end", "target", "genes", "gc", "mappability", "log2_ratio",
    "expected_cn", "cn", "call", "posterior",
]


def target_genes(target_name):
    """
    Gene symbols in a target name.

    Pipeline names (``ENST00000432791.7_1_2_KANSL1``) give the gene after the
    exon numbers; vendor names cleaned by params.clean_target_name give the
    symbols joined by "/". Generic names such as ``ROI`` give no gene.

    :param target_name: Target name as written in the ratio file.
    :type target_name: str

    :returns: Gene symbols, in order, without repeats.
    :rtype: list[str]
    """
    name = str(target_name).strip()
    if name in GENERIC_TARGET_NAMES:
        return []

    transcript_match = TRANSCRIPT_TARGET_PATTERN.fullmatch(name)
    if transcript_match:
        name = transcript_match.group(1)

    genes = []
    for symbol in name.split("/"):
        if symbol in GENERIC_TARGET_NAMES:
            continue
        if symbol in genes:
            continue
        genes.append(symbol)
    return genes


def copy_number_probabilities(state_posteriors, expected_cn):
    """
    Posterior probability of each copy number in REPORT_COPY_NUMBERS.

    :param state_posteriors: Posterior probability of each HMM state at one target.
    :type state_posteriors: sequence[float]
    :param expected_cn: Expected copies at the target (2, or 1 in haploid regions).
    :type expected_cn: float

    :returns: Probabilities in the order of REPORT_COPY_NUMBERS.
    :rtype: numpy.ndarray
    """
    probabilities = np.zeros(len(REPORT_COPY_NUMBERS))
    for state, posterior in enumerate(state_posteriors):
        copy_number = int(state_copy_number(state, expected_cn))
        position = REPORT_COPY_NUMBERS.index(copy_number)
        probabilities[position] += posterior
    return probabilities


def copy_number_call(copy_number, expected_cn):
    """
    DEL, DUP or NEUTRAL for a copy number against the expected copies.

    :param copy_number: Copy number of the HMM state.
    :type copy_number: int
    :param expected_cn: Expected copies at the target.
    :type expected_cn: float

    :returns: DEL, DUP or NEUTRAL.
    :rtype: str
    """
    if copy_number < expected_cn:
        return "DEL"
    if copy_number > expected_cn:
        return "DUP"
    return "NEUTRAL"


def report_target(region_fields, state, state_posteriors, expected_cn, genome_version):
    """
    One target of the reports, from its ratio-file fields and HMM results.

    :param region_fields: Ratio-file fields: chr, start, end, name, GC, mappability, log2 ratio.
    :type region_fields: sequence[str]
    :param state: Viterbi state of the target.
    :type state: int
    :param state_posteriors: Posterior probability of each HMM state at the target.
    :type state_posteriors: sequence[float]
    :param expected_cn: Expected copies at the target (0 where none are expected).
    :type expected_cn: float
    :param genome_version: Reference build used to separate ploidy blocks: hg19 or hg38.
    :type genome_version: str

    :returns: Target values used by write_target_report and segment_records.
    :rtype: dict
    """
    state_posteriors = np.asarray(state_posteriors, dtype=float)
    target = {
        "chr": region_fields[0],
        "start": int(region_fields[1]),
        "end": int(region_fields[2]),
        "name": region_fields[3],
        "gc": region_fields[4],
        "mappability": region_fields[5],
        "log2_ratio": region_fields[6],
        "state": int(state),
        "state_posterior": float(state_posteriors[int(state)]),
        "expected_cn": expected_cn,
        "block": region_block(region_fields[0], region_fields[1], region_fields[2], genome_version),
    }
    # No copies expected (chrY of a female): the HMM has no evidence there
    if expected_cn > 0:
        copy_number = int(state_copy_number(state, expected_cn))
        target["cn"] = copy_number
        target["call"] = copy_number_call(copy_number, expected_cn)
        target["cn_probabilities"] = copy_number_probabilities(state_posteriors, expected_cn)
    else:
        target["cn"] = None
        target["call"] = MISSING_VALUE
        target["cn_probabilities"] = None
    return target


def same_segment(previous, target):
    """
    Whether ``target`` continues the segment of ``previous``: same chromosome,
    same HMM state and same ploidy block, as in segment.merge_segments.

    :param previous: Previous target of the reports.
    :type previous: dict
    :param target: Current target of the reports.
    :type target: dict

    :returns: True when both targets belong to one segment.
    :rtype: bool
    """
    if previous["chr"] != target["chr"]:
        return False
    if previous["state"] != target["state"]:
        return False
    if previous["block"] != target["block"]:
        return False
    return True


def segment_targets(targets):
    """
    Targets grouped into segments: runs of consecutive targets in one segment
    (same_segment). Each target gets its ``segment_id`` (1, 2, ... in order).

    :param targets: Report targets in genomic order (report_target).
    :type targets: list[dict]

    :returns: Lists of targets, one per segment.
    :rtype: list[list[dict]]
    """
    segments = []
    current = []
    for target in targets:
        if current:
            if not same_segment(current[-1], target):
                segments.append(current)
                current = []
        current.append(target)
    if current:
        segments.append(current)

    for segment_number, segment in enumerate(segments, start=1):
        for target in segment:
            target["segment_id"] = segment_number
    return segments


def formatted(value, decimals):
    """
    A number rounded for a report, or MISSING_VALUE.

    :param value: Number to write, or None / nan when missing.
    :type value: float or None
    :param decimals: Number of decimals.
    :type decimals: int

    :returns: The text written in the report.
    :rtype: str
    """
    if value is None:
        return MISSING_VALUE
    if not np.isfinite(value):
        return MISSING_VALUE
    text = f"{round(float(value), decimals)}"
    return text


def copies_text(copies):
    """
    Copy number as report text: an integer, or MISSING_VALUE.

    :param copies: Copy number, or None when it does not apply.
    :type copies: float or None

    :returns: The text written in the report.
    :rtype: str
    """
    if copies is None:
        return MISSING_VALUE
    text = str(int(copies))
    return text


def probability_fields(probabilities):
    """
    p_cn0 ... p_cn4 values of a report line.

    :param probabilities: Probabilities in the order of REPORT_COPY_NUMBERS, or None.
    :type probabilities: numpy.ndarray or None

    :returns: One text field per copy number.
    :rtype: list[str]
    """
    fields = []
    for position in range(len(REPORT_COPY_NUMBERS)):
        if probabilities is None:
            fields.append(MISSING_VALUE)
        else:
            fields.append(formatted(probabilities[position], POSTERIOR_DECIMALS))
    return fields


def probability_header():
    """
    Header names of the copy-number probability columns.

    :returns: p_cn0 ... p_cn4.
    :rtype: list[str]
    """
    names = []
    for copy_number in REPORT_COPY_NUMBERS:
        names.append(f"p_cn{copy_number}")
    return names


def genes_text(targets):
    """
    Unique genes of some targets, in genomic order, joined by commas.

    :param targets: Report targets.
    :type targets: list[dict]

    :returns: The genes, or MISSING_VALUE when no target names a gene.
    :rtype: str
    """
    genes = []
    for target in targets:
        for gene in target_genes(target["name"]):
            if gene not in genes:
                genes.append(gene)
    if not genes:
        return MISSING_VALUE
    text = ",".join(genes)
    return text


def segment_line(segment):
    """
    One line of the segments report.

    The log2 ratio is the median of the targets; ``posterior`` and
    ``min_posterior`` are the mean and lowest posterior of the segment's state
    over its targets; p_cn* are the mean copy-number probabilities.

    :param segment: Targets of one segment (segment_targets).
    :type segment: list[dict]

    :returns: The tab-separated line, without newline.
    :rtype: str
    """
    first = segment[0]
    last = segment[-1]

    log2_ratios = []
    state_posteriors = []
    for target in segment:
        log2_ratios.append(float(target["log2_ratio"]))
        state_posteriors.append(target["state_posterior"])
    median_log2 = float(np.nanmedian(log2_ratios))
    mean_posterior = float(np.mean(state_posteriors))
    min_posterior = float(np.min(state_posteriors))

    mean_probabilities = None
    if first["cn_probabilities"] is not None:
        probability_rows = []
        for target in segment:
            probability_rows.append(target["cn_probabilities"])
        mean_probabilities = np.mean(np.asarray(probability_rows), axis=0)

    fields = [
        first["chr"],
        str(first["start"]),
        str(last["end"]),
        str(first["segment_id"]),
        str(len(segment)),
        genes_text(segment),
        copies_text(first["expected_cn"]),
        copies_text(first["cn"]),
        first["call"],
        formatted(median_log2, LOG2_DECIMALS),
        formatted(mean_posterior, POSTERIOR_DECIMALS),
        formatted(min_posterior, POSTERIOR_DECIMALS),
    ]
    fields.extend(probability_fields(mean_probabilities))
    line = "\t".join(fields)
    return line


def target_line(target):
    """
    One line of the targets report.

    :param target: Report target with its segment_id (segment_targets).
    :type target: dict

    :returns: The tab-separated line, without newline.
    :rtype: str
    """
    genes = target_genes(target["name"])
    gene_text = MISSING_VALUE
    if genes:
        gene_text = ",".join(genes)

    fields = [
        target["chr"],
        str(target["start"]),
        str(target["end"]),
        target["name"],
        gene_text,
        target["gc"],
        target["mappability"],
        target["log2_ratio"],
        copies_text(target["expected_cn"]),
        copies_text(target["cn"]),
        target["call"],
        formatted(target["state_posterior"], POSTERIOR_DECIMALS),
    ]
    fields.extend(probability_fields(target["cn_probabilities"]))
    fields.append(str(target["segment_id"]))
    line = "\t".join(fields)
    return line


def write_segment_reports(targets, segments_handle, targets_handle):
    """
    Write the segments and targets reports of one sample.

    :param targets: Report targets of all chromosomes, in genomic order (report_target).
    :type targets: list[dict]
    :param segments_handle: Open text handle of the segments report.
    :type segments_handle: io.TextIOBase
    :param targets_handle: Open text handle of the targets report.
    :type targets_handle: io.TextIOBase

    :returns: Number of segments written.
    :rtype: int
    """
    segments = segment_targets(targets)

    segment_header = SEGMENT_HEADER_FIELDS + probability_header()
    segment_header_text = "\t".join(segment_header)
    segments_handle.write(f"{segment_header_text}\n")
    for segment in segments:
        segments_handle.write(f"{segment_line(segment)}\n")

    target_header = TARGET_HEADER_FIELDS + probability_header() + ["segment_id"]
    target_header_text = "\t".join(target_header)
    targets_handle.write(f"{target_header_text}\n")
    for target in targets:
        targets_handle.write(f"{target_line(target)}\n")

    n_segments = len(segments)
    return n_segments
