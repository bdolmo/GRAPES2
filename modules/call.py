#!/usr/bin/env python3

import json
import logging
import math
import os
import subprocess
import tempfile
import warnings
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pybedtools
import pysam
from scipy.special import logsumexp
from scipy.stats import norm

from modules.pca_denoise import single_exon_heldout
from modules.ploidy import expected_copy_number, region, state_copy_number
from modules.ratio import run_reference_sexes
from modules.single_exon import call_single_exon_candidates, cohort_log2, trace_update
from modules.normalize import PER_BASE_ANNOTATION_COLUMNS, normalized_per_base_value
from modules.single_exon_model import load_single_exon_model, score_records
from modules.utils import (
    atomic_output_path,
    compress_and_index_bed,
    remove_bed_header,
    signal_to_noise,
    update_stage_manifest,
    validate_delimited_file,
    work_folder,
    clamp01,
    float_or_none,
    int_or_none,
    open_text,
    parse_info_field,
)


# Calling thresholds (recorded in the run's method signature)
MAX_EVENT_LOG2_SD = 0.3   # events whose within-event log2 SD is >= this are dropped
MIN_EVENT_BP = 10         # minimum event span
MIN_HMM_POSTERIOR = 0.5   # minimum mean HMM posterior of the called state
MIN_ABS_ZSCORE = 2.0      # |log2 ratio z-score| vs the sample's genome-wide ratio spread

# TargetDepth binary: per-base depth of the single-exon candidates
TARGET_DEPTH_PROGRAM = Path(__file__).resolve().parents[1] / "bin" / "TargetDepth" / "TargetDepth"

# Version of the CNV_QUALITY schema, written once in the VCF header
CNV_QUALITY_MODEL = "GRAPES2_HEURISTIC_V2"


def compute_zscore(log2_ratio, sample):
    """
    Z-score of a log2 ratio against the sample's own mean and SD of log2 ratios; nan when
    they are missing.

    :param log2_ratio: Observed log2 case-to-reference depth ratio.
    :type log2_ratio: float or numpy.ndarray
    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample

    :returns: Z-score of a log2 ratio against the sample's own mean and SD of log2 ratios;
        nan when they are missing.
    :rtype: float
    """
    sample_mean = getattr(sample, "mean_log2_ratio", np.nan)
    sample_std = getattr(sample, "std_log2_ratio", np.nan)

    if (
        np.isfinite(log2_ratio)
        and np.isfinite(sample_mean)
        and np.isfinite(sample_std)
        and sample_std > 0
    ):
        zscore = round((log2_ratio - sample_mean) / sample_std, 3)
    else:
        zscore = np.nan

    return zscore


def get_cnv_quality_from_info(info_field):
    """
    CNV_QUALITY of an INFO field (CNV_SCORE for older files), or None.

    :param info_field: Semicolon-separated VCF INFO text.
    :type info_field: str

    :returns: CNV_QUALITY of an INFO field (CNV_SCORE for older files), or None.
    :rtype: float or None
    """
    fallback_score = None
    for token in info_field.split(";"):
        if token.startswith("CNV_QUALITY="):
            return float_or_none(token.split("=", 1)[1])
        if token.startswith("CNV_SCORE="):
            fallback_score = float_or_none(token.split("=", 1)[1])
    return fallback_score


def read_good_calls(calls_bed, min_cnv_quality):
    """
    The calls of a sample's BED with CNV_QUALITY >= min_cnv_quality, as
    (line, fields, cnv_quality); header and short lines are skipped.

    :param calls_bed: BED-like table of candidate or final CNV calls.
    :type calls_bed: str or pathlib.Path
    :param min_cnv_quality: Minimum accepted CNV quality score.
    :type min_cnv_quality: float

    :returns: The calls of a sample's BED with CNV_QUALITY >= min_cnv_quality, as (line,
        fields, cnv_quality); header and short lines are skipped.
    :rtype: list
    """
    calls = []
    with open(calls_bed, encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith("chr\tstart"):
                continue
            fields = line.split("\t")
            if len(fields) < 4:
                continue
            cnv_quality = get_cnv_quality_from_info(fields[3])
            if cnv_quality is None or cnv_quality < min_cnv_quality:
                continue
            calls.append((line, fields, cnv_quality))
    return calls


def write_all_calls(output_path, sample_list, min_cnv_quality, sample_calls):
    """
    Write the good calls of every analysable sample to one table (sample, chr,
    start, end, info) and collect a summary of each call in sample_calls.

    :param output_path: Destination path for the generated output.
    :type output_path: str or pathlib.Path
    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param min_cnv_quality: Minimum accepted CNV quality score.
    :type min_cnv_quality: float
    :param sample_calls: Mutable sample-to-call summary populated during cohort export.
    :type sample_calls: dict

    :returns: None.
    :rtype: None
    """
    with open(output_path, "w", encoding="utf-8") as output_handle:
        output_handle.write("sample\tchr\tstart\tend\tinfo\n")
        for sample in sample_list:
            if sample.analyzable == "False":
                continue
            for line, fields, cnv_quality in read_good_calls(sample.calls_bed, min_cnv_quality):
                output_handle.write(f"{sample.name}\t{line}\n")
                info_dict = parse_info_field(fields[3])
                sample_calls[sample.name].append({
                    "chr": fields[0],
                    "start": fields[1],
                    "end": fields[2],
                    "svtype": info_dict.get("SVTYPE", "NA"),
                    "cn": info_dict.get("CN", "NA"),
                    "log2ratio": info_dict.get("LOG2RATIO", "NA"),
                    "cnv_quality": cnv_quality,
                })


ALL_CALLS_COLUMNS = ["sample", "chr", "start", "end", "info"]


def export_all_calls(sample_list, analysis_dict):
    """
    Write the cohort table of calls (<output_name>.all.calls.bed) and print, per sample,
    the calls with CNV_QUALITY at or above --min_cnv_quality.

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: None.
    :rtype: None
    :raises RuntimeError: Final cohort call table failed validation.
    """
    min_cnv_quality = float(analysis_dict.get("min_cnv_quality", 0.5))
    all_calls_name = f'{analysis_dict["output_name"]}.all.calls.bed'
    all_calls_bed = str(Path(analysis_dict["output_dir"]) / all_calls_name)
    sample_calls = defaultdict(list)

    def format_value(value):
        """
        Value with 4 decimals when it is a number, else as text.

        :param value: Value to inspect, convert or format.
        :type value: object

        :returns: Value with 4 decimals when it is a number, else as text.
        :rtype: str
        """
        number = float_or_none(value)
        if number is None:
            return str(value)
        return f"{number:.4f}"

    # Written under a temporary name; it replaces the final file only if valid
    with atomic_output_path(all_calls_bed) as temporary_calls_bed:
        write_all_calls(temporary_calls_bed, sample_list, min_cnv_quality, sample_calls)
        table_is_valid = validate_delimited_file(
            temporary_calls_bed,
            required_columns=ALL_CALLS_COLUMNS,
            min_columns=len(ALL_CALLS_COLUMNS),
            min_data_rows=0,
        )
        if not table_is_valid:
            raise RuntimeError("Final cohort call table failed validation")

    update_stage_manifest(
        analysis_dict["output_dir"],
        "final_cohort_calls",
        [all_calls_bed],
    )

    msg = f" INFO: Final call summary (CNV_QUALITY >= {min_cnv_quality:.1f})"
    print(msg)
    total_calls = 0
    for sample in sample_list:
        if sample.analyzable == "False":
            continue
        calls = sample_calls.get(sample.name, [])
        n_calls = len(calls)
        if n_calls == 0:
            continue
        total_calls += n_calls
        msg = f" INFO: {sample.name}\t{n_calls} calls"
        print(msg)
        for call in calls:
            msg = (
                f" INFO: {call['chr']}:{call['start']}-{call['end']} "
                f"SVTYPE={call['svtype']} "
                f"CN={call['cn']} "
                f"LOG2RATIO={format_value(call['log2ratio'])} "
                f"CNV_QUALITY={call['cnv_quality']:.4f}"
            )
            print(msg)
    if total_calls == 0:
        msg = " INFO: No calls passed the CNV_QUALITY threshold"
        print(msg)
    msg = f" INFO: Total calls\t{total_calls}"
    print(msg)


def scaled_noise(value, low, high):
    """
    Scale a metric into [0,1], where 0 is low-noise and 1 is high-noise.

    :param value: Value to inspect, convert or format.
    :type value: object
    :param low: Boundary of the scaling or classification interval, as described above.
    :type low: float
    :param high: Boundary of the scaling or classification interval, as described above.
    :type high: float

    :returns: Scale a metric into [0,1], where 0 is low-noise and 1 is high-noise.
    :rtype: float
    """
    v = float_or_none(value)
    if v is None:
        return 1.0
    if not np.isfinite(v):
        return 1.0
    if high <= low:
        if v > low:
            return 1.0
        else:
            return 0.0
    return clamp01((v - low) / (high - low))


def low_is_good_quality(value, good, poor, default=0.5):
    """
    Scale a non-negative dispersion metric to quality in [0, 1].

    :param value: Value to inspect, convert or format.
    :type value: object
    :param good: Boundary of the scaling or classification interval, as described above.
    :type good: float
    :param poor: Boundary of the scaling or classification interval, as described above.
    :type poor: float
    :param default: Fallback value when an input is absent or unusable. Defaults to ``0.5``.
    :type default: float

    :returns: Scale a non-negative dispersion metric to quality in [0, 1].
    :rtype: float
    """
    metric = float_or_none(value)
    if metric is None:
        return default
    if not np.isfinite(metric) or metric < 0:
        return default
    return 1.0 - scaled_noise(metric, good, poor)


def reference_quality_score(raw_correlation):
    """
    Scale raw Spearman correlation to a bounded reference-quality value.

    :param raw_correlation: Raw sample/reference correlation used in quality scoring.
    :type raw_correlation: float

    :returns: Scale raw Spearman correlation to a bounded reference-quality value.
    :rtype: float
    """
    correlation = float_or_none(raw_correlation)
    if correlation is None:
        return 0.5
    if not np.isfinite(correlation):
        return 0.5
    return clamp01((correlation - 0.80) / (0.98 - 0.80))


def compute_sample_quality(log2_mad, pct_calls, raw_correlation):
    """
    Combine sample-level evidence once into an uncalibrated [0, 1] score.

    :param log2_mad: Sample-wide spread of normalized log2 depth ratios.
    :type log2_mad: float
    :param pct_calls: Percentage of targets represented by candidate calls.
    :type pct_calls: float
    :param raw_correlation: Raw sample/reference correlation used in quality scoring.
    :type raw_correlation: float

    :returns: Combine sample-level evidence once into an uncalibrated [0, 1] score.
    :rtype: float
    """
    dispersion_quality = low_is_good_quality(log2_mad, 0.10, 0.35)
    call_burden_quality = low_is_good_quality(pct_calls, 0.8, 6.0)
    reference_quality = reference_quality_score(raw_correlation)
    return clamp01(
        0.45 * dispersion_quality
        + 0.25 * call_burden_quality
        + 0.30 * reference_quality
    )


def signal_fit_score(log2ratio, copy_number, tolerance, expected_cn=2):
    """
    Score agreement between observed log2 ratio and assigned copy number.

    :param log2ratio: Observed log2 case-to-reference depth ratio.
    :type log2ratio: float or numpy.ndarray
    :param copy_number: Biological copy number assigned to the variant.
    :type copy_number: int
    :param tolerance: Allowed deviation from the expected signal used in scoring.
    :type tolerance: float
    :param expected_cn: Expected biological copy number for the sample's genomic region.
        Defaults to ``2``.
    :type expected_cn: float

    :returns: Score agreement between observed log2 ratio and assigned copy number.
    :rtype: float
    """
    observed = float_or_none(log2ratio)
    copy_number = float_or_none(copy_number)
    if observed is None or copy_number is None:
        return 0.0
    if not np.isfinite(observed) or not np.isfinite(copy_number):
        return 0.0
    if copy_number <= 0:
        expected = -2.5
    else:
        expected = math.log2(copy_number / expected_cn)
    difference = abs(observed - expected)
    return 1.0 / (1.0 + (difference / tolerance) ** 2)


def posterior_quality(posterior):
    """
    HMM posterior clamped to [0, 1]; 0.5 when it is missing or not a number.

    :param posterior: Allele fraction, compatibility fraction or probability used by the
        calculation.
    :type posterior: float

    :returns: HMM posterior clamped to [0, 1]; 0.5 when it is missing or not a number.
    :rtype: float
    """
    value = float_or_none(posterior)
    if value is None:
        return 0.5
    if not np.isfinite(value):
        return 0.5
    return clamp01(value)


def roi_support_score(n_rois):
    """
    Smoothly reward multi-target support without forcing a perfect score.

    :param n_rois: Number of target regions supporting the call.
    :type n_rois: int

    :returns: Smoothly reward multi-target support without forcing a perfect score.
    :rtype: float
    """
    count = int_or_none(n_rois)
    if count is None:
        count = 1
    count = max(count, 1)
    return clamp01(1.0 - np.exp(-count / 3.0))


def kl_resolution_score(kl_divergence):
    """
    Convert KL divergence to a bounded [0, 1] score.

    :param kl_divergence: KL divergence measuring separation of reference and deletion depth
        distributions.
    :type kl_divergence: float

    :returns: Convert KL divergence to a bounded [0, 1] score.
    :rtype: float
    """
    if kl_divergence is None:
        return 0.5
    kl_value = float_or_none(kl_divergence)
    if kl_value is None:
        return 0.5
    if not np.isfinite(kl_value):
        return 0.5
    kl_value = max(0.0, kl_value)
    return min(1.0 - np.exp(-kl_value / 0.7), 1.0)


def single_exon_log2_snr_score(per_base_log2_snr):
    """
    Normalize per-base log2-ratio SNR score into [0,1].
    Accepts either a pre-normalized metric or a raw SNR value.

    :param per_base_log2_snr: Signal-to-noise ratio of the candidate's per-base log2 depth
        signal.
    :type per_base_log2_snr: float

    :returns: Normalize per-base log2-ratio SNR score into [0,1]. Accepts either a
        pre-normalized metric or a raw SNR value.
    :rtype: float
    """
    if per_base_log2_snr is None:
        return 0.5
    snr_val = float_or_none(per_base_log2_snr)
    if snr_val is None:
        return 0.5
    if not np.isfinite(snr_val):
        return 0.5
    if 0.0 <= snr_val <= 1.0:
        return snr_val
    snr_val = max(0.0, snr_val)
    return min(1.0 - np.exp(-snr_val / 2.5), 1.0)


def score_single_exon(
    svtype,
    posterior_prob,
    sampleStd,
    pctCalls,
    corr,
    log2ratio,
    control_cv,
    cn,
    nRois,
    kl_divergence=None,
    per_base_log2_snr=None,
    per_base_state_prob=None,
    return_components=False,
    expected_cn=2,
):
    """
    Return an uncalibrated single-exon CNV quality score in [0, 1].

    :param svtype: Variant direction, usually DEL or DUP.
    :type svtype: str
    :param posterior_prob: Allele fraction, compatibility fraction or probability used by
        the calculation.
    :type posterior_prob: float
    :param sampleStd: Sample-wide spread of normalized log2 depth ratios.
    :type sampleStd: float
    :param pctCalls: Percentage of targets represented by candidate calls.
    :type pctCalls: float
    :param corr: Raw sample/reference correlation used in quality scoring.
    :type corr: float
    :param log2ratio: Observed log2 case-to-reference depth ratio.
    :type log2ratio: float or numpy.ndarray
    :param control_cv: Reference coefficient of variation or within-event log2 spread.
    :type control_cv: float
    :param cn: Biological copy number assigned to the variant.
    :type cn: int
    :param nRois: Number of target regions supporting the call.
    :type nRois: int
    :param kl_divergence: KL divergence measuring separation of reference and deletion depth
        distributions. Defaults to ``None``.
    :type kl_divergence: float or None
    :param per_base_log2_snr: Signal-to-noise ratio of the candidate's per-base log2 depth
        signal. Defaults to ``None``.
    :type per_base_log2_snr: float or None
    :param per_base_state_prob: Per-base probability supporting the assigned copy number.
        Defaults to ``None``.
    :type per_base_state_prob: float or None
    :param return_components: Return named quality components instead of only the combined
        score. Defaults to ``False``.
    :type return_components: bool
    :param expected_cn: Expected biological copy number for the sample's genomic region.
        Defaults to ``2``.
    :type expected_cn: float

    :returns: Combined quality score, or a dictionary of named quality components when
        requested.
    :rtype: float or dict[str, float]
    """
    signal_fit = signal_fit_score(log2ratio, cn, tolerance=0.25, expected_cn=expected_cn)
    hmm_posterior = posterior_quality(posterior_prob)
    control_dispersion = low_is_good_quality(
        control_cv,
        good=0.05,
        poor=0.25,
    )
    sample_quality = compute_sample_quality(sampleStd, pctCalls, corr)
    per_base_support = clamp01(
        0.50 * posterior_quality(per_base_state_prob)
        + 0.25 * kl_resolution_score(kl_divergence)
        + 0.25 * single_exon_log2_snr_score(per_base_log2_snr)
    )
    quality = clamp01(
        0.32 * signal_fit
        + 0.20 * hmm_posterior
        + 0.23 * per_base_support
        + 0.15 * control_dispersion
        + 0.10 * sample_quality
    )
    components = {
        "CNV_QUALITY": quality,
        "HMM_POSTERIOR": hmm_posterior,
        "SIGNAL_FIT": signal_fit,
        "DISPERSION_SCORE": control_dispersion,
        "SAMPLE_QUALITY": sample_quality,
        "ROI_SUPPORT": roi_support_score(nRois),
        "PERBASE_SUPPORT": per_base_support,
    }
    if return_components:
        return components
    else:
        return quality


def score_multiple_exon(
    svtype,
    posterior_prob,
    sampleStd,
    pctCalls,
    corr,
    log2ratio,
    event_std,
    cn,
    nRois,
    return_components=False,
    expected_cn=2,
):
    """
    Return an uncalibrated multi-exon CNV quality score in [0, 1].

    :param svtype: Variant direction, usually DEL or DUP.
    :type svtype: str
    :param posterior_prob: Allele fraction, compatibility fraction or probability used by
        the calculation.
    :type posterior_prob: float
    :param sampleStd: Sample-wide spread of normalized log2 depth ratios.
    :type sampleStd: float
    :param pctCalls: Percentage of targets represented by candidate calls.
    :type pctCalls: float
    :param corr: Raw sample/reference correlation used in quality scoring.
    :type corr: float
    :param log2ratio: Observed log2 case-to-reference depth ratio.
    :type log2ratio: float or numpy.ndarray
    :param event_std: Reference coefficient of variation or within-event log2 spread.
    :type event_std: float
    :param cn: Biological copy number assigned to the variant.
    :type cn: int
    :param nRois: Number of target regions supporting the call.
    :type nRois: int
    :param return_components: Return named quality components instead of only the combined
        score. Defaults to ``False``.
    :type return_components: bool
    :param expected_cn: Expected biological copy number for the sample's genomic region.
        Defaults to ``2``.
    :type expected_cn: float

    :returns: Combined quality score, or a dictionary of named quality components when
        requested.
    :rtype: float or dict[str, float]
    """
    signal_fit = signal_fit_score(log2ratio, cn, tolerance=0.35, expected_cn=expected_cn)
    hmm_posterior = posterior_quality(posterior_prob)
    event_dispersion = low_is_good_quality(
        event_std,
        good=0.05,
        poor=0.30,
    )
    sample_quality = compute_sample_quality(sampleStd, pctCalls, corr)
    roi_support = roi_support_score(nRois)
    quality = clamp01(
        0.30 * signal_fit
        + 0.25 * hmm_posterior
        + 0.20 * event_dispersion
        + 0.15 * roi_support
        + 0.10 * sample_quality
    )
    components = {
        "CNV_QUALITY": quality,
        "HMM_POSTERIOR": hmm_posterior,
        "SIGNAL_FIT": signal_fit,
        "DISPERSION_SCORE": event_dispersion,
        "SAMPLE_QUALITY": sample_quality,
        "ROI_SUPPORT": roi_support,
        "PERBASE_SUPPORT": None,
    }
    if return_components:
        return components
    else:
        return quality

#########################################
def get_total_lines_bed(input_bed):
    """
    Number of data lines in a BED file (comment and header lines are not counted).

    :param input_bed: Path to the BED intervals used by this operation.
    :type input_bed: str or pathlib.Path

    :returns: Number of data lines in a BED file (comment and header lines are not counted).
    :rtype: int
    """
    n_rois = 0
    with open(input_bed) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("#"):
                continue
            if line.startswith("chrom\tstart"):
                continue
            if line.startswith("chr\tstart"):
                continue
            n_rois+=1
    return n_rois

########################################################################
# Export final CNV calls with explicit quality components.
########################################################################

def read_target_posteriors(extended_segment_file):
    """
    HMM posteriors of every target, from the extended segment file (the
    posterior vector of each target is the JSON list in its last column).

    Returns chromosome -> {"starts", "ends", "posteriors"} as NumPy arrays, one
    row per target, or an empty dict when the file does not exist.

    :param extended_segment_file: Path to a segmentation output or per-target HMM table.
    :type extended_segment_file: str or pathlib.Path

    :returns: HMM posteriors of every target, from the extended segment file (the posterior
        vector of each target is the JSON list in its last column).
    :rtype: dict
    """
    targets = {}
    if not extended_segment_file or not os.path.isfile(extended_segment_file):
        return targets

    starts = defaultdict(list)
    ends = defaultdict(list)
    posteriors = defaultdict(list)
    with open(extended_segment_file) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            chromosome = fields[0]
            starts[chromosome].append(int(fields[1]))
            ends[chromosome].append(int(fields[2]))
            posteriors[chromosome].append(json.loads(fields[-1]))

    for chromosome in starts:
        targets[chromosome] = {
            "starts": np.asarray(starts[chromosome], dtype=int),
            "ends": np.asarray(ends[chromosome], dtype=int),
            "posteriors": np.asarray(posteriors[chromosome], dtype=float),
        }
    return targets


def direction_posterior(target_posteriors, chromosome, start, end, svtype, expected_copies):
    """
    Mean HMM probability, over the targets of a call, that the copy number
    changed in the call's direction: fewer copies than expected for a DEL,
    more for a DUP.

    The posterior of the assigned state alone (HMM_POSTERIOR) is low when the
    HMM hesitates between two copy numbers in the same direction (CN3 or CN4),
    although it is sure that copies were gained. Returns None when the call
    has no targets in ``target_posteriors``.

    :param target_posteriors: Chromosome-indexed coordinates and per-target HMM posterior
        vectors.
    :type target_posteriors: dict
    :param chromosome: Chromosome name, with or without the chr prefix where supported.
    :type chromosome: str
    :param start: Start coordinate of the genomic interval.
    :type start: int
    :param end: End coordinate of the genomic interval.
    :type end: int
    :param svtype: Variant direction, usually DEL or DUP.
    :type svtype: str
    :param expected_copies: Expected biological copy number for the sample's genomic region.
    :type expected_copies: float

    :returns: Mean HMM probability, over the targets of a call, that the copy number changed
        in the call's direction: fewer copies than expected for a DEL, more for a DUP.
    :rtype: float or None
    """
    targets = target_posteriors.get(chromosome)
    if targets is None:
        return None

    inside = (targets["starts"] >= start) & (targets["ends"] <= end)
    if not np.any(inside):
        return None
    call_posteriors = targets["posteriors"][inside]

    n_states = call_posteriors.shape[1]
    in_direction = np.zeros(n_states, dtype=bool)
    for state in range(n_states):
        copies = state_copy_number(state, expected_copies)
        if svtype == "DEL":
            in_direction[state] = copies < expected_copies
        else:
            in_direction[state] = copies > expected_copies

    probability_per_target = call_posteriors[:, in_direction].sum(axis=1)
    return float(np.mean(probability_per_target))


def export_cnv_calls_to_bed(sample_list, analysis_dict):
    """
    Join CNV calls and export a file with CNV_QUALITY and its components.
    For each sample, it reads the CNV calls bed file (sample.cnv_calls_bed), and for each call,
    CNV_SCORE is retained only as a compatibility alias of CNV_QUALITY.

    The expected input file is tab-separated with columns:
      [0] sample, [1] chr, [2] start, [3] end, [4] GC, [5] MAP, [6] ZSCORE, [7] NREGIONS, 
      [8] LOG2RATIO, [9] CN, [10] HMM_POSTERIOR, [11] auxiliary metrics,
      [12] SVTYPE, [13] CONTROL_CV, [14] EVENT_STD.

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: Join CNV calls and export a file with CNV_QUALITY and its components. For each
        sample, it reads the CNV calls bed file (sample.cnv_calls_bed), and for each call,
        CNV_SCORE is retained only as a compatibility alias of CNV_QUALITY.
    :rtype: list[Sample]
    """

    total_rois = get_total_lines_bed(analysis_dict["bed"])
    min_cnv_quality = float(analysis_dict.get("min_cnv_quality", 0.5))
    

    for sample in sample_list:
        if sample.analyzable == "False":
            continue

        total_calls = get_total_lines_bed(sample.cnv_calls_bed)

        pctCalls = 100*(total_calls/total_rois)
        sample_log2_mad = getattr(sample, "log2_mad", sample.std_log2_ratio)
        raw_reference_correlation = getattr(
            sample,
            "mean_raw_reference_correlation",
            (2.0 * float(sample.mean_correlation)) - 1.0,
        )

        # QUAL of the multi-exon calls comes from these (see direction_posterior)
        target_posteriors = read_target_posteriors(getattr(sample, "segment_extended_file", None))

        # Output file name
        target_name = f'{sample.name}.GRAPES2.cnv.bed'
        target = os.path.join(analysis_dict["output_dir"], sample.name, target_name)
        with open(target, "w") as g, open(sample.cnv_calls_bed) as f:
            for line in f:
                line = line.rstrip("\n")
                if line.startswith("chr\tstart"):
                    continue
                tmp = line.split("\t")
                # The last column is within-event log2-ratio standard deviation.
                event_std = float_or_none(tmp[-1])
                if event_std is None:
                    event_std = MAX_EVENT_LOG2_SD
                event_std = abs(event_std)
                if event_std >= MAX_EVENT_LOG2_SD:
                    if len(tmp) > 7 and tmp[7] == "1":
                        trace_update(sample, tmp[0], tmp[1], tmp[2], stage="quality",
                                     reason=f"event_sd>={MAX_EVENT_LOG2_SD}")
                    continue

                svtype = tmp[-3]
                region_str = tmp[3].replace(";", "_")
                gc_val = tmp[4]
                map_val = tmp[5]
                nRois = int(tmp[7])
                log2ratio = float(tmp[8])
                hmm_posterior = float(tmp[10])
                kl_divergence = None
                per_base_log2_snr = None
                per_base_state_prob = None
                if nRois == 1 and len(tmp) > 11:
                    aux_metric = tmp[11]
                    if "|" in aux_metric:
                        aux_parts = aux_metric.split("|")
                        if len(aux_parts) == 3:
                            probability_str, kl_str, snr_str = aux_parts
                            per_base_state_prob = float_or_none(probability_str)
                        else:
                            # Backward-compatible parsing of legacy KL|SNR files.
                            kl_str, snr_str = aux_parts[0:2]
                        kl_divergence = float_or_none(kl_str)
                        per_base_log2_snr = float_or_none(snr_str)
                    else:
                        kl_divergence = float_or_none(aux_metric)

                cn = float(tmp[9])
                baseline = expected_copy_number(tmp[0], int(tmp[1]), int(tmp[2]), getattr(sample, "gender", "Undefined"), analysis_dict.get("genome_version", "hg19"))
                if not np.isfinite(baseline) or baseline <= 0:
                    continue
                control_cv = float_or_none(tmp[-2])
                if control_cv is not None:
                    control_cv = abs(control_cv)

                if nRois > 1:
                    score_components = score_multiple_exon(
                        svtype,
                        hmm_posterior,
                        sample_log2_mad,
                        pctCalls,
                        raw_reference_correlation,
                        log2ratio,
                        event_std,
                        cn,
                        nRois,
                        return_components=True,
                        expected_cn=baseline,
                    )
                else:
                    score_components = score_single_exon(
                        svtype,
                        hmm_posterior,
                        sample_log2_mad,
                        pctCalls,
                        raw_reference_correlation,
                        log2ratio,
                        control_cv,
                        cn,
                        nRois,
                        kl_divergence=kl_divergence,
                        per_base_log2_snr=per_base_log2_snr,
                        per_base_state_prob=per_base_state_prob,
                        return_components=True,
                        expected_cn=baseline,
                    )
                cnv_quality = score_components["CNV_QUALITY"]
                if nRois == 1 and control_cv is not None:
                    reported_dispersion = control_cv
                else:
                    reported_dispersion = event_std

                if nRois == 1:
                    if cnv_quality < min_cnv_quality:
                        trace_stage = "quality"
                        trace_reason = f"CNV_QUALITY<{min_cnv_quality:g}"
                    else:
                        trace_stage = "reported"
                        trace_reason = ""
                    trace_update(
                        sample, tmp[0], tmp[1], tmp[2],
                        stage=trace_stage,
                        reason=trace_reason,
                        cnv_quality=round(cnv_quality, 4),
                    )
                if cnv_quality < min_cnv_quality:
                    continue

                # Prepare the INFO field
                perbase_support = "."
                if score_components["PERBASE_SUPPORT"] is not None:
                    perbase_support = round(score_components["PERBASE_SUPPORT"], 4)
                control_cv_value = "."
                if control_cv is not None:
                    control_cv_value = round(control_cv, 4)
                info = {
                    "SVTYPE": svtype,
                    "REGION": region_str,
                    "GC": gc_val,
                    "MAP": map_val,
                    "ZSCORE": tmp[6],
                    "CV": round(reported_dispersion, 4),
                    "NREGIONS": tmp[7],
                    "LOG2RATIO": tmp[8],
                    "CN": tmp[9],
                    "HMM_POSTERIOR": round(
                        score_components["HMM_POSTERIOR"], 4
                    ),
                    "SIGNAL_FIT": round(score_components["SIGNAL_FIT"], 4),
                    "DISPERSION_SCORE": round(
                        score_components["DISPERSION_SCORE"], 4
                    ),
                    "SAMPLE_QUALITY": round(
                        score_components["SAMPLE_QUALITY"], 4
                    ),
                    "ROI_SUPPORT": round(score_components["ROI_SUPPORT"], 4),
                    "PERBASE_SUPPORT": perbase_support,
                    "EVENT_STD": round(event_std, 4),
                    "CONTROL_CV": control_cv_value,
                    # CNV_SCORE is retained as a backward-compatible alias.
                    "CNV_QUALITY": round(cnv_quality, 4),
                    "CNV_SCORE": round(cnv_quality, 4),
                }
                if nRois > 1:
                    change_posterior = direction_posterior(
                        target_posteriors, tmp[0], int(tmp[1]), int(tmp[2]), svtype, baseline
                    )
                    if change_posterior is not None:
                        info["CN_POSTERIOR"] = round(change_posterior, 6)
                if nRois == 1:
                    evidence = (getattr(sample, "single_exon_evidence", None) or {}).get(
                        (tmp[0], int(tmp[1]), int(tmp[2]))
                    )
                    if evidence:
                        info["TARGET_Z"] = evidence["target_z"]
                        info["TARGET_SD"] = evidence["target_sd"]
                        info["TARGET_REFS"] = evidence["n_refs"]
                        info["CN_POSTERIOR"] = evidence["cn_posterior"]
                        if evidence.get("se_score") is not None:
                            info["SE_SCORE"] = round(evidence["se_score"], 4)
                        info["RECURRENCE"] = evidence["recurrence"]
                        info["RECURRENT"] = int(evidence["recurrent"])
                info_items = []
                for key, value in info.items():
                    info_items.append(f"{key}={value}")
                info_text = ";".join(info_items)
                info_str = f"IMPRECISE;{info_text}"
               
                coordinates = "\t".join([tmp[0], tmp[1], tmp[2]])
                g.write(f"{coordinates}\t{info_str}\n")
    return sample_list


def calculate_z_score(case_coverage, background_coverage_list):
    # cnv_case is the log2 ratio for the CNV in your case sample (a single value)
    # cnv_background is a list/array of log2 ratios for the CNV in your background samples

    """
    Z-score of a case value against the median and SD of the background values.
    A zero case value or SD is replaced by 0.01, so the result is always finite.

    :param case_coverage: Observed per-base coverage values for the candidate exon.
    :type case_coverage: array-like
    :param background_coverage_list: Reference observations used to estimate background
        location and spread.
    :type background_coverage_list: array-like

    :returns: Z-score of a case value against the median and SD of the background values. A
        zero case value or SD is replaced by 0.01, so the result is always finite.
    :rtype: float
    """
    mean_background = np.median(background_coverage_list)
    std_dev_background = np.std(background_coverage_list)

    if case_coverage == 0:
        case_coverage = 0.01

    if std_dev_background == 0:
        std_dev_background = 0.01

    z_score = (case_coverage - mean_background) / std_dev_background

    return z_score


def compute_exon_cv(coverage_array):
    """
    Compute the coefficient of variation (CV) for an array of per-base coverage values.

    :param coverage_array: Observed per-base coverage values for the candidate exon.
    :type coverage_array: array-like

    :returns: Computed the coefficient of variation (CV) for an array of per-base coverage
        values.
    :rtype: float
    """
    mean_cov = np.mean(coverage_array)
    std_cov = np.std(coverage_array)
    if mean_cov == 0:
        return 0
    return std_cov / mean_cov


def kl_gaussian(mu1, sigma1, mu2, sigma2, epsilon=1e-10):
    """
    Compute the KL divergence between two univariate Gaussians:
         N(mu1, sigma1^2) and N(mu2, sigma2^2).

    :param mu1: Mean of the first or second Gaussian distribution.
    :type mu1: float
    :param sigma1: Standard deviation of the first or second Gaussian distribution.
    :type sigma1: float
    :param mu2: Mean of the first or second Gaussian distribution.
    :type mu2: float
    :param sigma2: Standard deviation of the first or second Gaussian distribution.
    :type sigma2: float
    :param epsilon: Small positive value guarding invalid or zero distribution parameters.
        Defaults to ``1e-10``.
    :type epsilon: float

    :returns: Computed the KL divergence between two univariate Gaussians: N(mu1, sigma1^2)
        and N(mu2, sigma2^2).
    :rtype: float
    """
    return np.log((sigma2+epsilon)/(sigma1+epsilon)) + (sigma1**2 + (mu1 - mu2)**2)/(2*(sigma2**2+epsilon)) - 0.5

MIN_SINGLE_EXON_REFERENCES = 3
PERBASE_MIN_ZSCORE = 2.5            # per-base case signal vs pooled reference per-base ratios
PERBASE_MAX_REFERENCE_SD = 0.25     # log2 SD of the references' exon-level values
PERBASE_INFORMATIVE_FRACTION = 0.25  # bases with reference depth >= this x target median


def exon_reference_spread(case_coverage, ref_rows):
    """
    Exon-level reference spread for the per-base confirmation.

    Each reference is summarized over the exon's informative bases (median of
    its log2 against the median of the other references, which removes the
    shared coverage shape), and the spread is 1.4826 x MAD across references.
    Bases are correlated (reads span most of a target), so they are summarized
    per sample rather than pooled as independent observations. Also returns
    the median per-base reference CV (reported as CONTROL_CV) and the
    fraction of informative bases.

    :param case_coverage: Observed per-base coverage values for the candidate exon.
    :type case_coverage: array-like
    :param ref_rows: Reference coverage at each candidate base, in fixed reference-column
        order.
    :type ref_rows: array-like

    :returns: Exon-level reference spread for the per-base confirmation.
    :rtype: dict
    """
    refs = np.asarray(ref_rows, dtype=float)
    out = {"ref_sd": np.inf, "control_cv": 1.0, "frac_informative": 0.0}
    if refs.ndim != 2 or refs.shape[1] < 3 or refs.shape[0] == 0:
        return out
    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        median = np.nanmedian(refs, axis=1)
        typical = np.nanmedian(median)
        informative = np.isfinite(median) & (median > 0) & (median >= PERBASE_INFORMATIVE_FRACTION * typical)
        out["frac_informative"] = float(informative.mean())
        if not informative.any():
            return out
        block = refs[informative]
        levels = []
        for j in range(block.shape[1]):
            others = np.nanmedian(np.delete(block, j, axis=1), axis=1)
            ratio = np.log2(np.maximum(block[:, j], 1e-3) / np.maximum(others, 1e-3))
            levels.append(np.nanmedian(ratio))
        levels = np.asarray(levels)
        levels = levels[np.isfinite(levels)]
        if len(levels) >= 3:
            out["ref_sd"] = float(1.4826 * np.median(np.abs(levels - np.median(levels))))
        cv = np.nanstd(block, axis=1) / median[informative]
        if np.isfinite(cv).any():
            out["control_cv"] = float(np.nanmedian(cv))
        else:
            out["control_cv"] = 1.0
    return out


def single_exon_coverage_overlaps(candidates, coverage):
    """
    For every single-exon candidate, the per-base coverage rows inside it, as
    lines "<candidate fields>   <coverage fields>" (as bedtools intersect -wa -wb
    would give). ``coverage`` is the bgzipped, tabix-indexed per-base table:
    only the candidates' regions are read.

    :param candidates: Candidate-call BED files whose intervals select coverage rows.
    :type candidates: str or sequence[str]
    :param coverage: Per-base coverage table, indexed when random access is required.
    :type coverage: str or pathlib.Path

    :yields: For every single-exon candidate, the per-base coverage rows inside it, as lines
        "<candidate fields> <coverage fields>" (as bedtools intersect -wa -wb would give).
        ``coverage`` is the bgzipped, tabix-indexed per-base table: only the candidates'
        regions are read.
    :rtype: iterator[str]
    """
    if os.path.getsize(candidates) == 0:
        return
    coverage_table = pysam.TabixFile(coverage)
    contigs = set(coverage_table.contigs)
    with open(candidates) as candidate_handle:
        for candidate_line in candidate_handle:
            candidate_line = candidate_line.rstrip("\n")
            if not candidate_line:
                continue
            fields = candidate_line.split("\t")
            chromosome = fields[0]
            if chromosome not in contigs:
                continue
            for coverage_row in coverage_table.fetch(chromosome, int(fields[1]), int(fields[2])):
                yield f"{candidate_line}\t{coverage_row}\n"
    coverage_table.close()


def accept_target_level_calls(sample, status):
    """
    Write target-level single-exon calls as final (no per-base step).

    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample
    :param status: Stage status or explanation recorded in the analysis diagnostics.
    :type status: str

    :returns: None.
    :rtype: None
    """
    evidence = getattr(sample, "single_exon_evidence", None) or {}
    with open(sample.raw_single_exon_calls) as raw, open(sample.filtered_single_exon_calls, "w") as out:
        for line in raw:
            tmp = line.rstrip("\n").split("\t")
            if len(tmp) < 13:
                continue
            key = (tmp[0], int(tmp[1]), int(tmp[2]))
            cv = evidence.get(key, {}).get("target_cv", ".")
            line = "\t".join(tmp[:13] + [str(cv)])
            out.write(f"{line}\n")
            trace_update(sample, *key, stage="accepted", reason=status)
    sample.analysis_json["single_exon_cnv"] = status


def candidate_intervals(candidate_files):
    """
    Single-exon candidates of one or more candidate files as chromosome ->
    (sorted starts, their ends, largest end so far), for
    target_rows_reach_candidate.

    :param candidate_files: Candidate-call BED files whose intervals select coverage rows.
    :type candidate_files: str or sequence[str]

    :returns: Single-exon candidates of one or more candidate files as chromosome -> (sorted
        starts, their ends, largest end so far), for target_rows_reach_candidate.
    :rtype: dict
    """
    intervals = defaultdict(list)
    for candidates_file in candidate_files:
        with open(candidates_file) as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 3:
                    continue
                intervals[fields[0]].append((int(fields[1]), int(fields[2])))

    sorted_intervals = {}
    for chromosome, pairs in intervals.items():
        pairs.sort()
        starts = []
        ends = []
        # Largest end among this candidate and the ones before it
        max_ends = []
        max_end = None
        for start, end in pairs:
            starts.append(start)
            ends.append(end)
            if max_end is None or end > max_end:
                max_end = end
            max_ends.append(max_end)
        sorted_intervals[chromosome] = (starts, ends, max_ends)
    return sorted_intervals


def target_rows_reach_candidate(intervals, chromosome, start, end):
    """
    True when a per-base row of the target overlaps a candidate. TargetDepth
    writes one row for every base from ``start`` to ``end`` inclusive, so a
    target that ends where a candidate starts has a row inside it.

    :param intervals: Intervals indexed by chromosome or kept in genomic order.
    :type intervals: dict or sequence[tuple]
    :param chromosome: Chromosome name, with or without the chr prefix where supported.
    :type chromosome: str
    :param start: Start coordinate of the genomic interval.
    :type start: int
    :param end: End coordinate of the genomic interval.
    :type end: int

    :returns: True when a per-base row of the target overlaps a candidate. TargetDepth
        writes one row for every base from ``start`` to ``end`` inclusive, so a target that
        ends where a candidate starts has a row inside it.
    :rtype: bool
    """
    if chromosome not in intervals:
        return False
    starts, ends, max_ends = intervals[chromosome]
    # Candidates that start at or before the target's last row
    last = bisect_right(starts, end) - 1
    for i in range(last, -1, -1):
        # No candidate up to i ends after the target's first row
        if max_ends[i] <= start:
            return False
        if ends[i] > start:
            return True
    return False


def candidate_targets(ready_bed, candidate_files):
    """
    Fields of the lines of ``ready_bed`` whose per-base rows overlap a
    candidate of ``candidate_files``, in their original order.

    :param ready_bed: Path to the BED intervals used by this operation.
    :type ready_bed: str or pathlib.Path
    :param candidate_files: Candidate-call BED files whose intervals select coverage rows.
    :type candidate_files: str or sequence[str]

    :returns: Fields of the lines of ``ready_bed`` whose per-base rows overlap a candidate
        of ``candidate_files``, in their original order.
    :rtype: list
    """
    intervals = candidate_intervals(candidate_files)
    targets = []
    with open(ready_bed) as source:
        for line in source:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            if target_rows_reach_candidate(intervals, fields[0], int(fields[1]), int(fields[2])):
                targets.append(fields)
    return targets


def per_base_sample_names(sample, bams):
    """
    The sample, then the references whose per-base depth its single-exon
    confirmation uses: in-run samples with a BAM, among its first references.

    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample
    :param bams: Sample identifiers mapped to alignment paths.
    :type bams: dict[str, str]

    :returns: The sample, then the references whose per-base depth its single-exon
        confirmation uses: in-run samples with a BAM, among its first references.
    :rtype: list
    """
    sample_names = [sample.name]
    for idx, s in enumerate(sample.references):
        if s[0] == sample.name:
            continue
        if idx > 10:
            break
        if s[0] not in bams:
            # Panel references have no per-base coverage in this run.
            continue
        sample_names.append(s[0])
    return sample_names


def run_target_depth_per_base(bams_by_name, reference, targets_bed, output_dir, threads):
    """
    TargetDepth -d of every BAM over ``targets_bed``, ``threads`` BAMs at a
    time. Returns {sample name: per-base coverage file}.

    :param bams_by_name: Sample identifiers mapped to their alignment paths.
    :type bams_by_name: dict[str, str]
    :param reference: Indexed reference FASTA matching the alignments and selected genome
        build.
    :type reference: str or pathlib.Path
    :param targets_bed: Path to the BED intervals used by this operation.
    :type targets_bed: str or pathlib.Path
    :param output_dir: Directory containing the operation's inputs or outputs.
    :type output_dir: str or pathlib.Path
    :param threads: Maximum number of concurrent workers or external threads.
    :type threads: int

    :returns: TargetDepth -d of every BAM over ``targets_bed``, ``threads`` BAMs at a time.
        Returns {sample name: per-base coverage file}.
    :rtype: dict
    :raises RuntimeError: TargetDepth per-base depth failed for ``name``.
    """
    names = list(bams_by_name)
    coverage_files = {}
    for batch_start in range(0, len(names), threads):
        running = []
        for name in names[batch_start:batch_start + threads]:
            sample_dir = os.path.join(output_dir, name)
            os.makedirs(sample_dir)
            command = [
                str(TARGET_DEPTH_PROGRAM),
                "-i", bams_by_name[name],
                "-d",
                "-g", reference,
                "-b", targets_bed,
                "-o", sample_dir,
            ]
            running.append((name, subprocess.Popen(command, stdout=subprocess.DEVNULL)))
            coverage_name = f"{os.path.basename(bams_by_name[name])}_coverage.bed"
            coverage_files[name] = os.path.join(sample_dir, coverage_name)
        for name, process in running:
            if process.wait() != 0:
                raise RuntimeError(f"TargetDepth per-base depth failed for {name}")
    return coverage_files


def read_per_base_coverage(coverage_file):
    """
    Columns of a TargetDepth per-base file over an indexed BED: (target
    index, position, GC text, mappability text, depth) as arrays.

    :param coverage_file: TargetDepth per-base output with coordinate and depth columns.
    :type coverage_file: str or pathlib.Path

    :returns: Columns of a TargetDepth per-base file over an indexed BED: (target index,
        position, GC text, mappability text, depth) as arrays.
    :rtype: pandas.DataFrame
    """
    table = pd.read_csv(
        coverage_file, sep="\t", header=None,
        names=["chr", "position", "next_position", "target", "gc", "map", "depth"],
        dtype={"chr": str, "position": np.int64, "next_position": np.int64, "target": np.int64,
               "gc": str, "map": str, "depth": np.int64},
        keep_default_na=False,
    )
    return table[["target", "position", "gc", "map", "depth"]]


def shared_candidate_depth(samples_with_names, bams, analysis_dict):
    """
    Per-base depth of the targets around every sample's single-exon
    candidates, read once per BAM and shared by all samples.

    ``samples_with_names`` lists (sample, names whose depth it needs). Each
    BAM is read once over the union of the targets of all samples, instead of
    once for every sample that uses it as a reference. The BED given to
    TargetDepth names each target by its index in the union, so the
    per-base text stays short; the real target names are put back when each
    sample's table is written.

    :param samples_with_names: Samples paired with the ordered names of case and reference
        BAMs they require.
    :type samples_with_names: sequence[tuple]
    :param bams: Sample identifiers mapped to alignment paths.
    :type bams: dict[str, str]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: Per-base depth of the targets around every sample's single-exon candidates,
        read once per BAM and shared by all samples.
    :rtype: dict
    :raises RuntimeError: Per-base rows of ``name`` differ from the other samples.
    """
    candidate_files = []
    needed_names = []
    for sample, sample_names in samples_with_names:
        candidate_files.append(sample.raw_single_exon_calls)
        for name in sample_names:
            if name not in needed_names:
                needed_names.append(name)
    targets = candidate_targets(analysis_dict["ready_bed"], candidate_files)
    shared = {"targets": targets, "rows": None, "depth": {}}
    if not targets:
        return shared

    bams_by_name = {}
    for name in needed_names:
        bams_by_name[name] = bams[name]
    with tempfile.TemporaryDirectory(prefix=".per-base-", dir=analysis_dict["output_dir"]) as depth_dir:
        targets_bed = os.path.join(depth_dir, "candidate.targets.bed")
        with open(targets_bed, "w") as out:
            for index, fields in enumerate(targets):
                indexed_fields = list(fields)
                indexed_fields[3] = str(index)
                indexed_line = "\t".join(indexed_fields)
                out.write(f"{indexed_line}\n")
        threads = int(analysis_dict.get("threads", 1) or 1)
        coverage_files = run_target_depth_per_base(
            bams_by_name, analysis_dict["reference"], targets_bed, depth_dir, threads
        )
        for name in needed_names:
            table = read_per_base_coverage(coverage_files[name])
            # Every BAM gives the same rows, in the same order (same BED)
            if shared["rows"] is None:
                shared["rows"] = table[["target", "position", "gc", "map"]]
            elif len(table) != len(shared["rows"]):
                raise RuntimeError(f"Per-base rows of {name} differ from the other samples")
            shared["depth"][name] = table["depth"].to_numpy()
    return shared


def write_candidate_per_base_table(sample, sample_names, shared, divisors):
    """
    Normalized per-base depth of the targets around ``sample``'s single-exon
    candidates, for ``sample_names`` (the sample, then its in-run references),
    bgzipped and tabix-indexed. Returns its path, or None without candidates.

    The rows and values are the ones the run-wide per-base table used to hold
    (TargetDepth -d rows divided by the sample's mean autosomal coverage), but
    only for these targets, so exomes need minutes instead of a table of
    several GB per sample.

    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample
    :param sample_names: Sample identifiers in the order of the associated matrix columns.
    :type sample_names: sequence[str]
    :param shared: Per-BAM candidate depth extracted once and reused by samples.
    :type shared: dict
    :param divisors: Sample identifiers mapped to mean autosomal coverage scales.
    :type divisors: dict[str, float]

    :returns: Normalized per-base depth of the targets around ``sample``'s single-exon
        candidates, for ``sample_names`` (the sample, then its in-run references), bgzipped
        and tabix-indexed. Returns its path, or None without candidates.
    :rtype: str or None
    """
    targets = shared["targets"]
    rows = shared["rows"]
    if rows is None:
        return None
    intervals = candidate_intervals([sample.raw_single_exon_calls])
    sample_targets = []
    for index, fields in enumerate(targets):
        if target_rows_reach_candidate(intervals, fields[0], int(fields[1]), int(fields[2])):
            sample_targets.append(index)
    if not sample_targets:
        return None

    table_name = f"{sample.name}.candidate.per.base.bed.gz"
    table_path = str(work_folder(sample) / table_name)
    plain_path = table_path.removesuffix(".gz")
    row_indices = np.flatnonzero(np.isin(rows["target"].to_numpy(), sample_targets))
    row_targets = rows["target"].to_numpy()
    row_positions = rows["position"].to_numpy()
    row_gc = rows["gc"].to_numpy()
    row_map = rows["map"].to_numpy()

    header_fields = list(PER_BASE_ANNOTATION_COLUMNS)
    header_fields.extend(sample_names)
    header = "\t".join(header_fields)
    with open(plain_path, "w") as out:
        out.write(f"{header}\n")
        for row in row_indices:
            fields = targets[row_targets[row]]
            position = row_positions[row]
            values = []
            for name in sample_names:
                values.append(normalized_per_base_value(int(shared["depth"][name][row]), divisors[name]))
            values_text = "\t".join(values)
            out.write(
                f"{fields[0]}\t{position}\t{position + 1}\t{fields[3]}\t"
                f"{row_gc[row]}\t{row_map[row]}\t{values_text}\n"
            )
    compress_and_index_bed(plain_path, table_path)
    return table_path


def filter_single_exon_cnv(sample_list, upper_del_threshold, dup_threshold, analysis_dict):
    """
    Filter single-exon CNVs using a Gaussian-based likelihood model and include a KL divergence measure.
    We compute the KL divergence between the heterozygous deletion state (effective ratio = 0.5)
    and the diploid state (effective ratio = 1.0) as a proxy for target resolution.

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param upper_del_threshold: Largest log2 depth ratio accepted as a deletion.
    :type upper_del_threshold: float
    :param dup_threshold: Smallest log2 depth ratio accepted as a duplication.
    :type dup_threshold: float
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: Filter single-exon CNVs using a Gaussian-based likelihood model and include a
        KL divergence measure. We compute the KL divergence between the heterozygous
        deletion state (effective ratio = 0.5) and the diploid state (effective ratio = 1.0)
        as a proxy for target resolution.
    :rtype: list[Sample]
    """
    divisors = analysis_dict.get("per_base_divisors")
    if not divisors:
        for sample in sample_list:
            if sample.analyzable == "False":
                continue
            accept_target_level_calls(sample, "target_level")
        return sample_list

    # In-run samples whose BAM gives per-base depth (panel samples have none)
    bams = {}
    for run_sample in sample_list:
        if getattr(run_sample, "bam", None) and run_sample.name in divisors:
            bams[run_sample.name] = run_sample.bam

    # Samples with enough in-run references for the per-base check: their
    # candidates' per-base depth is read once per BAM for all of them
    per_base_names = {}
    samples_with_names = []
    for run_sample in sample_list:
        if run_sample.analyzable == "False":
            continue
        sample_names = per_base_sample_names(run_sample, bams)
        per_base_names[run_sample.name] = sample_names
        if len(sample_names) - 1 >= MIN_SINGLE_EXON_REFERENCES:
            samples_with_names.append((run_sample, sample_names))
    shared_depth = shared_candidate_depth(samples_with_names, bams, analysis_dict)

    reference_sexes = run_reference_sexes(sample_list, analysis_dict)
    build = analysis_dict.get("genome_version", "hg19")
    for sample in sample_list:
        if sample.analyzable == "False":
            continue
        msg = f" INFO: Calling single-exon CNVs on sample {sample.name}"
        print(msg)
        
        filtered_file = os.path.join(work_folder(sample), f"{sample.name}.filtered.single.exon.calls.bed")
        sample.add("filtered_single_exon_calls", filtered_file)
        o = open(filtered_file, "w")
        
        candidate_cnvs = {}
        sample_names = per_base_names[sample.name]
        same_sex_perbase_terms = []
        for name in sample_names[1:]:
            same_sex_perbase_terms.append(reference_sexes.get(name) == getattr(sample, "gender", "Undefined"))
        same_sex_perbase = sum(same_sex_perbase_terms) >= 3
        columns_list = ["chr", "start", "end", "info"]
        columns_list.extend(sample_names)

        # Single-exon confirmation needs per-base coverage, which only in-run
        # samples have (reference-panel samples store target-level depth).
        n_per_base_refs = len(sample_names) - 1
        if n_per_base_refs < MIN_SINGLE_EXON_REFERENCES:
            msg = (
                f" INFO: {sample.name} has {n_per_base_refs} in-run reference(s) with per-base coverage "
                f"({MIN_SINGLE_EXON_REFERENCES} needed; reference-panel samples have none): single-exon "
                "calls rely on the target-level test only"
            )
            logging.info(msg)
            o.close()
            accept_target_level_calls(sample, "target_level")
            continue
        sample.analysis_json["single_exon_cnv"] = "target_level+per_base"

        # Per-base depth of the targets around the candidates only
        candidate_table = write_candidate_per_base_table(sample, sample_names, shared_depth, divisors)
        header_dict = {}
        c = []
        if candidate_table is not None:
            with open_text(candidate_table) as table_handle:
                header_fields = table_handle.readline().rstrip("\n").lstrip("#").split("\t")
            for i in range(len(PER_BASE_ANNOTATION_COLUMNS), len(header_fields)):
                header_dict[header_fields[i]] = i
                header_dict[i] = header_fields[i]
            c = single_exon_coverage_overlaps(sample.raw_single_exon_calls, candidate_table)
        # Every candidate is rejected unless the per-base step accepts it
        with open(sample.raw_single_exon_calls) as raw:
            for raw_line in raw:
                fields = raw_line.split("\t")
                if len(fields) >= 13:
                    trace_update(sample, fields[0], fields[1], fields[2],
                                 stage="per_base", reason="no_perbase_coverage")
        
        for line in iter(c):
            line = str(line).rstrip()
            tmp_line = line.split("\t")
            cnv_call = "\t".join(tmp_line[0:12])
            if cnv_call not in candidate_cnvs:
                candidate_cnvs[cnv_call] = {
                    "cnvtype": tmp_line[12],
                    "list_rows": [],
                    "case_coverage": [],
                    "controls_coverage": [],
                    "case_ratios": [],
                    "case_log2_ratios": [],
                    "control_ratios": [],
                    "case_median_ratio": "",
                    "ref_rows": [],
                }
            # Extract case coverage.
            case_coverage = float(tmp_line[header_dict[sample.name] + 13])
            candidate_cnvs[cnv_call]["case_coverage"].append(case_coverage)
            
            samples_cov_dict = {}
            background_cov_list = []
            for idx, s in enumerate(sample.references):
                if "baseline" in s[0]:
                    continue
                if s[0] == sample.name:
                    continue
                if idx > 10:
                    break
                if s[0] not in header_dict:
                    continue
                control_coverage = float(tmp_line[header_dict[s[0]] + 13])
                case_cn = expected_copy_number(tmp_line[0], tmp_line[1], tmp_line[2], getattr(sample, "gender", "Undefined"), build)
                ref_cn = expected_copy_number(tmp_line[0], tmp_line[1], tmp_line[2], reference_sexes.get(s[0], "Undefined"), build)
                if ref_cn > 0 and case_cn > 0:
                    control_coverage = control_coverage * case_cn / ref_cn
                else:
                    control_coverage = np.nan
                label = region(tmp_line[0], tmp_line[1], tmp_line[2], build)
                different_sex = reference_sexes.get(s[0]) != getattr(sample, "gender", "Undefined")
                if different_sex and (label in ("X_PAR1", "X_PAR2") or (same_sex_perbase and label == "X_NONPAR")):
                    control_coverage = np.nan
                candidate_cnvs[cnv_call]["controls_coverage"].append(control_coverage)
                samples_cov_dict[s[0]] = control_coverage
                background_cov_list.append(control_coverage)
            
            # Keep only finite control coverage values to avoid invalid mean/std operations.
            valid_background_cov = []
            for x in background_cov_list:
                if np.isfinite(x):
                    valid_background_cov.append(x)
            # Per-base reference coverage (fixed reference order) for the
            # exon-level reference spread computed once per candidate.
            candidate_cnvs[cnv_call]["ref_rows"].append(background_cov_list)
            
            row_dict = {
                "chr": tmp_line[0],
                "start": tmp_line[1],
                "end": tmp_line[2],
                "info": tmp_line[3]
            }
            if valid_background_cov:
                mean_bg_coverage = np.median(valid_background_cov)
            else:
                mean_bg_coverage = 0.001
            if not np.isfinite(mean_bg_coverage) or mean_bg_coverage <= 0:
                mean_bg_coverage = 0.001
            if not np.isfinite(case_coverage) or case_coverage <= 0:
                case_sample_ratio = -3
                case_bg_ratio = 0.0
            else:
                case_bg_ratio = case_coverage / mean_bg_coverage
                case_sample_ratio = math.log2(case_bg_ratio)
            row_dict[sample.name] = case_sample_ratio
            candidate_cnvs[cnv_call]["case_ratios"].append(case_bg_ratio)
            candidate_cnvs[cnv_call]["case_log2_ratios"].append(case_sample_ratio)
            candidate_cnvs[cnv_call]["case_median_ratio"] = case_bg_ratio
            
            for control_sample in samples_cov_dict:
                bg_for_control = []
                for other in samples_cov_dict:
                    if other != control_sample and np.isfinite(samples_cov_dict[other]):
                        bg_for_control.append(samples_cov_dict[other])
                if len(bg_for_control) > 0:
                    median_bg = np.median(bg_for_control)
                else:
                    median_bg = 0.001
                if (
                    not np.isfinite(samples_cov_dict[control_sample])
                    or samples_cov_dict[control_sample] <= 0
                    or not np.isfinite(median_bg)
                    or median_bg <= 0
                ):
                    control_ratio = -3
                else:
                    control_ratio = math.log2(samples_cov_dict[control_sample] / median_bg)
                row_dict[control_sample] = control_ratio
                candidate_cnvs[cnv_call]["control_ratios"].append(control_ratio)
            candidate_cnvs[cnv_call]["list_rows"].append(row_dict)
        
        # Process candidate CNVs.
        for cnv_call in candidate_cnvs:
            tmp_cnv_call = cnv_call.split("\t")
            ref_rows = np.asarray(candidate_cnvs[cnv_call]["ref_rows"], dtype=float)
            if ref_rows.size:
                n_compatible = int(np.isfinite(ref_rows).any(axis=0).sum())
            else:
                n_compatible = 0
            if n_compatible < MIN_SINGLE_EXON_REFERENCES:
                # Target-level references may come from the panel, while
                # the in-run per-base references are incompatible at PAR/Y.
                # Missing confirmation must not erase a valid target test.
                key = (tmp_cnv_call[0], int(tmp_cnv_call[1]), int(tmp_cnv_call[2]))
                evidence = getattr(sample, "single_exon_evidence", None) or {}
                cv = evidence.get(key, {}).get("target_cv", ".")
                o.write(f'{cnv_call}\t{candidate_cnvs[cnv_call]["cnvtype"]}\t{cv}\n')
                trace_update(sample, *key, stage="accepted", reason="target_level_no_compatible_perbase_references")
                continue
            valid_case_cov = []
            for case_value in candidate_cnvs[cnv_call]["case_coverage"]:
                if np.isfinite(case_value):
                    valid_case_cov.append(case_value)
            valid_control_cov = []
            for control_value in candidate_cnvs[cnv_call]["controls_coverage"]:
                if np.isfinite(control_value):
                    valid_control_cov.append(control_value)
            if not valid_case_cov or not valid_control_cov:
                continue

            median_cov_case = np.median(valid_case_cov)
            median_cov_controls = np.median(valid_control_cov)
            std_cov_controls = np.std(valid_control_cov)
            if not np.isfinite(median_cov_controls) or median_cov_controls <= 0:
                median_cov_controls = 0.001
            if not np.isfinite(std_cov_controls) or std_cov_controls <= 0:
                std_cov_controls = 0.001

            if not np.isfinite(median_cov_case) or median_cov_case <= 0:
                signal_ratio = -3
            else:
                signal_ratio = round(math.log2(median_cov_case / median_cov_controls), 3)
            z_score = calculate_z_score(signal_ratio, candidate_cnvs[cnv_call]["control_ratios"])
            
            # Normalize Gaussian state likelihoods on the log scale.
            baseline = expected_copy_number(tmp_cnv_call[0], tmp_cnv_call[1], tmp_cnv_call[2], getattr(sample, "gender", "Undefined"), build)
            if not np.isfinite(baseline) or baseline <= 0:
                continue
            log_likelihoods = []
            for state in [0,1,2,3,4]:
                if state == 0:
                    effective_ratio = 0.01
                else:
                    effective_ratio = state / baseline
                expected_depth = median_cov_controls * effective_ratio
                log_likelihoods.append(
                    norm.logpdf(
                        median_cov_case,
                        loc=expected_depth,
                        scale=std_cov_controls,
                    )
                )
            probs = np.exp(np.asarray(log_likelihoods) - logsumexp(log_likelihoods))
            probs /= np.sum(probs)
            cn = tmp_cnv_call[-3]            

            single_prob = probs[int(cn)]

            # Now compute KL divergence between heterozygous deletion and diploid states distributions
            # THe idea is to calculate the overlap between these distributions to account for how much uncertainity may be
            # For heterozygous deletion (CN=1): effective ratio = 0.5; for diploid (CN=2): ratio = 1.
            if baseline == 1:
                expected_fraction = 0.01
            else:
                expected_fraction = 0.5
            expected_depth_het = median_cov_controls * expected_fraction
            expected_depth_dip = median_cov_controls * 1.0
            # Assume the standard deviation is std_cov_controls for both.
            kl_val = kl_gaussian(expected_depth_het, std_cov_controls, expected_depth_dip, std_cov_controls)

            valid_case_log2 = []
            for log2_value in candidate_cnvs[cnv_call]["case_log2_ratios"]:
                if np.isfinite(log2_value) and log2_value > -2.95:
                    valid_case_log2.append(log2_value)
            valid_controls_log2 = []
            for x in candidate_cnvs[cnv_call]["control_ratios"]:
                if np.isfinite(x) and x > -2.95:
                    valid_controls_log2.append(x)
            if valid_case_log2:
                case_log2_snr = signal_to_noise(valid_case_log2)
            else:
                case_log2_snr = 0.0
            if valid_controls_log2:
                controls_log2_snr = signal_to_noise(valid_controls_log2)
            else:
                controls_log2_snr = 0.0
            case_snr_component = 1.0 - np.exp(-case_log2_snr / 2.5)
            contrast_component = case_log2_snr / (case_log2_snr + controls_log2_snr + 0.25)
            snr_metric = min(max(0.7 * case_snr_component + 0.3 * contrast_component, 0.0), 1.0)
            
            exon = exon_reference_spread(
                candidate_cnvs[cnv_call]["case_coverage"], candidate_cnvs[cnv_call]["ref_rows"]
            )
            ref_sd = exon["ref_sd"]
            cv_value = exon["control_cv"]
            perbase_reasons = []
            if not (signal_ratio <= upper_del_threshold or signal_ratio >= dup_threshold):
                perbase_reasons.append("perbase_log2_within_cutoffs")
            if abs(z_score) < PERBASE_MIN_ZSCORE:
                perbase_reasons.append(f"perbase_abs_z<{PERBASE_MIN_ZSCORE:g}")
            if not ref_sd <= PERBASE_MAX_REFERENCE_SD:
                perbase_reasons.append(f"perbase_ref_sd>{PERBASE_MAX_REFERENCE_SD:g}")
            if perbase_reasons:
                trace_stage = "per_base"
                trace_reason = ";".join(perbase_reasons)
            else:
                trace_stage = "accepted"
                trace_reason = "per_base"
            trace_update(
                sample, tmp_cnv_call[0], tmp_cnv_call[1], tmp_cnv_call[2],
                stage=trace_stage,
                reason=trace_reason,
                perbase_z=round(float(z_score), 3), perbase_ref_sd=round(ref_sd, 4),
                perbase_cv=round(cv_value, 4),
                perbase_informative=round(exon["frac_informative"], 3),
            )
            if signal_ratio <= upper_del_threshold or signal_ratio >= dup_threshold:
                if signal_ratio <= upper_del_threshold:
                    svtype_final = "DEL"
                else:
                    svtype_final = "DUP"
                # Apply all filtering criteria: robust z-score, low CV, and adequate KL divergence.
                if not perbase_reasons:
                    # Here, you can either output the KL divergence as part of the call or use it to adjust a score.
                    # We'll output the call with the KL value.
                    # Preserve the HMM posterior and record per-base evidence
                    # separately instead of replacing one probability with another.
                    tmp_cnv_call[-1] = (
                        f"{single_prob:.6f}|{kl_val:.4f}|{snr_metric:.4f}"
                    )
                    final_call = '\t'.join(tmp_cnv_call)
                    o.write(f"{final_call}\t{svtype_final}\t{cv_value}\n")
                    msg = (
                        f" INFO: {sample.name} median_cov_controls={median_cov_controls:.4f} "
                        f"std_dev_controls={std_cov_controls:.4f} CV={cv_value:.4f} "
                        f"exon_ref_sd={ref_sd:.4f} "
                        f"KL_divergence={kl_val:.4f} cnv_call={cnv_call} "
                        f"signal_ratio={signal_ratio:.4f} zscore={z_score:.4f}"
                    )
                    print(msg)
        o.close()
        apply_single_exon_model(sample)
    return sample_list


def has_finite_perbase_evidence(record):
    """
    True when a trace record has per-base evidence the single-exon model can
    score. Without enough informative reference bases the per-base reference
    SD stays infinite (exon_reference_spread): the per-base check has already
    rejected such a candidate, and the model cannot score an infinite value.

    :param record: Candidate or analysis record being inspected or updated.
    :type record: dict

    :returns: True when a trace record has per-base evidence the single-exon model can
        score. Without enough informative reference bases the per-base reference SD stays
        infinite (exon_reference_spread): the per-base check has already rejected such a
        candidate, and the model cannot score an infinite value.
    :rtype: bool
    """
    for field in ("perbase_z", "perbase_ref_sd", "perbase_informative"):
        value = float_or_none(record.get(field))
        if value is None:
            return False
        if not math.isfinite(value):
            return False
    return True


def apply_single_exon_model(sample):
    """
    Re-decide single-exon candidates that have per-base evidence with the
    single-exon random forest (when ml_models/single_exon_rf.pkl exists):
    accepted if score >= the model threshold. Candidates without per-base
    evidence keep the standard decision.

    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample

    :returns: None.
    :rtype: None
    """
    bundle = load_single_exon_model()
    trace = getattr(sample, "single_exon_trace", None)
    if bundle is None or not trace:
        return
    evidence = getattr(sample, "single_exon_evidence", None) or {}
    raw_lines, keys, records = [], [], []
    with open(sample.raw_single_exon_calls) as raw:
        for line in raw:
            tmp = line.rstrip("\n").split("\t")
            if len(tmp) < 13:
                continue
            key = (tmp[0], int(tmp[1]), int(tmp[2]))
            record = trace.get(key)
            raw_lines.append((key, tmp))
            if record is not None and has_finite_perbase_evidence(record):
                keys.append(key)
                records.append(record)
    if not keys:
        return
    scores = dict(zip(keys, score_records(records, bundle)))
    threshold = float(bundle["threshold"])
    previous = set()
    with open(sample.filtered_single_exon_calls) as handle:
        for line in handle:
            tmp = line.split("\t")
            if len(tmp) >= 3:
                previous.add((tmp[0], int(tmp[1]), int(tmp[2])))
    with open(sample.filtered_single_exon_calls, "w") as out:
        for key, tmp in raw_lines:
            if key in scores:
                score = float(scores[key])
                accepted = score >= threshold
                if accepted:
                    trace_stage = "accepted"
                    trace_reason = "single_exon_rf"
                else:
                    trace_stage = "single_exon_rf"
                    trace_reason = f"se_score<{threshold:.3f}"
                trace_update(sample, *key, stage=trace_stage, reason=trace_reason, se_score=round(score, 4))
                if key in evidence:
                    evidence[key]["se_score"] = score
            else:
                accepted = key in previous
            if accepted:
                cv = trace.get(key, {}).get("perbase_cv", evidence.get(key, {}).get("target_cv", "."))
                line = "\t".join(tmp[:13] + [str(cv)])
                out.write(f"{line}\n")
    sample.analysis_json["single_exon_cnv"] = "target_level+single_exon_rf"
    n_accepted = 0
    for score in scores.values():
        if score >= threshold:
            n_accepted += 1
    n_scores = len(scores)
    msg = f" INFO: {sample.name} single-exon RF: {n_accepted} of {n_scores} candidates accepted (threshold {threshold:.3f})"
    logging.info(msg)


# def filter_single_exon_cnv(sample_list, upper_del_threshold, dup_threshold, analysis_dict):
#     """ """
#     # get sample indices from per base coverage bed
#     header_dict = {}
#     with open(analysis_dict["normalized_per_base"]) as f:
#         header_line = f.readline().strip('\n')
#         tmp = header_line.split("\t")
#         for i in range(6, len(tmp)):
#             sample_name = tmp[i]
#             header_dict[sample_name] = i
#             header_dict[i] = sample_name

#     for sample in sample_list:

#         if sample.analyzable == "False":
#             continue
#         msg = f" INFO: Calling single-exon CNVs on sample {sample.name}"
#         logging.info(msg)       

#         a = pybedtools.BedTool(sample.raw_single_exon_calls)
#         b = pybedtools.BedTool(analysis_dict["normalized_per_base"])
#         c = a.intersect(b, wa=True, wb=True, stream=True)

#         filtered_single_cnv_name = f"{sample.name}.filtered.single.exon.calls.bed"
#         filtered_single_cnv_file = os.path.join(sample.sample_folder, filtered_single_cnv_name)
#         sample.add("filtered_single_exon_calls", filtered_single_cnv_file)
#         o = open(filtered_single_cnv_file, "w")

#         candidate_cnvs = {}
#         coverage_list = []

#         sample_names = [sample.name]
#         for idx,s in enumerate(sample.references):
#             if s[0] == sample.name:
#                 continue
#             if idx > 10:
#                 break
#             sample_names.append(s[0])
#         columns_list = ["chr", "start", "end", "info"]
#         columns_list.extend(sample_names)
        
#         case_log_ratios = []
#         controls_log_ratios = []

#         for line in iter(c):
#             line = str(line)
#             line = line.rstrip()

#             tmp_line = line.split("\t")
#             cnv_call = "\t".join(tmp_line[0:12])

#             #CNVCALL chrX	119590505	119590624	NM_002294_1_2;LAMP2	36.130001	100.0	1	0.802	1	60
#             if not cnv_call in candidate_cnvs:
#                 df = pd.DataFrame(columns=columns_list)
#                 candidate_cnvs[cnv_call] = {}
#                 candidate_cnvs[cnv_call]["list_rows"] = []
#                 candidate_cnvs[cnv_call]["dataframe"] = df
#                 candidate_cnvs[cnv_call]["case_coverage"] = []
#                 candidate_cnvs[cnv_call]["controls_coverage"] = []
#                 candidate_cnvs[cnv_call]["case_ratios"] =  []
#                 candidate_cnvs[cnv_call]["control_ratios"] =  []
#                 candidate_cnvs[cnv_call]["case_median_ratio"] = ""
#                 # Save the CV with the candidate call for later filtering/penalty:
#                 candidate_cnvs[cnv_call]["cv"] = ""

#             case_coverage = float(tmp_line[header_dict[sample.name]+13])
#             candidate_cnvs[cnv_call]["case_coverage"].append(case_coverage)

#             samples_cov_dict = {}
#             background_cov_list = []

#             for idx,s in enumerate(sample.references):
#                 if "baseline" in s[0]:
#                     continue
#                 if s[0] == sample.name:
#                     continue
#                 if idx > 10:
#                     break
#                 control_coverage = float(tmp_line[header_dict[s[0]]+13])
#                 candidate_cnvs[cnv_call]["controls_coverage"].append(control_coverage)
#                 samples_cov_dict[s[0]] = control_coverage
#                 background_cov_list.append(control_coverage)

#             cv = compute_exon_cv(background_cov_list)
#             candidate_cnvs[cnv_call]["cv"] = cv
#             row_dict = {
#                 "chr": tmp_line[0], 
#                 "start": tmp_line[1], 
#                 "end": tmp_line[2], 
#                 "info": tmp_line[3]
#             }

#             mean_bg_coverage = np.median(background_cov_list)
#             if mean_bg_coverage == 0:
#                 mean_bg_coverage = 0.001

#             if case_coverage == 0:
#                 case_sample_ratio = -3
#             else:
#                 case_sample_ratio  = math.log2(case_coverage/mean_bg_coverage)

#             row_dict[sample.name] = case_sample_ratio
#             case_log_ratios.append(case_coverage/mean_bg_coverage)
#             candidate_cnvs[cnv_call]["case_ratios"].append(case_coverage/mean_bg_coverage)
#             candidate_cnvs[cnv_call]["case_median_ratio"] = case_coverage/mean_bg_coverage

#             log_out_list = []

#             for control_sample in samples_cov_dict:
#                 background_cov_list = []
#                 for other in samples_cov_dict:
#                     if control_sample == other:
#                         continue
#                     background_cov_list.append(samples_cov_dict[other])
#                 mean_bg_coverage = np.median(background_cov_list)

#                 if mean_bg_coverage == 0:
#                     mean_bg_coverage = 0.001

#                 if samples_cov_dict[control_sample] == 0:
#                     control_ratio = -3
#                 else:
#                     control_ratio = math.log2(samples_cov_dict[control_sample]/mean_bg_coverage)

#                 log_out_list.append(f"{control_sample}, {control_ratio}")
#                 row_dict[control_sample] = control_ratio
#                 candidate_cnvs[cnv_call]["control_ratios"].append(control_ratio)
#             candidate_cnvs[cnv_call]["list_rows"].append(row_dict)

#         for cnv_call in candidate_cnvs:

#             tmp_cnv_call = cnv_call.split("\t")
#             coordinates = f"{tmp_cnv_call[0]}:{tmp_cnv_call[1]}-{tmp_cnv_call[2]}"
#             variant_title = f"{coordinates} {tmp_cnv_call[3]} {tmp_cnv_call[-1]}"

#             candidate_cnvs[cnv_call]["dataframe"] = \
#                 pd.DataFrame.from_records(candidate_cnvs[cnv_call]["list_rows"])
#             # plot_single_exon_cnv(candidate_cnvs[cnv_call]["dataframe"], sample, variant_title)

#             median_cov_case =  np.median(candidate_cnvs[cnv_call]["case_coverage"])
#             median_cov_controls = np.median(candidate_cnvs[cnv_call]["controls_coverage"])
#             std_cov_controls = np.std(candidate_cnvs[cnv_call]["controls_coverage"])
#             s2n_case = median_cov_case/std_cov_controls
#             s2n_controls = median_cov_controls/std_cov_controls

#             cv_value = candidate_cnvs[cnv_call].get("cv", 0)

#             if median_cov_controls == 0:
#                 median_cov_controls = 0.001
#             if median_cov_case == 0:
#                 signal_ratio = -3
#             else:
#                 signal_ratio = round(math.log2(median_cov_case/median_cov_controls), 3)

#             z_score = calculate_z_score(signal_ratio, 
#                 candidate_cnvs[cnv_call]["control_ratios"])

#             states = [0, 1, 2, 3, 4]
#             probs_list = []
#             for state in states:
#                 if state == 0:
#                     state = 0.01
#                 ratio = state / 2
#                 expected_depth = median_cov_controls * ratio
#                 prob = norm.pdf(median_cov_case, loc=expected_depth, scale=std_cov_controls)
#                 probs_list.append(prob)

#             max_log_prob = np.max(probs_list)

#             probs = np.exp(probs_list - max_log_prob)
#             probs /= np.sum(probs)
#             error_probs = 1 - probs
#             cn = tmp_cnv_call[-3]            

#             epsilon = 1e-10
#             Q = -10 * np.log10(np.clip(error_probs, epsilon, None))

#             Q_rounded = np.round(Q)
#             Q_capped = np.clip(Q_rounded, 0, 60)
#             if int(cn) >= len(probs):
#                 cn = str(len(probs)-1)

#             single_prob = probs[int(cn)]
#             # print(cv_value)
#             if signal_ratio <= upper_del_threshold or signal_ratio >= dup_threshold:
#                 if signal_ratio <= upper_del_threshold:
#                     svtype = "DEL"
#                 else:
#                     svtype = "DUP"

#                 if abs(z_score) > 2.5 and float(cv_value) <= 0.15:
#                     print(sample.name, "Coeff.Variation:", cv_value, cnv_call, "s2n_controls:", median_cov_controls/std_cov_controls,"std_cov_controls:", std_cov_controls, "s2n_case:",s2n_case, "s2n_controls:", s2n_controls, "case_ratio:", signal_ratio, "median_cov_case:", median_cov_case,"median_cov_controls:", median_cov_controls, "zscore:", z_score)
#                     tmp_cnv_call[-2] = str(single_prob)
#                     cnv_call = '\t'.join(tmp_cnv_call)
#                     o.write(cnv_call+"\t"+svtype+"\t"+str(cv_value)+"\n")
#         o.close()


RATIO_ROWS_CACHE = {}


def ratio_rows(ratios_bed):
    """
    Coordinates, GC and mappability of a header-less ratio file, as one
    DataFrame per chromosome (cached): a segment only needs the rows of its
    chromosome, and comparing every row's chromosome was slow on exomes.

    :param ratios_bed: Path to the case or cohort log2 ratio table.
    :type ratios_bed: str or pathlib.Path

    :returns: Coordinates, GC and mappability of a header-less ratio file, as one DataFrame
        per chromosome (cached): a segment only needs the rows of its chromosome, and
        comparing every row's chromosome was slow on exomes.
    :rtype: dict[str, pandas.DataFrame]
    """
    key = (ratios_bed, os.path.getmtime(ratios_bed))
    if key not in RATIO_ROWS_CACHE:
        RATIO_ROWS_CACHE.clear()
        rows = pd.read_csv(
            ratios_bed, sep="\t", header=None, usecols=[0, 1, 2, 4, 5],
            names=["chr", "start", "end", "gc", "map"], dtype={0: str},
        )
        rows_by_chromosome = {}
        for chromosome, chromosome_rows in rows.groupby("chr", sort=False):
            rows_by_chromosome[chromosome] = chromosome_rows
        RATIO_ROWS_CACHE[key] = rows_by_chromosome
    return RATIO_ROWS_CACHE[key]


def get_gc_map_from_segment(chr, start, end, ratios_bed):
    """
    Mean GC and mappability of the ratio rows overlapping a segment.

    Selected by coordinates in pandas: going through ``bedtools intersect``
    truncated rows with very long target names and corrupted these values.

    :param chr: Chromosome name, with or without the chr prefix where supported.
    :type chr: str
    :param start: Start coordinate of the genomic interval.
    :type start: int
    :param end: End coordinate of the genomic interval.
    :type end: int
    :param ratios_bed: Path to the case or cohort log2 ratio table.
    :type ratios_bed: str or pathlib.Path

    :returns: Mean GC and mappability of the ratio rows overlapping a segment.
    :rtype: tuple[float, float]
    """
    rows_by_chromosome = ratio_rows(ratios_bed)
    rows = rows_by_chromosome.get(str(chr))
    if rows is None:
        return np.nan, np.nan
    hit = rows[(rows["start"] < int(end)) & (rows["end"] > int(start))]
    if hit.empty:
        return np.nan, np.nan
    return round(float(hit["gc"].mean()), 3), round(float(hit["map"].mean()), 3)


def load_single_exon_inputs(sample_list, analysis_dict):
    """
    Normalized depth table, reference sexes and cohort log2 (loaded once).

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: Normalized depth table, reference sexes and cohort log2 (loaded once).
    :rtype: tuple[pandas.DataFrame, dict, tuple]
    """

    if analysis_dict.get("offtarget"):
        path = analysis_dict["normalized_all"]
    else:
        path = analysis_dict["normalized_depth"]
    df = pd.read_csv(path, sep="\t")
    df.attrs["genome_version"] = analysis_dict.get("genome_version", "hg19")
    sexes = run_reference_sexes(sample_list, analysis_dict)
    return df, sexes, cohort_log2(df, sexes)


def read_hmm_rows(segment_file_map):
    """
    (chr, start, end) -> (HMM state, state posterior) per ratio row.

    :param segment_file_map: Path to a segmentation output or per-target HMM table.
    :type segment_file_map: str or pathlib.Path

    :returns: (chr, start, end) -> (HMM state, state posterior) per ratio row.
    :rtype: dict
    """
    rows = {}
    with open(segment_file_map) as handle:
        for line in handle:
            tmp = line.rstrip("\n").split("\t")
            # Header or malformed lines are skipped
            if len(tmp) < 3:
                continue
            start = int_or_none(tmp[1])
            end = int_or_none(tmp[2])
            state = int_or_none(tmp[-2])
            posterior = float_or_none(tmp[-1])
            if start is None or end is None or state is None or posterior is None:
                continue
            rows[(tmp[0], start, end)] = (state, posterior)
    return rows


def call_raw_cnvs(
    sample_list,
    analysis_dict,
    upper_del_threshold,
    dup_threshold,
    analyze_single_exon_cnv=True,
):
    """
    Release a list of raw segmented calls and optionally single-exon cnvs.
    Only keep single-exon CNVs that do NOT overlap any multi-exon CNVs from the same sample.

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict
    :param upper_del_threshold: Largest log2 depth ratio accepted as a deletion.
    :type upper_del_threshold: float
    :param dup_threshold: Smallest log2 depth ratio accepted as a duplication.
    :type dup_threshold: float
    :param analyze_single_exon_cnv: Run target-level single-exon candidate calling in
        addition to segmented calls. Defaults to ``True``.
    :type analyze_single_exon_cnv: bool

    :returns: Input samples with paths to segmented and single-exon candidate outputs
        attached.
    :rtype: list[Sample]
    :raises RuntimeError: Ratio rows of ``sample.name`` do not match the normalized depth
        table.
    """
    upper_del_threshold = float(upper_del_threshold)
    dup_threshold = float(dup_threshold)
    single_exon_inputs = None

    for sample in sample_list:
        if sample.analyzable == "False":
            continue

        msg = f" INFO: Calling segmented CNVs on sample {sample.name}"
        logging.info(msg)

        # A place to record multi-exon intervals so we can exclude overlapping single-exon calls later
        multi_exon_intervals = {}  # dict of lists, keyed by chromosome

        seg_calls_name = f"{sample.name}.seg.calls.bed"
        seg_calls_bed = str(work_folder(sample) / seg_calls_name)
        sample.add("seg_calls_bed", seg_calls_bed)

        raw_seg_calls = f"{sample.name}.raw.seg.calls.bed"
        raw_seg_calls_bed = str(work_folder(sample) / raw_seg_calls)
        sample.add("raw_seg_calls", raw_seg_calls_bed)

        raw_single_cnv_name = f"{sample.name}.raw.single.exon.calls.bed"
        raw_single_cnv_file = str(work_folder(sample) / raw_single_cnv_name)
        sample.add("raw_single_exon_calls", raw_single_cnv_file)

        filtered_single_cnv_name = f"{sample.name}.filtered.single.exon.calls.bed"
        filtered_single_cnv_file = str(work_folder(sample) / filtered_single_cnv_name)
        sample.add("filtered_single_exon_calls", filtered_single_cnv_file)

        # We will use plain dicts and bedtools stuff, instead of pandas
        o = open(raw_seg_calls_bed, "w")
        p = open(seg_calls_bed, "w")
        if analyze_single_exon_cnv:
            q = open(raw_single_cnv_file, "w")
        else:
            q = None

        # A headerless copy of ratio_file, for bedtools
        ratio_file_no_header = remove_bed_header(sample.ratio_file, "chr\tstart", work_folder(sample))

        # Prepare headers
        o.write(
            "chr\tstart\tend\tregions\tn_regions\tlog2_ratio\tcn\t"
            "hmm_posterior\tzscore\tcnvtype\tdispersion\n"
        )
        
        # ------------------------------
        # Multi-exon calls
        # ------------------------------
        with open(sample.segment_file) as seg:
            for line in seg:
                line = line.rstrip("\n")
                if line.startswith("chr\tstart"): 
                    continue

                tmp = line.split("\t")
                chrom = tmp[0]
                start = int(tmp[1])
                end   = int(tmp[2])
                regions   = tmp[3]
                n_regions = int(tmp[4])

                log2_ratio = float(tmp[5])
                state = int(tmp[6])
                baseline = expected_copy_number(chrom, start, end, getattr(sample, "gender", "Undefined"), analysis_dict.get("genome_version", "hg19"))
                if not np.isfinite(baseline) or baseline <= 0:
                    continue
                cn = state_copy_number(state, baseline)
                if not np.isfinite(cn):
                    continue
                cn = int(cn)
                tmp[6] = str(cn)
                line = "\t".join(tmp)
                prob_score = float(tmp[7])

                mean_gc, mean_map = get_gc_map_from_segment(chrom, start, end, ratio_file_no_header)
                zscore = compute_zscore(log2_ratio, sample)

                # Filters (GC is not filtered: noisy rows were removed upstream)
                if (end - start) < MIN_EVENT_BP:
                    continue
                if cn == baseline:
                    continue
                if prob_score < MIN_HMM_POSTERIOR:
                    continue

                # Threshold-based type determination
                cnvtype = ""
                if log2_ratio <= upper_del_threshold or log2_ratio >= dup_threshold:
                    if cn > baseline:
                        if log2_ratio >= dup_threshold and abs(zscore) > MIN_ABS_ZSCORE:
                            cnvtype = "DUP"
                    else:
                        if log2_ratio <= upper_del_threshold and abs(zscore) > MIN_ABS_ZSCORE:
                            cnvtype = "DEL"

                # If we have a valid CNV
                if cnvtype != "":
                    # We consider multi-exon CNVs only if n_regions > 1
                    outline = f"{line}\t.\t{cnvtype}\t.\n"
                    if n_regions > 1:
                        # Check if it's on/off target
                        if analysis_dict["offtarget"] == False and "pwindow" in regions:
                            continue

                        # Insert mean_gc, mean_map, zscore in the output
                        tmp_outline = outline.split("\t")
                        tmp_outline.insert(4, str(zscore))
                        tmp_outline.insert(4, str(mean_map))
                        tmp_outline.insert(4, str(mean_gc))
                        outline = "\t".join(tmp_outline)

                        o.write(outline)
                        p.write(outline)

                        # Record interval in a dictionary for overlap checks
                        if chrom not in multi_exon_intervals:
                            multi_exon_intervals[chrom] = []
                        multi_exon_intervals[chrom].append((start, end))

                    # If you wanted to handle single-exon CNVs from this file, you could do so,
                    # but presumably we want only from segment_file_map below.
        
        o.close()
        p.close()

        if not analyze_single_exon_cnv:
            open(raw_single_cnv_file, "w").close()
            open(filtered_single_cnv_file, "w").close()
            msg = f" INFO: Skipping single-exon CNVs on sample {sample.name}"
            logging.info(msg)
            continue

        # -------------------
        # Single-exon calls: per-target test against the target's own
        # references (modules.single_exon); the HMM state is evidence only.
        # -------------------
        if single_exon_inputs is None:
            single_exon_inputs = load_single_exon_inputs(sample_list, analysis_dict)
        df, reference_sexes, cohort = single_exon_inputs
        ratios = pd.read_csv(sample.ratio_file, sep="\t")
        if len(ratios) != len(df) or not np.array_equal(
            ratios["start"].to_numpy(), df["start"].to_numpy()
        ):
            raise RuntimeError(f"Ratio rows of {sample.name} do not match the normalized depth table")
        hmm_rows = read_hmm_rows(sample.segment_file_map)
        # PCA mode: measure reference spread in the case's correction space
        heldout = single_exon_heldout(df, sample, analysis_dict)
        candidates = call_single_exon_candidates(
            sample, df, reference_sexes, cohort,
            ratios[f"{sample.name}_ratio"].to_numpy(dtype=float), hmm_rows,
            multi_exon_intervals, upper_del_threshold, dup_threshold, heldout=heldout,
        )
        for call in candidates:
            row = ratios.iloc[call["index"]]
            tmp_out = [
                call["chr"],
                str(call["start"]),
                str(call["end"]),
                str(row["exon"]),
                str(row["gc"]),
                str(row["map"]),
                f"{call['target_z']:.3f}",
                "1",
                f"{call['log2_ratio']:.3f}",
                str(call["cn"]),
                f"{call['hmm_posterior']:.6f}",
                # Target-level CN posterior; per-base confirmation replaces
                # this field with its own probability|KL|SNR metrics.
                f"{call['cn_posterior']:.6f}|.|.",
                call["cnvtype"],
            ]
            line = "\t".join(tmp_out)
            q.write(f"{line}\n")

        q.close()

    return sample_list


def unify_raw_calls(sample_list):
    """
    Combine raw single-exon and segmented calls

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]

    :returns: Input samples with a combined raw-call file attached to each analysed sample.
    :rtype: list[Sample]
    """

    for sample in sample_list:

        if sample.analyzable == "False":
            continue

        bed_list = [sample.raw_seg_calls, sample.filtered_single_exon_calls]

        raw_calls_name = f"{sample.name}.raw.calls.bed"
        raw_calls_bed = str(work_folder(sample) / raw_calls_name)
        sample.add("raw_calls_bed", raw_calls_bed)
        o = open(raw_calls_bed, "w")
        for file in bed_list:
            with open(file) as f:
                for line in f:
                    o.write(line)
            f.close()
        o.close()
    return sample_list


def call_cnvs(sample_list, upper_del_threshold, dup_threshold, z_score):
    """
    Calling CNVs

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param upper_del_threshold: Largest log2 depth ratio accepted as a deletion.
    :type upper_del_threshold: float
    :param dup_threshold: Smallest log2 depth ratio accepted as a duplication.
    :type dup_threshold: float
    :param z_score: Legacy standardized-signal threshold retained by the calling interface.
    :type z_score: float

    :returns: Input samples with finalized CNV call-table paths attached.
    :rtype: list[Sample]
    """
    upper_del_threshold = float(upper_del_threshold)
    dup_threshold = float(dup_threshold)

    for sample in sample_list:
        
        if sample.analyzable == "False":
            continue

        cnv_calls_name = f"{sample.name}.calls.bed"
        cnv_calls_bed = str(work_folder(sample) / cnv_calls_name)
        sample.add("cnv_calls_bed", cnv_calls_bed)

        ratio_no_header = remove_bed_header(sample.ratio_file, "chr\tstart", work_folder(sample))

        # We will use plain dicts instead of pandas
        tmp_calls = cnv_calls_bed.replace(".bed", ".tmp.bed")
        o = open(tmp_calls, "w")

        with open(sample.raw_calls_bed) as seg:
            for line in seg:
                line = line.rstrip("\n")
                # chr11	19200000	26550000 GENE_ANNOT	133	0.5013	DEL
                if line.startswith("chr\tstart"):
                    continue
                o.write(f"{line}\n")
        seg.close()
        o.close()

        segmented_cnvs_dict = get_segmented_cnvs(ratio_no_header, tmp_calls)

        o = open(cnv_calls_bed, "w")
        o.write(
            "chr\tstart\tend\tregions\tgc\tmap\tz_score\tn_regions\t"
            "log2_ratio\tcopy_number\thmm_posterior\tperbase_metrics\t"
            "cnvtype\tcontrol_cv\tevent_std\n"
        )
        for variant in segmented_cnvs_dict:
            arr = np.array(segmented_cnvs_dict[variant]["ratios"])
            std = round(np.std(arr), 3)
            tmp_variant = variant.split("\t")

            # Calculate coefficient of variation
            # cv = float(tmp_variant[8])/std
            # tmp_variant.insert(4, str(map_mean))
            # tmp_variant.insert(4, str(gc_mean))

            variant = '\t'.join(tmp_variant)

            outline = f"{variant}\t{str(std)}\n"
            o.write(outline)
        o.close()
        sample.add("ready_cnv_bed", cnv_calls_bed)

    return sample_list


def get_segmented_cnvs(ratio_no_header, tmp_calls):
    """
    Ratios, GC and mappability of the targets inside each call: intersects the ratio
    rows with the calls and groups them by call.

    :param ratio_no_header: Path to the case or cohort log2 ratio table.
    :type ratio_no_header: str or pathlib.Path
    :param tmp_calls: BED-like table of candidate or final CNV calls.
    :type tmp_calls: str or pathlib.Path

    :returns: Ratios, GC and mappability of the targets inside each call: intersects the
        ratio rows with the calls and groups them by call.
    :rtype: dict
    """
    calls_dict = defaultdict(list)
    a = pybedtools.BedTool(ratio_no_header)
    b = pybedtools.BedTool(tmp_calls)

    c = a.intersect(b, wo=True, stream=True)

    for line in iter(c):
        line = str(line)
        #chr3	57882599	57882659	NM_007159_13_14;SLMAP	45.0	100.0	-1.037	chr3	57850274	57882659	NM_007159_9_10;SLMAP,NM_007159_10_11;	5	-0.844	1	DEL	    60
        #chr11	2905233	    2905365	    CDKN1C	                68.18	50.0	-0.783	chr11	2905233	    2906720	    CDKN1C,CDKN1C	                        2	-0.663	1	32.0	DEL	132
        line = line.rstrip() 
        tmp = line.split("\t")
        variant = "\t".join(tmp[7:-1])
        if not variant in calls_dict:
            calls_dict[variant] = {
                "ratios": [],
                "gc": [],
                "map": []
            }
            calls_dict[variant]["ratios"].append(float(tmp[6]))
            calls_dict[variant]["gc"].append(float(tmp[4]))
            calls_dict[variant]["map"].append(float(tmp[5]))
        else:
            calls_dict[variant]["ratios"].append(float(tmp[6]))
            calls_dict[variant]["gc"].append(float(tmp[4]))
            calls_dict[variant]["map"].append(float(tmp[5]))
        
    return calls_dict
