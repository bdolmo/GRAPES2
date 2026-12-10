#!/usr/bin/env python3
"""
QUAL of the CNV calls in the GRAPES2 VCF.

QUAL is a Phred-scaled confidence, like in GATK and in the breakpoint calls of
grapes_sv2: QUAL = -10 * log10(1 - P), where P is the probability that the
call is right. QUAL 10 means P = 0.9, QUAL 20 means P = 0.99. It is capped at
999.

The probability P depends on how the call was made:

  Multi-exon calls (HMM segmentation)
      P is the HMM probability that the copy number changed in the call's
      direction (any loss for a DEL, any gain for a DUP), averaged over the
      targets of the call (INFO/CN_POSTERIOR). The posterior of the assigned
      copy number alone (INFO/HMM_POSTERIOR) is low when the HMM hesitates
      between CN3 and CN4, although it is sure of the gain; it is only used
      when CN_POSTERIOR is missing.

  Single-exon calls (target test)
      The HMM barely sees a single target, so its posterior is not used. P is
      the probability that the copy number changed in the call's direction,
      from the target's log2 ratio and the spread of its references (the same
      model as the target test in single_exon.py). The spread is modelled
      with a Student-t distribution with (references - 1) degrees of freedom
      instead of a normal one: with a handful of references the spread is
      uncertain, and a normal distribution is far too confident.

Calls with QUAL below MIN_QUALITY get the LowQual filter, the same name and
cutoff as in the breakpoint calls.

Records without the fields of either model (e.g. breakpoint calls merged into
the VCF) get no QUAL (".").

Measured on the GlobalV2 CNV benchmark (3 runs, 1,799 injected events): the
multi-exon rule raised PASS sensitivity from 72% to 80% with fewer false
calls than the random-forest filter it replaced; the single-exon QUAL ranks
the reported calls as well as the single-exon random forest score (which
still decides which single-exon candidates are reported).
"""

import math

from scipy import stats

from modules.utils import float_or_none, log_sum_exp

MAX_QUALITY = 999
MIN_QUALITY = 10              # below it the call gets FILTER LowQual
LOW_QUALITY_FILTER = "LowQual"

# Single-exon model: log2 floor and copy-number priors of single_exon.py.
# Each alternative copy number has its own prior; the neutral copy number
# takes the rest.
LOG2_FLOOR = -3.0
DELETION_PRIORS = {"lost_all": 0.002, "lost_one": 0.01}
DUPLICATION_PRIORS = {"gained_one": 0.01, "gained_two": 0.002}
MIN_DEGREES_OF_FREEDOM = 2
MIN_SD_ALL_LOST = 0.5         # spread of a target with no copies left


def phred_quality(probability):
    """
    Phred-scaled confidence of a probability: -10 * log10(1 - probability),
    rounded and capped at MAX_QUALITY. None if the probability is not a number.

    :param probability: Allele fraction, compatibility fraction or probability used by the
        calculation.
    :type probability: float

    :returns: Capped integer Phred confidence, or None for a missing or non-finite
        probability.
    :rtype: int or None
    """
    probability = float_or_none(probability)
    if probability is None:
        return None
    if not math.isfinite(probability):
        return None
    probability = min(max(probability, 0.0), 1.0)

    error = 1.0 - probability
    if error <= 0:
        return MAX_QUALITY
    quality = -10.0 * math.log10(error)
    return min(MAX_QUALITY, int(round(quality)))


def alternative_copies(svtype, expected_copies):
    """
    The copy numbers that the call's direction allows, with their priors:
    a deletion loses one copy or all of them, a duplication gains one or two.

    :param svtype: Variant direction, usually DEL or DUP.
    :type svtype: str
    :param expected_copies: Expected biological copy number for the sample's genomic region.
    :type expected_copies: float

    :returns: The copy numbers that the call's direction allows, with their priors: a
        deletion loses one copy or all of them, a duplication gains one or two.
    :rtype: list
    """
    if svtype == "DEL":
        return [
            (0, DELETION_PRIORS["lost_all"]),
            (expected_copies - 1, DELETION_PRIORS["lost_one"]),
        ]
    return [
        (expected_copies + 1, DUPLICATION_PRIORS["gained_one"]),
        (expected_copies + 2, DUPLICATION_PRIORS["gained_two"]),
    ]


def single_exon_probability(target_z, target_sd, n_references, svtype, expected_copies=2):
    """
    Probability that a single target changed copy number in the call's direction.

    The target's log2 shift from its references is target_z * target_sd. Each
    copy number c predicts a shift of log2(c / expected_copies), with a spread
    that grows when there are fewer copies (fewer reads); no copies at all
    predicts the log2 floor. Each prediction is weighed with a Student-t
    density and its prior, and the probability is the share of the
    alternative copy numbers.

    Returns None if a value is missing.

    :param target_z: Reference centre, spread or standardized target signal, as named.
    :type target_z: float or numpy.ndarray
    :param target_sd: Reference centre, spread or standardized target signal, as named.
    :type target_sd: float or numpy.ndarray
    :param n_references: Number of usable reference samples contributing to the target
        statistic.
    :type n_references: int
    :param svtype: Variant direction, usually DEL or DUP.
    :type svtype: str
    :param expected_copies: Expected biological copy number for the sample's genomic region.
        Defaults to ``2``.
    :type expected_copies: float

    :returns: Posterior probability of a copy-number change in the requested direction, or
        None without usable statistics.
    :rtype: float or None
    """
    target_z = float_or_none(target_z)
    target_sd = float_or_none(target_sd)
    n_references = float_or_none(n_references)
    expected_copies = float_or_none(expected_copies)
    values = [target_z, target_sd, n_references, expected_copies]
    if None in values:
        return None
    if not (math.isfinite(target_z) and math.isfinite(target_sd)):
        return None
    # Counts are whole numbers; int() of nan or inf is not possible
    if not (math.isfinite(n_references) and math.isfinite(expected_copies)):
        return None
    n_references = int(n_references)
    expected_copies = int(expected_copies)
    if target_sd <= 0 or expected_copies <= 0 or svtype not in ("DEL", "DUP"):
        return None

    shift = max(target_z * target_sd, LOG2_FLOOR)
    degrees_of_freedom = max(n_references - 1, MIN_DEGREES_OF_FREEDOM)

    alternatives = alternative_copies(svtype, expected_copies)
    neutral_prior_terms = []
    for _, prior in alternatives:
        neutral_prior_terms.append(prior)
    neutral_prior = 1.0 - sum(neutral_prior_terms)

    # Log of prior x density for the neutral copy number
    neutral = math.log(neutral_prior) + stats.t.logpdf(
        shift, degrees_of_freedom, loc=0.0, scale=target_sd
    )

    # The same for each alternative copy number
    alternative_terms = []
    for copies, prior in alternatives:
        if copies <= 0:
            expected_shift = LOG2_FLOOR
            spread = max(target_sd * 2.0, MIN_SD_ALL_LOST)
        else:
            expected_shift = math.log2(copies / expected_copies)
            spread = target_sd * math.sqrt(expected_copies / copies)
        term = math.log(prior) + stats.t.logpdf(
            shift, degrees_of_freedom, loc=expected_shift, scale=spread
        )
        alternative_terms.append(term)

    # P(alternative) = sum(alternatives) / (sum(alternatives) + neutral),
    # computed with logs to avoid underflow
    alternative = log_sum_exp(alternative_terms)
    total = log_sum_exp([alternative, neutral])
    return math.exp(alternative - total)


def call_quality(info):
    """
    QUAL of a CNV call from its INFO fields (a dict), or None if the call has
    the fields of neither model.

    Single-exon calls are recognised by TARGET_Z (written by the target test),
    multi-exon calls by HMM_POSTERIOR.

    :param info: VCF INFO fields keyed by annotation name.
    :type info: dict

    :returns: Integer Phred QUAL from target-level or HMM evidence, or None without either
        model.
    :rtype: int or None
    """
    if info.get("TARGET_Z") not in (None, "", "."):
        probability = single_exon_probability(
            info.get("TARGET_Z"),
            info.get("TARGET_SD"),
            info.get("TARGET_REFS"),
            info.get("SVTYPE"),
            info.get("EXPECTED_CN", 2),
        )
        return phred_quality(probability)

    if info.get("HMM_POSTERIOR") not in (None, "", "."):
        if info.get("CN_POSTERIOR") not in (None, "", "."):
            return phred_quality(info.get("CN_POSTERIOR"))
        return phred_quality(info.get("HMM_POSTERIOR"))

    return None


def is_low_quality(quality):
    """
    True if the call has a QUAL and it is below MIN_QUALITY.

    :param quality: Phred-scaled call quality, or None when no quality model is available.
    :type quality: float or None

    :returns: True if the call has a QUAL and it is below MIN_QUALITY.
    :rtype: bool
    """
    return quality is not None and quality < MIN_QUALITY
