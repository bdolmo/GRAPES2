#!/usr/bin/env python3
"""
Target-level single-exon CNV test.

Each target of a sample is tested against that target's own reference
distribution instead of the sample's genome-wide noise:

* Expected value and noise come from the sample's (sex-matched) references at
  that target: every reference is compared with the median of the others
  (leave-one-out log2), giving a per-target centre and robust SD. The SD is
  shrunk towards the sample's typical target SD so a target with few
  references cannot look artificially quiet.
* A copy-number posterior (CN0..CN4, Gaussian in log2 space with a strong
  regional neutral-copy prior) is computed per target.
* Candidates are selected by this test alone; the HMM state and posterior are
  recorded as supporting evidence but no longer act as a gate, so a lone exon
  that the HMM smooths back to CN2 can still be reported.
* Recurrence: a call whose target is also beyond the threshold, in the same
  direction, in many other run/panel samples is flagged (VCF FILTER
  ``Recurrent``); such targets are usually artefacts.

Works with reference-panel references and does not need per-base coverage;
per-base confirmation (``call.filter_single_exon_cnv``) is applied on top when
available.
"""

import logging
import math
import os

import numpy as np
import pandas as pd
from scipy.special import logsumexp

from modules.ploidy import expected_copies, state_copy_number, diploid_depth_matrix, regions
from modules.ratio import sample_reference_matrix, offtarget_window_rows
from modules.utils import call_quietly, non_sex_chromosome_mask

SINGLE_EXON_METHOD = "target_level_regional_v2"

MIN_TARGET_REFERENCES = 3      # references with depth at the target
MIN_TARGET_ZSCORE = 3.0        # |case - reference centre| / target SD
MIN_CN_POSTERIOR = 0.9         # P(CN != 2, in the call's direction)
SD_PRIOR_WEIGHT = 5            # pseudo-references of the sample-typical SD
MIN_TARGET_SD = 0.05           # log2 floor for the per-target SD
LOG2_FLOOR = -3.0              # same floor as the ratio files
CN_PRIOR = np.array([0.002, 0.01, 0.976, 0.01, 0.002])

CN_LOG2 = np.array([LOG2_FLOOR, -1.0, 0.0, math.log2(1.5), 1.0])
# Fewer copies -> fewer reads -> larger log2 spread (Poisson-like scaling)
CN_SD_SCALE = np.array([2.0, math.sqrt(2.0), 1.0, math.sqrt(2.0 / 3.0), math.sqrt(0.5)])

MAX_RECURRENCE_FRACTION = 0.10  # fraction of other samples with the same event
MIN_RECURRENT_SAMPLES = 2
MIN_RECURRENCE_COHORT = 5

SUFFIX = "_normalized_final"


def thresholds():
    """
    Thresholds of the single-exon method, recorded in the run's method signature.

    :returns: Thresholds of the single-exon method, recorded in the run's method signature.
    :rtype: dict
    """
    return {
        "method": SINGLE_EXON_METHOD,
        "min_target_references": MIN_TARGET_REFERENCES,
        "min_target_zscore": MIN_TARGET_ZSCORE,
        "min_cn_posterior": MIN_CN_POSTERIOR,
        "sd_prior_weight": SD_PRIOR_WEIGHT,
        "min_target_sd": MIN_TARGET_SD,
        "cn_prior": CN_PRIOR.tolist(),
        "max_recurrence_fraction": MAX_RECURRENCE_FRACTION,
        "min_recurrent_samples": MIN_RECURRENT_SAMPLES,
        "min_recurrence_cohort": MIN_RECURRENCE_COHORT,
    }


def floored_log2_ratio(numerator, denominator):
    """
    log2(n/d) floored at LOG2_FLOOR; NaN where d is missing or not > 0.

    :param numerator: Numerator or denominator of the requested ratio.
    :type numerator: float or numpy.ndarray
    :param denominator: Numerator or denominator of the requested ratio.
    :type denominator: float or numpy.ndarray

    :returns: Log2(n/d) floored at LOG2_FLOOR; NaN where d is missing or not > 0.
    :rtype: numpy.ndarray
    """
    with np.errstate(invalid="ignore", divide="ignore"):
        ratio = np.where(denominator > 0, numerator / denominator, np.nan)
        out = np.log2(np.where(ratio > 0, ratio, 2.0 ** LOG2_FLOOR))
    return np.where(np.isfinite(ratio), np.maximum(out, LOG2_FLOOR), np.nan)


def leave_one_out_log2(matrix):
    """
    log2 of every reference against the median of the other references.

    :param matrix: Two-dimensional numeric matrix, with targets in rows and samples in
        columns.
    :type matrix: numpy.ndarray

    :returns: Log2 of every reference against the median of the other references.
    :rtype: numpy.ndarray
    """
    matrix = np.asarray(matrix, dtype=float)
    loo = np.full(matrix.shape, np.nan)
    if matrix.ndim != 2 or matrix.shape[1] < 2:
        return loo
    for j in range(matrix.shape[1]):
        others = np.delete(matrix, j, axis=1)
        median = call_quietly(np.nanmedian, others, axis=1)
        loo[:, j] = floored_log2_ratio(matrix[:, j], median)
    return loo


def target_noise(matrix, typical_mask=None, loo=None):
    """
    Per-target (centre, sd, n_refs) of the references, in log2 units.
    ``typical_mask`` selects rows used for the sample-typical SD prior
    (autosomal targets); default all rows. ``loo`` overrides the
    leave-one-out log2 of the references (e.g. held-out PCA residuals).

    :param matrix: Two-dimensional numeric matrix, with targets in rows and samples in
        columns.
    :type matrix: numpy.ndarray
    :param typical_mask: Mask identifying rows used for autosomal scaling, model fitting or
        noise estimation. Defaults to ``None``.
    :type typical_mask: array-like[bool] or None
    :param loo: Leave-one-reference-out log2 ratios, overriding their internal calculation.
        Defaults to ``None``.
    :type loo: numpy.ndarray or None

    :returns: Per-target (centre, sd, n_refs) of the references, in log2 units.
        ``typical_mask`` selects rows used for the sample-typical SD prior (autosomal
        targets); default all rows. ``loo`` overrides the leave-one-out log2 of the
        references (e.g. held-out PCA residuals).
    :rtype: tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray, float]
    """
    if loo is None:
        loo = leave_one_out_log2(matrix)
    n_refs = np.sum(np.isfinite(np.asarray(matrix, dtype=float)), axis=1)
    n_loo = np.sum(np.isfinite(loo), axis=1)
    centre = call_quietly(np.nanmedian, loo, axis=1)
    mad_sd = 1.4826 * call_quietly(np.nanmedian, np.abs(loo - centre[:, None]), axis=1)

    usable = (n_loo >= MIN_TARGET_REFERENCES) & np.isfinite(mad_sd)
    if typical_mask is not None:
        usable &= np.asarray(typical_mask, dtype=bool)
    if usable.any():
        prior = float(np.median(mad_sd[usable]))
    else:
        prior = 0.15
    prior = max(prior, MIN_TARGET_SD)

    s2 = np.where(np.isfinite(mad_sd), mad_sd ** 2, prior ** 2)
    n = np.where(np.isfinite(mad_sd), n_loo, 0)
    sd = np.sqrt((n * s2 + SD_PRIOR_WEIGHT * prior ** 2) / (n + SD_PRIOR_WEIGHT))
    sd = np.maximum(sd, MIN_TARGET_SD)
    centre = np.where(np.isfinite(centre), centre, 0.0)
    return centre, sd, n_refs, prior


def cn_posteriors(case_log2, centre, sd, baseline=None):
    """
    Posterior of biological CN0..CN4, with a regional neutral-copy prior.

    :param case_log2: Observed log2 case-to-reference depth ratio.
    :type case_log2: float or numpy.ndarray
    :param centre: Reference centre, spread or standardized target signal, as named.
    :type centre: float or numpy.ndarray
    :param sd: Reference centre, spread or standardized target signal, as named.
    :type sd: float or numpy.ndarray
    :param baseline: Expected reference depth or baseline aligned with the observations.
        Defaults to ``None``.
    :type baseline: float or numpy.ndarray or None

    :returns: Posterior of biological CN0..CN4, with a regional neutral-copy prior.
    :rtype: numpy.ndarray
    """
    case_log2 = np.asarray(case_log2, dtype=float)
    if baseline is None:
        baseline = np.full(len(case_log2), 2.0)
    baseline = np.asarray(baseline, dtype=float)
    prior = np.tile(CN_PRIOR, (len(case_log2), 1))
    haploid = baseline == 1
    prior[haploid] = [0.01, 0.976, 0.01, 0.003, 0.001]
    loglik = gaussian_loglik(case_log2, centre, sd, baseline) + np.log(prior)
    post = np.exp(loglik - logsumexp(loglik, axis=1, keepdims=True))
    post[~np.isfinite(case_log2) | ~np.isfinite(baseline) | (baseline <= 0)] = np.nan
    return post


def gaussian_loglik(case_log2, centre, sd, baseline=None):
    """
    Rows x 5 Gaussian log-likelihood of CN0..CN4 in log2 space.

    :param case_log2: Observed log2 case-to-reference depth ratio.
    :type case_log2: float or numpy.ndarray
    :param centre: Reference centre, spread or standardized target signal, as named.
    :type centre: float or numpy.ndarray
    :param sd: Reference centre, spread or standardized target signal, as named.
    :type sd: float or numpy.ndarray
    :param baseline: Expected reference depth or baseline aligned with the observations.
        Defaults to ``None``.
    :type baseline: float or numpy.ndarray or None

    :returns: Rows x 5 Gaussian log-likelihood of CN0..CN4 in log2 space.
    :rtype: numpy.ndarray
    """
    if baseline is None:
        baseline = np.full(len(case_log2), 2.0)
    else:
        baseline = np.asarray(baseline, dtype=float)
    safe = np.where(np.isfinite(baseline) & (baseline > 0), baseline, 2.0)
    ratios = np.arange(1, 5)[None, :] / safe[:, None]
    offsets = np.column_stack((np.full(len(safe), LOG2_FLOOR), np.log2(ratios)))
    mu = np.asarray(centre, dtype=float)[:, None] + offsets
    scales = np.column_stack((np.full(len(safe), 2.0), np.sqrt(1.0 / ratios)))
    sigma = np.asarray(sd, dtype=float)[:, None] * scales
    sigma[:, 0] = np.maximum(sigma[:, 0], 0.5)
    obs = np.maximum(np.asarray(case_log2, dtype=float), LOG2_FLOOR)[:, None]
    return -0.5 * ((obs - mu) / sigma) ** 2 - np.log(sigma) - 0.5 * math.log(2 * math.pi)


def with_heldout(matrix, df, sample, heldout):
    """
    Leave-one-out log2 with PCA held-out residuals where available.

    :param matrix: Two-dimensional numeric matrix, with targets in rows and samples in
        columns.
    :type matrix: numpy.ndarray
    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample
    :param heldout: Reference column names and held-out corrected log2 ratios used to
        estimate target noise.
    :type heldout: tuple

    :returns: Leave-one-out log2 with PCA held-out residuals where available.
    :rtype: tuple[numpy.ndarray, str]
    """
    loo = leave_one_out_log2(matrix)
    if heldout is None:
        return loo, "leave_one_out"
    columns, values = heldout
    # sample_reference_matrix puts the target references first, in order
    target_cols = []
    for r in sample.references:
        if f"{r[0]}{SUFFIX}" in df.columns:
            target_cols.append(f"{r[0]}{SUFFIX}")
    replaced = 0
    for k, column in enumerate(target_cols[: matrix.shape[1]]):
        if column not in columns:
            continue
        held = values[:, columns.index(column)]
        rows = np.isfinite(held) & np.isfinite(loo[:, k])
        loo[rows, k] = held[rows]
        replaced += int(rows.sum())
    if replaced:
        method = "pca_heldout"
    else:
        method = "leave_one_out"
    return loo, method


def sample_target_stats(df, sample, reference_sexes, case_log2, heldout=None):
    """
    Per-row single-exon statistics for ``sample`` aligned with ``df``:
    target_z, target_sd, target_cv, n_refs and p_cn0..p_cn4. With
    ``heldout`` (PCA mode: reference columns, held-out corrected log2), the
    reference spread is measured in the same correction space as the case.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample
    :param reference_sexes: Sample identifiers mapped to Male, Female or Undefined
        reference-sex labels.
    :type reference_sexes: dict[str, str]
    :param case_log2: Observed log2 case-to-reference depth ratio.
    :type case_log2: float or numpy.ndarray
    :param heldout: Reference column names and held-out corrected log2 ratios used to
        estimate target noise. Defaults to ``None``.
    :type heldout: tuple or None

    :returns: Per-row single-exon statistics for ``sample`` aligned with ``df``: target_z,
        target_sd, target_cv, n_refs and p_cn0..p_cn4. With ``heldout`` (PCA mode: reference
        columns, held-out corrected log2), the reference spread is measured in the same
        correction space as the case.
    :rtype: pandas.DataFrame
    """

    matrix = sample_reference_matrix(df, sample, reference_sexes)
    loo, noise_model = with_heldout(matrix, df, sample, heldout)
    centre, sd, n_refs, prior = target_noise(matrix, typical_mask=non_sex_chromosome_mask(df["chr"]), loo=loo)
    case_log2 = np.asarray(case_log2, dtype=float)
    baseline = expected_copies(df, getattr(sample, "gender", "Undefined"))
    post = cn_posteriors(case_log2, centre, sd, baseline)
    stats = pd.DataFrame({
        "chr": df["chr"].astype(str).to_numpy(),
        "start": df["start"].astype(int).to_numpy(),
        "end": df["end"].astype(int).to_numpy(),
        "log2_ratio": case_log2,
        "expected_cn": baseline,
        "target_centre": centre,
        "target_sd": sd,
        # CV of linear depth implied by the log2 SD (delta method)
        "target_cv": sd * math.log(2.0),
        "target_z": (case_log2 - centre) / sd,
        "n_refs": n_refs,
    })
    for cn in range(5):
        stats[f"p_cn{cn}"] = post[:, cn]
    stats.attrs["typical_sd"] = prior
    stats.attrs["noise_model"] = noise_model
    return stats


def assess(row, upper_del_threshold, dup_threshold):
    """
    Target-level test of one stats row: (decision, direction, reasons).
    ``decision`` is (cnvtype, cn, p_alt) when every criterion passes, else
    None; ``direction`` is the tested direction (by the sign of the z-score);
    ``reasons`` lists every failed criterion.

    :param row: Target statistics containing log2_ratio, target_z, n_refs, expected_cn and
        p_cn0 through p_cn4.
    :type row: pandas.Series or dict
    :param upper_del_threshold: Largest log2 depth ratio accepted as a deletion.
    :type upper_del_threshold: float
    :param dup_threshold: Smallest log2 depth ratio accepted as a duplication.
    :type dup_threshold: float

    :returns: Target-level test of one stats row: (decision, direction, reasons).
        ``decision`` is (cnvtype, cn, p_alt) when every criterion passes, else None;
        ``direction`` is the tested direction (by the sign of the z-score); ``reasons``
        lists every failed criterion.
    :rtype: tuple[tuple or None, tuple or None, list[str]]
    """
    log2, z = row["log2_ratio"], row["target_z"]
    if not np.isfinite(log2):
        return None, None, ["no_ratio"]
    if np.isfinite(z):
        is_del = z < 0
    else:
        is_del = log2 < 0
    if is_del:
        cnvtype = "DEL"
    else:
        cnvtype = "DUP"
    p = []
    for cn in range(5):
        p.append(row[f"p_cn{cn}"])
    baseline = row.get("expected_cn", 2.0)
    if not np.isfinite(baseline) or baseline <= 0:
        return None, None, ["no_ploidy_baseline"]
    if is_del:
        choices = list(range(int(baseline)))
        p_alt = 0.0
        for c in choices:
            p_alt += p[c]
        cn = max(choices, key=lambda c: p[c])
        beyond = log2 <= upper_del_threshold
    else:
        choices = list(range(int(baseline) + 1, 5))
        p_alt = 0.0
        for c in choices:
            p_alt += p[c]
        cn = max(choices, key=lambda c: p[c])
        beyond = log2 >= dup_threshold
    reasons = []
    if row["n_refs"] < MIN_TARGET_REFERENCES:
        reasons.append(f"refs<{MIN_TARGET_REFERENCES}")
    if not beyond:
        reasons.append("log2_within_cutoffs")
    if not (np.isfinite(z) and abs(z) >= MIN_TARGET_ZSCORE):
        reasons.append(f"abs_z<{MIN_TARGET_ZSCORE:g}")
    if not (np.isfinite(p_alt) and p_alt >= MIN_CN_POSTERIOR):
        reasons.append(f"posterior<{MIN_CN_POSTERIOR:g}")
    if reasons:
        decision = None
    else:
        decision = (cnvtype, cn, float(p_alt))
    if np.isfinite(p_alt):
        p_alt = float(p_alt)
    else:
        p_alt = np.nan
    return decision, (cnvtype, p_alt), reasons


def classify(row, upper_del_threshold, dup_threshold):
    """
    (cnvtype, cn, p_alt) for a stats row, or None if it is not a call.

    :param row: Target statistics containing log2_ratio, target_z, n_refs, expected_cn and
        p_cn0 through p_cn4.
    :type row: pandas.Series or dict
    :param upper_del_threshold: Largest log2 depth ratio accepted as a deletion.
    :type upper_del_threshold: float
    :param dup_threshold: Smallest log2 depth ratio accepted as a duplication.
    :type dup_threshold: float

    :returns: (cnvtype, cn, p_alt) for a stats row, or None if it is not a call.
    :rtype: tuple[str, int, float] or None
    """
    return assess(row, upper_del_threshold, dup_threshold)[0]


def traced(row, upper_del_threshold, dup_threshold, p_alt):
    """
    Whether a target shows enough signal to appear in the candidate trace.

    :param row: Target statistics containing log2_ratio, target_z, n_refs, expected_cn and
        p_cn0 through p_cn4.
    :type row: pandas.Series or dict
    :param upper_del_threshold: Largest log2 depth ratio accepted as a deletion.
    :type upper_del_threshold: float
    :param dup_threshold: Smallest log2 depth ratio accepted as a duplication.
    :type dup_threshold: float
    :param p_alt: Allele fraction, compatibility fraction or probability used by the
        calculation.
    :type p_alt: float

    :returns: Whether a target shows enough signal to appear in the candidate trace.
    :rtype: bool
    """
    log2, z = row["log2_ratio"], row["target_z"]
    if not np.isfinite(log2):
        return False
    return bool(
        log2 <= upper_del_threshold or log2 >= dup_threshold
        or (np.isfinite(z) and abs(z) >= MIN_TARGET_ZSCORE)
        or (np.isfinite(p_alt) and p_alt >= MIN_CN_POSTERIOR)
    )


def hmm_support(cnvtype, state, posterior, expected_cn=2):
    """
    HMM agreement with a call: the state posterior if the HMM called the
    same direction, otherwise an upper bound (1 - posterior of its state).

    :param cnvtype: Variant direction, usually DEL or DUP.
    :type cnvtype: str
    :param state: Internal HMM state index; neutral state is index 2.
    :type state: int
    :param posterior: Allele fraction, compatibility fraction or probability used by the
        calculation.
    :type posterior: float
    :param expected_cn: Expected biological copy number for the sample's genomic region.
        Defaults to ``2``.
    :type expected_cn: float

    :returns: HMM agreement with a call: the state posterior if the HMM called the same
        direction, otherwise an upper bound (1 - posterior of its state).
    :rtype: float
    """
    state, posterior = int(state), float(posterior)
    copies = state_copy_number(state, expected_cn)
    if cnvtype == "DEL":
        same = copies < expected_cn
    else:
        same = copies > expected_cn
    if same:
        return posterior
    else:
        return max(0.0, 1.0 - posterior)


# --------------------------------------------------------------------------
# Recurrence across the run and panel samples
# --------------------------------------------------------------------------

def cohort_log2(df, sexes):
    """
    (names, rows x samples log2) of every ``*_normalized_final`` column against
    the row median of all of them, on a diploid scale (male chrX/chrY doubled,
    female chrY and undefined-sex non-PAR ignored). PAR recurrence uses
    within-sex medians because X/Y read allocation depends on the reference.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param sexes: Sample identifiers mapped to Male, Female or Undefined reference-sex
        labels.
    :type sexes: dict[str, str]

    :returns: (names, rows x samples log2) of every ``*_normalized_final`` column against
        the row median of all of them, on a diploid scale (male chrX/chrY doubled, female
        chrY and undefined-sex non-PAR ignored). PAR recurrence uses within-sex medians
        because X/Y read allocation depends on the reference.
    :rtype: tuple[list[str], numpy.ndarray]
    """
    columns = []
    for c in df.columns:
        if c.endswith(SUFFIX):
            columns.append(c)
    names = []
    for c in columns:
        names.append(c[: -len(SUFFIX)])
    if not columns:
        return names, np.empty((len(df), 0))
    matrix_items = []
    for name in names:
        matrix_items.append(sexes.get(name, "Undefined"))
    matrix = diploid_depth_matrix(df, columns, matrix_items)
    median = call_quietly(np.nanmedian, matrix, axis=1)
    result = floored_log2_ratio(matrix, median[:, None])
    # PAR read allocation can differ between XX and XY when Y is unmasked.
    # Measure recurrence within sex, matching the case-reference comparison.
    par = np.isin(regions(df), ["X_PAR1", "X_PAR2"])
    for sex in ("Male", "Female", "Undefined"):
        indices = []
        for j, name in enumerate(names):
            if sexes.get(name, "Undefined") == sex:
                indices.append(j)
        if indices and par.any():
            selected = matrix[np.ix_(par, indices)]
            centre = call_quietly(np.nanmedian, selected, axis=1)
            result[np.ix_(par, indices)] = floored_log2_ratio(selected, centre[:, None])
    return names, result


def recurrence(cohort_names, cohort, row, sample_name, cnvtype,
               upper_del_threshold, dup_threshold):
    """
    (n_same_event, n_others, recurrent) for one call.

    :param cohort_names: Sample identifiers in the order of the associated matrix columns.
    :type cohort_names: sequence[str]
    :param cohort: Cohort sample names and row-by-sample log2 ratios, as returned by
        cohort_log2.
    :type cohort: tuple[list[str], numpy.ndarray]
    :param row: Target statistics containing log2_ratio, target_z, n_refs, expected_cn and
        p_cn0 through p_cn4.
    :type row: pandas.Series or dict
    :param sample_name: Sample identifier used in table columns and output names.
    :type sample_name: str
    :param cnvtype: Variant direction, usually DEL or DUP.
    :type cnvtype: str
    :param upper_del_threshold: Largest log2 depth ratio accepted as a deletion.
    :type upper_del_threshold: float
    :param dup_threshold: Smallest log2 depth ratio accepted as a duplication.
    :type dup_threshold: float

    :returns: (n_same_event, n_others, recurrent) for one call.
    :rtype: tuple[int, int, bool]
    """
    others = []
    for j, name in enumerate(cohort_names):
        if name != sample_name:
            others.append(j)
    if others:
        values = cohort[row, others]
    else:
        values = np.array([])
    values = values[np.isfinite(values)]
    n_total = int(values.size)
    if cnvtype == "DEL":
        n_hit = int(np.sum(values <= upper_del_threshold))
    else:
        n_hit = int(np.sum(values >= dup_threshold))
    recurrent = (
        n_total >= MIN_RECURRENCE_COHORT
        and n_hit >= MIN_RECURRENT_SAMPLES
        and n_hit / n_total > MAX_RECURRENCE_FRACTION
    )
    return n_hit, n_total, bool(recurrent)


def call_single_exon_candidates(
    sample, df, reference_sexes, cohort, case_log2, hmm_rows,
    multi_exon_intervals, upper_del_threshold, dup_threshold, heldout=None,
):
    """
    Single-exon candidates of one sample. ``hmm_rows`` maps
    (chr, start, end) -> (state, posterior). Returns a list of dicts and
    stores per-call evidence in ``sample.single_exon_evidence``.

    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample
    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param reference_sexes: Sample identifiers mapped to Male, Female or Undefined
        reference-sex labels.
    :type reference_sexes: dict[str, str]
    :param cohort: Cohort sample names and row-by-sample log2 ratios, as returned by
        cohort_log2.
    :type cohort: tuple[list[str], numpy.ndarray]
    :param case_log2: Observed log2 case-to-reference depth ratio.
    :type case_log2: float or numpy.ndarray
    :param hmm_rows: Target coordinates mapped to HMM state and posterior probability.
    :type hmm_rows: dict
    :param multi_exon_intervals: Multi-target CNV spans by chromosome; overlapping
        single-exon candidates are excluded.
    :type multi_exon_intervals: dict[str, list[tuple[int, int]]]
    :param upper_del_threshold: Largest log2 depth ratio accepted as a deletion.
    :type upper_del_threshold: float
    :param dup_threshold: Smallest log2 depth ratio accepted as a duplication.
    :type dup_threshold: float
    :param heldout: Reference column names and held-out corrected log2 ratios used to
        estimate target noise. Defaults to ``None``.
    :type heldout: tuple or None

    :returns: Single-exon candidates of one sample. ``hmm_rows`` maps (chr, start, end) ->
        (state, posterior). Returns a list of dicts and stores per-call evidence in
        ``sample.single_exon_evidence``.
    :rtype: list[dict]
    """

    stats = sample_target_stats(df, sample, reference_sexes, case_log2, heldout)
    if hasattr(sample, "analysis_json"):
        sample.analysis_json["single_exon_noise"] = stats.attrs["noise_model"]
    windows = offtarget_window_rows(df)
    names, cohort_matrix = cohort
    evidence = {}
    trace = {}
    calls = []
    n_recurrent = 0
    if "exon" in df.columns:
        exons = df["exon"].astype(str).to_numpy()
    else:
        exons = np.full(len(df), ".")
    if "gc" in df.columns:
        gc = df["gc"].to_numpy(dtype=float)
    else:
        gc = np.full(len(df), np.nan)
    if "map" in df.columns:
        mappability = df["map"].to_numpy(dtype=float)
    else:
        mappability = np.full(len(df), np.nan)
    z_all = stats["target_z"].to_numpy(dtype=float)
    chroms = stats["chr"].to_numpy()

    def neighbour_z(i, step):
        """
        z of the nearest on-target target on the same chromosome (0 if none).

        :param i: Zero-based index of the selected target or row.
        :type i: int
        :param step: Benchmark stage identifier used for resuming or resetting a run.
        :type step: str

        :returns: Z of the nearest on-target target on the same chromosome (0 if none).
        :rtype: float
        """
        j = i + step
        while 0 <= j < len(stats) and chroms[j] == chroms[i]:
            if not windows[j]:
                if np.isfinite(z_all[j]):
                    return float(z_all[j])
                else:
                    return 0.0
            j += step
        return 0.0
    # Plain dicts: a pandas row per target is slow on exomes (~250,000 targets)
    stats_rows = stats.to_dict("records")
    for i in range(len(stats)):
        if windows[i]:
            continue
        row = stats_rows[i]
        decision, direction, reasons = assess(row, upper_del_threshold, dup_threshold)
        if direction is None or not traced(row, upper_del_threshold, dup_threshold, direction[1]):
            continue
        cnvtype = direction[0]
        chrom, start, end = row["chr"], int(row["start"]), int(row["end"])
        key = (chrom, start, end)
        state, posterior = hmm_rows.get(key, (2, 1.0))
        n_hit, n_total, recurrent = recurrence(
            names, cohort_matrix, i, sample.name, cnvtype,
            upper_del_threshold, dup_threshold,
        )
        target_posterior = np.nan
        if np.isfinite(direction[1]):
            target_posterior = round(direction[1], 6)
        recurrence_fraction = np.nan
        if n_total:
            recurrence_fraction = round(n_hit / n_total, 4)
        record = {
            "chr": chrom, "start": start, "end": end, "exon": exons[i],
            "svtype": cnvtype,
            "log2_ratio": round(float(row["log2_ratio"]), 4),
            "target_z": round(float(row["target_z"]), 3),
            "target_sd": round(float(row["target_sd"]), 4),
            "n_refs": int(row["n_refs"]),
            "target_posterior": target_posterior,
            "expected_cn": row["expected_cn"],
            "hmm_state": int(state),
            "hmm_posterior": round(float(posterior), 6),
            "recurrence": f"{n_hit}/{n_total}",
            "recurrent": bool(recurrent),
            "recurrence_fraction": recurrence_fraction,
            "gc": gc[i], "map": mappability[i], "length": end - start,
            "z_left": round(neighbour_z(i, -1), 3), "z_right": round(neighbour_z(i, +1), 3),
            "sample_sd": round(float(stats.attrs["typical_sd"]), 4),
            "stage": "target_test",
            "reason": ";".join(reasons),
        }
        trace[key] = record
        if decision is None:
            continue
        cnvtype, cn, p_alt = decision
        overlaps_multi_exon = False
        for m_start, m_end in multi_exon_intervals.get(chrom, []):
            if start < m_end and end > m_start:
                overlaps_multi_exon = True
        if overlaps_multi_exon:
            record.update(stage="multi_exon_overlap", reason="overlaps_multi_exon_candidate")
            continue
        record.update(stage="candidate", reason="")
        n_recurrent += recurrent
        evidence[key] = {
            "target_z": round(float(row["target_z"]), 3),
            "target_sd": round(float(row["target_sd"]), 4),
            "target_cv": round(float(row["target_cv"]), 4),
            "n_refs": int(row["n_refs"]),
            "cn_posterior": round(p_alt, 6),
            "expected_cn": row["expected_cn"],
            "hmm_state": int(state),
            "recurrence": f"{n_hit}/{n_total}",
            "recurrent": recurrent,
        }
        calls.append({
            "chr": chrom,
            "start": start,
            "end": end,
            "index": i,
            "cnvtype": cnvtype,
            "cn": cn,
            "log2_ratio": float(row["log2_ratio"]),
            "target_z": float(row["target_z"]),
            "target_cv": float(row["target_cv"]),
            "cn_posterior": p_alt,
            "hmm_posterior": hmm_support(cnvtype, state, posterior, row["expected_cn"]),
            "recurrent": recurrent,
        })
    sample.add("single_exon_trace", trace)
    sample.add("single_exon_evidence", evidence)
    n_calls = len(calls)
    typical_sd = stats.attrs["typical_sd"]
    noise_model = stats.attrs["noise_model"]
    msg = f" INFO: {sample.name} single-exon candidates: {n_calls} ({n_recurrent} recurrent); typical target SD {typical_sd:.3f} ({noise_model})"
    logging.info(msg)
    return calls


# --------------------------------------------------------------------------
# Candidate trace: last stage reached by every traced target
# --------------------------------------------------------------------------

TRACE_COLUMNS = [
    "chr", "start", "end", "exon", "svtype", "expected_cn", "log2_ratio", "target_z",
    "target_sd", "n_refs", "target_posterior", "hmm_state", "hmm_posterior",
    "recurrence", "recurrent", "recurrence_fraction", "gc", "map", "length",
    "z_left", "z_right", "sample_sd", "stage", "reason", "perbase_z", "perbase_ref_sd",
    "perbase_informative", "perbase_cv", "se_score", "cnv_quality", "filter", "qual",
]


def trace_update(sample, chrom, start, end, stage, reason="", **fields):
    """
    Move a traced target to ``stage``; unknown targets are ignored.

    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample
    :param chrom: Chromosome name, with or without the chr prefix where supported.
    :type chrom: str
    :param start: Start coordinate of the genomic interval.
    :type start: int
    :param end: End coordinate of the genomic interval.
    :type end: int
    :param stage: Stage status or explanation recorded in the analysis diagnostics.
    :type stage: str
    :param reason: Stage status or explanation recorded in the analysis diagnostics.
        Defaults to ``''``.
    :type reason: str
    :param fields: Additional keyword arguments forwarded to the wrapped operation.
    :type fields: dict

    :returns: None.
    :rtype: None
    """
    trace = getattr(sample, "single_exon_trace", None)
    if not trace:
        return
    record = trace.get((str(chrom), int(start), int(end)))
    if record is None:
        return
    record.update(stage=stage, reason=reason, **fields)


def vcf_single_target_records(vcf_path):
    """
    FILTER and QUAL of the single-target calls of a VCF, keyed by (chr, pos, end).

    :param vcf_path: Path to the VCF records processed by this operation.
    :type vcf_path: str or pathlib.Path

    :returns: FILTER and QUAL of the single-target calls of a VCF, keyed by (chr, pos, end).
    :rtype: dict
    """
    records = {}
    with open(vcf_path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            info_items = []
            for kv in fields[7].split(";"):
                if "=" in kv:
                    info_items.append(kv.split("=", 1))
            info = dict(info_items)
            if info.get("NREGIONS") != "1":
                continue
            records[(fields[0], int(fields[1]), int(info.get("END", fields[1])))] = (
                fields[6], fields[5],
            )
    return records


def finalize_trace(sample, vcf_path, output_path):
    """
    Resolve the VCF stage of reported candidates and write the trace TSV.
    Returns {stage: count} (VCF records split by FILTER).

    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample
    :param vcf_path: Path to the VCF records processed by this operation.
    :type vcf_path: str or pathlib.Path
    :param output_path: Destination path for the generated output.
    :type output_path: str or pathlib.Path

    :returns: Resolve the VCF stage of reported candidates and write the trace TSV. Returns
        {stage: count} (VCF records split by FILTER).
    :rtype: dict
    """
    trace = getattr(sample, "single_exon_trace", None) or {}
    if vcf_path and os.path.isfile(vcf_path):
        vcf = vcf_single_target_records(vcf_path)
    else:
        vcf = {}
    for key, record in trace.items():
        if record["stage"] == "accepted":
            record.update(stage="not_scored", reason="no_ratio_rows_in_call")
        if record["stage"] != "reported":
            continue
        hit = vcf.get(key)
        if hit is None:
            # VCF coordinates can differ slightly; fall back to overlap
            # The first VCF record overlapping the target
            hit = None
            for (c, s, e), v in vcf.items():
                if c == key[0] and s < key[2] and e > key[1]:
                    hit = v
                    break
        if hit is None:
            record.update(stage="vcf_dropped", reason="size_or_gc_filter")
        else:
            record.update(stage="vcf", filter=hit[0], qual=hit[1], reason=hit[0])
    rows = sorted(trace.values(), key=lambda r: (r["chr"], r["start"]))
    table = pd.DataFrame(rows, columns=TRACE_COLUMNS)
    table.to_csv(output_path, sep="\t", index=False, na_rep=".")
    counts = {}
    for record in rows:
        if record["stage"] != "vcf":
            label = record["stage"]
        else:
            label = f"vcf:{record['filter']}"
        counts[label] = counts.get(label, 0) + 1
    return counts
