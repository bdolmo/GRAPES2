"""
Coverage-based inference of the sex-chromosome complement.

Adapted from GC_NGS_PIPELINE ``modules/sex_from_coverage.py``:

* chrX copies (0-4) are predicted from the chrX/autosome depth ratio with
  Gaussian likelihoods around the ideal ratios; PARs are excluded.
* chrY presence is classified from the chrY/autosome depth ratio.
* Sex follows chrY when chrY is clearly present (Male) or absent (Female).
  Off-target chrY depth carries a background that overlaps between sexes
  (0.17-0.27 on AGILENT_GLOBAL_V2), so an off-target chrY between the two
  clear levels is "ambiguous" and the sex follows the chrX copy number.
* The karyotype (X, XX, XY, XXY, ...) is reported as QC.

Depth comes from two sources:

* on-target: per-target read counts already produced by TargetDepth;
* off-target: MAPQ-filtered reads in precomputed uniquely mappable windows
  (``annotations/sex/<genome>.sex_windows.bed``) at least ``OFFTARGET_PADDING``
  bp away from any target, so chrX/chrY can be measured even when the panel
  barely targets them.
"""

import bisect
import logging
import os
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from scipy.stats import norm

from modules.utils import bam_index_exists, bare_chromosome, divide_or_none

# PAR coordinates are 1-based and inclusive.
PAR_REGIONS = {
    "hg19": {
        "X": [(60_001, 2_699_520), (154_931_044, 155_260_560)],
        "Y": [(10_001, 2_649_520), (59_034_050, 59_363_566)],
    },
    "hg38": {
        "X": [(10_001, 2_781_479), (155_701_383, 156_030_895)],
        "Y": [(10_001, 2_781_479), (56_887_903, 57_217_415)],
    },
}

# Expected chrX depth divided by autosomal depth.
IDEAL_X_RATIOS = {0: 0.05, 1: 0.5, 2: 1.0, 3: 1.5, 4: 2.0}
X_RATIO_STANDARD_DEVIATION = 0.15
X_COPY_RATIO_TOLERANCE = 0.20
Y_ABSENT_RATIO_MAX = 0.05
Y_PRESENT_RATIO_MIN = 0.15
# Off-target chrY: XX samples reach ~0.27 and XY samples go down to ~0.17, so
# only clearly higher ratios are taken as present on their own.
Y_PRESENT_RATIO_MIN_OFFTARGET = 0.35

# Legacy chrX-only thresholds used only when chrY cannot be assessed.
LEGACY_FEMALE_X_RATIO_MIN = 0.75
LEGACY_MALE_X_RATIO_MAX = 0.65

MIN_ONTARGET_X_TARGETS = 10
MIN_ONTARGET_Y_TARGETS = 3
MIN_OFFTARGET_AUTOSOME_READS = 1000
OFFTARGET_PADDING = 2000
DEFAULT_MAPQ = 20

TYPICAL_KARYOTYPES = {"XX", "XY"}

COMPLEMENT_INTERPRETATIONS = {
    "X": "monosomy_X_compatible",
    "XX": "typical_XX",
    "XY": "typical_XY",
    "XXX": "trisomy_X_compatible",
    "XXY": "Klinefelter_syndrome_compatible",
    "XYY": "47_XYY_compatible",
    "XXXX": "tetrasomy_X_compatible",
    "XXXY": "48_XXXY_compatible",
    "XXXXY": "49_XXXXY_compatible",
}

SEX_WINDOWS_DIR = Path(__file__).resolve().parents[1] / "annotations" / "sex"


# ---------------------------------------------------------------------------
# Region helpers
# ---------------------------------------------------------------------------


def remove_par(chromosome, start, end, par_intervals):
    """
    Remove 1-based inclusive PAR intervals from a 0-based half-open region.

    :param chromosome: Chromosome name, with or without the chr prefix where supported.
    :type chromosome: str
    :param start: Start coordinate of the genomic interval.
    :type start: int
    :param end: End coordinate of the genomic interval.
    :type end: int
    :param par_intervals: PAR boundaries in 1-based inclusive coordinates, converted before
        BED subtraction.
    :type par_intervals: sequence[tuple[int, int]]

    :returns: Remove 1-based inclusive PAR intervals from a 0-based half-open region.
    :rtype: list
    """
    pieces = [(start, end)]
    for par_start, par_end in par_intervals:
        par_start -= 1
        new_pieces = []
        for piece_start, piece_end in pieces:
            if piece_end <= par_start or piece_start >= par_end:
                new_pieces.append((piece_start, piece_end))
                continue
            if piece_start < par_start:
                new_pieces.append((piece_start, par_start))
            if piece_end > par_end:
                new_pieces.append((par_end, piece_end))
        pieces = new_pieces
    result = []
    for s, e in pieces:
        if s < e:
            result.append((chromosome, s, e))
    return result


def sex_windows_path(genome_version):
    """
    Path of the bundled sex-inference windows of ``genome_version``.

    :param genome_version: Reference build used to select PAR coordinates: hg19 or hg38.
    :type genome_version: str

    :returns: Path of the bundled sex-inference windows of ``genome_version``.
    :rtype: str
    """
    return str(SEX_WINDOWS_DIR / f"{genome_version}.sex_windows.bed")


def load_sex_windows(path):
    """
    Windows (chrom, start, end, group) of a sex-inference windows BED.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: Windows (chrom, start, end, group) of a sex-inference windows BED.
    :rtype: list
    """
    windows = []
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, start, end, group = line.rstrip("\n").split("\t")[:4]
            windows.append((chrom, int(start), int(end), group))
    return windows


def exclude_near_targets(windows, targets, padding=OFFTARGET_PADDING):
    """
    Drop windows within ``padding`` bp of any target (chrom naming agnostic).

    :param windows: Off-target bins or windows with coordinates and associated depth
        metadata.
    :type windows: pandas.DataFrame
    :param targets: Target intervals and annotations used by this operation.
    :type targets: sequence or pandas.DataFrame
    :param padding: Number of bases added around the relevant intervals. Defaults to
        ``OFFTARGET_PADDING``.
    :type padding: int

    :returns: Drop windows within ``padding`` bp of any target (chrom naming agnostic).
    :rtype: list
    """
    by_chrom = defaultdict(list)
    for chrom, start, end in targets:
        by_chrom[bare_chromosome(chrom)].append((int(start) - padding, int(end) + padding))
    index = {}
    for chrom, intervals in by_chrom.items():
        intervals.sort()
        merged = []
        for s, e in intervals:
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        starts = []
        ends = []
        for m in merged:
            starts.append(m[0])
            ends.append(m[1])
        index[chrom] = (starts, ends)

    kept = []
    for window in windows:
        chrom, start, end = bare_chromosome(window[0]), window[1], window[2]
        if chrom in index:
            starts, ends = index[chrom]
            i = bisect.bisect_left(starts, end)  # intervals starting before window end
            if i > 0 and ends[i - 1] > start:
                continue
        kept.append(window)
    return kept


# ---------------------------------------------------------------------------
# Depth measurement
# ---------------------------------------------------------------------------


def count_offtarget_reads(bam_path, windows, mapq=DEFAULT_MAPQ):
    """
    Count primary, non-duplicate reads with MAPQ >= ``mapq`` starting inside
    each window. Returns {group: [reads, bases]}.

    :param bam_path: Path to the sample's BAM or CRAM alignment file.
    :type bam_path: str or pathlib.Path
    :param windows: Off-target bins or windows with coordinates and associated depth
        metadata.
    :type windows: pandas.DataFrame
    :param mapq: Minimum or assigned read mapping quality, according to the operation.
        Defaults to ``DEFAULT_MAPQ``.
    :type mapq: int

    :returns: Count primary, non-duplicate reads with MAPQ >= ``mapq`` starting inside each
        window. Returns {group: [reads, bases]}.
    :rtype: dict
    """

    totals = {"autosome": [0, 0], "chrX": [0, 0], "chrY": [0, 0]}
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        contigs = set(bam.references)
        for chrom, start, end, group in windows:
            if chrom in contigs:
                contig = chrom
            else:
                contig = bare_chromosome(chrom)
            if contig not in contigs:
                continue
            reads = 0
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
                reads += 1
            totals[group][0] += reads
            totals[group][1] += end - start
    return totals


def ontarget_depths(raw_df, sample_name, genome_version):
    """
    Sum read counts and target lengths per group from the per-target count
    matrix, excluding PARs. Returns {group: [reads, bases, n_targets]}.

    :param raw_df: Raw or normalized per-target depth table with coordinate and sample
        columns.
    :type raw_df: pandas.DataFrame
    :param sample_name: Sample identifier used in table columns and output names.
    :type sample_name: str
    :param genome_version: Reference build used to select PAR coordinates: hg19 or hg38.
    :type genome_version: str

    :returns: Sum read counts and target lengths per group from the per-target count matrix,
        excluding PARs. Returns {group: [reads, bases, n_targets]}.
    :rtype: dict
    """
    par = PAR_REGIONS.get(genome_version, {"X": [], "Y": []})
    totals = {"autosome": [0.0, 0, 0], "chrX": [0.0, 0, 0], "chrY": [0.0, 0, 0]}
    autosomes = set()
    for i in range(1, 23):
        autosomes.add(str(i))
    for chrom, start, end, count in zip(
        raw_df["chr"], raw_df["start"], raw_df["end"], raw_df[sample_name]
    ):
        bare = bare_chromosome(chrom)
        start, end = int(start), int(end)
        if bare in autosomes:
            group = "autosome"
        elif bare in ("X", "Y"):
            group = f"chr{bare}"
            if remove_par(bare, start, end, par[bare]) != [(bare, start, end)]:
                continue  # skip targets touching a PAR
        else:
            continue
        totals[group][0] += float(count)
        totals[group][1] += end - start
        totals[group][2] += 1
    return totals


# ---------------------------------------------------------------------------
# Classification
# ---------------------------------------------------------------------------


def predict_chrX_copies(x_ratio):
    """
    Predict 0-4 chrX copies; returns (copies or None, probabilities).

    :param x_ratio: Sex-chromosome depth divided by autosomal depth.
    :type x_ratio: float

    :returns: Predict 0-4 chrX copies; returns (copies or None, probabilities).
    :rtype: tuple[int or None, dict]
    """
    likelihoods = {}
    for copies, ideal in IDEAL_X_RATIOS.items():
        likelihoods[copies] = norm.pdf(x_ratio, loc=ideal, scale=X_RATIO_STANDARD_DEVIATION)
    total = sum(likelihoods.values())
    probabilities = {}
    for c, v in likelihoods.items():
        if total:
            probabilities[c] = v / total
        else:
            probabilities[c] = 0.0
    closest = min(IDEAL_X_RATIOS, key=lambda c: abs(x_ratio - IDEAL_X_RATIOS[c]))
    if abs(x_ratio - IDEAL_X_RATIOS[closest]) > X_COPY_RATIO_TOLERANCE:
        return None, probabilities
    return closest, probabilities


def classify_chrY(y_ratio, source=None):
    """
    absent / present / ambiguous (unknown if not measured).

    :param y_ratio: Sex-chromosome depth divided by autosomal depth.
    :type y_ratio: float
    :param source: Coverage source used for inference, such as on-target or off-target
        counts. Defaults to ``None``.
    :type source: str or None

    :returns: Absent / present / ambiguous (unknown if not measured).
    :rtype: str
    """
    if y_ratio is None:
        return "unknown"
    if source == "off_target":
        present_min = Y_PRESENT_RATIO_MIN_OFFTARGET
    else:
        present_min = Y_PRESENT_RATIO_MIN
    if y_ratio <= Y_ABSENT_RATIO_MAX:
        return "absent"
    if y_ratio >= present_min:
        return "present"
    return "ambiguous"


def classify_sex(x_ratio, y_ratio, y_source=None):
    """
    Return the inference result for given chrX and chrY ratios (either may be
    None when it could not be measured).

    :param x_ratio: Sex-chromosome depth divided by autosomal depth.
    :type x_ratio: float
    :param y_ratio: Sex-chromosome depth divided by autosomal depth.
    :type y_ratio: float
    :param y_source: Coverage source used for inference, such as on-target or off-target
        counts. Defaults to ``None``.
    :type y_source: str or None

    :returns: The inference result for given chrX and chrY ratios (either may be None when
        it could not be measured).
    :rtype: dict
    """
    x_copies, probabilities = (None, None)
    if x_ratio is not None:
        x_copies, probabilities = predict_chrX_copies(x_ratio)
    y_state = classify_chrY(y_ratio, y_source)

    if y_state == "present":
        sex, basis = "Male", "chrY"
    elif y_state == "absent":
        sex, basis = "Female", "chrY"
    elif y_state == "ambiguous" and x_copies in (1, 2):
        # chrY cannot tell XX from XY here: take the typical complement for
        # the chrX dosage. A 45,X sample with chrY background is not
        # distinguishable from XY and is reported as XY.
        if x_copies == 1:
            sex = "Male"
        else:
            sex = "Female"
        basis = "chrX_copies"
    elif x_ratio is not None and x_ratio >= LEGACY_FEMALE_X_RATIO_MIN:
        sex, basis = "Female", "chrX_only"
    elif x_ratio is not None and 0 < x_ratio <= LEGACY_MALE_X_RATIO_MAX:
        sex, basis = "Male", "chrX_only"
    else:
        sex, basis = "Undefined", "indeterminate"

    karyotype = "unknown"
    if x_copies is not None and y_state in ("present", "absent"):
        karyotype = "X" * x_copies
        if y_state == "present":
            karyotype = f"{karyotype}Y"
        if not karyotype:
            karyotype = "unknown"
    elif basis == "chrX_copies":
        if x_copies == 1:
            karyotype = "XY"
        else:
            karyotype = "XX"
    if karyotype != "unknown":
        interpretation = COMPLEMENT_INTERPRETATIONS.get(karyotype, "atypical_sex_chromosome_complement")
    else:
        interpretation = "indeterminate"

    rounded_x_ratio = None
    if x_ratio is not None:
        rounded_x_ratio = round(x_ratio, 4)
    rounded_y_ratio = None
    if y_ratio is not None:
        rounded_y_ratio = round(y_ratio, 4)
    rounded_probabilities = None
    if probabilities:
        rounded_probabilities = {}
        for copies, probability in probabilities.items():
            rounded_probabilities[copies] = round(probability, 4)
    return {
        "sex": sex,
        "sex_basis": basis,
        "karyotype": karyotype,
        "interpretation": interpretation,
        "chrX_to_autosome_ratio": rounded_x_ratio,
        "chrY_to_autosome_ratio": rounded_y_ratio,
        "predicted_chrX_copies": x_copies,
        "chrX_copy_probabilities": rounded_probabilities,
        "chrY_state": y_state,
    }


def reference_sex(sex, karyotype, sex_basis=None):
    """
    Sex to use when a sample serves as a reference on chrX/chrY.

    * Typical XX/XY: the sample's sex.
    * Unknown karyotype (chrX copy number ambiguous) but sex clearly set by
      chrY: the chrY-determined sex.
    * Atypical karyotypes (X, XXY, XXX, ...) or undetermined sex: Undefined,
      i.e. not used on sex chromosomes.

    :param sex: Sample sex or chromosome-complement label used to select the regional
        baseline.
    :type sex: str
    :param karyotype: Inferred sex-chromosome complement, such as XX, XY or XXY.
    :type karyotype: str
    :param sex_basis: Evidence source used to infer sample sex. Defaults to ``None``.
    :type sex_basis: str or None

    :returns: Sex to use when a sample serves as a reference on chrX/chrY.
    :rtype: str
    """
    if karyotype in TYPICAL_KARYOTYPES:
        return sex
    if karyotype == "unknown" and sex_basis == "chrY" and sex in ("Male", "Female"):
        return sex
    return "Undefined"


MIN_CALIBRATION_SAMPLES = 3
EXPECTED_X_RATIO_BY_CHRY = {"present": IDEAL_X_RATIOS[1], "absent": IDEAL_X_RATIOS[2]}


def estimate_chrX_calibration(results):
    """
    Per chrX source (on/off-target), the factor that maps observed chrX
    ratios onto the ideal scale (XY = 0.5, XX = 1.0).

    Capture designs differ in chrX efficiency, so raw chrX/autosome ratios
    can sit on a shifted scale (e.g. 0.75/1.5 instead of 0.5/1.0) while the
    2x gap between sexes is preserved. Samples whose sex is clear from chrY
    anchor the scale: factor = median(expected / observed). Requires at least
    MIN_CALIBRATION_SAMPLES such samples for a source.

    :param results: Inference or analysis result records, as described above.
    :type results: dict or sequence[dict]

    :returns: Per chrX source (on/off-target), the factor that maps observed chrX ratios
        onto the ideal scale (XY = 0.5, XX = 1.0).
    :rtype: dict
    """
    estimates = defaultdict(list)
    for result in results:
        observed = result.get("chrX_ratio_observed", result.get("chrX_to_autosome_ratio"))
        expected = EXPECTED_X_RATIO_BY_CHRY.get(result.get("chrY_state"))
        if expected is None or not observed or observed <= 0:
            continue
        estimates[result.get("chrX_source")].append(expected / observed)
    factors = {}
    for source, values in estimates.items():
        if source in ("on_target", "off_target") and len(values) >= MIN_CALIBRATION_SAMPLES:
            factors[source] = {"factor": round(float(np.median(values)), 6), "n_samples": len(values)}
    return factors


def apply_chrX_calibration(result, calibration):
    """
    Re-classify ``result`` with its chrX ratio rescaled by ``calibration``.

    :param result: Inference or analysis result records, as described above.
    :type result: dict or sequence[dict]
    :param calibration: Stored or cohort-derived sex-chromosome depth calibration.
    :type calibration: dict

    :returns: Re-classify ``result`` with its chrX ratio rescaled by ``calibration``.
    :rtype: dict
    """
    source = result.get("chrX_source")
    observed = result.get("chrX_ratio_observed", result.get("chrX_to_autosome_ratio"))
    entry = (calibration or {}).get(source)
    if observed is None or not entry:
        result.setdefault("chrX_ratio_observed", observed)
        result.setdefault("chrX_calibration_factor", None)
        return result
    factor = entry["factor"]
    calibrated = classify_sex(observed * factor, result.get("chrY_to_autosome_ratio"),
                              result.get("chrY_source"))
    keep = {}
    for k, v in result.items():
        if k not in calibrated:
            keep[k] = v
    calibrated.update(keep)
    calibrated["chrX_ratio_observed"] = observed
    calibrated["chrX_calibration_factor"] = factor
    calibrated["chrX_calibration_source"] = entry.get("origin", "cohort")
    return calibrated


def infer_sex(ontarget, offtarget):
    """
    Combine on-target and off-target depth into one inference result.

    ``ontarget``: {group: [reads, bases, n_targets]}
    ``offtarget``: {group: [reads, bases]} or None

    :param ontarget: On-target coverage evidence used for sex-chromosome inference.
    :type ontarget: bool
    :param offtarget: Off-target coverage evidence used for sex-chromosome inference.
    :type offtarget: dict

    :returns: Combine on-target and off-target depth into one inference result.
    :rtype: dict
    """
    on_auto = divide_or_none(ontarget["autosome"][0], ontarget["autosome"][1])
    off_ok = offtarget is not None and offtarget["autosome"][0] >= MIN_OFFTARGET_AUTOSOME_READS
    if off_ok:
        off_auto = divide_or_none(*offtarget["autosome"])
    else:
        off_auto = None

    x_ratio, x_source = None, "unavailable"
    if ontarget["chrX"][2] >= MIN_ONTARGET_X_TARGETS and on_auto:
        x_ratio = divide_or_none(divide_or_none(ontarget["chrX"][0], ontarget["chrX"][1]), on_auto)
        x_source = "on_target"
    elif off_ok and offtarget["chrX"][1] > 0:
        x_ratio = divide_or_none(divide_or_none(*offtarget["chrX"]), off_auto)
        x_source = "off_target"

    y_ratio, y_source = None, "unavailable"
    if ontarget["chrY"][2] >= MIN_ONTARGET_Y_TARGETS and on_auto:
        y_ratio = divide_or_none(divide_or_none(ontarget["chrY"][0], ontarget["chrY"][1]), on_auto)
        y_source = "on_target"
    elif off_ok and offtarget["chrY"][1] > 0:
        y_ratio = divide_or_none(divide_or_none(*offtarget["chrY"]), off_auto)
        y_source = "off_target"

    result = classify_sex(x_ratio, y_ratio, y_source)
    offtarget_reads = {"autosome": None, "chrX": None, "chrY": None}
    if offtarget is not None:
        for group in offtarget_reads:
            offtarget_reads[group] = offtarget[group][0]
    result.update(
        {
            "chrX_source": x_source,
            "chrY_source": y_source,
            "ontarget_chrX_targets": ontarget["chrX"][2],
            "ontarget_chrY_targets": ontarget["chrY"][2],
            "offtarget_autosome_reads": offtarget_reads["autosome"],
            "offtarget_chrX_reads": offtarget_reads["chrX"],
            "offtarget_chrY_reads": offtarget_reads["chrY"],
        }
    )
    return result


# ---------------------------------------------------------------------------
# Pipeline integration
# ---------------------------------------------------------------------------


def offtarget_worker(job):
    """
    Off-target read counts of one BAM (``job`` = (bam path, windows)), or None
    when the BAM is missing or not indexed: sex is then inferred from
    on-target depth only.

    :param job: Worker inputs, including the BAM path and extraction settings.
    :type job: tuple

    :returns: Off-target read counts of one BAM (``job`` = (bam path, windows)), or None
        when the BAM is missing or not indexed: sex is then inferred from on-target depth
        only.
    :rtype: dict or None
    """
    bam_path, windows = job
    if not os.path.isfile(bam_path) or not bam_index_exists(bam_path):
        msg = f" WARNING: Off-target sex counting skipped for {bam_path}: BAM or its index not found"
        logging.warning(msg)
        return None
    return count_offtarget_reads(bam_path, windows)


def infer_sample_sexes(sample_list, analysis_dict):
    """
    Infer sex/karyotype for every sample and store it on the sample object
    (``gender``, ``karyotype``, ``sex_inference``) and in its analysis JSON.

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: Infer sex/karyotype for every sample and store it on the sample object
        (``gender``, ``karyotype``, ``sex_inference``) and in its analysis JSON.
    :rtype: list[Sample]
    """

    genome_version = analysis_dict.get("genome_version")
    if genome_version not in PAR_REGIONS:
        msg = f" WARNING: Unknown genome version {genome_version!r} for sex inference; PARs are not excluded"
        logging.warning(msg)
    raw_df = pd.read_csv(analysis_dict["unified_raw_depth"], sep="\t")
    targets = list(zip(raw_df["chr"], raw_df["start"], raw_df["end"]))

    windows_file = analysis_dict.get("sex_windows")
    if not windows_file and genome_version in PAR_REGIONS:
        windows_file = sex_windows_path(genome_version)
    if not windows_file:
        windows_file = ""
    windows = []
    if windows_file and os.path.isfile(windows_file):
        windows = exclude_near_targets(load_sex_windows(windows_file), targets)
    else:
        msg = f" WARNING: Sex-inference windows not found ({windows_file}); using on-target depth only"
        logging.warning(msg)

    offtarget_results = [None] * len(sample_list)
    if windows:
        jobs = []
        for sample in sample_list:
            jobs.append((sample.bam, windows))
        threads = max(1, min(int(analysis_dict.get("threads", 1)), len(jobs)))
        if threads > 1:
            with Pool(processes=threads) as pool:
                offtarget_results = pool.map(offtarget_worker, jobs)
        else:
            offtarget_results = []
            for job in jobs:
                offtarget_results.append(offtarget_worker(job))

    results = []
    for sample, offtarget in zip(sample_list, offtarget_results):
        ontarget = ontarget_depths(raw_df, sample.name, genome_version)
        result = infer_sex(ontarget, offtarget)
        result["chrX_ratio_observed"] = result["chrX_to_autosome_ratio"]
        results.append(result)

    # Calibrate the chrX scale on this cohort; sources without enough samples
    # fall back to a calibration provided by a reference panel, if any.
    reference_panel = analysis_dict.get("reference_panel")
    if not analysis_dict.get("sex_calibration") and reference_panel and os.path.isfile(reference_panel):
        # Imported here, not at the top: reference_panel imports this module (circular import)
        from modules.reference_panel import read_panel_metadata

        panel_metadata = read_panel_metadata(reference_panel)
        analysis_dict["sex_calibration"] = panel_metadata.get("sex_calibration")
    calibration = estimate_chrX_calibration(results)
    for entry in calibration.values():
        entry["origin"] = "cohort"
    for source, entry in (analysis_dict.get("sex_calibration") or {}).items():
        if source not in calibration and entry and entry.get("factor"):
            calibration[source] = {**entry, "origin": "reference_panel"}
    for source, entry in calibration.items():
        factor = entry["factor"]
        origin = entry["origin"]
        n_samples = entry.get("n_samples", "?")
        msg = f" INFO: chrX ratio calibration ({source}): x{factor:.3f} from {origin} ({n_samples} samples)"
        logging.info(msg)
    analysis_dict["sex_calibration_used"] = calibration

    for sample, result in zip(sample_list, results):
        result = apply_chrX_calibration(result, calibration)
        sample.add("gender", result["sex"])
        sample.add("karyotype", result["karyotype"])
        sample.add("sex_inference", result)
        if hasattr(sample, "analysis_json"):
            sample.analysis_json["sex_inference"] = result

        message = (
            f" INFO: {sample.name}\tsex={result['sex']} ({result['sex_basis']})"
            f"\tkaryotype={result['karyotype']}"
            f"\tchrX/auto={result['chrX_to_autosome_ratio']} [{result['chrX_source']}]"
            f"\tchrY/auto={result['chrY_to_autosome_ratio']} [{result['chrY_source']}]"
        )
        logging.info(message)
        if reference_sex(result["sex"], result["karyotype"], result["sex_basis"]) == "Undefined":
            karyotype = result["karyotype"]
            interpretation = result["interpretation"]
            msg = (
                f" WARNING: {sample.name} has karyotype '{karyotype}' ({interpretation}); it will not be used as a "
                "chrX/chrY reference"
            )
            logging.warning(msg)
    return sample_list
