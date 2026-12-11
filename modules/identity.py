"""
Run identity and per-sample QC verdict.

* ``method_signature``: GRAPES2 version, method versions (normalization,
  ratios, reference-panel format), the reference panel used (name, md5) and
  the key parameters. Written to every sample JSON and the VCF header, so a
  call set can always be traced to how it was produced.
* ``sample_qc_verdict``: one PASS / WARN / FAIL status per sample with
  machine-readable reasons, shown identically in JSON and VCF.
"""
import os

import numpy as np

from modules import call, noise_filter, offtarget, normalize, single_exon
from modules.normalize import normalization_method
from modules.ratio import RATIO_METHOD
from modules.reference_panel import REFERENCE_FORMAT_VERSION, grapes_version, read_panel_metadata
from modules.single_exon import SINGLE_EXON_METHOD
from modules.utils import file_md5

# QC thresholds
MIN_MEAN_REFERENCE_CORRELATION = 0.90  # raw Spearman of selected references
MAX_LOG2_NOISE = 0.30                  # mean |log2 ratio - median| over rows
TYPICAL_KARYOTYPES = {"XX", "XY", "unknown"}

PARAMETER_KEYS = (
    "genome_version",
    "min_reference_correlation",
    "min_reference_samples",
    "max_reference_samples",
    "max_target_cv",
    "upper_del_cutoff",
    "lower_dup_cutoff",
    "panel_target_filter",
    "exon_length_correction",
    "offtarget",
    "offtarget_bin_size",
    "single_exon_cnv",
    "single_exon_calling",
    "experimental_pca",
    "segmentation",
    "hmm_transitions",
    "hmm_cnv_persistence",
    "hmm_outlier_weight",
    "min_hmm_mappability",
)


def method_signature(analysis_dict):

    """
    How a call set was produced: GRAPES2 and method versions, the reference panel
    used (name, md5, format), the key parameters and the fixed thresholds.

    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: How a call set was produced: GRAPES2 and method versions, the reference panel
        used (name, md5, format), the key parameters and the fixed thresholds.
    :rtype: dict
    """
    signature_items = {}
    for k in PARAMETER_KEYS:
        if k in analysis_dict:
            signature_items[k] = analysis_dict.get(k)
    signature = {
        "grapes_version": grapes_version(),
        "normalization": normalization_method(analysis_dict),
        "ratio": RATIO_METHOD,
        "single_exon": SINGLE_EXON_METHOD,
        "reference_panel": None,
        "parameters": signature_items,
    }
    panel = analysis_dict.get("reference_panel")
    if panel and os.path.isfile(panel):

        meta = read_panel_metadata(panel)
        signature["reference_panel"] = {
            "name": meta.get("name"),
            "path": os.path.abspath(panel),
            "md5": file_md5(panel),
            "created": meta.get("created"),
            "format_version": meta.get("format_version", REFERENCE_FORMAT_VERSION),
            "offtarget": bool(meta.get("offtarget")),
        }
    if analysis_dict.get("offtarget_windows"):
        signature["offtarget_windows"] = analysis_dict["offtarget_windows"]
    signature["thresholds"] = fixed_thresholds()
    return signature


def fixed_thresholds():
    """
    Built-in thresholds (module constants), recorded with every run.

    :returns: Built-in thresholds (module constants), recorded with every run.
    :rtype: dict
    """

    return {
        "calling": {
            "max_event_log2_sd": call.MAX_EVENT_LOG2_SD,
            "min_event_bp": call.MIN_EVENT_BP,
            "min_hmm_posterior": call.MIN_HMM_POSTERIOR,
            "min_abs_zscore": call.MIN_ABS_ZSCORE,
            "min_single_exon_references": call.MIN_SINGLE_EXON_REFERENCES,
        },
        "single_exon": single_exon.thresholds(),
        "ploidy": "regional_par_v1",
        "normalization": {
            "gc_bin_width": normalize.GC_BIN_WIDTH,
            "gc_min_rows_per_bin": normalize.GC_MIN_ROWS_PER_BIN,
            "gc_smooth_half_window": normalize.GC_SMOOTH_HALF_WINDOW,
        },
        "noise_filter": {"min_pool_samples": noise_filter.MIN_POOL_SAMPLES},
        "offtarget": {
            "min_mapq": offtarget.OFFTARGET_MIN_MAPQ,
            "padding": offtarget.OFFTARGET_PADDING,
            "reads_per_window": offtarget.READS_PER_WINDOW,
            "min_window_bp": offtarget.MIN_WINDOW_BP,
            "max_window_bp": offtarget.MAX_WINDOW_BP,
            "min_window_fraction": offtarget.MIN_WINDOW_FRACTION,
        },
        "qc": {
            "min_mean_reference_correlation": MIN_MEAN_REFERENCE_CORRELATION,
            "max_log2_noise": MAX_LOG2_NOISE,
        },
    }


def sample_qc_verdict(sample, analysis_dict):
    """
    PASS, WARN or FAIL with reasons:

    * FAIL ``too_few_references``: fewer than --min_reference_samples.
    * WARN ``low_reference_correlation``: mean raw Spearman < 0.90.
    * WARN ``high_noise``: log2-ratio noise > 0.30.
    * WARN ``sex_undetermined`` / ``atypical_sex_chromosomes``.
    * WARN ``no_offtarget_references``: off-target requested, none usable.

    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: PASS, WARN or FAIL with reasons:.
    :rtype: dict
    """
    reasons = []
    if str(getattr(sample, "analyzable", "True")) == "False":
        reasons.append("too_few_references")
    correlation = getattr(sample, "mean_raw_reference_correlation", None)
    if correlation is not None and float(correlation) < MIN_MEAN_REFERENCE_CORRELATION:
        reasons.append("low_reference_correlation")
    noise = getattr(sample, "log2_mad", None)
    if noise is not None and float(noise) > MAX_LOG2_NOISE:
        reasons.append("high_noise")
    sex = getattr(sample, "gender", "Undefined")
    if sex not in ("Male", "Female"):
        reasons.append("sex_undetermined")
    elif getattr(sample, "karyotype", "unknown") not in TYPICAL_KARYOTYPES:
        reasons.append("atypical_sex_chromosomes")
    if analysis_dict.get("offtarget") and getattr(sample, "offtarget_references", None) == []:
        reasons.append("no_offtarget_references")
    json_data = getattr(sample, "analysis_json", {}) or {}

    if "too_few_references" in reasons:
        status = "FAIL"
    elif reasons:
        status = "WARN"
    else:
        status = "PASS"
    return {
        "status": status,
        "reasons": reasons,
        "metrics": {
            "reference_count": json_data.get("reference_count"),
            "mean_raw_reference_correlation": correlation,
            "log2_noise": noise,
            "sex": sex,
            "karyotype": getattr(sample, "karyotype", "unknown"),
        },
    }


def vcf_header_lines(sample):
    """
    ##GRAPES2 and extended ##SAMPLE header lines (no spaces/commas in values).

    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample

    :returns: ##GRAPES2 and extended ##SAMPLE header lines (no spaces/commas in values).
    :rtype: list
    """
    signature = getattr(sample, "method_signature", None) or {}
    verdict = getattr(sample, "qc_verdict", None) or {}
    panel = signature.get("reference_panel") or {}
    sex_info = getattr(sample, "sex_inference", None) or {}
    lines = []
    if signature:
        lines.append(
            f'##GRAPES2=<Version={signature.get("grapes_version")},'
            f'Normalization={signature.get("normalization")},Ratio={signature.get("ratio")},'
            f'SingleExon={signature.get("single_exon")},'
            f'ReferencePanel={panel.get("name") or "none"},PanelMD5={panel.get("md5") or "none"}>'
        )
    metrics = verdict.get("metrics", {})
    lines.append(
        f'##SAMPLE=<ID={sample.name},Sex={getattr(sample, "gender", "Undefined")},'
        f'Karyotype={getattr(sample, "karyotype", "unknown")},'
        f'ChrXRatio={sex_info.get("chrX_to_autosome_ratio")},'
        f'ChrYRatio={sex_info.get("chrY_to_autosome_ratio")},'
        f'QC={verdict.get("status", "NA")},'
        f'QCReasons={"|".join(verdict.get("reasons", [])) or "none"},'
        f'References={metrics.get("reference_count")},'
        f'MeanReferenceCorrelation={metrics.get("mean_raw_reference_correlation")}>'
    )
    return lines


def json_default(value):
    """
    json.dump fallback for numpy scalars/arrays and other objects.

    :param value: Value to inspect, convert or format.
    :type value: object

    :returns: Json.dump fallback for numpy scalars/arrays and other objects.
    :rtype: str or list
    """
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, np.ndarray):
        return value.tolist()
    return str(value)
