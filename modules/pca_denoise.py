"""Experimental reference-only PCA denoising of library-scaled target depths.

References are observations and targets are features. The test sample never
contributes to the feature mask, centering, or SVD. Robust projection limits
the influence of focal case CNVs on its technical-factor coefficients.
"""

import json
import logging
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from modules.ploidy import PLOIDY_METHOD
from modules.utils import (
    atomic_output_path,
    atomic_write_dataframe,
    int_or_none,
    stage_manifest_matches,
    update_stage_manifest,
    validate_delimited_file,
    work_folder,
    median_absolute_deviation,
    weighted_median,
)


PCA_METHOD = "reference_only_log2_pca_huber_v3_library"
META_COLUMNS = ["chr", "start", "end", "exon", "gc", "map"]
DEPTH_COLUMNS = META_COLUMNS + [
    "normalized_depth", "bg_mean", "bg_std", "raw_log2_ratio",
    "corrected_log2_ratio", "technical_log2", "pca_applied",
]


def setting(analysis, key, default):
    """
    analysis[key], or ``default`` when it is missing or None.

    :param analysis: Run configuration, stage paths and cached analysis metadata; updated in
        place by pipeline stages.
    :type analysis: dict
    :param key: Field or column name to retrieve or update.
    :type key: str
    :param default: Fallback value when an input is absent or unusable.
    :type default: object

    :returns: Analysis[key], or ``default`` when it is missing or None.
    :rtype: object
    """
    value = analysis.get(key)
    if value is None:
        return default
    else:
        return value


def pca_settings(analysis):
    """
    Settings of the experimental PCA denoising, read from analysis_dict with defaults.
    pca_components must be "auto" or an integer.

    :param analysis: Run configuration, stage paths and cached analysis metadata; updated in
        place by pipeline stages.
    :type analysis: dict

    :returns: Settings of the experimental PCA denoising, read from analysis_dict with
        defaults. pca_components must be "auto" or an integer.
    :rtype: dict
    :raises ValueError: pca_components must be 'auto' or an integer >= 0.
    """
    requested = analysis.get("pca_components", 1)
    if str(requested).lower() == "auto":
        components = "auto"
    else:
        components = int_or_none(requested)
    if components is None:
        raise ValueError("pca_components must be 'auto' or an integer >= 0")
    settings = {
        "method": PCA_METHOD,
        "enabled": bool(analysis.get("experimental_pca", False)),
        "components": components,
        "max_components": int(analysis.get("pca_max_components", 3)),
        "min_noise_reduction": float(analysis.get("pca_min_noise_reduction", 0.10)),
        "min_cnv_retention": float(analysis.get("pca_min_cnv_retention", 0.90)),
        "min_references": int(analysis.get("pca_min_reference_samples", 5)),
        "min_targets": int(analysis.get("pca_min_targets", 50)),
        "min_reference_depth": 0.2,
        # Targets used to fit PCA: GC 20-80 unless --min_gc/--max_gc are set
        # (those flags default to off for calling)
        "min_gc": float(setting(analysis, "min_gc", 20)),
        "max_gc": float(setting(analysis, "max_gc", 80)),
        "min_mappability": float(setting(analysis, "min_mappability", 30)),
    }
    if components != "auto" and components < 0:
        raise ValueError("pca_components must be 'auto' or an integer >= 0")
    if settings["max_components"] < 1:
        raise ValueError("pca_max_components must be >= 1")
    for name in ("min_noise_reduction", "min_cnv_retention"):
        if not 0 < settings[name] < 1:
            raise ValueError(f"pca_{name} must be between 0 and 1 (exclusive)")
    if settings["min_references"] < 3:
        raise ValueError("pca_min_reference_samples must be >= 3")
    if settings["min_targets"] < 10:
        raise ValueError("pca_min_targets must be >= 10")
    return settings


@dataclass
class ReferencePCA:
    indices: np.ndarray
    center: np.ndarray
    components: np.ndarray
    background_median: np.ndarray
    background_std: np.ndarray
    explained_variance_ratio: np.ndarray
    weights: np.ndarray = None
    score_scale: np.ndarray = None
    calibration: dict = None


@dataclass
class ReferenceBasis:
    indices: np.ndarray
    center: np.ndarray
    centered: np.ndarray
    singular_values: np.ndarray
    components: np.ndarray
    weights: np.ndarray


def target_groups(df):
    """
    Infer original regions from touching windows with the same BED label.

    Labels alone need not identify an exon or a gene. Separate intervals with
    the same label remain separate; touching split windows stay together.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame

    :returns: Infer original regions from touching windows with the same BED label.
    :rtype: numpy.ndarray
    """
    groups = np.empty(len(df), dtype=int)
    next_group = 0
    positions = pd.DataFrame({
        "chrom": df["chr"].astype(str).to_numpy(),
        "label": df["exon"].astype(str).to_numpy(),
        "start": df["start"].to_numpy(), "end": df["end"].to_numpy(),
        "position": np.arange(len(df)),
    }).sort_values(["chrom", "label", "start", "end"], kind="stable")
    previous = None
    last_end = None
    for row in positions.itertuples(index=False):
        key = (row.chrom, row.label)
        if key != previous or row.start > last_end:
            group = next_group
            next_group += 1
            last_end = row.end
        else:
            last_end = max(last_end, row.end)
        groups[row.position] = group
        previous = key
    return groups


def qualified_targets(df, refs, settings):
    """
    Targets usable to fit the PCA: autosomal, not off-target windows, GC and
    mappability in range, and enough depth in every reference.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param refs: Selected reference columns or reference data; see the function's matrix
        layout.
    :type refs: sequence or numpy.ndarray
    :param settings: Settings controlling filtering, normalization or the current operation.
    :type settings: dict

    :returns: Targets usable to fit the PCA: autosomal, not off-target windows, GC and
        mappability in range, and enough depth in every reference.
    :rtype: numpy.ndarray
    """
    chrom = df["chr"].astype(str).str.removeprefix("chr")
    eligible_values = []
    for i in range(1, 23):
        eligible_values.append(str(i))
    eligible = chrom.isin(eligible_values).to_numpy()
    eligible &= ~df["exon"].astype(str).str.contains("pwindow", regex=False).to_numpy()
    eligible &= df["gc"].between(settings["min_gc"], settings["max_gc"]).to_numpy()
    eligible &= (df["map"] >= settings["min_mappability"]).to_numpy()
    eligible &= np.all(np.isfinite(refs) & (refs > 0), axis=0)
    eligible &= np.median(refs, axis=0) >= settings["min_reference_depth"]
    return eligible


def reference_basis(df, reference_columns, settings, weighted=False):
    """
    One SVD supports all candidate component counts in a training fold.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param reference_columns: Normalized-depth column names of the selected reference
        samples, in matrix order.
    :type reference_columns: sequence[str]
    :param settings: Settings controlling filtering, normalization or the current operation.
    :type settings: dict
    :param weighted: Weight target groups or observations when fitting the reference
        decomposition. Defaults to ``False``.
    :type weighted: bool

    :returns: Reusable reference decomposition, or None on failure, and a fitting-status
        string.
    :rtype: tuple[ReferenceBasis or None, str]
    """
    refs = df[reference_columns].to_numpy(dtype=float).T
    indices = np.flatnonzero(qualified_targets(df, refs, settings))
    if len(indices) < settings["min_targets"]:
        return None, "insufficient_qualified_targets"

    logs = np.log2(refs[:, indices])
    center = logs.mean(axis=0)
    centered = logs - center
    weights = None
    if weighted:
        groups = target_groups(df)[indices]
        _, inverse, counts = np.unique(groups, return_inverse=True, return_counts=True)
        weights = 1.0 / counts[inverse]
    if weighted:
        root_weights = np.sqrt(weights)
    else:
        root_weights = np.ones(len(indices))
    _, singular_values, loadings = np.linalg.svd(centered * root_weights, full_matrices=False)
    tolerance = np.finfo(float).eps * max(centered.shape) * max(singular_values[0], 1.0)
    rank = int(np.count_nonzero(singular_values > tolerance))
    # Keep at least one reference residual degree of freedom.
    if settings["components"] == "auto":
        requested = settings["max_components"]
    else:
        requested = settings["components"]
    count = min(requested, len(reference_columns) - 2, rank)
    if count == 0:
        return None, "no_reference_variation"
    return ReferenceBasis(indices, center, centered, singular_values,
                          loadings[:count] / root_weights, weights), "applied"


def model_from_basis(basis, count):
    """
    ReferencePCA model that keeps the first ``count`` components of ``basis``.

    :param basis: Fitted model or reusable decomposition described above.
    :type basis: object
    :param count: Number of components, observations or items selected by the operation.
    :type count: int

    :returns: ReferencePCA model that keeps the first ``count`` components of ``basis``.
    :rtype: ReferencePCA
    """
    components = basis.components[:count]
    if basis.weights is None:
        weighted = basis.centered
    else:
        weighted = basis.centered * basis.weights
    ref_noise = (weighted @ components.T) @ components
    corrected_refs = np.exp2(np.clip(basis.centered + basis.center - ref_noise, -1022, 1023))
    explained = basis.singular_values[:count] ** 2 / np.sum(basis.singular_values ** 2)
    return ReferencePCA(basis.indices, basis.center, components, np.median(corrected_refs, axis=0),
                        np.std(corrected_refs, axis=0), explained, basis.weights,
                        basis.singular_values[:count] / np.sqrt(len(basis.centered) - 1))


def fit_reference_pca(df, reference_columns, settings):
    """
    Fit only qualified autosomal on-target features from references.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param reference_columns: Normalized-depth column names of the selected reference
        samples, in matrix order.
    :type reference_columns: sequence[str]
    :param settings: Settings controlling filtering, normalization or the current operation.
    :type settings: dict

    :returns: Fitted reference model, or None on failure, and a fitting-status string.
    :rtype: tuple[ReferencePCA or None, str]
    """
    basis, reason = reference_basis(df, reference_columns, settings)
    if basis is None:
        return None, reason
    return model_from_basis(basis, len(basis.components)), reason


def robust_scores(design, residual, target_weights=None):
    """
    Huber IRLS, using the same reference loadings for every iteration.

    :param design: Reference loadings used to fit robust PCA scores.
    :type design: numpy.ndarray
    :param residual: Observed log2 signal after removing the fitted centre.
    :type residual: numpy.ndarray
    :param target_weights: Per-target weights used in robust PCA projection. Defaults to
        ``None``.
    :type target_weights: array-like or None

    :returns: Fitted component-score vector in the order of the reference loadings.
    :rtype: numpy.ndarray
    """
    if target_weights is None:
        base_weights = np.ones(len(residual))
    else:
        base_weights = target_weights
    root = np.sqrt(base_weights)
    scores = np.linalg.lstsq(design * root[:, None], residual * root, rcond=None)[0]
    for _ in range(25):
        error = residual - design @ scores
        scale = max(1.4826 * weighted_median(np.abs(error - weighted_median(error, target_weights)), target_weights), 1e-6)
        weights = base_weights * np.minimum(1.0, 3.0 * scale / np.maximum(np.abs(error), 1e-12))
        root_weights = np.sqrt(weights)
        updated = np.linalg.lstsq(design * root_weights[:, None], residual * root_weights, rcond=None)[0]
        if np.allclose(updated, scores, rtol=1e-6, atol=1e-8):
            return updated
        scores = updated
    return scores


def log2_ratios(case, baseline):
    """
    log2(case / baseline), with zeros replaced by 0.01 and the result floored at -3.

    :param case: Case depth values aligned with the reference baseline.
    :type case: numpy.ndarray
    :param baseline: Expected reference depth or baseline aligned with the observations.
    :type baseline: float or numpy.ndarray

    :returns: Log2(case / baseline), with zeros replaced by 0.01 and the result floored at
        -3.
    :rtype: numpy.ndarray
    """
    baseline = np.where(baseline == 0, 0.01, baseline)
    case = np.nan_to_num(case, nan=0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        ratios = case / baseline
        ratios = np.where(ratios == 0, 0.01, ratios)
        return np.maximum(np.round(np.log2(ratios), 3), -3)


def project(model, depth, settings):
    """
    Robust projection of one sample's depth on a reference-only model:
    (failure reason or None, (valid mask over model.indices, scores,
    technical log2, corrected depth)).

    :param model: Fitted model or reusable decomposition described above.
    :type model: object
    :param depth: Case normalized-depth vector aligned with the original target rows.
    :type depth: numpy.ndarray
    :param settings: Settings controlling filtering, normalization or the current operation.
    :type settings: dict

    :returns: Robust projection of one sample's depth on a reference-only model: (failure
        reason or None, (valid mask over model.indices, scores, technical log2, corrected
        depth)).
    :rtype: tuple[str or None, tuple or None]
    """
    test_depth = depth[model.indices]
    valid = np.isfinite(test_depth) & (test_depth > 0)
    design = model.components[:, valid].T
    if np.count_nonzero(valid) < settings["min_targets"]:
        return "insufficient_projection_targets", None
    if np.linalg.matrix_rank(design) < len(model.components):
        return "insufficient_projection_rank", None
    test_log = np.log2(test_depth[valid])
    if model.weights is None:
        weights = None
    else:
        weights = model.weights[valid]
    scores = robust_scores(design, test_log - model.center[valid], weights)
    technical = scores @ model.components[:, valid]
    corrected = np.exp2(np.clip(test_log - technical, -1022, 1023))
    return None, (valid, scores, technical, corrected)


def heldout_reference_log2(df, reference_columns, settings, components):
    """
    Rows x references log2 of each reference after PCA correction by a model
    fitted on the *other* references only (same component count as the case,
    capped by what the smaller set supports), against that model's corrected
    background median. This is the predictive spread a new sample sees; the
    in-sample residuals of the fitted references would understate it.
    NaN where a reference was not corrected (non-qualified target, failed fit
    or projection).

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param reference_columns: Normalized-depth column names of the selected reference
        samples, in matrix order.
    :type reference_columns: sequence[str]
    :param settings: Settings controlling filtering, normalization or the current operation.
    :type settings: dict
    :param components: Number of components, observations or items selected by the
        operation.
    :type components: int

    :returns: Rows x references log2 of each reference after PCA correction by a model
        fitted on the *other* references only (same component count as the case, capped by
        what the smaller set supports), against that model's corrected background median.
    :rtype: numpy.ndarray
    """
    out = np.full((len(df), len(reference_columns)), np.nan)
    if components <= 0:
        return out
    weighted = settings["components"] == "auto"
    for j, column in enumerate(reference_columns):
        others = []
        for c in reference_columns:
            if c != column:
                others.append(c)
        if len(others) < 3:
            continue
        basis, _ = reference_basis(df, others, settings, weighted=weighted)
        if basis is None:
            continue
        model = model_from_basis(basis, min(int(components), len(basis.components)))
        failure, projection = project(model, df[column].to_numpy(dtype=float), settings)
        if failure is not None:
            continue
        valid, _, _, corrected = projection
        background = model.background_median[valid]
        with np.errstate(invalid="ignore", divide="ignore"):
            log2 = np.log2(np.where(background > 0, corrected / background, np.nan))
        out[model.indices[valid], j] = np.maximum(log2, -3.0)
    return out


def single_exon_heldout(df, sample, analysis):
    """
    (reference column names, held-out corrected log2 matrix) for the
    single-exon noise model when PCA was applied to ``sample``, else None.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample
    :param analysis: Run configuration, stage paths and cached analysis metadata; updated in
        place by pipeline stages.
    :type analysis: dict

    :returns: (reference column names, held-out corrected log2 matrix) for the single-exon
        noise model when PCA was applied to ``sample``, else None.
    :rtype: tuple[list[str], numpy.ndarray] or None
    """
    report = (getattr(sample, "analysis_json", None) or {}).get("pca_denoising") or {}
    if report.get("status") != "applied" or not report.get("components_removed"):
        return None
    columns = []
    for c in report.get("reference_columns", []):
        if c in df.columns:
            columns.append(c)
    if len(columns) < 4:
        return None
    settings = pca_settings(analysis)
    return columns, heldout_reference_log2(df, columns, settings, int(report["components_removed"]))


def denoise_sample(df, sample_column, reference_columns, reference_matrix, settings, model_cache=None):
    """
    Return depths, background statistics and comparison ratios for one case.

    reference_matrix is the caller's sex-matched matrix for uncorrected rows.
    PCA-corrected backgrounds and case depths use the same reference-only fit.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param sample_column: Normalized-depth column containing the case sample.
    :type sample_column: str
    :param reference_columns: Normalized-depth column names of the selected reference
        samples, in matrix order.
    :type reference_columns: sequence[str]
    :param reference_matrix: Reference depth or log2 background matrix aligned with the
        targets.
    :type reference_matrix: numpy.ndarray
    :param settings: Settings controlling filtering, normalization or the current operation.
    :type settings: dict
    :param model_cache: Reusable models keyed by reference set and fitting settings.
        Defaults to ``None``.
    :type model_cache: dict or None

    :returns: Depths, background statistics and comparison ratios for one case.
    :rtype: tuple[pandas.DataFrame, dict]
    :raises ValueError: PCA requires references other than the test sample.
    """
    # Imported here, not at the top: modules.pca_calibration imports this module (circular import)
    from modules.pca_calibration import calibrate_reference_pca, sample_projection_guard

    references_keys = []
    for col in reference_columns:
        if col != sample_column:
            references_keys.append(col)
    references = list(dict.fromkeys(references_keys))
    if not references:
        raise ValueError("PCA requires references other than the test sample")
    if settings["components"] == "auto":
        # Correlation-based selection can order the same reference set
        # differently for each case. Calibration depends on the set itself.
        references.sort()
    kept = []
    for column in references:
        kept.append(reference_columns.index(column))
    original_refs = reference_matrix[:, kept]
    case = df[sample_column].to_numpy(dtype=float).copy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        baseline = np.nanmedian(original_refs, axis=1)
        background_std = np.nanstd(original_refs, axis=1)
    raw_ratios = log2_ratios(case, baseline)
    technical = np.zeros(len(df), dtype=float)
    applied = np.zeros(len(df), dtype=bool)
    qc = {
        "method": PCA_METHOD, "status": "skipped", "reason": None,
        "input_normalization": "library_median_v1",
        "reference_columns": references, "reference_count": len(references),
        "requested_components": settings["components"], "components_removed": 0,
        "training_targets": 0, "corrected_targets": 0,
        "explained_variance_ratio": [], "projection_scores": [],
    }

    model = None
    if settings["components"] == 0:
        reason = "zero_components_requested"
    elif len(references) < settings["min_references"]:
        reason = "insufficient_references"
    else:
        if model_cache is not None:
            cache = model_cache
        else:
            cache = {}
        key = (id(df), tuple(references), json.dumps(settings, sort_keys=True))
        if key not in cache:
            if settings["components"] == "auto":
                cache[key] = calibrate_reference_pca(df, references, settings)
            else:
                cache[key] = fit_reference_pca(df, references, settings)
        model, selection = cache[key]
        if settings["components"] == "auto":
            qc["calibration"] = selection
            reason = selection["reason"]
            if model is not None:
                qc["training_targets"] = len(model.indices)
                supported, qc["sample_validation"] = sample_projection_guard(
                    df, sample_column, references, model, settings)
                if not supported:
                    reason = qc["sample_validation"]["reason"]
                    model = None
        else:
            reason = selection
        # LOO reference sets can differ for every case in a large cohort.
        # Retain only a few fits, each storing background summaries rather
        # than the complete corrected reference matrix.
        while len(cache) > 4:
            cache.pop(next(iter(cache)))
    if model is not None:
        qc["training_targets"] = len(model.indices)
        failure, projection = project(model, case, settings)
        if failure is not None:
            reason = failure
        else:
            valid, scores, technical_valid, corrected = projection
            indices = model.indices[valid]
            technical[indices] = technical_valid
            case[indices] = corrected
            baseline[indices] = model.background_median[valid]
            background_std[indices] = model.background_std[valid]
            applied[indices] = True
            qc.update(
                status="applied", components_removed=len(model.components),
                corrected_targets=int(applied.sum()),
                explained_variance_ratio=model.explained_variance_ratio.tolist(),
                projection_scores=scores.tolist(),
            )
            reason = None

    corrected_ratios = log2_ratios(case, baseline)
    frame = df[META_COLUMNS].copy()
    frame["normalized_depth"] = case
    frame["bg_mean"] = baseline
    frame["bg_std"] = background_std
    frame["raw_log2_ratio"] = raw_ratios
    frame["corrected_log2_ratio"] = corrected_ratios
    frame["technical_log2"] = technical
    frame["pca_applied"] = applied
    qc["reason"] = reason
    evaluation = qualified_targets(df, original_refs.T, settings)
    evaluation &= np.isfinite(df[sample_column].to_numpy(dtype=float)) & (df[sample_column].to_numpy(dtype=float) > 0)
    qc["evaluation_targets"] = int(evaluation.sum())
    qc["raw_log2_mad"] = median_absolute_deviation(raw_ratios[evaluation])
    qc["corrected_log2_mad"] = median_absolute_deviation(corrected_ratios[evaluation])
    return frame, qc


def load_pca_depth(path, df):
    """
    Require exact target alignment before reusing case-specific depths.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path
    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame

    :returns: Require exact target alignment before reusing case-specific depths.
    :rtype: pandas.DataFrame
    :raises RuntimeError: PCA depth output has an invalid schema or target count: ``path``.
    """
    result = pd.read_csv(path, sep="\t")
    if not set(DEPTH_COLUMNS).issubset(result.columns) or len(result) != len(df):
        raise RuntimeError(f"PCA depth output has an invalid schema or target count: {path}")
    for column in ["chr", "start", "end", "exon"]:
        if not np.array_equal(result[column].astype(str).to_numpy(), df[column].astype(str).to_numpy()):
            raise RuntimeError(f"PCA depth output target order differs from normalized depths: {path}")
    return result


def prepare_pca_depths(sample_list, analysis, df, ratio_input, reference_sexes):
    """
    Prepare cached case-specific inputs shared by the ratio and HMM stages.

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis: Run configuration, stage paths and cached analysis metadata; updated in
        place by pipeline stages.
    :type analysis: dict
    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param ratio_input: Path to the case or cohort log2 ratio table.
    :type ratio_input: str or pathlib.Path
    :param reference_sexes: Sample identifiers mapped to Male, Female or Undefined
        reference-sex labels.
    :type reference_sexes: dict[str, str]

    :returns: None.
    :rtype: None
    """
    # Imported here, not at the top: modules.ratio imports this module (circular import)
    from modules.ratio import sex_matched_reference_matrix

    settings = pca_settings(analysis)
    analysis["pca_depth_files"] = {}
    if not settings["enabled"]:
        for sample in sample_list:
            getattr(sample, "analysis_json", {}).pop("pca_denoising", None)
        return

    samples = []
    paths = {}
    for candidate_sample in sample_list:
        if candidate_sample.analyzable == "False":
            continue
        samples.append(candidate_sample)
        paths[candidate_sample.name] = str(work_folder(candidate_sample) / f"{candidate_sample.name}.pca.depth.bed")
    qc_path = str(Path(analysis["output_dir"]) / f"{analysis['output_name']}.pca.qc.json")
    sample_references = {}
    sample_sexes = {}
    for analysed_sample in samples:
        reference_names = []
        for reference in analysed_sample.references:
            reference_names.append(reference[0])
        sample_references[analysed_sample.name] = reference_names
        sample_sexes[analysed_sample.name] = getattr(analysed_sample, "gender", "Undefined")
    metadata = dict(
        settings,
        ploidy_method=PLOIDY_METHOD,
        genome_version=df.attrs.get("genome_version", "hg19"),
        references=sample_references,
        reference_sexes=reference_sexes,
        sample_sexes=sample_sexes,
    )
    outputs = [qc_path, *paths.values()]
    reusable = not analysis.get("force", False) and stage_manifest_matches(
        analysis["output_dir"], "pca_denoising", outputs, input_paths=[ratio_input], metadata=metadata
    )
    reports = None
    if reusable:
        with open(qc_path, encoding="utf-8") as handle:
            qc_report = json.load(handle)
        reports = None
        if isinstance(qc_report, dict):
            reports = qc_report.get("samples")
        if not isinstance(reports, dict):
            reusable = False
    if reusable:
        # Every sample needs its QC report and a valid depth table
        for s in samples:
            depth_valid = validate_delimited_file(
                paths[s.name], required_columns=DEPTH_COLUMNS, min_columns=len(DEPTH_COLUMNS)
            )
            if s.name not in reports or not depth_valid:
                reusable = False
                break
    if not reusable:
        reports = {}
        model_cache = {}
        for sample in samples:
            columns = []
            for name, *_ in sample.references:
                columns.append(f"{name}_normalized_final")
            sample_column = f"{sample.name}_normalized_final"
            columns_keys = []
            for col in columns:
                if col != sample_column:
                    columns_keys.append(col)
            columns = list(dict.fromkeys(columns_keys))
            background = sex_matched_reference_matrix(
                df, columns, getattr(sample, "gender", "Undefined"), reference_sexes
            )
            frame, reports[sample.name] = denoise_sample(
                df, sample_column, columns, background, settings, model_cache
            )
            atomic_write_dataframe(frame, paths[sample.name], sep="\t", index=False)
        with (
            atomic_output_path(qc_path) as temporary,
            open(temporary, "w", encoding="utf-8") as handle,
        ):
            json.dump({"settings": settings, "samples": reports}, handle, indent=2, allow_nan=False)
        update_stage_manifest(analysis["output_dir"], "pca_denoising", outputs,
                              input_paths=[ratio_input], metadata=metadata)
    for sample in samples:
        report = reports[sample.name]
        sample.analysis_json["pca_denoising"] = report
        pca_status = report["status"]
        components_removed = int(report["components_removed"])
        corrected_targets = int(report["corrected_targets"])
        pca_reason = report["reason"]
        if not pca_reason:
            pca_reason = "reference-only fit"
        msg = (
            f" INFO: Experimental PCA for {sample.name}: {pca_status} "
            f"({components_removed} components, {corrected_targets} targets; {pca_reason})"
        )
        logging.info(msg)
    analysis["pca_depth_files"] = paths
    analysis["pca_qc"] = qc_path
