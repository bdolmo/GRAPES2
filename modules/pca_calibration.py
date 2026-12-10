"""Reference-only model selection for experimental adaptive PCA.

All tuning uses held-out references. Genomic blocks keep touching windows and
nearby regions together during projection validation. Paired synthetic CNVs
measure how much the projection itself attenuates an added signal; they are
amplitude/detection proxies, not a clinical sensitivity estimate.
"""

import numpy as np

from modules.pca_denoise import model_from_basis, reference_basis, robust_scores, target_groups
from modules.utils import weighted_mad, weighted_median, weighted_quantile


BLOCK_BP = 100_000
VALIDATION_FOLDS = 3
SCORE_LIMIT = 5.0


def panel_layout(df, indices):
    """
    Group original regions and assign complete 100 kb blocks to folds.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param indices: Selected row indices in the original target table.
    :type indices: array-like[int]

    :returns: Group original regions and assign complete 100 kb blocks to folds.
    :rtype: tuple[numpy.ndarray, numpy.ndarray, dict]
    """
    groups = target_groups(df)
    # Use the full BED to locate a region, even when some windows fail QC.
    starts = {}
    chroms = df["chr"].astype(str).to_numpy()
    region_starts = df["start"].to_numpy()
    for i, group in enumerate(groups):
        key = (chroms[i], int(region_starts[i]))
        if group not in starts or key < starts[group]:
            starts[group] = key
    keys = []
    for group in groups[indices]:
        keys.append((starts[group][0], starts[group][1] // BLOCK_BP))
    unique = sorted(set(keys))
    lookup = {}
    for block_number, block_key in enumerate(unique):
        lookup[block_key] = block_number
    block_numbers = []
    for block_key in keys:
        block_numbers.append(lookup[block_key])
    blocks = np.array(block_numbers, dtype=int)
    summary_items = set()
    for key in unique:
        summary_items.add(key[0])
    summary = {
        "qualified_targets": len(indices),
        "original_regions": len(np.unique(groups[indices])),
        "genomic_blocks": len(unique),
        "chromosomes": len(summary_items),
        "block_bp": BLOCK_BP, "validation_folds": VALIDATION_FOLDS,
        "grouping": "touching_windows_with_same_chromosome_and_label",
    }
    return groups[indices], blocks, summary


def prediction(model, logs, fit_mask, minimum):
    """
    Fit the PCA components to a case's log2 ratios on ``fit_mask``: returns (scores,
    predicted noise), or None with too few targets or a rank-deficient design.

    :param model: Fitted model or reusable decomposition described above.
    :type model: object
    :param logs: Log2 ratios or residuals aligned with the model's target rows.
    :type logs: numpy.ndarray
    :param fit_mask: Mask identifying rows used for autosomal scaling, model fitting or
        noise estimation.
    :type fit_mask: array-like[bool]
    :param minimum: Minimum number of target observations required for fitting.
    :type minimum: int

    :returns: Fit the PCA components to a case's log2 ratios on ``fit_mask``: returns
        (scores, predicted noise), or None with too few targets or a rank-deficient design.
    :rtype: tuple[numpy.ndarray, numpy.ndarray] or None
    """
    fit = fit_mask & np.isfinite(logs)
    if np.count_nonzero(fit) < minimum or model.weights[fit].sum() + 1e-8 < minimum:
        return None
    design = model.components[:, fit].T
    if np.linalg.matrix_rank(design) < len(model.components):
        return None
    scores = robust_scores(design, logs[fit] - model.center[fit], model.weights[fit])
    return scores, scores @ model.components


def validate_projection(model, logs, raw_background, blocks, settings):
    """
    Fit case coefficients on other blocks, then evaluate held-out blocks.

    :param model: Fitted model or reusable decomposition described above.
    :type model: object
    :param logs: Log2 ratios or residuals aligned with the model's target rows.
    :type logs: numpy.ndarray
    :param raw_background: Reference depth or log2 background matrix aligned with the
        targets.
    :type raw_background: numpy.ndarray
    :param blocks: Genomic-block or region-group assignments aligned with target indices.
    :type blocks: array-like
    :param settings: Settings controlling filtering, normalization or the current operation.
    :type settings: dict

    :returns: Fit case coefficients on other blocks, then evaluate held-out blocks.
    :rtype: list[dict] or None
    """
    records = []
    valid = np.isfinite(logs)
    for fold in range(VALIDATION_FOLDS):
        evaluation = valid & (blocks % VALIDATION_FOLDS == fold)
        if np.count_nonzero(evaluation) < 5 or model.weights[evaluation].sum() + 1e-8 < 5:
            return None
        result = prediction(model, logs, blocks % VALIDATION_FOLDS != fold,
                             settings["min_targets"])
        if result is None:
            return None
        _, noise = result
        weights = model.weights[evaluation]
        raw = logs[evaluation] - np.log2(raw_background[evaluation])
        corrected = logs[evaluation] - noise[evaluation] - np.log2(model.background_median[evaluation])
        before, after = weighted_mad(raw, weights), weighted_mad(corrected, weights)
        if max(before, after) <= 1e-6:
            gain = 0.0
        else:
            gain = 1 - after / max(before, 1e-6)
        records.append({
            "fold": fold, "raw_log2_mad": before, "corrected_log2_mad": after,
            "noise_reduction": float(gain),
            "raw_outlier_fraction": float(np.average(np.abs(raw) >= 0.4, weights=weights)),
            "corrected_outlier_fraction": float(np.average(np.abs(corrected) >= 0.4, weights=weights)),
        })
    return records


def injection_events(df, indices, groups, blocks, location=0.5):
    """
    Single region, genomic block, and contiguous 5%/20% region spans.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param indices: Selected row indices in the original target table.
    :type indices: array-like[int]
    :param groups: Genomic-block or region-group assignments aligned with target indices.
    :type groups: array-like
    :param blocks: Genomic-block or region-group assignments aligned with target indices.
    :type blocks: array-like
    :param location: Relative placement of the synthetic event within its genomic block.
        Defaults to ``0.5``.
    :type location: float

    :returns: Single region, genomic block, and contiguous 5%/20% region spans.
    :rtype: list
    """
    chroms = df["chr"].astype(str).to_numpy()[indices]
    starts = df["start"].to_numpy()[indices]
    locations = {}
    for group, chrom, start in zip(groups, chroms, starts):
        key = (chrom, int(start))
        if group not in locations or key < locations[group]:
            locations[group] = key
    ordered = sorted(locations, key=locations.get)
    anchor = ordered[min(int(len(ordered) * location), len(ordered) - 1)]
    events = [("single_region", groups == anchor)]
    unique_blocks = np.unique(blocks)
    block = unique_blocks[min(int(len(unique_blocks) * location), len(unique_blocks) - 1)]
    events.append(("genomic_block", blocks == block))
    # Keep each broad event on one chromosome; never join distant chromosomes.
    chromosome = locations[anchor][0]
    available = []
    for g in ordered:
        if locations[g][0] == chromosome:
            available.append(g)
    for fraction in (0.05, 0.20):
        width = min(len(available), max(1, int(np.ceil(len(ordered) * fraction))))
        offset = max(0, min(available.index(anchor) - width // 2, len(available) - width))
        events.append((f"region_span_{int(fraction * 100)}pct", np.isin(groups, available[offset:offset + width])))
    return events


def injection_metrics(model, logs, events, settings):
    """
    Inject a deletion (-1) and a CN3 duplication into each event of a case and measure
    how much of the change survives the PCA correction. One record per event and size.

    :param model: Fitted model or reusable decomposition described above.
    :type model: object
    :param logs: Log2 ratios or residuals aligned with the model's target rows.
    :type logs: numpy.ndarray
    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]
    :param settings: Settings controlling filtering, normalization or the current operation.
    :type settings: dict

    :returns: Inject a deletion (-1) and a CN3 duplication into each event of a case and
        measure how much of the change survives the PCA correction. One record per event and
        size.
    :rtype: list
    """
    valid = np.isfinite(logs)
    original = prediction(model, logs, valid, settings["min_targets"])
    if original is None:
        return []
    _, original_noise = original
    records = []
    for name, event in events:
        affected = event & valid
        outside = ~event & valid
        if not np.any(affected) or not np.any(outside):
            continue
        for amplitude in (-1.0, float(np.log2(1.5))):
            injected = logs.copy()
            injected[affected] += amplitude
            result = prediction(model, injected, valid, settings["min_targets"])
            if result is None:
                return []
            _, injected_noise = result
            difference = injected - injected_noise - (logs - original_noise)
            retention = difference[affected] / amplitude
            weights = model.weights[affected]
            records.append({
                "event": name, "log2_amplitude": amplitude,
                "panel_fraction": float(model.weights[affected].sum() / model.weights[valid].sum()),
                "amplitude_retention": weighted_median(retention, weights),
                "detection_proxy_fraction": float(np.average(retention >= 0.5, weights=weights)),
                "off_event_shift_p95": weighted_quantile(np.abs(difference[outside]), model.weights[outside], 0.95),
            })
    return records


def candidate_report(count, folds, injections, reference_count, settings):
    """
    Validation report of one number of components: noise reduction across folds, CNV
    retention in the injections, and the reasons that make it not eligible.

    :param count: Number of components, observations or items selected by the operation.
    :type count: int
    :param folds: Held-out validation or synthetic-injection results used to select PCA
        complexity.
    :type folds: sequence[dict]
    :param injections: Held-out validation or synthetic-injection results used to select PCA
        complexity.
    :type injections: sequence[dict]
    :param reference_count: Number of reference samples available for calibration.
    :type reference_count: int
    :param settings: Settings controlling filtering, normalization or the current operation.
    :type settings: dict

    :returns: Validation report of one number of components: noise reduction across folds,
        CNV retention in the injections, and the reasons that make it not eligible.
    :rtype: dict
    """
    gains_values = []
    for row in folds:
        gains_values.append(row["noise_reduction"])
    gains = np.array(gains_values)
    retention_values = []
    for injection in injections:
        retention_values.append(injection["amplitude_retention"])
    retention = np.array(retention_values)
    report = {"components": count, "eligible": False, "rejection_reasons": [],
              "fold_metrics": folds, "injection_metrics": injections}
    if len(folds) != reference_count * VALIDATION_FOLDS or len(injections) != reference_count * 8:
        report["rejection_reasons"].append("incomplete_validation")
        return report
    per_reference = []
    for i in range(0, len(gains), VALIDATION_FOLDS):
        per_reference.append(np.median(gains[i:i + VALIDATION_FOLDS]))
    off_event_shifts = []
    detection_fractions = []
    for row in injections:
        off_event_shifts.append(row["off_event_shift_p95"])
        detection_fractions.append(row["detection_proxy_fraction"])
    report.update(
        median_noise_reduction=float(np.median(gains)),
        noise_reduction_q25=float(np.quantile(gains, 0.25)),
        noise_reduction_q75=float(np.quantile(gains, 0.75)),
        beneficial_reference_fraction=float(np.mean(np.array(per_reference) > 0)),
        mean_reference_noise_reduction=float(np.mean(per_reference)),
        reference_noise_reduction_se=float(np.std(per_reference, ddof=1) / np.sqrt(reference_count)),
        amplitude_retention_p10=float(np.quantile(retention, 0.10)),
        amplitude_retention_p90=float(np.quantile(retention, 0.90)),
        min_amplitude_retention=float(np.min(retention)),
        max_amplitude_retention=float(np.max(retention)),
        min_detection_proxy_fraction=min(detection_fractions),
        max_off_event_shift_p95=max(off_event_shifts),
    )
    if (report["median_noise_reduction"] < settings["min_noise_reduction"]
            or report["noise_reduction_q25"] < 0
            or report["beneficial_reference_fraction"] < 0.75):
        report["rejection_reasons"].append("insufficient_or_inconsistent_noise_reduction")
    if (report["min_amplitude_retention"] < settings["min_cnv_retention"]
            or report["max_amplitude_retention"] > 1 / settings["min_cnv_retention"]
            or report["min_detection_proxy_fraction"] < 0.90
            or report["max_off_event_shift_p95"] > 0.10):
        report["rejection_reasons"].append("cnv_preservation_failed")
    outlier_increases = []
    for r in folds:
        outlier_increases.append(r["corrected_outlier_fraction"] - r["raw_outlier_fraction"])
    if np.median(outlier_increases) > 0.01:
        report["rejection_reasons"].append("increased_validation_outliers")
    report["eligible"] = not report["rejection_reasons"]
    return report


def calibrate_reference_pca(df, references, settings):
    """
    Select the smallest useful K using only references and BED metadata.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param references: Reference normalized-depth column names selected for fitting and
        held-out validation.
    :type references: sequence[str]
    :param settings: Settings controlling filtering, normalization or the current operation.
    :type settings: dict

    :returns: Selected reference model, or None if none is eligible, and calibration
        diagnostics.
    :rtype: tuple[ReferencePCA or None, dict]
    """
    report = {
        "status": "skipped", "reason": None, "selected_components": 0,
        "held_out_references": len(references),
        "training_references_per_fold": len(references) - 1,
        "thresholds": {"min_noise_reduction": settings["min_noise_reduction"],
                       "min_cnv_retention": settings["min_cnv_retention"],
                       "min_beneficial_reference_fraction": 0.75,
                       "min_detection_proxy_fraction": 0.90,
                       "max_off_event_shift_p95": 0.10,
                       "max_outlier_fraction_increase": 0.01,
                       "sample_score_limit": SCORE_LIMIT},
        "candidates": [{"components": 0, "eligible": True,
                        "description": "ordinary normalization baseline"}],
    }
    if len(references) <= settings["min_references"]:
        report["reason"] = "insufficient_validation_references"
        return None, report
    basis, reason = reference_basis(df, references, settings, weighted=True)
    if basis is None:
        report["reason"] = reason
        return None, report
    _, _, panel = panel_layout(df, basis.indices)
    report["panel"] = panel
    if panel["original_regions"] < settings["min_targets"] or panel["genomic_blocks"] < VALIDATION_FOLDS:
        report["reason"] = "insufficient_independent_regions_or_blocks"
        return None, report
    maximum = min(len(basis.components), len(references) - 3)
    fold_results = {}
    for k in range(1, maximum + 1):
        fold_results[k] = []
    injection_results = {}
    for k in range(1, maximum + 1):
        injection_results[k] = []
    baseline_metrics = []
    for reference_index, held_out in enumerate(references):
        training = []
        for column in references:
            if column != held_out:
                training.append(column)
        fold_basis, _ = reference_basis(df, training, settings, weighted=True)
        if fold_basis is None:
            continue
        groups, blocks, fold_panel = panel_layout(df, fold_basis.indices)
        if fold_panel["original_regions"] < settings["min_targets"] or fold_panel["genomic_blocks"] < VALIDATION_FOLDS:
            continue
        depths = df[held_out].to_numpy(dtype=float)[fold_basis.indices]
        logs = np.full(len(depths), np.nan)
        valid = np.isfinite(depths) & (depths > 0)
        logs[valid] = np.log2(depths[valid])
        background = np.median(np.exp2(fold_basis.centered + fold_basis.center), axis=0)
        # Spread deterministic injection locations across the panel, rather
        # than testing the same locus in every held-out reference.
        location = (reference_index + 0.5) / len(references)
        events = injection_events(df, fold_basis.indices, groups, blocks, location)
        for count in range(1, min(maximum, len(fold_basis.components)) + 1):
            model = model_from_basis(fold_basis, count)
            folds = validate_projection(model, logs, background, blocks, settings)
            if folds is None:
                continue
            for row in folds:
                row["reference"] = held_out
            fold_results[count].extend(folds)
            injected = injection_metrics(model, logs, events, settings)
            for row in injected:
                row["reference"] = held_out
            injection_results[count].extend(injected)
            if count == 1:
                for fold in folds:
                    baseline_metrics.append({
                        "reference": held_out,
                        "fold": fold["fold"],
                        "log2_mad": fold["raw_log2_mad"],
                        "outlier_fraction": fold["raw_outlier_fraction"],
                    })
    report["candidates"][0]["fold_metrics"] = baseline_metrics
    for count in range(1, maximum + 1):
        candidate = candidate_report(count, fold_results[count], injection_results[count], len(references), settings)
        report["candidates"].append(candidate)
    acceptable = []
    for candidate in report["candidates"][1:]:
        if candidate["eligible"]:
            acceptable.append(candidate["components"])
    if not acceptable:
        report["reason"] = "no_validated_component_count"
        return None, report
    candidates = []
    for candidate in report["candidates"][1:]:
        if candidate["eligible"]:
            candidates.append(candidate)
    best = max(candidates, key=lambda row: row["mean_reference_noise_reduction"])
    cutoff = best["mean_reference_noise_reduction"] - best["reference_noise_reduction_se"]
    selected_candidates = []
    for row in candidates:
        if row["mean_reference_noise_reduction"] >= cutoff:
            selected_candidates.append(row["components"])
    selected = min(selected_candidates)
    report.update(status="selected", reason="smallest_within_one_se_of_best", selected_components=selected,
                  best_validated_components=best["components"], selection_noise_reduction_cutoff=cutoff)
    model = model_from_basis(basis, selected)
    model.calibration = report
    return model, report


def sample_projection_guard(df, sample_column, references, model, settings):
    """
    A calibrated model may still be inappropriate for a particular case.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param sample_column: Normalized-depth column containing the case sample.
    :type sample_column: str
    :param references: Reference normalized-depth column names selected for fitting and
        held-out validation.
    :type references: sequence[str]
    :param model: Fitted model or reusable decomposition described above.
    :type model: object
    :param settings: Settings controlling filtering, normalization or the current operation.
    :type settings: dict

    :returns: A calibrated model may still be inappropriate for a particular case.
    :rtype: tuple[bool, dict]
    """
    depths = df[sample_column].to_numpy(dtype=float)[model.indices]
    logs = np.full(len(depths), np.nan)
    valid = np.isfinite(depths) & (depths > 0)
    logs[valid] = np.log2(depths[valid])
    result = prediction(model, logs, valid, settings["min_targets"])
    if result is None:
        return False, {"reason": "insufficient_projection_support"}
    scores, _ = result
    maximum_score = float(np.max(np.abs(scores / np.maximum(model.score_scale, 1e-12))))
    background = np.median(df[references].to_numpy(dtype=float)[model.indices], axis=1)
    _, blocks, _ = panel_layout(df, model.indices)
    folds = validate_projection(model, logs, background, blocks, settings)
    report = {"max_standardized_score": maximum_score, "fold_metrics": folds or []}
    if maximum_score > SCORE_LIMIT:
        return False, dict(report, reason="projection_outside_reference_support")
    if folds is None:
        return False, dict(report, reason="insufficient_block_validation_support")
    gains = []
    for row in folds:
        gains.append(row["noise_reduction"])
    report["median_noise_reduction"] = float(np.median(gains))
    outlier_increases = []
    for fold in folds:
        outlier_increases.append(fold["corrected_outlier_fraction"] - fold["raw_outlier_fraction"])
    too_little_gain = np.median(gains) < settings["min_noise_reduction"]
    often_worse = np.quantile(gains, 0.25) < 0
    rarely_better = np.mean(np.array(gains) > 0) < 2 / 3
    more_outliers = np.median(outlier_increases) > 0.01
    if too_little_gain or often_worse or rarely_better or more_outliers:
        return False, dict(report, reason="sample_has_no_validated_noise_benefit")
    return True, dict(report, reason="validated")
