#!/usr/bin/env python3

import logging
import os
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
from natsort import index_natsorted, order_by_index

from modules.exon_length import correct_exon_length_bias
from modules.noise_filter import DEFAULT_MAX_CV, drop_noisy_rows
from modules.ploidy import PLOIDY_METHOD
from modules.ratio import sample_reference_sex
from modules.reference_panel import (
    LIBRARY_NORMALIZATION_METHOD,
    apply_panel_to_normalized_depth,
    load_panel_for_calling,
    panel_reference_sexes,
)
from modules.utils import (
    calculate_bed_md5,
    atomic_write_dataframe,
    stage_manifest_matches,
    update_stage_manifest,
    validate_delimited_file,
    autosome_mask,
)

# v3: library size from autosomes, then a smooth per-sample GC curve (1% bins,
# depth per bp) divided out; chrX/chrY keep their copy level. Same method for
# targets and off-target windows. Bumping this invalidates cached
# normalization stages and older reference panels.
NORMALIZATION_METHOD = "gc_smooth_v3"
# from modules.loopca import simulate_artificial_cnvs, loo_pca, find_optimal_pc_removal



def normalization_method(analysis_dict):
    """
    PCA is an alternative to explicit GC/map correction, after library scaling.

    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: PCA is an alternative to explicit GC/map correction, after library scaling.
    :rtype: str
    """
    if analysis_dict.get("experimental_pca", False):
        return LIBRARY_NORMALIZATION_METHOD
    else:
        return NORMALIZATION_METHOD


def exon_length_correction_enabled(analysis_dict):
    """
    Whether target depth gets the exon length correction (modules.exon_length).

    It is off with --no_exon_length_correction and in experimental PCA mode,
    whose library-only depths keep every bias for the PCA to remove.

    :param analysis_dict: Run configuration, stage paths and cached analysis metadata.
    :type analysis_dict: dict

    :returns: True when the correction is applied.
    :rtype: bool
    """
    if not analysis_dict.get("exon_length_correction", True):
        return False
    if analysis_dict.get("experimental_pca", False):
        return False
    return True


def launch_normalization(sample_list, analysis_dict, ann_dict):
    """
    Normalize the raw target depth of every sample (library size and GC, plus the
    off-target windows with --offtarget), add the reference panel samples, and record
    the outputs in analysis_dict. Validated outputs of an earlier run are reused.

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict
    :param ann_dict: Genome annotation paths, including relevant exclusion or mappability
        resources.
    :type ann_dict: dict[str, str]

    :returns: Samples and analysis metadata with normalized depth output paths attached.
    :rtype: tuple[list[Sample], dict]
    :raises RuntimeError: Normalized depth output failed validation: ``normalized_depth``.
    """

    analysis_dict["bed_md5"] = calculate_bed_md5(analysis_dict["bed"])

    raw_depth_df = pd.read_csv(analysis_dict["unified_raw_depth"], sep="\t")
    for sample in sample_list:
        # Calculate median coverage
        median_depth = round(raw_depth_df[sample.name].median(), 6)
        sample.add("median_depth", median_depth)

    # Normalize exon-level coverage by GC-content
    normalized_depth_name = f"{analysis_dict['output_name']}.normalized.depth.bed"
    normalized_depth = str(Path(analysis_dict["output_dir"]) / normalized_depth_name)
    analysis_dict["normalized_depth"] = normalized_depth

    pca_mode = bool(analysis_dict.get("experimental_pca", False))
    if pca_mode:
        norm_factors = []
    else:
        norm_factors = ["gc"]
    analysis_dict["normalization_method"] = normalization_method(analysis_dict)
    normalized_required_columns = list(PER_BASE_ANNOTATION_COLUMNS)
    for run_sample in sample_list:
        normalized_required_columns.append(f"{run_sample.name}_normalized_final")
    normalization_inputs_candidates = [
        analysis_dict.get("unified_raw_depth"),
        analysis_dict.get("autosomal_coverage"),
        analysis_dict.get("bed"),
        analysis_dict.get("offtarget_raw_counts"),
        analysis_dict.get("reference_panel"),
    ]
    normalization_inputs = []
    for path in normalization_inputs_candidates:
        if path and os.path.isfile(path):
            normalization_inputs.append(path)
    if pca_mode:
        bias_reduction = "reference_only_pca"
    else:
        bias_reduction = "gc_smooth"
    sample_names = []
    for run_sample in sample_list:
        sample_names.append(run_sample.name)
    normalization_metadata = {
        "ploidy_method": PLOIDY_METHOD,
        "reference_sexes": pool_sexes(sample_list, analysis_dict),
        "genome_version": analysis_dict.get("genome_version", "hg19"),
        "normalization_method": normalization_method(analysis_dict),
        "bias_reduction": bias_reduction,
        "offtarget": bool(analysis_dict.get("offtarget", False)),
        "max_target_cv": analysis_dict.get("max_target_cv", DEFAULT_MAX_CV),
        "offtarget_windows": analysis_dict.get("offtarget_windows"),
        "offtarget_panel_samples": analysis_dict.get("offtarget_panel_samples") or [],
        "per_base_normalization": bool(
            analysis_dict.get("single_exon_cnv", True)
        ),
        "samples": sample_names,
        "reference_panel": analysis_dict.get("reference_panel"),
        "panel_target_filter": bool(analysis_dict.get("panel_target_filter", True)),
        "exon_length_correction": exon_length_correction_enabled(analysis_dict),
    }
    normalization_current = stage_manifest_matches(
        analysis_dict["output_dir"],
        "normalization",
        [normalized_depth],
        input_paths=normalization_inputs,
        metadata=normalization_metadata,
    )
    normalized_depth_valid = (
        normalization_current
        and not analysis_dict.get("force", False)
        and validate_delimited_file(
            normalized_depth,
            required_columns=normalized_required_columns,
            min_columns=len(normalized_required_columns),
        )
    )
    if not normalized_depth_valid:
        # normalize ontarget exon-level normalized depth
        df = normalize_exon_level(analysis_dict["unified_raw_depth"], sample_list, norm_factors)
    else:
        df = pd.read_csv(analysis_dict["normalized_depth"], sep="\t")

    df.attrs["genome_version"] = analysis_dict.get("genome_version", "hg19")
    if analysis_dict.get("reference_panel"):
        if pca_mode:
            panel_options_items = []
            for s in sample_list:
                panel_options_items.append(s.name)
            panel_options = {"library_only": True, "run_samples": panel_options_items}
        else:
            panel_options = {}
        panel_table, panel_meta = load_panel_for_calling(
            analysis_dict["reference_panel"], analysis_dict["bed"], analysis_dict["genome_version"],
            **panel_options,
        )
        analysis_dict["reference_sexes"] = panel_reference_sexes(panel_meta)
        if not normalized_depth_valid:
            run_sample_names = []
            for sample in sample_list:
                run_sample_names.append(sample.name)
            df, excluded_targets = apply_panel_to_normalized_depth(
                df,
                panel_table,
                panel_meta,
                run_sample_names,
                filter_targets=analysis_dict.get("panel_target_filter", True),
            )
            excluded_bed = str(
                Path(analysis_dict["output_dir"])
                / f"{analysis_dict['output_name']}.panel.excluded.targets.bed"
            )
            atomic_write_dataframe(excluded_targets, excluded_bed, sep="\t", index=False)
            analysis_dict["panel_excluded_targets"] = excluded_bed

    df.attrs["genome_version"] = analysis_dict.get("genome_version", "hg19")
    if not normalized_depth_valid:
        # Before the noise filter: the bias inflates the CV of long-exon targets
        if exon_length_correction_enabled(analysis_dict):
            df = correct_exon_length_bias(df)
        df, noisy_targets = drop_noisy_rows(
            df, pool_sexes(sample_list, analysis_dict),
            max_cv=analysis_dict.get("max_target_cv", DEFAULT_MAX_CV), label="targets",
        )
        atomic_write_dataframe(
            noisy_targets,
            str(Path(analysis_dict["output_dir"]) / f"{analysis_dict['output_name']}.noisy.excluded.targets.bed"),
            sep="\t", index=False,
        )
        atomic_write_dataframe(df, normalized_depth, sep="\t", index=False)
    if not validate_delimited_file(
        normalized_depth,
        required_columns=normalized_required_columns,
        min_columns=len(normalized_required_columns),
    ):
        raise RuntimeError(f"Normalized depth output failed validation: {normalized_depth}")

    normalized_offtarget_name = f"{analysis_dict['output_name']}.normalized.offtarget.bed"
    normalized_offtarget = str(Path(analysis_dict["output_dir"]) / normalized_offtarget_name)
    analysis_dict["normalized_offtarget"] = normalized_offtarget

    if analysis_dict["offtarget"]:
        normalized_offtarget_current = stage_manifest_matches(
            analysis_dict["output_dir"],
            "normalization",
            [normalized_offtarget],
            input_paths=normalization_inputs,
            metadata=normalization_metadata,
        )
        if not (
            normalized_offtarget_current
            and not analysis_dict.get("force", False)
            and validate_delimited_file(
                normalized_offtarget,
                required_columns=normalized_required_columns,
                min_columns=len(normalized_required_columns),
            )
        ):
            # normalize off-target normalized depth
            # Panel samples' window counts (panel:NAME) are normalized the
            # same way, so they can serve as references for windows.

            offtarget_samples_items = []
            for name in analysis_dict.get("offtarget_panel_samples") or []:
                offtarget_samples_items.append(SimpleNamespace(name=name, ontarget_reads=1))
            offtarget_samples = list(sample_list) + offtarget_samples_items
            offtarget_df = normalize_exon_level(
                analysis_dict["offtarget_raw_counts"], offtarget_samples, norm_factors
            )
            offtarget_df.attrs["genome_version"] = analysis_dict.get("genome_version", "hg19")
            offtarget_df, noisy_windows = drop_noisy_rows(
                offtarget_df, pool_sexes(sample_list, analysis_dict),
                max_cv=analysis_dict.get("max_target_cv", DEFAULT_MAX_CV), label="off-target windows",
            )
            atomic_write_dataframe(
                noisy_windows,
                str(Path(analysis_dict["output_dir"]) / f"{analysis_dict['output_name']}.noisy.excluded.windows.bed"),
                sep="\t", index=False,
            )

            # Export offtarget normalized depth
            atomic_write_dataframe(
                offtarget_df,
                normalized_offtarget,
                sep="\t",
                index=False,
            )
    
    normalized_all = None
    if analysis_dict["offtarget"]:
        normalized_all_name = f"{analysis_dict['output_name']}.normalized.all.bed"
        normalized_all = str(Path(analysis_dict["output_dir"]) / normalized_all_name)
        analysis_dict["normalized_all"] = normalized_all
        normalized_all_current = stage_manifest_matches(
            analysis_dict["output_dir"],
            "normalization",
            [normalized_all],
            input_paths=normalization_inputs,
            metadata=normalization_metadata,
        )
        if not (
            normalized_all_current
            and not analysis_dict.get("force", False)
            and validate_delimited_file(
                normalized_all,
                required_columns=normalized_required_columns,
                min_columns=len(normalized_required_columns),
            )
        ):
            bed1 = pd.read_csv(normalized_depth, sep="\t")
            bed2 = pd.read_csv(normalized_offtarget, sep="\t")
            # Align by column name (target and window tables can carry
            # different intermediate/panel columns); missing values are NaN.
            col_names_items = []
            for c in bed2.columns:
                if c.endswith("_normalized_final") and c not in bed1.columns:
                    col_names_items.append(c)
            col_names = bed1.columns.tolist() + col_names_items
            combined = pd.concat([bed1, bed2], ignore_index=True)[col_names]
            combined["chr"] = combined["chr"].astype(str)
            combined["start"] = combined["start"].astype(int)
            combined = combined.reindex(
                index=order_by_index(
                    combined.index,
                    index_natsorted(combined["chr"]),
                )
            )
            combined = combined.sort_values(["chr", "start"])
            atomic_write_dataframe(combined, normalized_all, sep="\t", index=False)


    # Single-exon confirmation scales per-base depth by these divisors
    needs_per_base_coverage = bool(analysis_dict.get("single_exon_cnv", True))
    if needs_per_base_coverage:
        analysis_dict["per_base_divisors"] = per_base_divisors(analysis_dict["autosomal_coverage"])
    else:
        analysis_dict["per_base_divisors"] = None
        msg = (
            " INFO: Skipping per-base divisors because single-exon CNV "
            "analysis is not enabled"
        )
        logging.info(msg)

    stage_outputs = [normalized_depth]
    if normalized_all is not None:
        stage_outputs.append(normalized_all)
    update_stage_manifest(
        analysis_dict["output_dir"],
        "normalization",
        stage_outputs,
        metadata=normalization_metadata,
        input_paths=normalization_inputs,
    )

    return sample_list, analysis_dict


# The columns of a per-base coverage file before the sample columns
PER_BASE_ANNOTATION_COLUMNS = ["chr", "start", "end", "exon", "gc", "map"]
MIN_PER_BASE_DIVISOR = 0.01


def per_base_divisors(autosomal_coverage_file):
    """
    Mean coverage of each sample over the autosomal target bases, as
    {sample: divisor}, floored at MIN_PER_BASE_DIVISOR. The sums come from
    TargetDepth -a (see readcount.py).

    Only autosomes are used: normalizing chrX by its own mean would erase
    broad chrX changes and mix PAR and non-PAR baselines.

    :param autosomal_coverage_file: TargetDepth table containing autosomal coverage sums and
        base counts per sample.
    :type autosomal_coverage_file: str or pathlib.Path

    :returns: Mean coverage of each sample over the autosomal target bases, as {sample:
        divisor}, floored at MIN_PER_BASE_DIVISOR. The sums come from TargetDepth -a (see
        readcount.py).
    :rtype: dict
    :raises ValueError: Per-base normalization requires autosomal coverage; chrX cannot
        define its own baseline.
    """
    divisors = {}
    with open(autosomal_coverage_file, encoding="utf-8") as handle:
        handle.readline()
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            coverage_sum = float(fields[1])
            n_bases = int(fields[2])
            if not n_bases:
                raise ValueError("Per-base normalization requires autosomal coverage; chrX cannot define its own baseline")
            divisors[fields[0]] = max(coverage_sum / n_bases, MIN_PER_BASE_DIVISOR)
    return divisors


def normalized_per_base_value(raw_coverage, divisor):
    """
    Per-base depth divided by the sample's divisor, as text with 3 decimals.

    :param raw_coverage: Unnormalized coverage at a target base.
    :type raw_coverage: int
    :param divisor: Sample's mean autosomal coverage used to scale per-base depth.
    :type divisor: float

    :returns: Per-base depth divided by the sample's divisor, as text with 3 decimals.
    :rtype: str
    """
    return str(round(raw_coverage / divisor, 3))


def pool_sexes(sample_list, analysis_dict):
    """
    Reference-sex of every pool member: run samples and panel samples.

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: Reference-sex of every pool member: run samples and panel samples.
    :rtype: dict
    """

    sexes = dict(analysis_dict.get("reference_sexes") or {})
    for sample in sample_list:
        sexes[sample.name] = sample_reference_sex(sample)
    return sexes


GC_BIN_WIDTH = 1.0
GC_MIN_ROWS_PER_BIN = 30
GC_SMOOTH_HALF_WINDOW = 2  # running median over +-2 bins


def gc_curve(relative_density, gc, fit_rows):
    """
    Smoothed relative depth as a function of GC for one sample: medians in
    1% GC bins (bins with >= GC_MIN_ROWS_PER_BIN fitting rows), smoothed with
    a running median and linearly interpolated (clamped beyond the ends).
    Returns the curve value per row (1.0 where it cannot be estimated).

    :param relative_density: Depth per base relative to the sample's autosomal density
        scale.
    :type relative_density: array-like
    :param gc: Target GC percentages, aligned with the depth rows.
    :type gc: array-like
    :param fit_rows: Mask identifying rows used for autosomal scaling, model fitting or
        noise estimation.
    :type fit_rows: array-like[bool]

    :returns: Smoothed relative depth as a function of GC for one sample: medians in 1% GC
        bins (bins with >= GC_MIN_ROWS_PER_BIN fitting rows), smoothed with a running median
        and linearly interpolated (clamped beyond the ends). Returns the curve value per row
        (1.0 where it cannot be estimated).
    :rtype: numpy.ndarray
    """
    bins = np.floor(gc / GC_BIN_WIDTH)
    usable = fit_rows & np.isfinite(bins) & np.isfinite(relative_density)
    frame = pd.DataFrame({"bin": bins[usable], "value": relative_density[usable]})
    stats = frame.groupby("bin")["value"].agg(["median", "size"])
    stats = stats[stats["size"] >= GC_MIN_ROWS_PER_BIN]
    if stats.empty:
        return np.ones(len(gc))
    centers = stats.index.to_numpy(dtype=float)
    medians = stats["median"].to_numpy(dtype=float)
    h = GC_SMOOTH_HALF_WINDOW
    smooth_values = []
    for k in range(len(medians)):
        smooth_values.append(np.median(medians[max(0, k - h): k + h + 1]))
    smooth = np.array(smooth_values)
    curve = np.interp(np.where(np.isfinite(bins), bins, centers[0]), centers, smooth)
    return np.where(np.isfinite(curve) & (curve > 0), curve, 1.0)


def gc_normalize_matrix(counts, gc, length, autosomal, correct_gc=True):
    """
    Library-size and GC normalization of a rows x samples count matrix.

    * library: counts / the sample's median autosomal count (1.0 = a typical
      row of this sample).
    * GC: a smooth curve of depth-per-bp vs GC (1% bins, autosomes) is fitted
      per sample and divided out. Per-bp depth keeps target length out of the
      curve; the correction is multiplicative, so chrX/chrY keep their copy
      level (male chrX ~0.5).

    Used for targets and off-target windows alike. Returns (library, normalized).

    :param counts: Per-target read counts, with samples in columns where two-dimensional.
    :type counts: numpy.ndarray
    :param gc: Target GC percentages, aligned with the depth rows.
    :type gc: array-like
    :param length: Target lengths in bases, aligned with the depth rows.
    :type length: array-like
    :param autosomal: Mask identifying autosomal target rows used for library-size and GC
        fitting.
    :type autosomal: array-like[bool]
    :param correct_gc: Apply the fitted GC curve after library-size normalization. Defaults
        to ``True``.
    :type correct_gc: bool

    :returns: Library-size and GC normalization of a rows x samples count matrix.
    :rtype: tuple[numpy.ndarray, numpy.ndarray]
    :raises ValueError: Library normalization requires autosomal targets; sex chromosomes
        cannot define their own baseline.
    """
    counts = np.asarray(counts, dtype=float)
    if counts.ndim == 1:
        counts = counts[:, None]
    gc = np.asarray(gc, dtype=float)
    length = np.clip(np.asarray(length, dtype=float), 1.0, None)
    autosomal = np.asarray(autosomal, dtype=bool)
    if not autosomal.any():
        raise ValueError("Library normalization requires autosomal targets; sex chromosomes cannot define their own baseline")

    medians = np.median(counts[autosomal], axis=0)
    medians = np.where(medians > 0, medians, 0.01)
    library = counts / medians
    if not correct_gc:
        return library, library.copy()

    normalized = np.empty_like(library)
    for j in range(counts.shape[1]):
        density = counts[:, j] / length
        positive = autosomal & (density > 0)
        if positive.any():
            scale = np.median(density[positive])
        else:
            scale = 1.0
        curve = gc_curve(density / scale, gc, autosomal)
        normalized[:, j] = library[:, j] / curve
    return library, normalized


def normalize_exon_level(input_bed, sample_list, fields):
    """
    Normalize a rows x samples read-count table (targets or off-target
    windows): library size, then GC with a smooth per-sample curve
    (``gc_normalize_matrix``). Adds ``{sample}_normalized_library``,
    ``{sample}_normalized_gc`` and ``{sample}_normalized_final`` columns, plus
    ``length``, ``gc_bin`` (1% bin) and ``gc_integer`` for plots.

    :param input_bed: Path to the BED intervals used by this operation.
    :type input_bed: str or pathlib.Path
    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param fields: Bias-correction fields requested for normalization.
    :type fields: sequence[str]

    :returns: Normalize a rows x samples read-count table (targets or off-target windows):
        library size, then GC with a smooth per-sample curve (``gc_normalize_matrix``). Adds
        ``{sample}_normalized_library``, ``{sample}_normalized_gc`` and
        ``{sample}_normalized_final`` columns, plus ``length``, ``gc_bin`` (1% bin) and
        ``gc_integer`` for plots.
    :rtype: pandas.DataFrame
    """
    df = pd.read_csv(input_bed, sep="\t")
    df["length"] = df["end"] - df["start"]
    df["gc_bin"] = np.floor(df["gc"].astype(float) / GC_BIN_WIDTH)
    df["gc_integer"] = df["gc"].astype(float).round().astype("Int64")

    names = []
    for sample in sample_list:
        names.append(sample.name)
    fields_text = ",".join(fields)
    if not fields_text:
        fields_text = "nothing"
    msg = f" INFO: Normalizing coverage by library size and {fields_text}"
    logging.info(msg)
    library, normalized = gc_normalize_matrix(
        df[names].to_numpy(dtype=float),
        df["gc"].to_numpy(dtype=float),
        df["length"].to_numpy(dtype=float),
        autosome_mask(df["chr"]),
        correct_gc="gc" in fields,
    )
    new_columns = {}
    for k, name in enumerate(names):
        new_columns[f"{name}_normalized_library"] = np.round(library[:, k], 6)
        new_columns[f"{name}_normalized_gc"] = np.round(normalized[:, k], 6)
        new_columns[f"{name}_normalized_final"] = np.round(normalized[:, k], 6)
    return pd.concat([df, pd.DataFrame(new_columns, index=df.index)], axis=1)
