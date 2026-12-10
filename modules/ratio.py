#!/usr/bin/env python3

import logging
import math
import warnings
from functools import reduce
from pathlib import Path

import numpy as np
import pandas as pd

from modules.pca_denoise import load_pca_depth, pca_settings, prepare_pca_depths
from modules.ploidy import expected_copies, regions
from modules.sex_inference import reference_sex
from modules.utils import (
    atomic_write_dataframe,
    stage_manifest_matches,
    update_stage_manifest,
    validate_delimited_file,
)


def calculate_coverage_ratios(sample_list, analysis_dict, log2=True):
    """
    Calculate coverage ratios

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict
    :param log2: Return logarithmic rather than linear case-to-reference ratios. Defaults to
        ``True``.
    :type log2: bool

    :returns: Samples and analysis metadata with ratio output paths and summary statistics
        attached.
    :rtype: tuple[list[Sample], dict]
    :raises RuntimeError: No reference samples selected for ``sample.name``.
    """
    df_list = []

    all_ratios_name = f'{analysis_dict["output_name"]}.ratios.bed'
    all_ratios = str(Path(analysis_dict["output_dir"]) / all_ratios_name)

    if analysis_dict["offtarget"]:
        merged_df = pd.read_csv(analysis_dict["normalized_all"], sep="\t")
        ratio_input = analysis_dict["normalized_all"]
    else:
        merged_df = pd.read_csv(analysis_dict["normalized_depth"], sep="\t")
        ratio_input = analysis_dict["normalized_depth"]

    merged_df.attrs["genome_version"] = analysis_dict.get("genome_version", "hg19")
    analyzable_samples = []
    for sample in sample_list:
        if sample.analyzable != "False":
            analyzable_samples.append(sample)
    ratio_outputs = [all_ratios]
    reference_metadata = {}
    for sample in analyzable_samples:
        ratio_file = str(Path(sample.sample_folder) / f"{sample.name}.ratios.bed")
        sample.add("ratio_file", ratio_file)
        ratio_outputs.append(ratio_file)
        reference_names = []
        for reference in sample.references:
            reference_names.append(reference[0])
        reference_metadata[sample.name] = reference_names

    # Sex of every potential reference (in-run samples and panel samples),
    # used to put chrX/chrY reference depth on the analysed sample's scale.
    reference_sexes = run_reference_sexes(sample_list, analysis_dict)

    prepare_pca_depths(sample_list, analysis_dict, merged_df, ratio_input, reference_sexes)
    pca_paths = analysis_dict.get("pca_depth_files", {})
    ratio_inputs = [ratio_input, *pca_paths.values()]
    ratio_metadata_items = {}
    for s in analyzable_samples:
        ratio_metadata_items[s.name] = getattr(s, "gender", "Undefined")
    analyzable_names = []
    for analyzable_sample in analyzable_samples:
        analyzable_names.append(analyzable_sample.name)
    if pca_paths:
        pca_metadata = pca_settings(analysis_dict)
    else:
        pca_metadata = {"enabled": False}
    ratio_metadata = {
        "ratio_method": RATIO_METHOD,
        "genome_version": merged_df.attrs["genome_version"],
        "references": reference_metadata,
        "samples": analyzable_names,
        "reference_sexes": reference_sexes,
        "sample_sexes": ratio_metadata_items,
        "pca": pca_metadata,
    }
    ratio_stage_current = (
        not analysis_dict.get("force", False)
        and stage_manifest_matches(
            analysis_dict["output_dir"],
            "coverage_ratios",
            ratio_outputs,
            input_paths=ratio_inputs,
            metadata=ratio_metadata,
        )
    )

    for sample in sample_list:

        if sample.analyzable == "False":
            continue

        msg = f" INFO: Calculating coverage ratios for sample {sample.name}"
        logging.info(msg)

        baseline_samples = []
        for oth in sample.references:
            normalized_depth_tag = f"{oth[0]}_normalized_final"
            if normalized_depth_tag not in merged_df.columns:
                raise RuntimeError(
                    f"Selected reference column is missing: {normalized_depth_tag}"
                )
            baseline_samples.append(normalized_depth_tag)
        if not baseline_samples:
            raise RuntimeError(f"No reference samples selected for {sample.name}")

        ratio_file_name = f"{sample.name}.ratios.bed"
        ratio_file = str(Path(sample.sample_folder) / ratio_file_name)

        sample_ratio = f"{sample.name}_ratio"
        if sample.name in pca_paths:
            pca_depth = load_pca_depth(pca_paths[sample.name], merged_df)
        else:
            pca_depth = None
        required_ratio_columns = [
            "chr",
            "start",
            "end",
            "exon",
            "gc",
            "map",
            sample_ratio,
        ]
        ratio_file_valid = (
            ratio_stage_current
            and validate_delimited_file(
                ratio_file,
                required_columns=required_ratio_columns,
                min_columns=len(required_ratio_columns),
            )
        )
        if not ratio_file_valid:
            normalized_depth_tag = f"{sample.name}_normalized_final"
            new_df = merged_df.copy()
            if pca_depth is not None:
                new_df[sample_ratio] = pca_depth["corrected_log2_ratio"].to_numpy()
            else:
                new_df[sample_ratio] = compute_log2_ratios(
                    merged_df,
                    normalized_depth_tag,
                    baseline_samples,
                    matrix=sample_reference_matrix(merged_df, sample, reference_sexes),
                )

            # Now substract sample ratios
            new_df = new_df[["chr", "start", "end", "exon", "gc", "map", sample_ratio]]
            df_list.append(new_df)

            mean_ratio = new_df[sample_ratio].median()
            std_ratio = (new_df[sample_ratio] - mean_ratio).abs().mean()

            sample.add("mean_log2_ratio", mean_ratio)
            sample.add("std_log2_ratio", std_ratio)
            sample.add("log2_mad", std_ratio)

            if pca_depth is not None:
                case_depth = pca_depth["normalized_depth"]
            else:
                case_depth = merged_df[normalized_depth_tag]
            mean_normalized_cov = case_depth.mean()
            std_normalized_cov = (case_depth - mean_normalized_cov).abs().mean()

            sample.add("mean_norm_cov", mean_normalized_cov)
            sample.add("std_norm_cov", std_normalized_cov)

            # if analysis_dict["mappability_cutoff"]:
            #     new_df = new_df[
            #             (new_df['map'] >= float(analysis_dict["mappability_cutoff"])) & 
            #             (new_df['gc'] >= float(analysis_dict["gc_content_low_cutoff"])) & 
            #             (new_df['gc'] <= float(analysis_dict["gc_content_high_cutoff"]))
            #         ]
            atomic_write_dataframe(new_df, ratio_file, sep="\t", index=False, na_rep="nan")
            if not validate_delimited_file(
                ratio_file,
                required_columns=required_ratio_columns,
                min_columns=len(required_ratio_columns),
            ):
                raise RuntimeError(f"Ratio output failed validation: {ratio_file}")
        else:
            normalized_depth_tag = f"{sample.name}_normalized_final"
            new_df = pd.read_csv(ratio_file, sep="\t")
            mean_ratio = new_df[sample_ratio].median()
            std_ratio = (new_df[sample_ratio] - mean_ratio).abs().mean()

            if pca_depth is not None:
                case_depth = pca_depth["normalized_depth"]
            else:
                case_depth = merged_df[normalized_depth_tag]
            mean_normalized_cov = case_depth.mean()
            std_normalized_cov = (case_depth - mean_normalized_cov).abs().mean()

            sample.add("mean_log2_ratio", mean_ratio)
            sample.add("std_log2_ratio", std_ratio)
            sample.add("log2_mad", std_ratio)
  
            sample.add("mean_norm_cov", mean_normalized_cov)
            sample.add("std_norm_cov", std_normalized_cov)

            # if analysis_dict["mappability_cutoff"]:
            #     new_df = new_df[
            #             (new_df['map'] >= float(analysis_dict["mappability_cutoff"])) & 
            #             (new_df['gc'] >= float(analysis_dict["gc_content_low_cutoff"])) & 
            #             (new_df['gc'] <= float(analysis_dict["gc_content_high_cutoff"]))
            #         ]
            df_list.append(new_df)
    if df_list:
        result = reduce(
            lambda df1, df2: pd.merge(
                df1, df2, on=["chr", "start", "end", "exon", "gc", "map"]
            ),
            df_list,
        )
        atomic_write_dataframe(result, all_ratios, sep="\t", index=False, na_rep="nan")
        analysis_dict["all_ratios"] = all_ratios
        update_stage_manifest(
            analysis_dict["output_dir"],
            "coverage_ratios",
            ratio_outputs,
            metadata=ratio_metadata,
            input_paths=ratio_inputs,
        )


    return sample_list, analysis_dict


RATIO_METHOD = "regional_sex_matched_nanmedian_v5"


def sample_reference_sex(sample):
    """
    Sex of a sample when used as a chrX/chrY reference (typical XX/XY only).

    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample

    :returns: Sex of a sample when used as a chrX/chrY reference (typical XX/XY only).
    :rtype: str
    """

    sex = getattr(sample, "gender", "Undefined")
    karyotype = getattr(sample, "karyotype", None)
    basis = (getattr(sample, "sex_inference", None) or {}).get("sex_basis")
    if karyotype is None:
        return sex
    else:
        return reference_sex(sex, karyotype, basis)
def run_reference_sexes(sample_list, analysis_dict):
    """
    Sex of every potential reference: panel samples plus in-run samples.

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: Sex of every potential reference: panel samples plus in-run samples.
    :rtype: dict
    """
    sexes = dict(analysis_dict.get("reference_sexes") or {})
    for sample in sample_list:
        sexes[sample.name] = sample_reference_sex(sample)
    return sexes


X_COPIES = {"Male": 1.0, "Female": 2.0}


MIN_SAME_SEX_REFERENCES = 3


def sex_matched_reference_matrix(
    df, reference_columns, sample_sex, reference_sexes, min_same_sex=MIN_SAME_SEX_REFERENCES
):
    """
    Reference depths on the case's regional copy-number scale.

    X non-PAR prefers same-sex references; with fewer than three, opposite
    sex references are scaled by the 1:2 baseline. X PAR remains at
    two copies, using same-sex references because X/Y read allocation depends
    on the alignment reference. Y non-PAR uses male references for male cases
    only. Undefined sex, Y PAR and boundary-crossing intervals have no usable
    sex-chromosome comparison.
    Empty sex-chromosome comparisons stay NaN, rather than falling back to
    references whose expected copy number is incompatible with the case.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param reference_columns: Normalized-depth column names of the selected reference
        samples, in matrix order.
    :type reference_columns: sequence[str]
    :param sample_sex: Sample sex or chromosome-complement label used to select the regional
        baseline.
    :type sample_sex: str
    :param reference_sexes: Sample identifiers mapped to Male, Female or Undefined
        reference-sex labels.
    :type reference_sexes: dict[str, str]
    :param min_same_sex: Minimum number of usable reference samples required by the
        operation. Defaults to ``MIN_SAME_SEX_REFERENCES``.
    :type min_same_sex: int

    :returns: Reference depths on the case's regional copy-number scale.
    :rtype: numpy.ndarray
    """

    original = df[reference_columns].to_numpy(dtype=float)
    matrix = original.copy()
    labels = regions(df)
    # Preserve the legacy coordinate-free API; production tables have BED
    # coordinates and undefined sex is uninformative outside X PAR.
    if sample_sex not in X_COPIES and "start" not in df:
        return original
    case_cn = expected_copies(df, sample_sex)
    ref_sexes = []
    for column in reference_columns:
        if column.endswith("_normalized_final"):
            name = column[: -len("_normalized_final")]
        else:
            name = column
        ref_sexes.append(reference_sexes.get(name, "Undefined"))
    same_sex_only_terms = []
    for sex in ref_sexes:
        same_sex_only_terms.append(sex == sample_sex)
    same_sex_only = sum(same_sex_only_terms) >= min_same_sex
    for j, ref_sex in enumerate(ref_sexes):
        ref_cn = expected_copies(df, ref_sex)
        usable = np.isfinite(case_cn) & (case_cn > 0) & np.isfinite(ref_cn) & (ref_cn > 0)
        if ref_sex != sample_sex or sample_sex not in X_COPIES:
            usable &= ~np.isin(labels, ["X_PAR1", "X_PAR2"])
        if same_sex_only and ref_sex != sample_sex:
            usable &= labels != "X_NONPAR"
        matrix[~usable, j] = np.nan
        matrix[usable, j] *= case_cn[usable] / ref_cn[usable]
    return matrix


WINDOW_PREFIX = "pwindow"


def offtarget_window_rows(df):
    """
    Boolean mask of off-target window rows (``exon`` starts with pwindow).

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame

    :returns: Boolean mask of off-target window rows (``exon`` starts with pwindow).
    :rtype: numpy.ndarray
    """
    if "exon" not in df.columns:
        return np.zeros(len(df), dtype=bool)
    return df["exon"].astype(str).str.startswith(WINDOW_PREFIX).to_numpy()


def sample_reference_matrix(df, sample, reference_sexes):
    """
    Reference depth matrix for ``sample`` (rows x reference columns), sex
    matched on chrX/chrY. Target rows use ``sample.references``. When
    off-target analysis is on (``sample.offtarget_references`` set by
    ``cluster_samples``), window rows use those in-run references instead;
    rows without usable references are all-NaN.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample
    :param reference_sexes: Sample identifiers mapped to Male, Female or Undefined
        reference-sex labels.
    :type reference_sexes: dict[str, str]

    :returns: Reference depth matrix for ``sample`` (rows x reference columns), sex matched
        on chrX/chrY. Target rows use ``sample.references``. When off-target analysis is on
        (``sample.offtarget_references`` set by ``cluster_samples``), window rows use those
        in-run references instead; rows without usable references are all-NaN.
    :rtype: numpy.ndarray
    """
    def columns(refs):
        """
        Normalized-depth column names of the given references.

        :param refs: Selected reference columns or reference data; see the function's matrix
            layout.
        :type refs: sequence or numpy.ndarray

        :returns: Normalized-depth column names of the given references.
        :rtype: list
        """
        result = []
        for ref in refs or []:
            result.append(f"{ref[0]}_normalized_final")
        return result

    target_cols = []
    for c in columns(sample.references):
        if c in df.columns:
            target_cols.append(c)
    offtarget_refs = getattr(sample, "offtarget_references", None)
    if offtarget_refs is None:
        # Off-target analysis off: every row uses the sample's references
        return sex_matched_reference_matrix(
            df, target_cols, getattr(sample, "gender", "Undefined"), reference_sexes or {}
        )
    window_cols = []
    for column_name in columns(offtarget_refs):
        if column_name in df.columns:
            window_cols.append(column_name)
    windows = offtarget_window_rows(df)
    all_cols = list(dict.fromkeys(target_cols + window_cols))
    matrix = sex_matched_reference_matrix(
        df, all_cols, getattr(sample, "gender", "Undefined"), reference_sexes or {}
    )
    if len(all_cols):
        in_target_flags = []
        for column_name in all_cols:
            in_target_flags.append(column_name in target_cols)
        in_target = np.array(in_target_flags, dtype=bool)
        in_window_values = []
        for c in all_cols:
            in_window_values.append(c in window_cols)
        in_window = np.array(in_window_values, dtype=bool)
        matrix[np.ix_(~windows, ~in_target)] = np.nan
        matrix[np.ix_(windows, ~in_window)] = np.nan
    return matrix


def compute_log2_ratios(df, sample_column, reference_columns, sample_sex="Undefined", reference_sexes=None, matrix=None):
    """
    Vectorized log2(sample / median(references)), floored at -3. Pass
    ``matrix`` (from ``sample_reference_matrix``) to use per-row references;
    rows without references get NaN.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param sample_column: Normalized-depth column containing the case sample.
    :type sample_column: str
    :param reference_columns: Normalized-depth column names of the selected reference
        samples, in matrix order.
    :type reference_columns: sequence[str]
    :param sample_sex: Sample sex or chromosome-complement label used to select the regional
        baseline. Defaults to ``'Undefined'``.
    :type sample_sex: str
    :param reference_sexes: Sample identifiers mapped to Male, Female or Undefined
        reference-sex labels. Defaults to ``None``.
    :type reference_sexes: dict[str, str] or None
    :param matrix: Two-dimensional numeric matrix, with targets in rows and samples in
        columns. Defaults to ``None``.
    :type matrix: numpy.ndarray or None

    :returns: Vectorized log2(sample / median(references)), floored at -3. Pass ``matrix``
        (from ``sample_reference_matrix``) to use per-row references; rows without
        references get NaN.
    :rtype: pandas.Series
    """
    if matrix is None:
        matrix = sex_matched_reference_matrix(
            df, reference_columns, sample_sex, reference_sexes or {}
        )
    with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        median = np.nanmedian(matrix, axis=1)
    median = np.where(median == 0, 0.01, median)

    case = np.nan_to_num(df[sample_column].to_numpy(dtype=float), nan=0.0)
    ratio = case / median  # NaN where no reference is available
    ratio = np.where(ratio == 0, 0.01, ratio)
    with np.errstate(invalid="ignore", divide="ignore"):
        log2 = np.round(np.log2(ratio), 3)
    log2 = np.where(log2 < -3, -3, log2)
    return pd.Series(log2, index=df.index)


def do_ratio_ref(row, baseline, sample, log2=True):
    """
    log2 ratio calculation

    :param row: Record being inspected or transformed; its schema is described above.
    :type row: dict or sequence
    :param baseline: Expected reference depth or baseline aligned with the observations.
    :type baseline: float or numpy.ndarray
    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample
    :param log2: Return logarithmic rather than linear case-to-reference ratios. Defaults to
        ``True``.
    :type log2: bool

    :returns: Log2 ratio calculation.
    :rtype: int
    """
    a = row[baseline].to_numpy()
    median_baseline = np.median(a)
    if median_baseline == 0:
        median_baseline = 0.01

    if math.isnan(row[sample]):
        row[sample] = 0

    ratio = row[sample] / float(median_baseline)
    if ratio == 0:
        ratio = 0.01
    
    log2_ratio = round(math.log2(ratio), 3)
    if log2_ratio < -3:
        log2_ratio = -3
    
    return log2_ratio
