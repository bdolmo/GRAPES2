#!/usr/bin/env python3

import logging
from collections import defaultdict
from pathlib import Path

import numpy as np

# Testing with a negative binomial distribution
from modules.hmmnb import (
    DEFAULT_CNV_PERSISTENCE,
    DEFAULT_OUTLIER_WEIGHT,
    DEFAULT_TRANSITION_PRESET,
    CustomHMM,
    MultiscaleHMM,
    calculate_positional_mean_variance,
    preset_transitions,
)
from modules.ploidy import region_block
from modules.segment_report import report_target, write_segment_reports
from modules.utils import (
    atomic_output_path,
    stage_manifest_matches,
    update_stage_manifest,
    validate_delimited_file,
    work_folder,
    float_or_none,
    nan_median,
    vector_field,
)

# --segmentation: the standard HMM, or the experimental multiscale HMM
DEFAULT_SEGMENTATION = "hmm"
# Name of each HMM in the segmentation stage record; a new name makes earlier
# segments be computed again
HMM_MODELS = {
    "hmm": "hmm_persistent_transitions_v2",
    "multiscale": "multiscale_hmm_v1",
}


def custom_hmm_seg(sample_list, analysis_dict):
    """
    Segment every analysable sample with the HMM and write its segment files;
    validated outputs of an earlier run are reused.

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: Segment every analysable sample with the HMM and write its segment files;
        validated outputs of an earlier run are reused.
    :rtype: list[Sample]
    :raises RuntimeError: Segmentation outputs failed validation for ``sample.name``.
    """
    obs_dict = None

    for sample in sample_list:

        if sample.analyzable == "False":
            continue

        chr_dict = load_observations_by_chr(sample.ratio_file)

        segment_file_name = f"{sample.name}.segment.bed"
        segment_file = str(work_folder(sample) / segment_file_name)
        sample.add("segment_file", segment_file)

        segment_file_extended_name = f"{sample.name}.extended.segment.bed"
        segment_file_extended = str(
            work_folder(sample) / segment_file_extended_name
        )
        sample.add("segment_extended_file", segment_file_extended)

        segment_file_map_name = f"{sample.name}.segment.map.bed"
        segment_file_map = str(
            work_folder(sample) / segment_file_map_name
        )
        sample.add("segment_file_map", segment_file_map)

        # Readable copies of the HMM results, kept in the sample folder
        segments_report_name = f"{sample.name}.GRAPES2.segments.bed"
        segments_report = str(Path(sample.sample_folder) / segments_report_name)
        sample.add("segments_report", segments_report)

        targets_report_name = f"{sample.name}.GRAPES2.targets.bed"
        targets_report = str(Path(sample.sample_folder) / targets_report_name)
        sample.add("targets_report", targets_report)

        segmentation = analysis_dict.get("segmentation", DEFAULT_SEGMENTATION)
        transition_preset = analysis_dict.get("hmm_transitions", DEFAULT_TRANSITION_PRESET)
        min_mappability = float(analysis_dict.get("min_hmm_mappability", 0.0) or 0.0)
        hmm_settings = hmm_decoding_settings(analysis_dict)
        segment_metadata = {
            "chromosomes": len(chr_dict),
            # Segments of another HMM are not reused
            "hmm_model": HMM_MODELS[segmentation],
            "hmm_transitions": transition_preset,
            "min_hmm_mappability": min_mappability,
            "confidence_schema": 4,
            "ploidy_method": "regional_par_v1",
            "genome_version": analysis_dict.get("genome_version", "hg19"),
        }
        # Only set when not the default, so segments of default runs are reused
        if hmm_settings["persistence"] is not None:
            segment_metadata["hmm_cnv_persistence"] = hmm_settings["persistence"]
        if hmm_settings["outlier_weight"] > 0:
            segment_metadata["hmm_outlier_weight"] = hmm_settings["outlier_weight"]
        segment_inputs = [sample.ratio_file]
        pca_depth = analysis_dict.get("pca_depth_files", {}).get(sample.name)
        if pca_depth:
            segment_inputs.append(pca_depth)
            segment_metadata["experimental_pca"] = True
        segment_outputs = [
            segment_file,
            segment_file_extended,
            segment_file_map,
            segments_report,
            targets_report,
        ]
        segment_outputs_valid = (
            not analysis_dict.get("force", False)
            and stage_manifest_matches(
                analysis_dict["output_dir"],
                f"segmentation:{sample.name}",
                segment_outputs,
                input_paths=segment_inputs,
                metadata=segment_metadata,
            )
            and segment_files_valid(segment_file, segment_file_extended, segment_file_map)
        )
        if segment_outputs_valid:
            msg = f" INFO: Reusing validated segmentation outputs for {sample.name}"
            logging.info(msg)
            continue

        msg = f" INFO: segmenting sample {sample.name}"
        logging.info(msg)
        if obs_dict is None:
            obs_dict = calculate_positional_mean_variance(sample_list, analysis_dict)

        # The three files are written under temporary names and replace the
        # final files only if all of them pass validation.
        genome_version = analysis_dict.get("genome_version", "hg19")
        with (
            atomic_output_path(segment_file) as segment_tmp,
            atomic_output_path(segment_file_extended) as extended_tmp,
            atomic_output_path(segment_file_map) as map_tmp,
            atomic_output_path(segments_report) as segments_report_tmp,
            atomic_output_path(targets_report) as targets_report_tmp,
        ):
            report_paths = {
                "segments": segments_report_tmp,
                "targets": targets_report_tmp,
            }
            write_segments(sample, chr_dict, obs_dict, genome_version, segment_tmp, extended_tmp, map_tmp,
                           segmentation, transition_preset, min_mappability, hmm_settings,
                           report_paths)
            if not segment_files_valid(segment_tmp, extended_tmp, map_tmp):
                raise RuntimeError(f"Segmentation outputs failed validation for {sample.name}")

        update_stage_manifest(
            analysis_dict["output_dir"],
            f"segmentation:{sample.name}",
            segment_outputs,
            metadata=segment_metadata,
            input_paths=segment_inputs,
        )

    return sample_list


# Minimum columns of the segmentation outputs
SEGMENT_MIN_COLUMNS = 8     # merged segments
EXTENDED_MIN_COLUMNS = 11   # per target: state, MAP and posterior vectors
MAP_MIN_COLUMNS = 10        # per target: log-likelihoods, state and posterior


def segment_files_valid(segment_path, extended_path, map_path):
    """
    True if the three segmentation files have rows with enough columns.

    :param segment_path: Path to a segmentation output or per-target HMM table.
    :type segment_path: str or pathlib.Path
    :param extended_path: Path to a segmentation output or per-target HMM table.
    :type extended_path: str or pathlib.Path
    :param map_path: Path to a segmentation output or per-target HMM table.
    :type map_path: str or pathlib.Path

    :returns: True if the three segmentation files have rows with enough columns.
    :rtype: bool
    """
    if not validate_delimited_file(segment_path, min_columns=SEGMENT_MIN_COLUMNS,
                                   min_data_rows=1, has_header=False):
        return False
    if not validate_delimited_file(extended_path, min_columns=EXTENDED_MIN_COLUMNS,
                                   min_data_rows=1, has_header=False):
        return False
    return validate_delimited_file(map_path, min_columns=MAP_MIN_COLUMNS,
                                   min_data_rows=1, has_header=False)


def targets_for_hmm(targets, observations, min_mappability):
    """
    (targets, observations) of one chromosome for the HMM: without the
    targets whose mappability (%) is below ``min_mappability``.

    Low-mappability targets (segmental duplications such as the 22q11 LCRs)
    get reads from paralogous copies, so their depth understates a CNV and
    used to split a call in two. Left out, the targets on both sides become
    neighbours and the segment continues across them. ``targets`` and
    ``observations`` are aligned (one entry per target, in genomic order).

    :param targets: Target intervals and annotations used by this operation.
    :type targets: sequence or pandas.DataFrame
    :param observations: Target observations in genomic order.
    :type observations: sequence[dict]
    :param min_mappability: Minimum accepted mappability percentage.
    :type min_mappability: float

    :returns: (targets, observations) of one chromosome for the HMM: without the targets
        whose mappability (%) is below ``min_mappability``.
    :rtype: tuple[list[dict], list[dict]]
    """
    if min_mappability <= 0:
        return targets, observations
    kept_targets = []
    kept_observations = []
    for target, observation in zip(targets, observations):
        fields = target["region"].split("\t")
        mappability = float_or_none(fields[5])
        if mappability is not None and mappability < min_mappability:
            continue
        kept_targets.append(target)
        kept_observations.append(observation)
    return kept_targets, kept_observations


def hmm_decoding_settings(analysis_dict):
    """
    Experimental HMM settings of the run: the persistence of the gain and loss
    states (--hmm_cnv_persistence) and the outlier weight (--hmm_outlier_weight).

    :param analysis_dict: Run configuration, stage paths and cached analysis metadata.
    :type analysis_dict: dict

    :returns: Dict with "persistence" (float, or None for TRANSITION_WEIGHTS) and
        "outlier_weight" (float, 0 when off).
    :rtype: dict
    """
    persistence = analysis_dict.get("hmm_cnv_persistence", DEFAULT_CNV_PERSISTENCE)
    if persistence is not None:
        persistence = float(persistence)

    outlier_weight = analysis_dict.get("hmm_outlier_weight", DEFAULT_OUTLIER_WEIGHT)
    if outlier_weight is None:
        outlier_weight = DEFAULT_OUTLIER_WEIGHT
    outlier_weight = float(outlier_weight)

    settings = {
        "persistence": persistence,
        "outlier_weight": outlier_weight,
    }
    return settings


def write_segments(sample, chr_dict, obs_dict, genome_version, segment_path, extended_path, map_path,
                   segmentation=DEFAULT_SEGMENTATION, transition_preset=DEFAULT_TRANSITION_PRESET,
                   min_mappability=0.0, hmm_settings=None, report_paths=None):
    """
    Segment one sample with the HMM, chromosome by chromosome, and write:
      segment_path   merged segments
      extended_path  every target with its state, MAP and posterior vectors
      map_path       every target with its log-likelihoods, state and posterior

    Targets with mappability below ``min_mappability`` are left out of the
    HMM (see targets_for_hmm).

    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample
    :param chr_dict: Chromosomes mapped to their ordered ratio observations.
    :type chr_dict: dict
    :param obs_dict: Chromosome-indexed target observations containing sample depth,
        reference statistics and expected CN.
    :type obs_dict: dict
    :param genome_version: Reference build used to select PAR coordinates: hg19 or hg38.
    :type genome_version: str
    :param segment_path: Path to a segmentation output or per-target HMM table.
    :type segment_path: str or pathlib.Path
    :param extended_path: Path to a segmentation output or per-target HMM table.
    :type extended_path: str or pathlib.Path
    :param map_path: Path to a segmentation output or per-target HMM table.
    :type map_path: str or pathlib.Path
    :param segmentation: Named segmentation mode or transition preset. Defaults to
        ``DEFAULT_SEGMENTATION``.
    :type segmentation: str
    :param transition_preset: Named segmentation mode or transition preset. Defaults to
        ``DEFAULT_TRANSITION_PRESET``.
    :type transition_preset: str
    :param min_mappability: Minimum accepted mappability percentage. Defaults to ``0.0``.
    :type min_mappability: float
    :param hmm_settings: Persistence and outlier weight (hmm_decoding_settings). Defaults to
        ``None``: both off.
    :type hmm_settings: dict or None
    :param report_paths: Paths of the segments and targets reports (keys "segments" and
        "targets"; modules.segment_report). Defaults to ``None``: no reports.
    :type report_paths: dict or None

    :returns: None.
    :rtype: None
    """
    if hmm_settings is None:
        hmm_settings = hmm_decoding_settings({})
    transitions, start_prob = preset_transitions(transition_preset, hmm_settings["persistence"])
    outlier_weight = hmm_settings["outlier_weight"]
    report_targets = []

    with (
        open(segment_path, "w", encoding="utf-8") as segment_handle,
        open(extended_path, "w", encoding="utf-8") as extended_handle,
        open(map_path, "w", encoding="utf-8") as map_handle,
    ):
        for chromosome in chr_dict:
            chromosome_targets, chromosome_observations = targets_for_hmm(
                chr_dict[chromosome], obs_dict.get(chromosome, []), min_mappability
            )
            if not chromosome_targets:
                continue
            hmm_observations = {chromosome: chromosome_observations}
            if segmentation == "multiscale":
                model = MultiscaleHMM(hmm_observations, sample.name, chromosome,
                                      transitions=transitions, start_prob=start_prob,
                                      outlier_weight=outlier_weight)
            else:
                model = CustomHMM(hmm_observations, sample.name, chromosome,
                                  transitions=transitions, start_prob=start_prob,
                                  outlier_weight=outlier_weight)

            dispersions = model.fit_dispersion()
            states, transition_scores = model.decode()

            # Forward-backward runs once; the MAP probability of each target
            # is its largest posterior.
            posteriors = model.posterior_decoding()
            map_probabilities = np.max(posteriors, axis=1)

            log_likelihoods = model.compute_log_likelihood()

            state_posteriors = []
            for jdx, item in enumerate(chromosome_targets):
                state = int(states[jdx])
                posterior_row = np.asarray(posteriors[jdx])
                if posterior_row.ndim == 0:
                    state_posterior = float(posterior_row)
                else:
                    state_posterior = float(posterior_row[state])
                state_posterior = min(max(state_posterior, 0.0), 1.0)
                state_posteriors.append(state_posterior)
                map_handle.write(
                    f"{item['region']}\t{vector_field(log_likelihoods[jdx])}\t"
                    f"{state}\t{state_posterior:.6f}\n"
                )

            for jdx, item in enumerate(chromosome_targets):
                region_fields = item["region"].split("\t")
                expected_cn = chromosome_observations[jdx][sample.name]["expected_cn"]
                target = report_target(region_fields, int(states[jdx]), posteriors[jdx],
                                       expected_cn, genome_version)
                report_targets.append(target)

            unmerged_list = []
            for idx, item in enumerate(chromosome_targets):
                state = states[idx]
                state_posterior = state_posteriors[idx]
                tmp = item["region"].split("\t")
                data_dict = {
                    "chr": tmp[0],
                    "start": tmp[1],
                    "end": tmp[2],
                    "region": tmp[3],
                    "gc": tmp[4],
                    "map": posteriors[idx],
                    "log2_ratio": tmp[6],
                    "state": str(state),
                    "hmm_posterior": state_posterior,
                }
                data_dict["ploidy_region"] = region_block(tmp[0], tmp[1], tmp[2], genome_version)
                unmerged_list.append(data_dict)
                extended_handle.write(
                    f"{item['region']}\t{state}\t{vector_field(map_probabilities[idx])}\t"
                    f"{state}\t{vector_field(posteriors[idx])}\n"
                )

            merged_list = merge_segments(unmerged_list)
            for item in merged_list:
                fields = []
                for value in item.values():
                    fields.append(str(value))
                line = "\t".join(fields)
                segment_handle.write(f"{line}\n")

            state_values, state_counts = np.unique(states, return_counts=True)
            state_summary_parts = []
            for state, count in zip(state_values, state_counts):
                state_summary_parts.append(f"{int(state)}:{int(count)}")
            state_summary = ", ".join(state_summary_parts)
            n_targets = len(chromosome_targets)
            n_segments = len(merged_list)
            dispersions_text = np.asarray(dispersions).round(6).tolist()
            msg = (
                f" INFO: Segmented {sample.name} {chromosome}: targets={n_targets} segments={n_segments} "
                f"states={{{state_summary}}} dispersions={dispersions_text}"
            )
            logging.info(msg)

    if report_paths is not None:
        with (
            open(report_paths["segments"], "w", encoding="utf-8") as segments_handle,
            open(report_paths["targets"], "w", encoding="utf-8") as targets_handle,
        ):
            write_segment_reports(report_targets, segments_handle, targets_handle)


def merge_segments(unmerged_list):
    """
    Merge runs of consecutive targets in the same state and ploidy block into
    segments, with the median log2 ratio and the mean HMM posterior of their targets.

    :param unmerged_list: Per-target state assignments to combine into homogeneous segments.
    :type unmerged_list: sequence[dict]

    :returns: Merge runs of consecutive targets in the same state and ploidy block into
        segments, with the median log2 ratio and the mean HMM posterior of their targets.
    :rtype: list
    """
    merged_list = []
    merging_items = []

    flag = 0
    for region in unmerged_list:
        if flag == 0:
            first_dict = region
            flag = 1
            merging_items.append(first_dict)
            continue
        second_dict = region
        if (first_dict["state"] == second_dict["state"]
                and first_dict.get("ploidy_region") == second_dict.get("ploidy_region")
                and first_dict["chr"] == second_dict["chr"]):
            if first_dict is not second_dict:
                merging_items.append(second_dict)
        else:
            min_start = 10e20
            max_end = 0
            region_list = []
            ratio_list = []
            posterior_list = []
            for item in merging_items:
                if int(item["start"]) < min_start:
                    min_start = int(item["start"])
                if int(item["end"]) > max_end:
                    max_end = int(item["end"])
                ratio_list.append(float(item["log2_ratio"]))
                region_list.append(item["region"])
                posterior_list.append(item["hmm_posterior"])

            mean_posterior = np.mean(posterior_list)
            mean_ratio = nan_median(ratio_list)
            new_segment = {
                "chr": first_dict["chr"],
                "start": min_start,
                "end": max_end,
                "region": ",".join(region_list),
                "n_regions": str(len(region_list)),
                "log2_ratio": mean_ratio,
                "state": first_dict["state"],
                "hmm_posterior": mean_posterior,
            }
            merged_list.append(new_segment)
            first_dict = region
            merging_items = []
            merging_items.append(second_dict)

    if len(merging_items) > 0:

        min_start = 10e20
        max_end = 0
        region_list = []
        ratio_list = []
        posterior_list = []

        for item in merging_items:
            if int(item["start"]) < min_start:
                min_start = int(item["start"])
            if int(item["end"]) > max_end:
                max_end = int(item["end"])

            ratio_list.append(float(item["log2_ratio"]))
            region_list.append(item["region"])
            posterior_list.append(item["hmm_posterior"])

        mean_posterior = np.mean(posterior_list)
        mean_ratio = nan_median(ratio_list)
        new_segment = {
            "chr": first_dict["chr"],
            "start": min_start,
            "end": max_end,
            "region": ",".join(region_list),
            "n_regions": str(len(region_list)),
            "log2_ratio": mean_ratio,
            "state": first_dict["state"],
            "hmm_posterior": mean_posterior,
        }
        merged_list.append(new_segment)

    return merged_list


def load_observations_by_chr(ratio_file):
    """
    Rows of a ratio file grouped by chromosome: region text and log2 ratio.

    :param ratio_file: Path to the case or cohort log2 ratio table.
    :type ratio_file: str or pathlib.Path

    :returns: Rows of a ratio file grouped by chromosome: region text and log2 ratio.
    :rtype: dict[str, list[dict]]
    """
    # Load observations
    chr_obs_dict = defaultdict(dict)
    with open(ratio_file) as f:
        for line in f:
            if line.startswith("chr\tstart"):
                continue
            line = line.rstrip("\n")
            tmp = line.split("\t")
            coordinate = f"{tmp[0]}\t{tmp[1]}\t{tmp[2]}\t{tmp[3]}\t{tmp[4]}\t{tmp[5]}\t{tmp[-1]}\n"
            chr = tmp[0]
            log2_ratio = tmp[-1]
            if not chr in chr_obs_dict:
                chr_obs_dict[chr] = []
            data_dict = {"log2_ratio": log2_ratio, "region": coordinate.rstrip("\n")}
            chr_obs_dict[chr].append(data_dict)

        f.close()
    return chr_obs_dict
