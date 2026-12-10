import logging
import os
import shlex
import shutil
import subprocess
import tempfile
from pathlib import Path

from modules.gc_content import annotate_gc
from modules.mappability import annotate_mappability
from modules.sex_inference import infer_sample_sexes
from modules.utils import (
    stage_manifest_matches,
    update_stage_manifest,
    validate_delimited_file,
)


READ_DEPTH_META_COLUMNS = ["chr", "start", "end", "exon", "gc", "map"]

# TargetDepth -a writes one file per BAM with the sum of the per-base coverage
# of the autosomal target bases and the number of those bases
SAMPLE_AUTOSOMAL_COVERAGE_SUFFIX = ".bam_autosomal_coverage.txt"
AUTOSOMAL_COVERAGE_COLUMNS = ["sample", "coverage_sum", "bases"]


def autosomal_coverage_samples(autosomal_coverage_file):
    """
    Sample names of an autosomal coverage table (empty when it is missing or malformed).

    :param autosomal_coverage_file: TargetDepth table containing autosomal coverage sums and
        base counts per sample.
    :type autosomal_coverage_file: str or pathlib.Path

    :returns: Sample names of an autosomal coverage table (empty when it is missing or
        malformed).
    :rtype: set
    """
    if not validate_delimited_file(
        autosomal_coverage_file,
        required_columns=AUTOSOMAL_COVERAGE_COLUMNS,
        min_columns=len(AUTOSOMAL_COVERAGE_COLUMNS),
    ):
        return set()
    names = set()
    with open(autosomal_coverage_file, encoding="utf-8") as handle:
        handle.readline()
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            names.add(fields[0])
    return names


def read_depth_outputs_valid(
    unified_raw_depth,
    summary_log,
    sample_list,
    autosomal_coverage_file=None,
):
    """
    True when the TargetDepth outputs are complete: depth table with every sample,
    summary log and, when required, the autosomal coverage of every sample.

    :param unified_raw_depth: TargetDepth count table containing coordinate and sample
        columns.
    :type unified_raw_depth: str or pathlib.Path
    :param summary_log: Path to the diagnostic log.
    :type summary_log: str or pathlib.Path
    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param autosomal_coverage_file: TargetDepth table containing autosomal coverage sums and
        base counts per sample. Defaults to ``None``.
    :type autosomal_coverage_file: str or pathlib.Path or None

    :returns: True when the TargetDepth outputs are complete: depth table with every sample,
        summary log and, when required, the autosomal coverage of every sample.
    :rtype: bool
    """
    sample_names = []
    for sample in sample_list:
        sample_names.append(sample.name)
    required_depth_columns = READ_DEPTH_META_COLUMNS + sample_names
    if not validate_delimited_file(
        unified_raw_depth,
        required_columns=required_depth_columns,
        min_columns=len(required_depth_columns),
    ):
        return False
    if not validate_delimited_file(
        summary_log,
        required_columns=[
            "SAMPLE",
            "READS_ON_TARGET",
            "%ROI",
            "MEAN_COVERAGE",
            "MEAN_COVERAGE_X",
        ],
        min_columns=5,
    ):
        return False
    if autosomal_coverage_file is not None:
        covered_samples = autosomal_coverage_samples(autosomal_coverage_file)
        for name in sample_names:
            if name not in covered_samples:
                return False
    return True


def write_autosomal_coverage_table(stage_dir, output_path):
    """
    Gather the per-BAM autosomal coverage files of TargetDepth -a into one
    table (sample, coverage_sum, bases) and delete them.

    :param stage_dir: Temporary directory containing the stage outputs to validate.
    :type stage_dir: str or pathlib.Path
    :param output_path: Destination path for the generated output.
    :type output_path: str or pathlib.Path

    :returns: Gather the per-BAM autosomal coverage files of TargetDepth -a into one table
        (sample, coverage_sum, bases) and delete them.
    :rtype: str or pathlib.Path
    """
    rows = []
    for sample_file in sorted(Path(stage_dir).glob(f"*{SAMPLE_AUTOSOMAL_COVERAGE_SUFFIX}")):
        sample_name = sample_file.name.removesuffix(SAMPLE_AUTOSOMAL_COVERAGE_SUFFIX)
        with open(sample_file, encoding="utf-8") as handle:
            fields = handle.readline().split()
        rows.append(f"{sample_name}\t{fields[0]}\t{fields[1]}\n")
        sample_file.unlink()

    header = "\t".join(AUTOSOMAL_COVERAGE_COLUMNS)
    with open(output_path, "w", encoding="utf-8") as handle:
        handle.write(f"{header}\n")
        for row in rows:
            handle.write(row)
    return output_path


def link_bams_by_sample_name(sample_list):
    """
    Temporary directory (local temp dir: symlinks may be unsupported on the
    output drive) with ``<sample.name>.bam`` symlinks and their indexes.

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]

    :returns: Temporary directory (local temp dir: symlinks may be unsupported on the output
        drive) with ``<sample.name>.bam`` symlinks and their indexes.
    :rtype: str
    """
    link_dir = tempfile.mkdtemp(prefix="grapes2-bams-")
    for sample in sample_list:
        if not getattr(sample, "bam", None):
            continue
        bam = os.path.abspath(sample.bam)
        target = os.path.join(link_dir, f"{sample.name}.bam")
        os.symlink(bam, target)
        for index, suffix in ((f"{bam}.bai", ".bam.bai"), (f"{bam[:-4]}.bai", ".bam.bai"), (f"{bam}.csi", ".bam.csi")):
            if os.path.isfile(index) and not os.path.exists(target[:-4] + suffix):
                os.symlink(index, target[:-4] + suffix)
    return link_dir


def launch_read_depth(sample_list, analysis_dict, ngs_utils, ann_dict):
    """
    Read depth of every target for every sample (see extract_read_depth).

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict
    :param ngs_utils: Configured paths to external analysis executables.
    :type ngs_utils: dict[str, str]
    :param ann_dict: Genome annotation paths, including relevant exclusion or mappability
        resources.
    :type ann_dict: dict[str, str]

    :returns: Read depth of every target for every sample (see extract_read_depth).
    :rtype: tuple[list[Sample], dict]
    """
    sample_list, analysis_dict = extract_read_depth(
        sample_list, analysis_dict, ngs_utils, ann_dict
    )
    return sample_list, analysis_dict


def extract_read_depth(sample_list, analysis_dict, ngs_utils_dict, ann_dict):
    """
    Annotate the targets with GC and mappability, run TargetDepth on all BAMs and
    infer each sample's sex. Validated outputs of an earlier run are reused.

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict
    :param ngs_utils_dict: Configured paths to external analysis executables.
    :type ngs_utils_dict: dict[str, str]
    :param ann_dict: Genome annotation paths, including relevant exclusion or mappability
        resources.
    :type ann_dict: dict[str, str]

    :returns: Annotate the targets with GC and mappability, run TargetDepth on all BAMs and
        infer each sample's sex. Validated outputs of an earlier run are reused.
    :rtype: tuple[list[Sample], dict]
    :raises RuntimeError: TargetDepth outputs failed final validation.
    """
    analysis_dict = annotate_gc(analysis_dict)
    analysis_dict = annotate_mappability(analysis_dict, ann_dict)
    unified_depth_name = f'{analysis_dict["output_name"]}.read.counts.bed'
    unified_raw_depth = str(Path(analysis_dict["output_dir"]) / unified_depth_name)
    analysis_dict["unified_raw_depth"] = unified_raw_depth


    # Single-exon confirmation needs each sample's mean autosomal per-base
    # coverage; the per-base depth of its candidates is read later (call.py)
    needs_per_base_coverage = bool(analysis_dict.get("single_exon_cnv", True))
    autosomal_coverage_name = f'{analysis_dict["output_name"]}.autosomal.coverage.tsv'
    autosomal_coverage_file = str(
        Path(analysis_dict["output_dir"]) / autosomal_coverage_name
    )
    if needs_per_base_coverage:
        analysis_dict["autosomal_coverage"] = autosomal_coverage_file
    else:
        analysis_dict["autosomal_coverage"] = None

    summary_log_name = "summary_metrics.log"
    summary_log = str(Path(analysis_dict["output_dir"]) / summary_log_name)
    if needs_per_base_coverage:
        required_autosomal_file = autosomal_coverage_file
    else:
        required_autosomal_file = None
    read_depth_inputs_candidates_items = []
    for sample in sample_list:
        read_depth_inputs_candidates_items.append(getattr(sample, "bam", None))
    read_depth_inputs_candidates = [
        analysis_dict.get("ready_bed"),
        analysis_dict.get("reference"),
        analysis_dict.get("bam_dir"),
        *read_depth_inputs_candidates_items,
    ]
    read_depth_inputs = []
    for path in read_depth_inputs_candidates:
        if path and os.path.isfile(path):
            read_depth_inputs.append(path)
    sample_names = []
    for run_sample in sample_list:
        sample_names.append(run_sample.name)
    read_depth_metadata = {
        "per_base_coverage": needs_per_base_coverage,
        "samples": sample_names,
    }
    expected_outputs = [unified_raw_depth, summary_log]
    if needs_per_base_coverage:
        expected_outputs.append(autosomal_coverage_file)
    read_depth_current = stage_manifest_matches(
        analysis_dict["output_dir"],
        "read_depth",
        expected_outputs,
        input_paths=read_depth_inputs,
        metadata=read_depth_metadata,
    )

    if (
        analysis_dict.get("force", False)
        or not read_depth_current
        or not read_depth_outputs_valid(
            unified_raw_depth,
            summary_log,
            sample_list,
            required_autosomal_file,
        )
    ):
        msg = f' INFO: Extracting coverage for {analysis_dict["output_name"]}'
        logging.info(msg)
        if not needs_per_base_coverage:
            msg = " INFO: Per-base coverage disabled (no single exon CNV analysis done)"
            logging.info(msg)

        stage_dir = tempfile.mkdtemp(
            prefix=".targetdepth-",
            dir=analysis_dict["output_dir"],
        )
        targetdepth_log = str(
            Path(analysis_dict["output_dir"]) / "targetdepth.console.log"
        )
        # TargetDepth names samples after the BAM files: run it on symlinks
        # named "<sample name>.bam" so its columns match GRAPES2 sample names.
        bam_links = link_bams_by_sample_name(sample_list)
        cmd = [
            ngs_utils_dict["targetdepth"],
            "-i",
            bam_links,
            "-o",
            stage_dir,
            "-n",
            analysis_dict["output_name"],
            "-g",
            analysis_dict["reference"],
            "-b",
            analysis_dict["ready_bed"],
            "-t",
            str(analysis_dict["threads"]),
            "-c",
        ]
        if needs_per_base_coverage:
            cmd.append("-a")
        command_text = shlex.join(cmd)
        msg = f" INFO: TargetDepth command: {command_text}"
        logging.info(msg)

        with open(targetdepth_log, "wb") as log_handle:
            completed = subprocess.run(
                cmd,
                stdout=log_handle,
                stderr=subprocess.STDOUT,
            )
        staged_unified_depth = str(Path(stage_dir) / unified_depth_name)
        staged_summary_log = str(Path(stage_dir) / summary_log_name)
        if needs_per_base_coverage:
            staged_autosomal = str(Path(stage_dir) / autosomal_coverage_name)
        else:
            staged_autosomal = None
        if completed.returncode == 0 and needs_per_base_coverage:
            write_autosomal_coverage_table(stage_dir, staged_autosomal)
        outputs_valid = completed.returncode == 0 and read_depth_outputs_valid(
            staged_unified_depth,
            staged_summary_log,
            sample_list,
            staged_autosomal,
        )
        if not outputs_valid:
            # Staging folders are removed before stopping, as after a success
            shutil.rmtree(stage_dir, ignore_errors=True)
            shutil.rmtree(bam_links, ignore_errors=True)
            raise RuntimeError(
                "TargetDepth failed or produced invalid outputs; console output "
                f"is available at {targetdepth_log}"
            )

        for staged_file in Path(stage_dir).iterdir():
            if staged_file.is_file():
                os.replace(
                    str(staged_file),
                    str(Path(analysis_dict["output_dir"]) / staged_file.name),
                )
        shutil.rmtree(stage_dir, ignore_errors=True)
        shutil.rmtree(bam_links, ignore_errors=True)
    else:
        msg = " INFO: Reusing validated TargetDepth outputs"
        logging.info(msg)

    if not read_depth_outputs_valid(
        unified_raw_depth,
        summary_log,
        sample_list,
        required_autosomal_file,
    ):
        raise RuntimeError("TargetDepth outputs failed final validation")

    stage_outputs = [unified_raw_depth, summary_log]
    if needs_per_base_coverage:
        stage_outputs.append(autosomal_coverage_file)
    update_stage_manifest(
        analysis_dict["output_dir"],
        "read_depth",
        stage_outputs,
        metadata=read_depth_metadata,
        input_paths=read_depth_inputs,
    )

    with open(summary_log) as f:
        header_line = f.readline().rstrip("\n")
        header_cols = header_line.split("\t")
        header_idx = {}
        for idx, name in enumerate(header_cols):
            header_idx[name] = idx

        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            tmp = line.split("\t")
            sample_name = tmp[header_idx["SAMPLE"]].replace(".bam", "")

            for sample in sample_list:
                if sample.name != sample_name:
                    continue

                # Robust field extraction by header names.
                enrichment = float(tmp[header_idx["%ROI"]])
                ontarget_reads = int(tmp[header_idx["READS_ON_TARGET"]])
                mean_coverage = float(tmp[header_idx["MEAN_COVERAGE"]])
                mean_coverage_X = float(tmp[header_idx["MEAN_COVERAGE_X"]])

                sample.add("enrichment", enrichment)
                sample.add("ontarget_reads", ontarget_reads)
                sample.add("mean_coverage", mean_coverage)
                sample.add("mean_coverage_X", mean_coverage_X)

    # Sex / sex-chromosome complement from on- and off-target coverage
    sample_list = infer_sample_sexes(sample_list, analysis_dict)

    return sample_list, analysis_dict
