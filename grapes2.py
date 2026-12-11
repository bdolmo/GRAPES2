#!/usr/bin/env python3
import argparse
import json
import logging
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from modules.breakpoint import call_structural_variants
from modules.call import (
    call_cnvs,
    call_raw_cnvs,
    filter_single_exon_cnv,
    unify_raw_calls,
    export_cnv_calls_to_bed,
    export_all_calls,
)
from modules.cluster import launch_sample_clustering
from modules.identity import json_default, method_signature, sample_qc_verdict
from modules.merge_calls import DEFAULT_MIN_CNV_OVERLAP, merge_breakpoint_calls, write_sorted_cnv_calls
from modules.normalize import launch_normalization
from modules.offtarget import create_offtarget_bed, extract_offtarget, pieces_md5
from modules.params import initialize
from modules.pca_denoise import pca_settings
from modules.plot import CnvPlot
from modules.ratio import calculate_coverage_ratios
from modules.readcount import launch_read_depth
from modules.reference_panel import (
    add_reference_subparsers,
    read_panel_metadata,
    load_panel_offtarget_bins,
)
from modules.segment import custom_hmm_seg
from modules.single_exon import finalize_trace
from modules.snv_evidence import make_snv_source, snv_vcf_problems
from modules.utils import (
    clear_unanalysable_outputs,
    atomic_output_path,
    remove_tmp_files,
    update_stage_manifest,
    validate_vcf_file,
    work_folder,
)
from modules.vcf import bed_to_vcf, export_vcf_calls_to_bed

main_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.join(main_dir, "/modules"))

# First word of the command line: "call" (optional) or "reference"
CALL_COMMAND = "call"
REFERENCE_COMMAND = "reference"


def single_exon_calling_enabled(args, analysis_dict):
    """
    Whether single-exon CNVs are called at all.

    Off with --skip_single_exon_cnv and on with --single_exon_cnv. By default
    they are called on panels up to --single_exon_cnv_target_limit targets
    and not on larger panels (exomes): there, single-exon calls are mostly
    false positives. A limit of 0 keeps them on every panel.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata.
    :type analysis_dict: dict

    :returns: True when single-exon CNVs are called.
    :rtype: bool
    """
    if args.single_exon_cnv is False:
        return False
    if args.single_exon_cnv is True:
        return True

    limit = args.single_exon_cnv_target_limit
    if limit == 0:
        return True

    target_count = analysis_dict.get("target_count", 0)
    if target_count > limit:
        msg = (
            f" INFO: Single-exon CNVs are not called on exomes ({target_count} targets > "
            f"{limit}); use --single_exon_cnv to call them"
        )
        logging.info(msg)
        return False
    return True


def resolve_single_exon_cnv_setting(args, analysis_dict):
    """
    Whether per-base coverage is produced for single-exon confirmation, when
    single-exon CNVs are called: always with --single_exon_cnv, otherwise for
    panels up to --single_exon_cnv_target_limit targets (0 disables it).

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: Whether per-base coverage is produced for single-exon confirmation.
    :rtype: bool
    """
    if args.single_exon_cnv is not None:
        return args.single_exon_cnv

    target_count = analysis_dict.get("target_count", 0)
    limit = args.single_exon_cnv_target_limit
    per_base = limit > 0 and target_count <= limit
    if per_base:
        msg = (
            f" INFO: Single-exon CNVs: target-level test plus per-base confirmation "
            f"({target_count} targets <= {args.single_exon_cnv_target_limit})"
        )
    else:
        msg = (
            f" INFO: Single-exon CNVs: target-level test only, no per-base coverage "
            f"(--single_exon_cnv_target_limit {args.single_exon_cnv_target_limit})"
        )
    logging.info(msg)
    return per_base


def apply_single_exon_settings(args, analysis_dict):
    """
    (single_exon_calling, per_base) stored in analysis_dict. The flag is read
    first: analysis_dict is vars(args), so writing "single_exon_cnv" also
    overwrites args.single_exon_cnv.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: (single_exon_calling, per_base) stored in analysis_dict.
    :rtype: tuple[bool, bool]
    """
    calling = single_exon_calling_enabled(args, analysis_dict)
    if calling:
        per_base = resolve_single_exon_cnv_setting(args, analysis_dict)
    else:
        per_base = False
    analysis_dict["single_exon_cnv"] = per_base
    analysis_dict["single_exon_calling"] = calling
    return calling, per_base


def setup_logging(output_dir: str):
    """
    Configure file and console logging for the analysis output directory.

    :param output_dir: Directory containing the operation's inputs or outputs.
    :type output_dir: str

    :returns: None.
    :rtype: None
    """
    output_name = os.path.basename(os.path.normpath(output_dir))
    log_file_name = f"{output_name}.grapes.log"
    log_file = str(Path(output_dir) / log_file_name)

    # logging formatting
    logging.basicConfig(
        filename=log_file,
        filemode="w",
        format="%(asctime)s\t%(message)s",
        level=logging.INFO,
        force=True,
    )
    stream_handler = logging.StreamHandler(sys.stdout)
    stream_handler.setFormatter(logging.Formatter("%(message)s"))
    logging.getLogger().addHandler(stream_handler)

def write_sample_outputs(sample, args, analysis_dict):
    """
    Write the final outputs of one sample: the CNV calls (<sample>.GRAPES2.bed),
    the VCF, the single-exon trace and the JSON. With --breakpoint the VCF also
    has the breakpoint calls, merged with the CNVs they confirm (merge_calls).

    Returns the updated sample (bed_to_vcf and the trace add to it) and the
    paths to record in the stage manifest. Runs in a worker process.

    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample
    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: Write the final outputs of one sample: the CNV calls (<sample>.GRAPES2.bed),
        the VCF, the single-exon trace and the JSON. With --breakpoint the VCF also has the
        breakpoint calls, merged with the CNVs they confirm (merge_calls).
    :rtype: tuple[Sample, list]
    :raises RuntimeError: Final VCF failed validation for sample ``sample.name``.
    """
    sample_dir = os.path.join(args.output_dir, sample.name)
    cnv_bed = os.path.join(sample_dir, f"{sample.name}.GRAPES2.cnv.bed")
    calls_bed = os.path.join(sample_dir, f"{sample.name}.GRAPES2.bed")
    final_vcf = os.path.join(sample_dir, f"{sample.name}.GRAPES2.vcf")
    breakpoint_vcf = os.path.join(sample_dir, f"{sample.name}.GRAPES2.breakpoints.vcf")

    # Earlier versions wrote the merged calls next to the sample folders
    for suffix in (".bed", ".rf.bed"):
        Path(args.output_dir, f"{sample.name}.GRAPES2{suffix}").unlink(missing_ok=True)

    sample.add("calls_bed", calls_bed)
    write_sorted_cnv_calls(cnv_bed, calls_bed)

    # SNVs inside the calls: from --snv_vcf when it has the sample, else the BAM
    snv_source = make_snv_source(sample.bam, args.reference, args.snv_vcf, sample.name)

    # Breakpoints of an earlier --breakpoint run are not part of this one
    with_breakpoints = args.breakpoint and os.path.isfile(breakpoint_vcf)
    if with_breakpoints:
        depth_vcf = str(work_folder(sample) / f"{sample.name}.GRAPES2.depth.vcf")
    else:
        depth_vcf = final_vcf

    with atomic_output_path(depth_vcf) as temporary_vcf:
        sample = bed_to_vcf(
            calls_bed,
            analysis_dict["bed"],
            sample.bam,
            args.reference,
            temporary_vcf,
            sample,
            args.min_gc,
            args.max_gc,
            args.min_mappability,
            args.min_size,
            genome_version=analysis_dict["genome_version"],
            snv_source=snv_source,
        )
        if not validate_vcf_file(temporary_vcf):
            raise RuntimeError(
                f"Final VCF failed validation for sample {sample.name}"
            )

    if with_breakpoints:
        with atomic_output_path(final_vcf) as temporary_vcf:
            n_merged = merge_breakpoint_calls(
                depth_vcf,
                breakpoint_vcf,
                temporary_vcf,
                min_overlap=args.sv_min_cnv_overlap,
                snv_source=snv_source,
                sex=getattr(sample, "gender", "Undefined"),
            )
            if not validate_vcf_file(temporary_vcf):
                raise RuntimeError(
                    f"Merged VCF failed validation for sample {sample.name}"
                )
        msg = f" INFO: {sample.name}: {n_merged} CNVs confirmed by breakpoint calls"
        logging.info(msg)
        # The PASS calls of the final VCF, for the cohort table
        export_vcf_calls_to_bed(final_vcf, sample.calls_bed, passing_only=True)

    # The single-exon trace follows the CNV calls, at their read-depth coordinates
    if getattr(sample, "single_exon_trace", None) is not None:
        trace_tsv = os.path.join(sample_dir, f"{sample.name}.GRAPES2.single_exon_candidates.tsv")
        sample.analysis_json["single_exon_trace"] = finalize_trace(sample, depth_vcf, trace_tsv)

    # One JSON object (it used to be a JSON-encoded string of the object)
    output_json = os.path.join(args.output_dir, sample.name,
        f"{sample.name}.GRAPES2.json")
    json_text = json.dumps(sample.analysis_json, indent=2, default=json_default)
    json.loads(json_text)  # fails before anything is written if the JSON is invalid
    with (
        atomic_output_path(output_json) as temporary_json,
        open(temporary_json, "w", encoding="utf-8") as handle,
    ):
        handle.write(json_text)

    return sample, [calls_bed, final_vcf, output_json]


def write_all_sample_outputs(sample_list, args, analysis_dict):
    """
    write_sample_outputs for every sample, up to --threads samples at a time.
    Returns (sample, outputs) in the order of sample_list. An error in any
    sample stops the run, as before.

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: Write_sample_outputs for every sample, up to --threads samples at a time.
        Returns (sample, outputs) in the order of sample_list. An error in any sample stops
        the run, as before.
    :rtype: list
    """
    workers = max(1, min(int(args.threads), len(sample_list)))
    if workers == 1:
        result = []
        for sample in sample_list:
            result.append(write_sample_outputs(sample, args, analysis_dict))
        return result

    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = []
        for sample in sample_list:
            jobs.append(pool.submit(write_sample_outputs, sample, args, analysis_dict))
        result = []
        for job in jobs:
            result.append(job.result())
        return result


def main(args):

    # Create output directory
    """
    Run the GRAPES2 coverage, CNV and optional breakpoint analysis pipeline.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace

    :returns: None.
    :rtype: None
    """
    if not os.path.isdir(args.output_dir):
        os.mkdir(os.path.normpath(args.output_dir))

    # logging formatting
    setup_logging(args.output_dir)
    # I/O Initialization
    sample_list, analysis_dict, ngs_utils_dict, ann_dict = initialize(args)
    # single_exon_cnv: per-base confirmation (and per-base coverage);
    # single_exon_calling: target-level single-exon calls at all.
    single_exon_calling, single_exon_cnv = apply_single_exon_settings(args, analysis_dict)

    # Off-target depth extraction. Windows are compared with in-run samples,
    # plus reference-panel samples when the panel was built with --offtarget.
    panel_offtarget = None
    if args.offtarget and args.reference_panel:

        panel_offtarget = read_panel_metadata(args.reference_panel).get("offtarget")
        if panel_offtarget:
            args.offtarget_bin_size = int(panel_offtarget["bin_size"])
        else:
            logging.info(
                " INFO: The reference panel has no off-target data (built without "
                "--offtarget); off-target windows use in-run references only"
            )
    if args.offtarget and not panel_offtarget:
        min_refs = int(analysis_dict.get("min_reference_samples", 3))
        if len(sample_list) < min_refs + 1:
            logging.warning(
                " WARNING: --offtarget needs at least %d samples in the run, or a "
                "reference panel built with --offtarget; skipping off-target "
                "analysis for %d sample(s)",
                min_refs + 1,
                len(sample_list),
            )
            args.offtarget = False
            analysis_dict["offtarget"] = False
    if args.offtarget:
        analysis_dict = create_offtarget_bed(analysis_dict["bed"], args.output_dir, args.reference,
            analysis_dict, ann_dict["mappability"], ann_dict["chromosomes"], ann_dict["blacklist"],
            bin_size=args.offtarget_bin_size)
        panel_bins = None
        if panel_offtarget:

            panel_bins_items = []
            for sample in sample_list:
                panel_bins_items.append(sample.name)
            panel_bins = load_panel_offtarget_bins(
                args.reference_panel,
                panel_bins_items,
                pieces_md5(analysis_dict["offtarget_gc_map"]),
                args.offtarget_bin_size,
            )
        extract_offtarget(sample_list, args.reference, ngs_utils_dict, analysis_dict, panel_bins=panel_bins)

    # SV breakpoint analysis
    if args.breakpoint:
        for sample in sample_list:
            msg = f" INFO: Calling SV breakpoints on sample {sample.name}"
            logging.info(msg)

            call_structural_variants(sample.bam, analysis_dict["bed"], args.reference, args.output_dir, 
                sample, analysis_dict, ngs_utils_dict, ann_dict)

    # Depth, gc, mappability extraction formatting
    sample_list, analysis_dict = launch_read_depth(
        sample_list, analysis_dict, ngs_utils_dict, ann_dict
    )

    # Library scaling; explicit GC correction is bypassed in PCA mode.
    sample_list, analysis_dict = launch_normalization(
        sample_list, analysis_dict, ann_dict
    )

    # Plot normalization profiles
    # sample_list = plot_normalization(sample_list, analysis_dict)

    sample_list, analysis_dict = launch_sample_clustering(sample_list, analysis_dict)
    clear_unanalysable_outputs(sample_list, args.output_dir)

    # calculate ratios
    sample_list, analysis_dict = calculate_coverage_ratios(sample_list, analysis_dict)

    # Segmentation
    sample_list = custom_hmm_seg(sample_list, analysis_dict)

    # Raw cnv calling
    sample_list = call_raw_cnvs(
        sample_list,
        analysis_dict,
        args.upper_del_cutoff,
        args.lower_dup_cutoff,
        single_exon_calling,
    )
    
    if single_exon_calling:
        # Filter single-exon CNVs using statistics
        filter_single_exon_cnv(sample_list, args.upper_del_cutoff,
            args.lower_dup_cutoff, analysis_dict
        )

    
    sample_list = unify_raw_calls(sample_list)

    sample_list = call_cnvs(sample_list, args.upper_del_cutoff, 
        args.lower_dup_cutoff, args.min_zscore)

    sample_list = export_cnv_calls_to_bed(sample_list, analysis_dict)

    for sample in sample_list:
        if sample.analyzable == "False":
            continue
        cnp = CnvPlot(
            cnr_file=sample.ratio_file,
            cns_file=".",
            calls=".",
            sample=sample.name,
            output_dir=sample.sample_folder,
            dup_cutoff=args.lower_dup_cutoff,
            del_cutoff=args.upper_del_cutoff,
        )
        # Plotting genomewide CNV profile
        sample_plot, sample = cnp.plot_genomewide(genomewide=True, by_chr=False, sample=sample)

    # Run identity and per-sample QC verdict (JSON + VCF header)
    signature = method_signature(analysis_dict)
    for sample in sample_list:
        verdict = sample_qc_verdict(sample, analysis_dict)
        sample.add("method_signature", signature)
        sample.add("qc_verdict", verdict)
        sample.analysis_json["method"] = signature
        sample.analysis_json["qc"] = verdict
        if verdict["status"] == "PASS":
            level = logging.INFO
        else:
            level = logging.WARNING
        if level == logging.INFO:
            level_name = "INFO"
        else:
            level_name = "WARNING"
        reasons_text = ""
        if verdict["reasons"]:
            reasons = ", ".join(verdict["reasons"])
            reasons_text = f" ({reasons})"
        logging.log(level, " %s: %s QC %s%s", level_name, sample.name, verdict["status"], reasons_text)

    # The final outputs of each sample are independent: write several samples
    # at once (the SNV lookup of each call reads the BAM and is the slowest step)
    finished = write_all_sample_outputs(sample_list, args, analysis_dict)
    sample_list = []
    for sample, outputs in finished:
        sample_list.append(sample)
        # The stage manifest is one shared file: update it here, not in the workers
        update_stage_manifest(args.output_dir, f"final_outputs:{sample.name}", outputs)

    export_all_calls(sample_list, analysis_dict)

    if getattr(args, "keep_intermediate_files", False):
        logging.info(" INFO: Keeping GRAPES2 intermediate files")
    else:
        sample_names = []
        for sample in sample_list:
            sample_names.append(sample.name)
        removed_files, reclaimed_bytes = remove_tmp_files(
            args.output_dir, sample_names=sample_names)
        reclaimed_gib = reclaimed_bytes / (1024 ** 3)
        logging.info(
            f" INFO: Removed {len(removed_files)} GRAPES2 intermediate files "
            f"({reclaimed_gib:.2f} GiB)"
        )


def with_underscores(arguments):
    """
    Use underscores in the option names, so that scripts with the old spelling
    still work: --min-cnv-quality becomes --min_cnv_quality. Values do not change.

    :param arguments: Command-line arguments, excluding the program name.
    :type arguments: list[str]

    :returns: Use underscores in the option names, so that scripts with the old spelling
        still work: --min-cnv-quality becomes --min_cnv_quality. Values do not change.
    :rtype: list
    """
    result = []
    for argument in arguments:
        if argument.startswith("--"):
            name, separator, value = argument[2:].partition("=")
            option_name = name.replace("-", "_")
            argument = f"--{option_name}{separator}{value}"
        result.append(argument)
    return result


def call_arguments(arguments):
    """
    Options of a calling run. The word ``call`` is optional, so that
    ``grapes2.py call --bam_dir ...`` and ``grapes2.py --bam_dir ...`` (the
    older form, used by existing scripts) are the same command.

    :param arguments: Command-line arguments, excluding the program name.
    :type arguments: list[str]

    :returns: The arguments without a leading ``call``.
    :rtype: list[str]
    """
    if arguments[:1] == [CALL_COMMAND]:
        call_options = arguments[1:]
    else:
        call_options = arguments
    return call_options


def parse_arguments():

    """
    Parse and validate the GRAPES2 command-line options.

    :returns: Parse and validate the GRAPES2 command-line options.
    :rtype: argparse.Namespace
    """
    parser = argparse.ArgumentParser(
        prog="grapes2.py call",
        description=(
            "GRAPES2: CNV and SV calling on gene panels and exomes. Reference panels "
            "are built with 'grapes2.py reference create|add|info'."
        ),
    )
    parser.add_argument(
        "--bam_dir",
        type=str,
        dest="bam_dir",
        required=True,
        help="Input directory with bam files to be analyzed",
    )
    parser.add_argument(
        "-o",
        "--output_dir", 
        dest="output_dir", 
        required=True, 
        help="Output directory"
    )
    parser.add_argument(
        "--bed", 
        dest="bed", 
        required=True, 
        help="BED target regions")
    parser.add_argument(
        "-t",
        "--threads",
        type=int,
        default=4,
        help="Number of CPU threads",
        dest="threads",
    )
    parser.add_argument(
        "-f",
        "--fasta",
        required=True,
        type=str,
        help="Genome reference in FASTA format",
        dest="reference",
    )
    parser.add_argument(
        "-g",
        "--genome_version",
        required=True,
        type=str,
        choices=["hg19", "hg38"],
        default="hg19",
        help="Genome build",
        dest="genome_version",
    )
    parser.add_argument(
        "--breakpoint", 
        action="store_true", 
        help="Perform breakpoint (SV) analysis",
        dest="breakpoint"
    )
    sv_options = parser.add_argument_group("Breakpoint calling (--breakpoint)")
    for option, default, help_text in (
        ("sv_min_support", 3, "Minimum unique alternate fragments"),
        ("sv_min_mapq", 20, "Minimum breakpoint mapping quality"),
        ("sv_min_clip", 15, "Minimum soft clip length"),
        ("sv_min_size", 15, "Minimum intrachromosomal SV size"),
        ("sv_max_size", 1000000, "Maximum intrachromosomal SV size"),
        ("sv_assembly_window", 500, "Reference/read padding at each breakend"),
        ("sv_max_reads", 500, "Maximum assembly sequences per candidate"),
        ("sv_assembly_max_mismatches", 3, "Maximum substitutions in an overlap (overlap assembler)"),
        ("sv_assembly_min_base_support", 1, "Fragments required per extension base (overlap assembler)"),
        ("sv_max_fragment", 0, "Discordant fragment threshold; 0 estimates from the library"),
    ):
        sv_options.add_argument(f"--{option}", type=int, default=default,
                                help=f"{help_text} (default: {default})")
    sv_options.add_argument("--sv_assembler", choices=("fermi", "overlap"), default="fermi",
                            help="Local assembler (default: fermi)")
    sv_options.add_argument("--sv_remapper", choices=("jump", "chain"), default="jump",
                            help="How junctions are found in contigs: jump, or chain to also cut "
                                 "contigs at the junctions of a focal interval chain, for short "
                                 "inversions and other contigs with two junctions "
                                 "(experimental; default: jump)")
    sv_options.add_argument("--sv_assembly_max_mismatch_rate", type=float, default=0.03,
                            help="Maximum overlap mismatch fraction (default: 0.03; overlap only)")
    sv_options.add_argument("--sv_assembly_branch_fraction", type=float, default=0.25,
                            help="Competing base fraction stopping extension (default: 0.25; overlap only)")
    sv_options.add_argument("--sv_min_vaf", type=float, default=0,
                            help="Also accept breakpoints in part of the cells, from this fraction "
                                 "of fragments, such as FLT3-ITD in tumours (default: 0, germline only)")
    sv_options.add_argument("--sv_min_cnv_overlap", type=float, default=DEFAULT_MIN_CNV_OVERLAP,
                            help="Minimum reciprocal overlap (0-1) for a breakpoint DEL/DUP and a CNV "
                                 "of the same type to be merged as one event in the final VCF "
                                 f"(default: {DEFAULT_MIN_CNV_OVERLAP})")
    parser.add_argument(
        "--offtarget",
        action="store_true",
        help="Perform offtarget CNV analysis",
        dest="offtarget"
    )
    parser.add_argument(
        "--offtarget_bin_size",
        type=int,
        default=100_000,
        dest="offtarget_bin_size",
        help="Off-target bin size in bp of off-target sequence (default: 100000; "
        "a reference panel built with --offtarget sets it). Bins are merged into "
        "windows of ~500 reads for the run's 25th-percentile sample",
    )
    single_exon_cnv_group = parser.add_mutually_exclusive_group()
    single_exon_cnv_group.add_argument(
        "--single_exon_cnv",
        action="store_true",
        default=None,
        help="Always call single-exon CNVs, with per-base confirmation (by default "
        "they are called only on panels up to --single_exon_cnv_target_limit targets)",
        dest="single_exon_cnv",
    )
    single_exon_cnv_group.add_argument(
        "--skip_single_exon_cnv",
        action="store_false",
        default=None,
        help="Skip single-exon CNV calls (and per-base coverage) while keeping segmented CNV analysis enabled",
        dest="single_exon_cnv",
    )
    parser.add_argument(
        "--single_exon_cnv_target_limit",
        type=int,
        default=10000,
        help="Panels up to this many targets get single-exon CNV calls with per-base "
        "confirmation; larger panels (exomes) get no single-exon calls (default: 10000; "
        "0: target-level single-exon calls on every panel, without per-base confirmation)",
        dest="single_exon_cnv_target_limit",
    )
    parser.add_argument(
        "--min_reference_correlation",
        type=float,
        default=0.85,
        help="Minimum raw Spearman correlation for a reference sample (default: 0.85)",
        dest="min_reference_correlation",
    )
    parser.add_argument(
        "--min_reference_samples",
        type=int,
        default=3,
        help="Minimum number of qualified references required per sample (default: 3)",
        dest="min_reference_samples",
    )
    parser.add_argument(
        "--segmentation",
        choices=["hmm", "multiscale"],
        default="hmm",
        help=(
            "Segmentation of multi-exon CNVs: hmm (default) or multiscale, an "
            "EXPERIMENTAL HMM with focal, regional and broad states per copy "
            "number (not benchmarked yet)"
        ),
        dest="segmentation",
    )
    parser.add_argument(
        "--hmm_transitions",
        choices=["standard", "conservative"],
        default="standard",
        help=(
            "EXPERIMENTAL: HMM transition matrix to compare: standard (default; "
            "the neutral state stays with 0.908) or conservative (it stays with 0.99)"
        ),
        dest="hmm_transitions",
    )
    parser.add_argument(
        "--hmm_cnv_persistence",
        type=float,
        default=None,
        help=(
            "EXPERIMENTAL: probability that a gain or loss HMM state stays at the "
            "next target, between 0 and 1 (default: 0.95, from the transition matrix; "
            "1.2.1 used 0.5). Higher values keep long CNVs in one piece"
        ),
        dest="hmm_cnv_persistence",
    )
    parser.add_argument(
        "--hmm_outlier_weight",
        type=float,
        default=0.0,
        help=(
            "EXPERIMENTAL: weight of an outlier component in the HMM emissions, "
            "e.g. 0.01, so a single discordant target cannot split a CNV "
            "(default: 0, off)"
        ),
        dest="hmm_outlier_weight",
    )
    parser.add_argument(
        "--min_hmm_mappability",
        type=float,
        default=0.0,
        help=(
            "EXPERIMENTAL: leave targets with mappability (%%) below this out of "
            "the HMM, so a CNV continues across low-mappability stretches such as "
            "segmental duplications (default: 0, off)"
        ),
        dest="min_hmm_mappability",
    )
    parser.add_argument(
        "--max_reference_samples",
        type=int,
        default=10,
        help="Maximum number of highest-correlation references to use (default: 10)",
        dest="max_reference_samples",
    )
    parser.add_argument(
        "--sample_groups",
        default=None,
        help=(
            "TSV of sample<TAB>group (e.g. individual ID). Samples in the same "
            "group (replicates, same patient) are never references for each other"
        ),
        dest="sample_groups",
    )
    parser.add_argument(
        "--snv_vcf",
        default=None,
        help=(
            "SNVs for the allele fractions inside CNV calls: a bgzipped, indexed VCF "
            "with one column per sample (FORMAT GT and AD), or a TSV of sample<TAB>vcf. "
            "Samples without one use a pileup of their BAM"
        ),
        dest="snv_vcf",
    )
    parser.add_argument(
        "--force",
        action="store_true", 
        help="Force recomputation of outputs when files already exist ",
        dest="force",
    )
    parser.add_argument(
        "--keep_intermediate_files",
        action="store_true",
        help=(
            "Keep large coverage, count, normalization, and other reproducible "
            "intermediate files (removed by default)"
        ),
        dest="keep_intermediate_files",
    )
    parser.add_argument(
        "--reference_panel",
        dest="reference_panel",
        default=None,
        help=(
            "GRAPES2 reference panel (.parquet) built with 'grapes2.py reference "
            "create'. Its samples join the reference pool and non-PASS targets "
            "are excluded from calling."
        ),
    )
    parser.add_argument(
        "--experimental_pca", action="store_true",
        help="Experimental reference-only PCA bias reduction after library scaling, replacing GC/map normalization",
    )
    parser.add_argument(
        "--pca_components", default=1,
        help="Reference PCs to remove: an integer or 'auto' for held-out calibration (default: 1; 0 retains library scaling only)",
    )
    parser.add_argument(
        "--pca_max_components", type=int, default=3,
        help="Largest component count tested by automatic PCA calibration (default: 3)",
    )
    parser.add_argument(
        "--pca_min_noise_reduction", type=float, default=0.10,
        help="Minimum fractional reduction in held-out log2 MAD for automatic PCA (default: 0.10)",
    )
    parser.add_argument(
        "--pca_min_cnv_retention", type=float, default=0.90,
        help="Minimum injected CNV amplitude retention for automatic PCA (default: 0.90)",
    )
    parser.add_argument(
        "--pca_min_reference_samples", type=int, default=5,
        help="Minimum selected references for PCA correction (default: 5; otherwise retain library-scaled depths)",
    )
    parser.add_argument(
        "--pca_min_targets", type=int, default=50,
        help="Minimum qualified autosomal targets; auto mode also requires this many original regions (default: 50)",
    )
    parser.add_argument(
        "--no_exon_length_correction",
        action="store_false",
        dest="exon_length_correction",
        help="Do not correct target depth for exon length and distance to the exon "
        "edge (insert size differences between the sample and its references)",
    )
    parser.add_argument(
        "--keep_panel_filtered_targets",
        action="store_false",
        dest="panel_target_filter",
        help="Use panel samples as references but do not exclude non-PASS targets",
    )

    parser.add_argument(
        "--upper_del_cutoff",
        type=float,
        default=-0.6,
        help=".",
        dest="upper_del_cutoff",
    )
    parser.add_argument(
        "--lower_dup_cutoff",
        type=float,
        default=0.4,
        help=".",
        dest="lower_dup_cutoff",
    )
    parser.add_argument(
        "--min_zscore",
        type=float,
        default=2.58,
        help=".",
        dest="min_zscore",
    )
    parser.add_argument(
        "--min_cnv_quality",
        type=float,
        default=0.5,
        help="Minimum uncalibrated CNV_QUALITY value to report (default: 0.5)",
        dest="min_cnv_quality",
    )
    parser.add_argument(
        "--min_size",
        type=int,
        default=10,
        help="Minimum SV/CNV size to be reported",
        dest="min_size"
    )

    parser.add_argument(
        "--max_target_cv",
        type=float,
        default=0.25,
        dest="max_target_cv",
        help="Remove targets and off-target windows whose robust CV of normalized "
        "depth across the reference pool (run + panel samples, >= 5) exceeds this "
        "(default: 0.25, same rule as reference panels)",
    )
    parser.add_argument(
        "--min_gc",
        type=float,
        default=None,
        help="Optionally drop calls with mean GC below this (default: off; "
        "noisy regions are removed by --max_target_cv)",
        dest="min_gc"
    )

    parser.add_argument(
        "--max_gc",
        type=float,
        default=None,
        help="Optionally drop calls with mean GC above this (default: off)",
        dest="max_gc"
    )
    parser.add_argument(
        "--min_mappability",
        type=int,
        default=30,
        help="Minimum mappability of targets used to fit PCA denoising (default: 30)",
        dest="min_mappability"
    )

    parser.add_argument(
        "--plot_normalization", 
        default=False, 
        help="Plot depth normalization"
    )
    parser.add_argument(
        "--plot_gene",
        default=None,
        help="Plot gene log2 ratios by exon",
        dest="plot_gene",
    )
    parser.add_argument(
        "--mappability_cutoff",
        type=float,
        default=90,
        help="Filter out bins with low mappability",
        dest="mappability_cutoff",
    )
    parser.add_argument(
        "--gc_content_low_cutoff",
        type=float,
        default=10,
        help="Lower cutoff for GC content filtering",
        dest="gc_content_low_cutoff",
    )
    parser.add_argument(
        "--gc_content_high_cutoff",
        type=float,
        default=90,
        help="Upper cutoff for GC content filtering",
        dest="gc_content_high_cutoff",
    )


    arguments = call_arguments(sys.argv[1:])
    args = parser.parse_args(with_underscores(arguments))
    try:
        pca_settings(vars(args))
    except ValueError as error:
        parser.error(str(error))
    if not 0.0 <= args.min_cnv_quality <= 1.0:
        parser.error("--min_cnv_quality must be between 0 and 1")
    if not 0.0 < args.sv_min_cnv_overlap <= 1.0:
        parser.error("--sv_min_cnv_overlap must be greater than 0 and at most 1")
    if args.hmm_cnv_persistence is not None:
        if args.hmm_cnv_persistence <= 0.0:
            parser.error("--hmm_cnv_persistence must be greater than 0 and smaller than 1")
        if args.hmm_cnv_persistence >= 1.0:
            parser.error("--hmm_cnv_persistence must be greater than 0 and smaller than 1")
    if args.hmm_outlier_weight < 0.0:
        parser.error("--hmm_outlier_weight must be at least 0 and smaller than 1")
    if args.hmm_outlier_weight >= 1.0:
        parser.error("--hmm_outlier_weight must be at least 0 and smaller than 1")
    if args.sample_groups and not os.path.isfile(args.sample_groups):
        parser.error(f"--sample_groups file not found: {args.sample_groups}")
    if args.snv_vcf:
        problems = snv_vcf_problems(args.snv_vcf)
        if problems:
            problems_text = "; ".join(problems)
            parser.error(f"--snv_vcf: {problems_text}")
    if args.reference_panel and not os.path.isfile(args.reference_panel):
        parser.error(f"--reference_panel file not found: {args.reference_panel}")
    return args


#########################################################
def reference_main(argv):
    """
    Dispatch ``grapes2.py reference <create|add|info> ...``.

    :param argv: Command-line arguments, excluding the program name.
    :type argv: list[str]

    :returns: None.
    :rtype: None
    """

    parser = argparse.ArgumentParser(
        prog="grapes2.py reference",
        description="Create, extend and inspect GRAPES2 reference panels",
    )
    add_reference_subparsers(parser)
    args = parser.parse_args(with_underscores(argv))

    if args.reference_command in ("create", "add"):
        os.makedirs(args.output_dir, exist_ok=True)
        setup_logging(args.output_dir)
    args.reference_func(args)


if __name__ == "__main__":
    if sys.argv[1:2] == [REFERENCE_COMMAND]:
        reference_main(sys.argv[2:])
    else:
        args = parse_arguments()
        main(args)
