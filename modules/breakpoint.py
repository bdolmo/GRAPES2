"""Run the HTSlib breakpoint caller and publish a validated per-sample bundle."""

import json
import logging
import os
import shlex
import subprocess
import tempfile
from pathlib import Path

import pysam

from modules.utils import file_digest, file_identity, run_with_log


# Every successful run must publish this complete bundle, including empty files
# for valid no-call results. The manifest is the final publication marker.
OUTPUT_SUFFIXES = (".vcf", ".bed", ".evidence.tsv", ".candidates.tsv", ".contigs.fa", ".metrics.json",
                   ".assembly_layout.tsv", ".assembly_consensus.tsv")
# Map GRAPES2 argument destinations to native flags and their fallback defaults.
OPTIONS = {
    "sv_min_support": ("--min-support", 3),
    "sv_min_mapq": ("--min-mapq", 20),
    "sv_min_clip": ("--min-clip", 15),
    "sv_min_size": ("--min-size", 15),
    "sv_max_size": ("--max-size", 1_000_000),
    "sv_assembly_window": ("--assembly-window", 500),
    "sv_max_reads": ("--max-reads", 500),
    "sv_max_fragment": ("--max-fragment", 0),
    "sv_assembler": ("--assembler", "fermi"),
    "sv_remapper": ("--remapper", "jump"),
    "sv_min_vaf": ("--min-vaf", 0),
    "sv_assembly_max_mismatches": ("--assembly_max_mismatches", 3),
    "sv_assembly_max_mismatch_rate": ("--assembly_max_mismatch_rate", 0.03),
    "sv_assembly_min_base_support": ("--assembly_min_base_support", 1),
    "sv_assembly_branch_fraction": ("--assembly_branch_fraction", 0.25),
}


def validation_problem(prefix, sample):
    """
    What is wrong with a breakpoint bundle, or None when it is complete: every
    output file present, the VCF of ``sample`` and as many VCF records as the
    metrics report. ``prefix`` excludes the output suffix. Empty BED/FASTA
    files and a VCF with no records are valid.

    :param prefix: Native output prefix without .vcf, .bed or diagnostic suffixes.
    :type prefix: str or pathlib.Path
    :param sample: Sample identifier used to select records or matrix entries.
    :type sample: str

    :returns: What is wrong with a breakpoint bundle, or None when it is complete: every
        output file present, the VCF of ``sample`` and as many VCF records as the metrics
        report. ``prefix`` excludes the output suffix. Empty BED/FASTA files and a VCF with
        no records are valid.
    :rtype: None or str
    """
    for suffix in OUTPUT_SUFFIXES:
        if not Path(f"{prefix}{suffix}").is_file():
            return f"Breakpoint caller did not create {prefix}{suffix}"
    with pysam.VariantFile(f"{prefix}.vcf") as vcf:
        if list(vcf.header.samples) != [sample]:
            return "Breakpoint VCF sample does not match the requested sample"
        records = 0
        for _ in vcf:
            records += 1
    with open(f"{prefix}.metrics.json") as handle:
        metrics = json.load(handle)
    if not isinstance(metrics, dict) or metrics.get("vcf_records") != records:
        return "Breakpoint VCF record count does not match caller metrics"
    return None


def validate(prefix, sample):
    """
    Stop with RuntimeError when the breakpoint bundle is incomplete (see validation_problem).

    :param prefix: Native output prefix without .vcf, .bed or diagnostic suffixes.
    :type prefix: str or pathlib.Path
    :param sample: Sample identifier used to select records or matrix entries.
    :type sample: str

    :returns: None.
    :rtype: None
    :raises RuntimeError: If an input or intermediate result violates the requirements
        described above.
    """
    problem = validation_problem(prefix, sample)
    if problem is not None:
        raise RuntimeError(problem)


def cached_outputs_match(manifest_path, signature, prefix, sample):
    """
    True when the saved manifest has the same run signature, every output
    still has the digest recorded in it, and the bundle is complete. Any
    difference means the caller runs again.

    :param manifest_path: Path to the JSON manifest recording stage identities and outputs.
    :type manifest_path: str or pathlib.Path
    :param signature: Input and settings identity expected in the saved manifest.
    :type signature: dict
    :param prefix: Native output prefix without .vcf, .bed or diagnostic suffixes.
    :type prefix: str or pathlib.Path
    :param sample: Sample identifier used to select records or matrix entries.
    :type sample: str

    :returns: True when the saved manifest has the same run signature, every output still
        has the digest recorded in it, and the bundle is complete. Any difference means the
        caller runs again.
    :rtype: bool
    """
    saved = json.loads(Path(manifest_path).read_text())
    if not isinstance(saved, dict) or saved.get("signature") != signature:
        return False
    outputs = saved.get("outputs")
    if not isinstance(outputs, dict):
        return False
    for output_suffix in OUTPUT_SUFFIXES:
        output_path = f"{prefix}{output_suffix}"
        if not Path(output_path).is_file():
            return False
        if outputs.get(output_suffix) != file_digest(output_path):
            return False
    return validation_problem(prefix, sample) is None


def call_structural_variants(bam, bed, fasta, output_dir, sample, analysis_dict, ngs_utils_dict, ann_dict):
    """
    Run or reuse breakpoint calling and return the native VCF path.

    Keep the native VCF and audit outputs plus a PASS-only compatibility BED for
    the existing CNV merger. Cache reuse requires matching input identities,
    indexes, caller binary/version, settings, and every output digest.

    New results are generated and validated in a temporary directory on the same
    filesystem. Each output is replaced individually, then the manifest is
    published last; this is not an atomic multi-file transaction. Failed native
    runs or validation leave prior published outputs intact, while an interrupted
    publication is detected by manifest/digest checks on the next invocation.

    On success, attach breakpoint_vcf and breakpoint_evidence paths to sample.
    Missing inputs, an incompatible executable, caller errors, and invalid output
    bundles raise rather than silently continuing with stale calls.

    :param bam: Indexed BAM/CRAM containing the sample alignments.
    :type bam: str or pathlib.Path
    :param bed: Target BED used to restrict native evidence discovery.
    :type bed: str or pathlib.Path
    :param fasta: Indexed reference FASTA matching the alignment header.
    :type fasta: str or pathlib.Path
    :param output_dir: Parent directory of the per-sample output folder.
    :type output_dir: str or pathlib.Path
    :param sample: Sample object providing ``name`` and the ``add`` metadata method.
    :type sample: Sample
    :param analysis_dict: Run settings, including force, threads, and sv_* thresholds.
    :type analysis_dict: dict
    :param ngs_utils_dict: Tool paths; grapes_sv must select the SV2 executable.
    :type ngs_utils_dict: dict[str, str]
    :param ann_dict: Annotation paths, optionally including a blacklist BED and a mask BED
        (calls with a cut inside get the MASKED flag).
    :type ann_dict: dict[str, str]

    :returns: Run or reuse breakpoint calling and return the native VCF path.
    :rtype: str
    :raises RuntimeError: The legacy breakpoint executable cannot be used. Run make -C
        bin/grapes_sv.
    """
    sample_dir = Path(output_dir) / sample.name
    sample_dir.mkdir(parents=True, exist_ok=True)
    prefix = sample_dir / f"{sample.name}.GRAPES2.breakpoints"
    manifest_path = Path(f"{prefix}.manifest.json")
    binary = Path(ngs_utils_dict["grapes_sv"]).resolve()
    version_run = subprocess.run([str(binary), "--version"], capture_output=True, text=True, check=True)
    version = version_run.stdout.strip()
    if not version.startswith("GRAPES-SV2 "):
        raise RuntimeError("The legacy breakpoint executable cannot be used. Run make -C bin/grapes_sv.")
    options = {}
    for key, (_, default) in OPTIONS.items():
        options[key] = analysis_dict.get(key, default)
    threads = analysis_dict.get("threads", 1)
    blacklist = ann_dict.get("blacklist")
    mask = ann_dict.get("mask")
    inputs = [bam, bed, fasta, f"{fasta}.fai", binary]
    if Path(f"{fasta}.gzi").is_file():
        inputs.append(f"{fasta}.gzi")
    if blacklist:
        inputs.append(blacklist)
    if mask:
        inputs.append(mask)
    # Include whichever index layout HTSlib may select (BAI/CSI/CRAI).
    alignment = Path(bam)
    indexes_items = set()
    for path in (
            Path(f"{alignment}.bai"), alignment.with_suffix(".bai"),
            Path(f"{alignment}.csi"), alignment.with_suffix(".csi"),
            Path(f"{alignment}.crai"), alignment.with_suffix(".crai"),
        ):
        if path.is_file():
            indexes_items.add(str(path))
    indexes = sorted(indexes_items)
    if not indexes:
        raise RuntimeError(f"An indexed BAM/CRAM is required for breakpoint calling: {bam}")
    inputs.extend(indexes)
    signature_items = []
    for path in inputs:
        signature_items.append(file_identity(path))
    signature = {"schema": 2, "caller": version, "sample": sample.name,
                 "inputs": signature_items, "options": options,
                 "threads": threads}
    reusable = False
    # A previous BED alone is insufficient: require the matching run signature,
    # every output digest, and a parseable VCF before skipping native execution.
    if not analysis_dict.get("force", False) and manifest_path.is_file():
        reusable = cached_outputs_match(manifest_path, signature, prefix, sample.name)
    if reusable:
        msg = f" INFO: Reusing validated breakpoint outputs for {sample.name}"
        logging.info(msg)
    else:
        log = sample_dir / f"{sample.name}.GRAPES2.breakpoints.console.log"
        with tempfile.TemporaryDirectory(prefix=".breakpoints-", dir=sample_dir) as temporary:
            # Staging under sample_dir allows os.replace to stay on one filesystem.
            staged_prefix = Path(temporary) / prefix.name
            command = [str(binary), "--bam", str(bam), "--reference", str(fasta),
                       "--bed", str(bed), "--sample", sample.name,
                       "--output-prefix", str(staged_prefix), "--threads", str(threads)]
            for key, (flag, _) in OPTIONS.items():
                command.extend((flag, str(options[key])))
            if blacklist:
                command.extend(("--blacklist", str(blacklist)))
            if mask:
                command.extend(("--mask", str(mask)))
            command_text = shlex.join(command)
            msg = f" INFO: Running GRAPES-SV2: {command_text}"
            logging.info(msg)
            result = run_with_log(command, log)
            if result.returncode:
                raise RuntimeError(f"GRAPES-SV2 failed for {sample.name}; see {log}")
            validate(staged_prefix, sample.name)
            outputs = {}
            for output_suffix in OUTPUT_SUFFIXES:
                outputs[output_suffix] = file_digest(f"{staged_prefix}{output_suffix}")
            staged_manifest = Path(temporary) / "manifest.json"
            manifest = {"signature": signature, "outputs": outputs}
            manifest_text = json.dumps(manifest, indent=2)
            staged_manifest.write_text(f"{manifest_text}\n")
            for suffix in OUTPUT_SUFFIXES:
                os.replace(f"{staged_prefix}{suffix}", f"{prefix}{suffix}")
            # Publish the completion marker only after all bundle files are in place.
            os.replace(staged_manifest, manifest_path)
    sample.add("breakpoint_vcf", f"{prefix}.vcf")
    sample.add("breakpoint_evidence", f"{prefix}.evidence.tsv")
    sample.add("breakpoint_assembly_layout", f"{prefix}.assembly_layout.tsv")
    sample.add("breakpoint_assembly_consensus", f"{prefix}.assembly_consensus.tsv")
    return f"{prefix}.vcf"
