#!/usr/bin/env python3
"""
CNV injection benchmark: insert CNVs into real BAMs with BAMulator, run GRAPES2
before and after, and measure what the user gets in the VCF.

Works with any panel or exome: the BED, reference, samples and GRAPES2
configurations come from a JSON config (keys = option names) or the command line.
Examples are in benchmarks/cnv/configs/.

    python3 benchmarks/cnv/cnv_benchmark.py run --config benchmarks/cnv/configs/crev4_no_offtarget.json \
        --dataset_dir ROOT/datasets/NAME --output ROOT/experiments/DATE_QUESTION --question "..."
    python3 benchmarks/cnv/cnv_benchmark.py dataset --config CONFIG --dataset_dir ROOT/datasets/NAME
    python3 benchmarks/cnv/cnv_benchmark.py report --output ROOT/experiments/DATE_QUESTION --conclusion "..."
    python3 benchmarks/cnv/cnv_benchmark.py index --root ROOT

Folders
  ROOT/datasets/NAME          made once: samples.tsv, truth.tsv, raw/ (GRAPES2 on the
                              original BAMs, per method) and simulated/ (BAMulator BAMs)
  ROOT/datasets/NAME/simulated/calls/METHOD
                              GRAPES2 calls of each method, shared by experiments
                              (a method name means one configuration)
  ROOT/experiments/NAME       one comparison of GRAPES2 methods on a dataset:
                              README.md, methods.tsv, tables, report.html
  ROOT/INDEX.md               every dataset and experiment, with question and conclusion

Steps (each is resumable and skipped when done)
  dataset
  1. samples   sample sheet: --samples TSV (bam[, lab_id, run_id]), --bam_dir
               (every *.bam in it), or --run_json (lab_id list; missing BAMs are
               downloaded from --server)
  2. baseline  GRAPES2 on the original BAMs, once per method
  3. design    CNVs per sample: DEL (CN1) / DUP (CN3) by size class;
               breakpoints in introns/intergenic gaps; loci with a baseline call
               in that sample are avoided; each locus is used by one sample only
  4. inject    BAMulator per sample (all its events at once; changed reads are
               remapped with BWA) + read-group repair
  experiment
  5. injected  GRAPES2 on the injected BAMs, once per method (and on the
               original BAMs first for methods that have no calls there)
  6. evaluate  calls vs truth -> events.tsv, calls.tsv, samples_metrics.tsv, summary.tsv
  7. report    report.html, README.md, methods.tsv, INDEX.md

Methods (GRAPES2 configurations) run in one of two modes
  cohort       all BAMs in one GRAPES2 run: references come from the same cohort
  per_sample   one GRAPES2 run per BAM, e.g. with --reference_panel: references
               come from the panel (GRAPES2 leaves out panel samples with the
               same name, so the original copy of a simulated BAM is not used)

Definitions (used everywhere in the report)
  detected     calls of the right type cover >= 50% of the event's targets
  sensitivity  detected events / evaluable events (Wilson 95% CI)
  false call   a call that overlaps no injected event and no call made in the
               same sample before injection (baseline)
  specificity  1 - (non-injected targets inside a false call) / (non-injected
               targets), per sample; targets of pre-existing calls excluded
  PPV          calls matching an injected event / (those + false calls)
  call sets    "reported" = every VCF record; "PASS" = FILTER PASS/"." only
"""

import argparse
import concurrent.futures
import datetime
import json
import logging
import math
import os
import random
import shutil
import subprocess
import sys
import time
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cnv_report import write_report  # noqa: E402
from config_file import parse_with_config  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
DEFAULT_BAMULATOR = REPO.parent / "BAMulator"
# GRAPES2 configuration when none is given: defaults, all samples together
DEFAULT_METHODS = {"default": {"args": [], "mode": "cohort"}}
MODES = ("cohort", "per_sample")
# Options whose relative paths in a config file are relative to that file (config_file.py)
PATH_OPTIONS = ("bed", "fasta", "samples", "bam_dir", "run_json", "bamulator", "snv_cache",
                "sample_groups", "dataset_dir", "output", "root")
SIZE_CLASSES = ["1 exon", "2 exons", "3-5 exons", "6-10 exons", "whole gene", "large 1-10 Mb",
                "11-50 targets", "51-100 targets", "arm 10-50 Mb", "low mappability edge"]
# Classes added on 2026-12-08: weight 0 unless --size_weights asks for them, so
# earlier configs design the same events
EXTRA_SIZE_CLASSES = ["11-50 targets", "51-100 targets", "arm 10-50 Mb", "low mappability edge"]
# Consecutive targets of the classes that are not tied to one gene
TARGET_RUN_CLASSES = {"11-50 targets": (11, 50), "51-100 targets": (51, 100)}
# Targets below this mappability (%) are "low mappability" (segmental duplications)
LOW_MAPPABILITY = 50.0
# Reliable targets before (or after) the low-mappability run of a "low mappability edge" event
LOW_MAPPABILITY_EDGE_TARGETS = (5, 30)
TYPES = [("DEL", 1), ("DUP", 3)]
CALL_SETS = ["reported", "PASS"]
STEPS = ["samples", "baseline", "design", "inject", "injected", "evaluate", "report"]
# Steps that build the dataset (shared by experiments); the rest belong to one experiment
DATASET_STEPS = ["samples", "baseline", "design", "inject"]
COMMANDS = ["dataset", "run", "report", "index"]
SEED = 20261127
# Targets that must separate two events of the same sample, so that one call
# cannot bridge two neighbouring events
MIN_EVENT_GAP_TARGETS = 5


log = logging.getLogger("cohort")


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def sh(cmd, logfile=None, cwd=None):
    """
    Run a command; stream output to ``logfile``; raise with its tail.

    :param cmd: Command and arguments passed to the external process.
    :type cmd: str or sequence[str]
    :param logfile: Path to the diagnostic log. Defaults to ``None``.
    :type logfile: str or pathlib.Path or None
    :param cwd: Directory containing the operation's inputs or outputs. Defaults to
        ``None``.
    :type cwd: str or pathlib.Path or None

    :returns: None.
    :rtype: None
    :raises RuntimeError: If an input or intermediate result violates the requirements
        described above.
    """
    log.info("  $ %s", " ".join(map(str, cmd)))
    if logfile is None:
        subprocess.run(list(map(str, cmd)), check=True, cwd=cwd)
        return
    Path(logfile).parent.mkdir(parents=True, exist_ok=True)
    with open(logfile, "a") as handle:
        handle.write(f"\n### {datetime.datetime.now():%F %T} {' '.join(map(str, cmd))}\n")
        handle.flush()
        result = subprocess.run(list(map(str, cmd)), stdout=handle, stderr=subprocess.STDOUT, cwd=cwd)
    if result.returncode:
        tail = Path(logfile).read_text(errors="replace").splitlines()[-25:]
        raise RuntimeError(f"command failed ({result.returncode}): see {logfile}\n" + "\n".join(tail))


def cohort_dir(dataset, cohort):
    """
    Folder of one cohort of the dataset: raw/ (the original BAMs) or
    simulated/ (the BAMulator BAMs). Each holds calls/METHOD/SAMPLE (GRAPES2
    results, shared by every experiment), grapes_work/ (read depth reused by
    all methods), logs/ and runs/ (per_sample methods).

    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param cohort: Cohort sample names and aligned comparison ratios, as described above.
    :type cohort: tuple or numpy.ndarray

    :returns: Folder of one cohort of the dataset: raw/ (the original BAMs) or simulated/
        (the BAMulator BAMs). Each holds calls/METHOD/SAMPLE (GRAPES2 results, shared by
        every experiment), grapes_work/ (read depth reused by all methods), logs/ and runs/
        (per_sample methods).
    :rtype: float
    """
    if cohort == "baseline":
        return Path(dataset) / "raw"
    return Path(dataset) / "simulated"


def raw_calls_dir(dataset):
    """
    Calls on the original BAMs, one folder per method.

    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path

    :returns: Calls on the original BAMs, one folder per method.
    :rtype: float
    """
    return cohort_dir(dataset, "baseline") / "calls"


def simulated_bams_dir(dataset):
    """
    The BAMs with the variants inserted by BAMulator.

    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path

    :returns: The BAMs with the variants inserted by BAMulator.
    :rtype: float
    """
    return cohort_dir(dataset, "injected") / "bams"


def calls_dir(dataset, cohort):
    """
    Harvested calls of a cohort: "baseline" (original BAMs) or "injected" (simulated).

    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param cohort: Cohort sample names and aligned comparison ratios, as described above.
    :type cohort: tuple or numpy.ndarray

    :returns: Harvested calls of a cohort: "baseline" (original BAMs) or "injected"
        (simulated).
    :rtype: float
    """
    return cohort_dir(dataset, cohort) / "calls"


def done_path(folder, step):
    """
    Marker of a finished step, in the dataset or the experiment folder.

    :param folder: Directory containing the operation's inputs or outputs.
    :type folder: str or pathlib.Path
    :param step: Benchmark stage identifier used for resuming or resetting a run.
    :type step: str

    :returns: Marker of a finished step, in the dataset or the experiment folder.
    :rtype: float
    """
    return Path(folder) / "state" / f"{step}.done.json"


def mark_done(folder, step, **info):
    """
    Write the marker of a finished step with its time and INFO.

    :param folder: Directory containing the operation's inputs or outputs.
    :type folder: str or pathlib.Path
    :param step: Benchmark stage identifier used for resuming or resetting a run.
    :type step: str
    :param info: Additional keyword arguments forwarded to the wrapped operation.
    :type info: dict

    :returns: None.
    :rtype: None
    """
    path = done_path(folder, step)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"finished": f"{datetime.datetime.now():%F %T}", **info}, indent=2, default=str))


def is_done(folder, step):
    """
    True when the step has a marker.

    :param folder: Directory containing the operation's inputs or outputs.
    :type folder: str or pathlib.Path
    :param step: Benchmark stage identifier used for resuming or resetting a run.
    :type step: str

    :returns: True when the step has a marker.
    :rtype: bool
    """
    return done_path(folder, step).exists()


def overlaps(a_start, a_end, b_start, b_end):
    """
    Test whether two half-open genomic intervals share at least one base.

    :param a_start: Start of the first or second interval in the coordinate system of its
        caller.
    :type a_start: int
    :param a_end: End of the first or second interval in the coordinate system of its
        caller.
    :type a_end: int
    :param b_start: Start of the first or second interval in the coordinate system of its
        caller.
    :type b_start: int
    :param b_end: End of the first or second interval in the coordinate system of its
        caller.
    :type b_end: int

    :returns: Test whether two half-open genomic intervals share at least one base.
    :rtype: bool
    """
    return a_start < b_end and b_start < a_end


def wilson(k, n, z=1.96):
    """
    Calculate a detected-event fraction and its Wilson confidence limits.

    :param k: Number of selected principal components or benchmark entries.
    :type k: int
    :param n: Number of entries to select or generate.
    :type n: int
    :param z: Normal critical value used for the confidence interval. Defaults to ``1.96``.
    :type z: float

    :returns: Calculate a detected-event fraction and its Wilson confidence limits.
    :rtype: tuple[float, float, float]
    """
    if n == 0:
        return (np.nan, np.nan, np.nan)
    p = k / n
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (p, max(0.0, centre - half), min(1.0, centre + half))


def is_autosome(chrom):
    """
    Test whether a contig denotes one of the human autosomes 1 through 22.

    :param chrom: Chromosome name, with or without the chr prefix where supported.
    :type chrom: str

    :returns: Test whether a contig denotes one of the human autosomes 1 through 22.
    :rtype: bool
    """
    plain = str(chrom).replace("chr", "")
    return plain.isdigit()


def normalize_methods(methods):
    """
    {name: {"args": [...], "mode": ...}} from any accepted form: a list of
    arguments, a string, or a dict with "args" (list or string) and "mode"
    (cohort, the default, or per_sample). Old config.json files hold lists.

    :param methods: Caller configurations or method names included in the benchmark.
    :type methods: dict or sequence[str]

    :returns: {name: {"args": [...], "mode": ...}} from any accepted form: a list of
        arguments, a string, or a dict with "args" (list or string) and "mode" (cohort, the
        default, or per_sample). Old config.json files hold lists.
    :rtype: dict
    :raises SystemExit: method ``name``: mode must be one of ``MODES``, not ``mode``.
    """
    normalized = {}
    for name, value in methods.items():
        if not isinstance(value, dict):
            value = {"args": value}
        extra = value.get("args", [])
        if isinstance(extra, str):
            extra = extra.split()
        mode = value.get("mode", "cohort")
        if mode not in MODES:
            raise SystemExit(f"method {name}: mode must be one of {MODES}, not {mode!r}")
        items = []
        for a in extra:
            items.append(str(a))
        normalized[name] = {"args": items, "mode": mode}
    return normalized


def methods_from_args(args):
    """
    Methods from --method NAME[:per_sample]="ARGS" (repeatable) or the config file.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace

    :returns: Methods from --method NAME[:per_sample]="ARGS" (repeatable) or the config
        file.
    :rtype: dict
    """
    if not args.method:
        return normalize_methods(args.methods or DEFAULT_METHODS)
    methods = {}
    for item in args.method:
        name, _, extra = item.partition("=")
        name, _, mode = name.strip().partition(":")
        methods[name] = {"args": extra, "mode": mode or "cohort"}
    return normalize_methods(methods)


# ---------------------------------------------------------------------------
# 1. samples
# ---------------------------------------------------------------------------

def load_sheet(args):
    """
    Read benchmark sample metadata with lab_id, run_id and bam columns.

    Inputs are selected in priority order:

    * ``--samples``: a headered TSV with bam and optional lab_id/run_id columns,
      or the legacy headerless lab_id, run_id and optional bam layout.
    * ``--run_json``: run/sample identifiers; missing BAMs may be downloaded
      from the configured server.
    * ``--bam_dir``: every ``*.bam`` in the directory.

    Missing lab_id values use the BAM basename; run_id uses ``--run_id``.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace

    :returns: Read benchmark sample metadata with lab_id, run_id and bam columns.
    :rtype: pandas.DataFrame
    :raises SystemExit: --bam_dir is needed to find the BAMs of the lab_id list.
    """
    if args.samples:
        sheet = pd.read_csv(args.samples, sep="\t", dtype=str, comment="#")
        if "lab_id" not in sheet.columns and "bam" not in sheet.columns:  # header-less
            sheet = pd.read_csv(args.samples, sep="\t", dtype=str, comment="#", header=None)
            sheet.columns = ["lab_id", "run_id", "bam"][: sheet.shape[1]]
    elif args.run_json:
        run = json.loads(Path(args.run_json).read_text())
        sheet = pd.DataFrame({"lab_id": run["samples"], "run_id": run["run_id"]})
    elif args.bam_dir:
        bams = sorted(Path(args.bam_dir).glob("*.bam"))
        sheet_items = []
        for b in bams:
            sheet_items.append(str(b))
        sheet = pd.DataFrame({"bam": sheet_items})
    else:
        raise SystemExit("Give the samples with --samples, --run_json or --bam_dir")
    if "bam" not in sheet.columns:
        if not args.bam_dir:
            raise SystemExit("--bam_dir is needed to find the BAMs of the lab_id list")
        sheet["bam"] = None
    if "lab_id" not in sheet.columns:
        sheet["lab_id"] = None
    sheet["bam"] = [
        b if isinstance(b, str) and b else str(Path(args.bam_dir) / f"{lab}.bam")
        for lab, b in zip(sheet["lab_id"], sheet["bam"])
    ]
    sheet["lab_id"] = [
        lab if isinstance(lab, str) and lab else Path(b).name.removesuffix(".bam")
        for lab, b in zip(sheet["lab_id"], sheet["bam"])
    ]
    if "run_id" not in sheet.columns:
        sheet["run_id"] = None
    sheet["run_id"] = sheet["run_id"].fillna(args.run_id)
    sheet = sheet.drop_duplicates("lab_id")
    if args.max_samples:
        local_items = []
        for b in sheet["bam"]:
            local_items.append(Path(b).exists())
        local = sheet[local_items]
        sheet = pd.concat([local, sheet.drop(local.index)]).head(args.max_samples)
    return sheet.reset_index(drop=True)


def download(lab_id, run_id, bam, server):
    """
    Download a missing laboratory BAM for the requested sequencing run.

    :param lab_id: Laboratory sample identifier used to group benchmark inputs.
    :type lab_id: str
    :param run_id: Sequencing-run identifier used to group benchmark inputs.
    :type run_id: str
    :param bam: Path to the sample's BAM or CRAM alignment file.
    :type bam: str or pathlib.Path
    :param server: Base URL of the BAMulator service.
    :type server: str

    :returns: Download a missing laboratory BAM for the requested sequencing run.
    :rtype: str
    """
    bam = Path(bam)
    bam.parent.mkdir(parents=True, exist_ok=True)
    for kind, path in [("bam", bam), ("bai", Path(f"{bam}.bai"))]:
        if path.exists() and path.stat().st_size > 0:
            continue
        partial = path.with_name(f"{path.name}.partial")
        url = f"{server}/download_sample_{kind}/{lab_id}/{run_id}"
        subprocess.run(["curl", "--fail", "--location", "--retry", "4", "--retry-delay", "3",
                        "--connect-timeout", "20", "--max-time", "3600", "--silent", "--show-error",
                        "--output", str(partial), url], check=True)
        partial.replace(path)
    return lab_id


def step_samples(args, dataset):
    """
    Resolve benchmark samples and write their reusable dataset sample sheet.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace
    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path

    :returns: None.
    :rtype: None
    :raises RuntimeError: If an input or intermediate result violates the requirements
        described above.
    """
    sheet = load_sheet(args)
    missing_items = []
    for b in sheet["bam"]:
        missing_items.append(not Path(b).exists() or not Path(f"{b}.bai").exists())
    missing = sheet[missing_items]
    failed = []
    if len(missing) and (args.local_only or not args.server):
        failed = list(missing["lab_id"])
    elif len(missing):
        log.info("Downloading %d BAMs from %s", len(missing), args.server)
        with concurrent.futures.ThreadPoolExecutor(2) as pool:
            futures = {}
            for r in missing.itertuples():
                futures[pool.submit(download, r.lab_id, r.run_id, r.bam, args.server)] = r.lab_id
            for future in concurrent.futures.as_completed(futures):
                try:
                    log.info("  downloaded %s", future.result())
                except Exception as exc:  # keep going; report at the end
                    failed.append(futures[future])
                    log.warning("  could not download %s: %s", futures[future], exc)
    sheet = sheet[~sheet["lab_id"].isin(failed)].copy()
    sys.path.insert(0, str(REPO))
    from modules.params import sample_name_from_bam

    sheet["sample"] = [sample_name_from_bam(b) for b in sheet["bam"]]
    if len(sheet) < 10:
        raise RuntimeError(f"Only {len(sheet)} usable samples; at least 10 are needed"
                           + (f" (missing BAMs: {', '.join(failed)})" if failed else ""))
    if sheet["sample"].duplicated().any():
        raise RuntimeError(f'Duplicate SM tags: {", ".join(sheet.loc[sheet["sample"].duplicated(), "sample"])}')
    sheet.to_csv(Path(dataset) / "samples.tsv", sep="\t", index=False)
    mark_done(dataset, "samples", n=len(sheet), skipped=failed)
    log.info("%d samples in %d run(s); skipped: %s", len(sheet), sheet["run_id"].nunique(), failed or "none")


def sample_sheet(dataset):
    """
    The sample sheet of the dataset (lab_id, run_id, bam, sample).

    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path

    :returns: The sample sheet of the dataset (lab_id, run_id, bam, sample).
    :rtype: pandas.DataFrame
    """
    return pd.read_csv(Path(dataset) / "samples.tsv", sep="\t", dtype=str)


# ---------------------------------------------------------------------------
# 2 / 5. GRAPES2 runs
# ---------------------------------------------------------------------------

def grapes_command(args, bam_list, output, extra):
    """
    The GRAPES2 command line for a list of BAMs.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace
    :param bam_list: Input files in the requested sample order.
    :type bam_list: sequence[str or pathlib.Path]
    :param output: Output path used by the operation.
    :type output: str or pathlib.Path
    :param extra: Additional native-caller options appended to the fixture command.
    :type extra: sequence[str]

    :returns: The GRAPES2 command line for a list of BAMs.
    :rtype: list
    """
    cmd = [sys.executable, REPO / "grapes2.py", "call", "--bam_dir", bam_list, "--bed", args.bed,
           "-o", output, "-f", args.fasta, "-g", args.genome, "-t", args.threads,
           "--keep_intermediate_files", *extra, *args.grapes_args.split()]
    if args.sample_groups:
        cmd += ["--sample_groups", args.sample_groups]
    return cmd


def write_bam_list(bam_list, bams):
    """
    Write the BAM list for GRAPES2, but only when its content changes: it is
    an input of GRAPES2's read-depth stage, and a new file time alone would
    make GRAPES2 run TargetDepth again on the same BAMs.

    :param bam_list: Input files in the requested sample order.
    :type bam_list: sequence[str or pathlib.Path]
    :param bams: Sample identifiers mapped to alignment paths.
    :type bams: dict[str, str]

    :returns: None.
    :rtype: None
    """
    lines = []
    for bam in bams:
        lines.append(f"{bam}\n")
    text = "".join(lines)
    if bam_list.exists() and bam_list.read_text() == text:
        return
    bam_list.write_text(text)


def harvest_sample(vcf, dest):
    """
    Copy the results of one sample (VCF, JSON, ratios, single-exon trace) to DEST.

    :param vcf: VCF input whose sample column or records are inspected.
    :type vcf: object
    :param dest: Destination directory or filename.
    :type dest: str or pathlib.Path

    :returns: None.
    :rtype: None
    """
    sample = vcf.parent.name
    dest.mkdir(parents=True, exist_ok=True)
    for f in [vcf, vcf.parent / f"{sample}.GRAPES2.json", vcf.parent / f"{sample}.ratios.bed",
              vcf.parent / f"{sample}.GRAPES2.single_exon_candidates.tsv"]:
        if f.exists():
            shutil.copy2(f, dest / f.name)


def run_cohort(args, dataset, cohort, bams, name, extra):
    """
    One GRAPES2 run with every BAM. All cohort methods of all experiments
    share one grapes_work folder per cohort, so read depth is computed once
    and reused.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace or sequence[str]
    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param cohort: Cohort sample names and aligned comparison ratios, as described above.
    :type cohort: tuple or numpy.ndarray
    :param bams: Sample identifiers mapped to alignment paths.
    :type bams: dict[str, str]
    :param name: Identifier used for the sample, field or output.
    :type name: str
    :param extra: Additional native-caller options appended to the fixture command.
    :type extra: sequence[str]

    :returns: None.
    :rtype: None
    """
    grapes_work = cohort_dir(dataset, cohort) / "grapes_work"
    grapes_work.mkdir(parents=True, exist_ok=True)
    bam_list = cohort_dir(dataset, cohort) / "bams.txt"
    write_bam_list(bam_list, bams)
    for stale in list(grapes_work.glob("*/*.GRAPES2.vcf")) + list(grapes_work.glob("*/*.GRAPES2.json")):
        stale.unlink()
    sh(grapes_command(args, bam_list, grapes_work, extra),
       logfile=cohort_dir(dataset, cohort) / "logs" / f"{name}.log", cwd=REPO)
    harvest = calls_dir(dataset, cohort) / name
    for vcf in grapes_work.glob("*/*.GRAPES2.vcf"):
        harvest_sample(vcf, harvest / vcf.parent.name)
    for f in grapes_work.glob("*.noisy.excluded.*.bed"):
        shutil.copy2(f, harvest / f.name)


def run_per_sample(args, dataset, cohort, bams, name, extra):
    """
    One GRAPES2 run per BAM, each in its own folder (runs/METHOD/SAMPLE), so
    no file of one run is reused by another. Samples already harvested are
    skipped, so an interrupted method resumes where it stopped.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace or sequence[str]
    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param cohort: Cohort sample names and aligned comparison ratios, as described above.
    :type cohort: tuple or numpy.ndarray
    :param bams: Sample identifiers mapped to alignment paths.
    :type bams: dict[str, str]
    :param name: Identifier used for the sample, field or output.
    :type name: str
    :param extra: Additional native-caller options appended to the fixture command.
    :type extra: sequence[str]

    :returns: None.
    :rtype: None
    """
    from modules.params import sample_name_from_bam

    harvest = calls_dir(dataset, cohort) / name
    for number, bam in enumerate(bams, 1):
        sample = sample_name_from_bam(str(bam))
        if (harvest / sample / f"{sample}.GRAPES2.vcf").exists():
            continue
        log.info("  [%d/%d] %s", number, len(bams), sample)
        run_folder = cohort_dir(dataset, cohort) / "runs" / name / sample
        run_folder.mkdir(parents=True, exist_ok=True)
        bam_list = run_folder / "bams.txt"
        write_bam_list(bam_list, [bam])
        sh(grapes_command(args, bam_list, run_folder / "grapes_work", extra),
           logfile=cohort_dir(dataset, cohort) / "logs" / f"{name}.log", cwd=REPO)
        vcf = run_folder / "grapes_work" / sample / f"{sample}.GRAPES2.vcf"
        if vcf.exists():
            harvest_sample(vcf, harvest / sample)
        else:
            log.warning("  %s/%s: GRAPES2 wrote no VCF for %s", cohort, name, sample)


def code_version():
    """
    The GRAPES2 code that runs: repository folder and git commit (dirty when edited).

    :returns: The GRAPES2 code that runs: repository folder and git commit (dirty when
        edited).
    :rtype: dict
    """
    commit = subprocess.run(["git", "-C", str(REPO), "describe", "--always", "--dirty"],
                            capture_output=True, text=True).stdout.strip()
    if not commit:
        commit = "unknown"
    return {"code": str(REPO), "commit": commit}


def check_same_method(marker, name, method):
    """
    Stop when finished calls named NAME were made with other GRAPES2 options:
    calls on the original BAMs are shared by experiments, so a reused name
    must mean the same configuration.

    :param marker: Stage-completion marker filename.
    :type marker: str
    :param name: Identifier used for the sample, field or output.
    :type name: str
    :param method: Benchmark caller or normalization method identifier.
    :type method: str

    :returns: None.
    :rtype: None
    :raises SystemExit: method ``name``: ``marker.parent`` was made with [``saved_args``],
        not [``new_args``]; give this configuration another name.
    """
    finished = json.loads(marker.read_text())
    if finished.get("args") == method["args"] and finished.get("mode", "cohort") == method["mode"]:
        return
    saved_args = " ".join(finished.get("args", []))
    new_args = " ".join(method["args"])
    raise SystemExit(f"method {name}: {marker.parent} was made with [{saved_args}], "
                     f"not [{new_args}]; give this configuration another name")


def run_grapes(args, dataset, cohort, bams, methods):
    """
    Run every method on the BAMs of a cohort ("baseline" or "injected").

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace or sequence[str]
    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param cohort: Cohort sample names and aligned comparison ratios, as described above.
    :type cohort: tuple or numpy.ndarray
    :param bams: Sample identifiers mapped to alignment paths.
    :type bams: dict[str, str]
    :param methods: Caller configurations or method names included in the benchmark.
    :type methods: dict or sequence[str]

    :returns: None.
    :rtype: None
    """
    sys.path.insert(0, str(REPO))
    for name, method in methods.items():
        harvest = calls_dir(dataset, cohort) / name
        marker = harvest / "complete.json"
        if marker.exists():
            check_same_method(marker, name, method)
            log.info("%s/%s: already done", cohort, name)
            continue
        log.info("GRAPES2 %s cohort, method %s (%s, %d BAMs)", cohort, name, method["mode"], len(bams))
        started = time.time()
        if method["mode"] == "per_sample":
            run_per_sample(args, dataset, cohort, bams, name, method["args"])
        else:
            run_cohort(args, dataset, cohort, bams, name, method["args"])
        n = len(list(harvest.glob("*/*.GRAPES2.vcf")))
        minutes = round((time.time() - started) / 60, 1)
        marker.parent.mkdir(parents=True, exist_ok=True)
        marker.write_text(json.dumps({"method": name, **method, "samples": n, "minutes": minutes,
                                      **code_version()}, indent=2))
        log.info("  %s/%s: %d samples in %.1f min", cohort, name, n, minutes)


def baseline_method_of(args, method):
    """
    Method whose original-BAM calls stand for ``method`` (itself unless --baseline_method).

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace or sequence[str]
    :param method: Benchmark caller or normalization method identifier.
    :type method: str

    :returns: Method whose original-BAM calls stand for ``method`` (itself unless
        --baseline_method).
    :rtype: str
    """
    baseline_method = getattr(args, "baseline_method", None)
    if baseline_method:
        return baseline_method
    return method


def step_baseline(args, dataset, methods):
    """
    GRAPES2 on the original BAMs, for each method that has no calls there yet.
    With --baseline_method the calls of that one method stand for all.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace or sequence[str]
    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param methods: Caller configurations or method names included in the benchmark.
    :type methods: dict or sequence[str]

    :returns: None.
    :rtype: None
    :raises SystemExit: --baseline_method ``baseline_method``: no finished run on the
        original BAMs.
    """
    baseline_method = getattr(args, "baseline_method", None)
    if baseline_method:
        marker = raw_calls_dir(dataset) / baseline_method / "complete.json"
        if not marker.exists():
            raise SystemExit(f"--baseline_method {baseline_method}: no finished run on the original BAMs")
        log.info("original BAMs: using the calls of %s for every method", baseline_method)
        return
    run_grapes(args, dataset, "baseline", list(sample_sheet(dataset)["bam"]), methods)


def step_injected(args, dataset, out, methods):
    """
    GRAPES2 on the simulated BAMs, once per method (methods already run are reused).

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace or sequence[str]
    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path
    :param methods: Caller configurations or method names included in the benchmark.
    :type methods: dict or sequence[str]

    :returns: None.
    :rtype: None
    """
    sheet = sample_sheet(dataset)
    bams = []
    for s in sheet["sample"]:
        bams.append(simulated_bams_dir(dataset) / s / f"{s}.bam")
    run_grapes(args, dataset, "injected", bams, methods)
    mark_done(out, "injected", methods=list(methods))


# ---------------------------------------------------------------------------
# result readers
# ---------------------------------------------------------------------------

VCF_COLUMNS = ["chr", "start", "end", "svtype", "cn", "filter", "nregions", "quality"]


def read_vcf_calls(path):
    """
    Read CNV calls and their copy-number, filter and quality annotations from a VCF.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: Read CNV calls and their copy-number, filter and quality annotations from a
        VCF.
    :rtype: pandas.DataFrame
    """
    rows = []
    if not Path(path).exists():
        return pd.DataFrame(columns=VCF_COLUMNS)
    with open(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            info_items = []
            for kv in f[7].split(";"):
                if "=" in kv:
                    info_items.append(kv.split("=", 1))
            info = dict(info_items)
            rows.append({
                "chr": f[0], "start": int(f[1]), "end": int(info.get("END", f[1])),
                "svtype": info.get("SVTYPE", "."), "cn": info.get("CN", "."),
                "filter": f[6], "nregions": int(info.get("NREGIONS", "0") or 0),
                "quality": float(info.get("CNV_QUALITY", "nan") or "nan"),
            })
    return pd.DataFrame(rows, columns=VCF_COLUMNS)


def read_ratios(path):
    """
    Read target log2 ratios from a GRAPES2 ratio table.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: Read target log2 ratios from a GRAPES2 ratio table.
    :rtype: pandas.DataFrame
    """
    df = pd.read_csv(path, sep="\t")
    df = df.rename(columns={df.columns[-1]: "log2"})
    return df[["chr", "start", "end", "exon", "log2"]]


def result_dir(dataset, cohort, method, sample):
    """
    Harvested results of one sample, method and cohort.

    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param cohort: Cohort sample names and aligned comparison ratios, as described above.
    :type cohort: tuple or numpy.ndarray
    :param method: Benchmark caller or normalization method identifier.
    :type method: str
    :param sample: Sample identifier used in benchmark records and output filenames.
    :type sample: str

    :returns: Harvested results of one sample, method and cohort.
    :rtype: float
    """
    return calls_dir(dataset, cohort) / method / sample


# Furthest single-exon stage reached (GRAPES2 *.single_exon_candidates.tsv)
TRACE_RANK = {"target_test": 0, "multi_exon_overlap": 1, "per_base": 2, "single_exon_rf": 2, "quality": 3,
              "not_scored": 3, "vcf_dropped": 4, "vcf": 5}
TRACE_DETAIL = {"target_test", "per_base", "quality"}  # single_exon_rf reason is a score


def read_trace(path):
    """
    Read a single-exon candidate trace, returning None when the file is absent.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: Read a single-exon candidate trace, returning None when the file is absent.
    :rtype: pandas.DataFrame or None
    """
    if not Path(path).exists():
        return None
    return pd.read_csv(path, sep="\t", dtype={"chr": str, "reason": str, "filter": str}).fillna("")


def event_trace(trace, chrom, start, end):
    """
    (stage label, reason) of the furthest-reaching traced target of an event.

    :param trace: Candidate-trace records used to derive model features.
    :type trace: dict
    :param chrom: Chromosome name, with or without the chr prefix where supported.
    :type chrom: str
    :param start: Start coordinate of the genomic interval.
    :type start: int
    :param end: End coordinate of the genomic interval.
    :type end: int

    :returns: (stage label, reason) of the furthest-reaching traced target of an event.
    :rtype: tuple[str, str]
    """
    if trace is None:
        return "no_trace_file", ""
    rows = trace[(trace["chr"] == chrom) & (trace["start"] < end) & (trace["end"] > start)]
    if rows.empty:
        return "no_signal", ""
    best = rows.loc[rows["stage"].map(TRACE_RANK).fillna(-1).idxmax()]
    stage = best["stage"]
    if stage == "vcf":
        return f"vcf:{best['filter']}", best["reason"]
    if stage in TRACE_DETAIL and best["reason"]:
        return f"{stage}: {best['reason']}", best["reason"]
    return stage, best["reason"]


# ---------------------------------------------------------------------------
# 3. design
# ---------------------------------------------------------------------------

# Transcript and gene identifiers that are not gene symbols (Agilent "ref|..." names)
ACCESSION_PREFIXES = ("NM_", "NR_", "XM_", "XR_", "ENST", "ENSG", "CCDS")


def gene_name(name):
    """
    The gene symbol of a BED name. Plain names ("BRCA1") are kept. Agilent
    names list sources and identifiers ("ref|WASH7P,ref|NR_024540,ens|ENST...");
    the first one that is not an accession is the symbol. Empty if none.

    :param name: Identifier used for the sample, field or output.
    :type name: str

    :returns: The gene symbol of a BED name. Plain names ("BRCA1") are kept. Agilent names
        list sources and identifiers ("ref|WASH7P,ref|NR_024540,ens|ENST..."); the first one
        that is not an accession is the symbol. Empty if none.
    :rtype: str
    """
    if not isinstance(name, str):
        return ""
    for item in name.split(","):
        symbol = item.split("|")[-1].strip()
        if symbol and not symbol.startswith(ACCESSION_PREFIXES):
            return symbol
    return ""


def load_targets(bed):
    """
    Autosomal targets of a BED (chr, start, end, gene); header lines are skipped.

    :param bed: Path to the BED intervals used by this operation.
    :type bed: str or pathlib.Path

    :returns: Autosomal targets of a BED (chr, start, end, gene); header lines are skipped.
    :rtype: pandas.DataFrame
    """
    rows = []
    with open(bed) as handle:
        for line in handle:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            rows.append((fields[0], int(fields[1]), int(fields[2]),
                         gene_name(fields[3]) if len(fields) > 3 else ""))
    df = pd.DataFrame(rows, columns=["chr", "start", "end", "gene"])
    df = df[df["chr"].map(is_autosome)].sort_values(["chr", "start"]).reset_index(drop=True)
    return df


def chrom_sizes(fasta):
    """
    Read contig lengths from the indexed reference FASTA.

    :param fasta: Indexed reference FASTA matching the alignments and selected genome build.
    :type fasta: str or pathlib.Path

    :returns: Read contig lengths from the indexed reference FASTA.
    :rtype: dict
    """
    sizes = {}
    with open(f"{fasta}.fai") as handle:
        for line in handle:
            name, length = line.split("\t")[:2]
            sizes[name] = int(length)
    return sizes


def parse_size_weights(text):
    """
    '1 exon=10,2 exons=2' -> {size class: integer weight}. Unlisted classes keep
    1, except EXTRA_SIZE_CLASSES, which keep 0.

    :param text: Text included in the returned label or report.
    :type text: str

    :returns: '1 exon=10,2 exons=2' -> {size class: integer weight}. Unlisted classes keep
        1, except EXTRA_SIZE_CLASSES, which keep 0.
    :rtype: dict
    :raises SystemExit: --size_weights: at least one weight must be > 0.
    """
    weights = {}
    for size in SIZE_CLASSES:
        if size in EXTRA_SIZE_CLASSES:
            weights[size] = 0
        else:
            weights[size] = 1
    for item in filter(None, (text or "").split(",")):
        name, _, value = item.partition("=")
        name = name.strip()
        if name not in weights:
            raise SystemExit(f"--size_weights: unknown size class {name!r}; use one of {SIZE_CLASSES}")
        weights[name] = int(value)
        if weights[name] < 0:
            raise SystemExit("--size_weights: weights must be >= 0")
    if not any(weights.values()):
        raise SystemExit("--size_weights: at least one weight must be > 0")
    return weights


def events_per_size_class(weights, events_per_sample):
    """
    Events of each size class in one sample: ``events_per_sample`` split in
    proportion to ``weights`` (largest remainders get the leftover events, so
    the counts add up exactly). Weights that already add up to
    ``events_per_sample`` are used as they are.

    :param weights: Non-negative weights aligned with the values.
    :type weights: array-like
    :param events_per_sample: Number of variants to inject into each sample.
    :type events_per_sample: int

    :returns: Events of each size class in one sample: ``events_per_sample`` split in
        proportion to ``weights`` (largest remainders get the leftover events, so the counts
        add up exactly). Weights that already add up to ``events_per_sample`` are used as
        they are.
    :rtype: dict
    """
    total_weight = sum(weights.values())
    counts = {}
    remainders = []
    for size in SIZE_CLASSES:
        share = weights[size] * events_per_sample / total_weight
        counts[size] = int(share)
        remainders.append((share - int(share), -SIZE_CLASSES.index(size), size))

    leftover = events_per_sample - sum(counts.values())
    remainders.sort(reverse=True)
    for _, _, size in remainders[:leftover]:
        counts[size] += 1
    return counts


def sample_event_plan(counts, rng):
    """
    Shuffled list of (size class, svtype, cn) for one sample. Within each size
    class deletions and duplications alternate, starting with a random type,
    so an odd count differs by one between types.

    :param counts: Per-target read counts, with samples in columns where two-dimensional.
    :type counts: numpy.ndarray
    :param rng: Seeded random generator used to place reproducible simulated events.
    :type rng: random.Random

    :returns: Shuffled list of (size class, svtype, cn) for one sample. Within each size
        class deletions and duplications alternate, starting with a random type, so an odd
        count differs by one between types.
    :rtype: list
    """
    plan = []
    for size in SIZE_CLASSES:
        first_type = rng.randrange(len(TYPES))
        for k in range(counts[size]):
            svtype, cn = TYPES[(first_type + k) % len(TYPES)]
            plan.append((size, svtype, cn))
    rng.shuffle(plan)
    return plan


def step_design(args, dataset, methods):
    """
    Place reproducible CNV truth events using the selected cohort and target intervals.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace
    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param methods: Caller configurations or method names included in the benchmark.
    :type methods: dict or sequence[str]

    :returns: None.
    :rtype: None
    """
    rng = random.Random(args.seed)
    sheet = sample_sheet(dataset)
    targets = load_targets(args.bed)
    sizes = chrom_sizes(args.fasta)
    first = baseline_method_of(args, list(methods)[0])

    # targets GRAPES2 actually analyses (noise filter applied): any sample's ratio rows
    ratio_file = next((raw_calls_dir(dataset) / first).glob("*/*.ratios.bed"))
    ratios = read_ratios(ratio_file)
    analysed = defaultdict(list)
    for r in ratios.itertuples():
        analysed[r.chr].append((r.start, r.end))
    for chrom in analysed:
        analysed[chrom].sort()

    def is_analysed(t):
        """
        Test whether the candidate target passes the benchmark eligibility rules.

        :param t: Target, candidate or trace row being inspected.
        :type t: pandas.DataFrame or dict

        :returns: Test whether the candidate target passes the benchmark eligibility rules.
        :rtype: bool
        """
        rows = analysed.get(t.chr, [])
        i = bisect_left(rows, (t.start, -1))
        for j in range(max(0, i - 2), min(len(rows), i + 3)):
            if overlaps(t.start, t.end, *rows[j]):
                return True
        return False

    targets["ok"] = [is_analysed(t) for t in targets.itertuples()]

    # Mappability (%) of every analysed target, from the same ratio file
    # (split exons are matched by overlap, like is_analysed)
    ratio_columns = pd.read_csv(ratio_file, sep="\t", usecols=["chr", "start", "end", "map"])
    mappability_rows = defaultdict(list)
    for r in ratio_columns.itertuples():
        mappability_rows[r.chr].append((r.start, r.end, r.map))
    for chrom in mappability_rows:
        mappability_rows[chrom].sort()

    def lowest_mappability(t):
        """
        Lowest mappability of the ratio rows overlapping target t (None if none).

        :param t: Target, candidate or trace row being inspected.
        :type t: pandas.DataFrame or dict

        :returns: Lowest mappability of the ratio rows overlapping target t (None if none).
        :rtype: float or None
        """
        rows = mappability_rows.get(t.chr, [])
        i = bisect_left(rows, (t.start, -1, -1.0))
        values = []
        for k in range(max(0, i - 2), min(len(rows), i + 3)):
            if overlaps(t.start, t.end, rows[k][0], rows[k][1]):
                values.append(rows[k][2])
        if not values:
            return None
        return min(values)

    low_mappability = []
    for t in targets.itertuples():
        value = lowest_mappability(t)
        low_mappability.append(value is not None and value < LOW_MAPPABILITY)
    targets["low_map"] = low_mappability
    by_chr = {}
    for c, g in targets.groupby("chr"):
        by_chr[c] = g.reset_index()

    # genes = runs of consecutive targets with the same name
    genes = []
    for chrom, g in by_chr.items():
        run_start = 0
        for i in range(1, len(g) + 1):
            if i == len(g) or g.loc[i, "gene"] != g.loc[run_start, "gene"]:
                if g.loc[run_start, "gene"]:
                    genes.append((chrom, run_start, i))  # [run_start, i)
                run_start = i

    # baseline calls per sample (any method, any filter) are forbidden
    forbidden = defaultdict(list)
    for method in methods:
        for s in sheet["sample"]:
            baseline_vcf = result_dir(dataset, "baseline", baseline_method_of(args, method), s) / f"{s}.GRAPES2.vcf"
            calls = read_vcf_calls(baseline_vcf)
            for c in calls.itertuples():
                forbidden[s].append((c.chr, c.start - 1000, c.end + 1000))

    # runs of consecutive low-mappability targets: (chr, first, last) target index
    low_map_runs = []
    for chrom, g in by_chr.items():
        run_first = None
        for t in range(len(g) + 1):
            is_low = t < len(g) and g.loc[t, "low_map"] and g.loc[t, "ok"]
            if is_low and run_first is None:
                run_first = t
            if not is_low and run_first is not None:
                low_map_runs.append((chrom, run_first, t - 1))
                run_first = None

    usage = defaultdict(int)  # (chr, target index) -> samples using it

    def gap_point(g, i, side):
        """
        Breakpoint inside the gap left of target i (side=-1) or right (side=+1).

        :param g: Gap coordinates associated with the selected target.
        :type g: object
        :param i: Zero-based index of the selected target or row.
        :type i: int
        :param side: Neighbouring gap to use: -1 on the left or +1 on the right.
        :type side: int

        :returns: Breakpoint inside the gap left of target i (side=-1) or right (side=+1).
        :rtype: int or None
        """
        if side < 0:
            if i > 0:
                lo = g.loc[i - 1, "end"]
            else:
                lo = max(1, g.loc[i, "start"] - 1000)
            hi = g.loc[i, "start"]
        else:
            lo = g.loc[i, "end"]
            if i + 1 < len(g):
                hi = g.loc[i + 1, "start"]
            else:
                hi = min(sizes[g.loc[i, "chr"]] - 1, lo + 1000)
        width = max(0, hi - lo)
        if width > 4:
            return int(lo + width * rng.uniform(0.2, 0.8))
        else:
            return None

    def propose_low_mappability_edge():
        """
        Reliable targets followed (or preceded) by a run of low-mappability
        targets, with the breakpoint past that run: like a CNV whose end lies in
        a segmental duplication.

        :returns: Reliable targets followed (or preceded) by a run of low-mappability targets,
            with the breakpoint past that run: like a CNV whose end lies in a segmental
            duplication.
        :rtype: tuple or None
        """
        if not low_map_runs:
            return None
        chrom, run_first, run_last = rng.choice(low_map_runs)
        g = by_chr[chrom]
        n_reliable = rng.randint(*LOW_MAPPABILITY_EDGE_TARGETS)
        if rng.random() < 0.5:
            # reliable targets, then the low-mappability run
            i = run_first - n_reliable
            j = run_last
        else:
            i = run_first
            j = run_last + n_reliable
        if i < 0 or j >= len(g):
            return None
        reliable = list(range(i, run_first)) + list(range(run_last + 1, j + 1))
        for t in reliable:
            if g.loc[t, "low_map"]:
                return None
        start, end = gap_point(g, i, -1), gap_point(g, j, +1)
        if start is None or end is None or end - start > 10_000_000:
            return None
        return (chrom, i, j, start, end)

    def propose_span(span_low, span_high):
        """
        Consecutive targets covering a random span (log-uniform, in bp) on one chromosome.

        :param span_low: Smallest simulated event span in bases.
        :type span_low: int
        :param span_high: Largest simulated event span in bases.
        :type span_high: int

        :returns: Consecutive targets covering a random span (log-uniform, in bp) on one
            chromosome.
        :rtype: tuple or None
        """
        chrom = rng.choice(list(by_chr))
        g = by_chr[chrom]
        i = rng.randrange(len(g))
        start = gap_point(g, i, -1)
        if start is None:
            return None
        span = int(10 ** rng.uniform(np.log10(span_low), np.log10(span_high)))
        j = i
        while j + 1 < len(g) and g.loc[j + 1, "end"] <= start + span:
            j += 1
        if j - i + 1 < 3:
            return None
        end = gap_point(g, j, +1)
        # Cut short by the end of the chromosome: not this size class
        if not end or end - start < span_low:
            return None
        return (chrom, i, j, start, end)

    def propose(size_class):
        """
        Propose a covered event interval in the requested simulation size class.

        :param size_class: Named simulation size class.
        :type size_class: str

        :returns: Propose a covered event interval in the requested simulation size class.
        :rtype: tuple or None
        """
        if size_class == "low mappability edge":
            return propose_low_mappability_edge()
        if size_class == "arm 10-50 Mb":
            return propose_span(10_000_000, 50_000_000)
        if size_class in TARGET_RUN_CLASSES:
            k = rng.randint(*TARGET_RUN_CLASSES[size_class])
            chrom = rng.choice(list(by_chr))
            g = by_chr[chrom]
            if len(g) <= k:
                return None
            i = rng.randrange(len(g) - k + 1)
            j = i + k - 1
            start, end = gap_point(g, i, -1), gap_point(g, j, +1)
            if start is None or end is None or end - start > 10_000_000:
                return None
            return (chrom, i, j, start, end)
        if size_class == "large 1-10 Mb":
            chrom = rng.choice(list(by_chr))
            g = by_chr[chrom]
            i = rng.randrange(len(g))
            start = gap_point(g, i, -1)
            if start is None:
                return None
            span = int(10 ** rng.uniform(6, 7))
            j = i
            while j + 1 < len(g) and g.loc[j + 1, "end"] <= start + span:
                j += 1
            if j - i + 1 < 3:
                return None
            end = gap_point(g, j, +1)
            if end:
                return (chrom, i, j, start, end)
            else:
                return None
        if size_class == "whole gene":
            items = []
            for x in genes:
                if x[2] - x[1] >= 2:
                    items.append(x)
            chrom, i, stop = rng.choice(items)
            j = stop - 1
        else:
            k = {"1 exon": (1, 1), "2 exons": (2, 2), "3-5 exons": (3, 5), "6-10 exons": (6, 10)}[size_class]
            k = rng.randint(*k)
            pool = []
            for x in genes:
                if x[2] - x[1] > k:
                    pool.append(x)
            if not pool:
                return None
            chrom, g0, g1 = rng.choice(pool)
            i = rng.randrange(g0, g1 - k + 1)
            j = i + k - 1
        g = by_chr[chrom]
        start, end = gap_point(g, i, -1), gap_point(g, j, +1)
        if start is None or end is None or end - start > 10_000_000:
            return None
        return (chrom, i, j, start, end)

    # Every sample gets the same number of events of each size class
    weights = parse_size_weights(args.size_weights)
    counts = events_per_size_class(weights, args.events_per_sample)
    counts_text = []
    for size in SIZE_CLASSES:
        counts_text.append(f"{size}: {counts[size]}")
    log.info("events per sample: %s", ", ".join(counts_text))

    sample_plans = []
    for sample, bam in zip(sheet["sample"], sheet["bam"]):
        sample_plans.append((sample, bam, sample_event_plan(counts, rng)))

    # Samples take turns, so no sample gets first pick of the unique loci
    plan = []
    for k in range(args.events_per_sample):
        for sample, bam, sample_plan in sample_plans:
            size, svtype, cn = sample_plan[k]
            plan.append((sample, bam, size, svtype, cn))

    events = []
    events_in_sample = defaultdict(int)
    placed = defaultdict(list)  # sample -> list of (chr, first target, last target)
    for sample, bam, size, svtype, cn in plan:
        for attempt in range(400):
            prop = propose(size)
            if prop is None:
                continue
            chrom, i, j, start, end = prop
            g = by_chr[chrom]
            covered = range(i, j + 1)
            ok_fraction = g.loc[i:j, "ok"].mean()
            if size in ("large 1-10 Mb", "arm 10-50 Mb"):
                min_ok_fraction = 0.5
            else:
                min_ok_fraction = 1.0
            if ok_fraction < min_ok_fraction:
                continue
            if attempt < 300:
                reuse_limit = 1
            else:
                reuse_limit = args.max_locus_reuse
            if any(usage[(chrom, t)] >= reuse_limit for t in covered):
                continue
            if any(c == chrom and overlaps(start, end, a, b) for c, a, b in forbidden[sample]):
                continue
            # At least MIN_EVENT_GAP_TARGETS targets from the sample's other events
            too_close = False
            for c, a, b in placed[sample]:
                blocked_start = a - MIN_EVENT_GAP_TARGETS
                blocked_end = b + MIN_EVENT_GAP_TARGETS + 1
                if c == chrom and overlaps(i, j + 1, blocked_start, blocked_end):
                    too_close = True
                    break
            if too_close:
                continue
            for t in covered:
                usage[(chrom, t)] += 1
            placed[sample].append((chrom, i, j))
            events_in_sample[sample] += 1
            event_number = events_in_sample[sample]
            genes_hit = sorted(set(g.loc[i:j, "gene"]))
            events.append({
                "event_id": f"{sample}_E{event_number:03d}_{svtype}",
                "sample": sample, "bam": bam, "chr": chrom, "start": start, "end": end,
                "svtype": svtype, "cn": cn, "size_class": size, "n_targets": j - i + 1,
                "span_bp": end - start, "genes": ",".join(genes_hit[:5]) + ("+" if len(genes_hit) > 5 else ""),
            })
            break
        else:
            log.warning("  could not place a %s %s in %s", size, svtype, sample)

    truth = pd.DataFrame(events)
    truth.to_csv(Path(dataset) / "truth.tsv", sep="\t", index=False)
    write_configs(dataset, truth)
    mark_done(dataset, "design", events=len(truth), seed=args.seed)
    parts = []
    for k, v in truth.groupby(["svtype"]).size().items():
        parts.append(f"{k}: {v}")
    log.info("%d events designed (%s)", len(truth),
             ", ".join(parts))


# ---------------------------------------------------------------------------
# 4. inject
# ---------------------------------------------------------------------------

# BAMulator applies phased background SNVs only to named haplotypes: with "hap1",
# a deletion removes the fragments of one haplotype and a duplication copies them,
# so the heterozygous SNVs inside an event change their allele fraction as in a
# real CNV (0 or 1 for a deletion, 1/3 or 2/3 for a duplication).
HAPLOTYPE = "hap1"


# SNVs called from the BAM: quality filters
SNV_MIN_QUAL = 30
SNV_MIN_DEPTH = 10
# GRAPES2 tests the SNVs over the whole span of a call, flanks of the targets
# included, where reads still reach: call SNVs there too
SNV_TARGET_PADDING = 300


def padded_targets(bed, padding):
    """
    A temporary BED of the targets widened by PADDING on each side, merged. The caller deletes it.

    :param bed: Path to the BED intervals used by this operation.
    :type bed: str or pathlib.Path
    :param padding: Number of bases added around the relevant intervals.
    :type padding: int

    :returns: A temporary BED of the targets widened by PADDING on each side, merged. The
        caller deletes it.
    :rtype: pathlib.Path
    """
    import tempfile

    intervals = defaultdict(list)
    with open(bed) as handle:
        for line in handle:
            fields = line.split("\t")
            if len(fields) < 3 or line.startswith(("#", "track", "browser")):
                continue
            intervals[fields[0]].append((max(0, int(fields[1]) - padding), int(fields[2]) + padding))
    handle = tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False)
    for chrom, spans in intervals.items():
        spans.sort()
        current_start, current_end = spans[0]
        for start, end in spans[1:]:
            if start <= current_end:
                current_end = max(current_end, end)
                continue
            handle.write(f"{chrom}\t{current_start}\t{current_end}\n")
            current_start, current_end = start, end
        handle.write(f"{chrom}\t{current_start}\t{current_end}\n")
    handle.close()
    return Path(handle.name)


def snvs_vcf_path(snv_cache, lab_id, run_id):
    """
    Where the phased SNVs of a sample are kept: SNV_CACHE/RUN/LAB_ID.snvs.bcftools.phased.vcf.gz.

    :param snv_cache: Precomputed SNVs for the selected sample and genomic interval.
    :type snv_cache: dict
    :param lab_id: Laboratory sample identifier used to group benchmark inputs.
    :type lab_id: str
    :param run_id: Sequencing-run identifier used to group benchmark inputs.
    :type run_id: str

    :returns: Where the phased SNVs of a sample are kept:
        SNV_CACHE/RUN/LAB_ID.snvs.bcftools.phased.vcf.gz.
    :rtype: float
    """
    return Path(snv_cache) / run_id / f"{lab_id}.snvs.bcftools.phased.vcf.gz"


def call_snvs(bam, bed, fasta):
    """
    The germline SNVs of a BAM inside the targets, called with bcftools:
    a list of (chrom, pos, ref, alt, genotype) with genotype "0/1" or "1/1".
    The targets are padded by SNV_TARGET_PADDING.
    All SNVs that GRAPES2 can see are needed: one left out keeps a B-allele
    fraction of 0.5 inside a simulated deletion. (The merged VCFs from NGS_APP
    hold only a filtered subset of the GATK calls.)

    :param bam: Path to the sample's BAM or CRAM alignment file.
    :type bam: str or pathlib.Path
    :param bed: Path to the BED intervals used by this operation.
    :type bed: str or pathlib.Path
    :param fasta: Indexed reference FASTA matching the alignments and selected genome build.
    :type fasta: str or pathlib.Path

    :returns: The germline SNVs of a BAM inside the targets, called with bcftools: a list of
        (chrom, pos, ref, alt, genotype) with genotype "0/1" or "1/1".
    :rtype: list
    :raises RuntimeError: bcftools failed on ``bam``: ``calling.stderr[-500:]``.
    """
    regions = padded_targets(bed, SNV_TARGET_PADDING)
    pileup = subprocess.Popen(["bcftools", "mpileup", "--fasta-ref", str(fasta), "--regions-file", str(regions),
                               "--min-MQ", "20", "--min-BQ", "20", "--max-depth", "2000",
                               # BAQ lowers the qualities of real heterozygous SNVs in some
                               # reads, and GRAPES2 counts the bases without it
                               "--no-BAQ",
                               "--annotate", "FORMAT/AD,FORMAT/DP", "--output-type", "u", str(bam)],
                              stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    calling = subprocess.run(["bcftools", "call", "--multiallelic-caller", "--variants-only",
                              "--skip-variants", "indels", "--output-type", "v"],
                             stdin=pileup.stdout, capture_output=True, text=True)
    pileup.stdout.close()
    pileup.wait()
    regions.unlink()
    if pileup.returncode or calling.returncode:
        raise RuntimeError(f"bcftools failed on {bam}: {calling.stderr[-500:]}")
    snvs = []
    for line in calling.stdout.splitlines():
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        ref = fields[3]
        alt = fields[4]
        if len(ref) != 1 or len(alt) != 1:
            continue
        if fields[5] == "." or float(fields[5]) < SNV_MIN_QUAL:
            continue
        values = dict(zip(fields[8].split(":"), fields[9].split(":")))
        depth = values.get("DP", "0")
        if not depth.isdigit() or int(depth) < SNV_MIN_DEPTH:
            continue
        genotype = values.get("GT", "")
        if genotype not in ("0/1", "1/1"):
            continue
        snvs.append((fields[0], int(fields[1]), ref, alt, genotype))
    return snvs


def background_snvs(snv_cache, lab_id, run_id, bam, bed, fasta, seed):
    """
    A bgzipped, indexed VCF with the germline SNVs of a sample, phased at random
    (0|1 or 1|0; 1|1 for homozygous ones), for BAMulator. The phase between SNVs is
    unknown, but in a panel most are further apart than a fragment, so each SNV
    only needs one allele per haplotype. Made once per sample and kept.

    :param snv_cache: Precomputed SNVs for the selected sample and genomic interval.
    :type snv_cache: dict
    :param lab_id: Laboratory sample identifier used to group benchmark inputs.
    :type lab_id: str
    :param run_id: Sequencing-run identifier used to group benchmark inputs.
    :type run_id: str
    :param bam: Path to the sample's BAM or CRAM alignment file.
    :type bam: str or pathlib.Path
    :param bed: Path to the BED intervals used by this operation.
    :type bed: str or pathlib.Path
    :param fasta: Indexed reference FASTA matching the alignments and selected genome build.
    :type fasta: str or pathlib.Path
    :param seed: Random seed making sampling or model fitting reproducible.
    :type seed: int

    :returns: A bgzipped, indexed VCF with the germline SNVs of a sample, phased at random
        (0|1 or 1|0; 1|1 for homozygous ones), for BAMulator. The phase between SNVs is
        unknown, but in a panel most are further apart than a fragment, so each SNV only
        needs one allele per haplotype. Made once per sample and kept.
    :rtype: float
    """
    target = snvs_vcf_path(snv_cache, lab_id, run_id)
    if target.exists() and Path(f"{target}.tbi").exists():
        return target
    import pysam

    snvs = call_snvs(bam, bed, fasta)
    rng = random.Random(f"{seed}:{lab_id}")
    header = ["##fileformat=VCFv4.2",
              f"##source=bcftools mpileup --no-BAQ | call, QUAL >= {SNV_MIN_QUAL}, DP >= {SNV_MIN_DEPTH}",
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype, phased at random">']
    with pysam.FastaFile(str(fasta)) as reference:
        for chrom, length in zip(reference.references, reference.lengths):
            header.append(f"##contig=<ID={chrom},length={length}>")
    header.append(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{lab_id}")
    target.parent.mkdir(parents=True, exist_ok=True)
    plain = target.with_suffix("")   # .vcf
    with open(plain, "w") as out_file:
        out_file.write("\n".join(header) + "\n")
        for chrom, pos, ref, alt, genotype in snvs:
            if genotype == "0/1":
                if rng.random() < 0.5:
                    phased = "0|1"
                else:
                    phased = "1|0"
            else:
                phased = "1|1"
            out_file.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{phased}\n")
    pysam.tabix_index(str(plain), preset="vcf", force=True)   # writes TARGET and TARGET.tbi
    heterozygous_terms = []
    for snv in snvs:
        if snv[4] == "0/1":
            heterozygous_terms.append(1)
    heterozygous = sum(heterozygous_terms)
    log.info("  %s: %d SNVs (%d heterozygous) for BAMulator", lab_id, len(snvs), heterozygous)
    return target


def inject_one(args, dataset, sample, bam):
    """
    Inject the configured CNVs into one sample with BAMulator.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace
    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param sample: Sample identifier used in benchmark records and output filenames.
    :type sample: str
    :param bam: Path to the sample's BAM or CRAM alignment file.
    :type bam: str or pathlib.Path

    :returns: Inject the configured CNVs into one sample with BAMulator.
    :rtype: str
    """
    folder = simulated_bams_dir(dataset) / sample
    final = folder / f"{sample}.bam"
    if (folder / "complete.json").exists():
        return sample
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)
    config = simulated_bams_dir(dataset) / "configs" / f"{sample}.tsv"
    # BAMulator reads the background SNVs of each BAM from OUTPUT/bam_vcf.txt
    row = sample_sheet(dataset).set_index("sample").loc[sample]
    snvs = background_snvs(args.snv_cache or Path(dataset) / "snvs", row["lab_id"], row["run_id"],
                           bam, args.bed, args.fasta, args.seed)
    (folder / "bam_vcf.txt").write_text(f"{bam}\t{snvs}\n")
    samtools = Path(args.bamulator) / "samtools/samtools"
    if samtools.exists():
        samtools = samtools
    else:
        samtools = Path(shutil.which("samtools"))
    started = time.time()
    sh([sys.executable, Path(args.bamulator) / "bamulator.py", "--variants",
        config, "--reference", args.fasta, "--output", folder,
        "--threads", args.bamulator_threads, "--seed", args.seed, "--sort-memory-mb", "768",
        "--sort-compression-level", "1"], logfile=folder / "bamulator.log", cwd=args.bamulator)
    merged = next(folder.glob("*_merged.bam"))
    # BAMulator can overwrite read groups; restore the original single RG
    import pysam

    with pysam.AlignmentFile(str(bam)) as source:
        groups = source.header.to_dict().get("RG", [])
    if len(groups) == 1:
        rg = groups[0]
        line_parts = []
        for k, v in rg.items():
            line_parts.append(f"{k}:{v}")
        line = "@RG\\t" + "\\t".join(line_parts)
        with pysam.AlignmentFile(str(merged)) as edited:
            present_checks = []
            for g in edited.header.to_dict().get("RG", []):
                present_checks.append(g.get("ID") == rg["ID"])
            present = any(present_checks)
        if present:
            rg_args = ["-R", rg["ID"]]
        else:
            rg_args = ["-r", line]
        sh([samtools, "addreplacerg", "-@", "1", *rg_args, "-m", "overwrite_all",
            "-o", final, merged], logfile=folder / "bamulator.log")
    else:
        log.warning("  %s: %d read groups in the original; not repaired", sample, len(groups))
        merged.replace(final)
    sh([samtools, "index", final], logfile=folder / "bamulator.log")
    for pattern in ["*_merged.bam*", "*_simulated*", "*_unsimulated*", "*.fq", "*.fq.gz"]:
        for f in folder.glob(pattern):
            if f.is_file() and f.name not in (final.name, f"{final.name}.bai"):
                f.unlink()
    warnings = list(folder.glob("*_coverage_warnings.tsv"))
    warned = []
    if warnings:
        w = pd.read_csv(warnings[0], sep="\t", dtype=str)
        if "SVID" in w.columns:
            warned = sorted(set(w["SVID"]))
        else:
            warned = []
    (folder / "complete.json").write_text(json.dumps(
        {"seconds": round(time.time() - started), "coverage_warnings": warned,
         "background_snvs": str(snvs) if snvs else None}, indent=2))
    return sample


def write_configs(dataset, truth):
    """
    One BAMulator TSV per sample, from the design (truth.tsv). 1-based coordinates.

    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param truth: Simulated structural variants and their truth annotations.
    :type truth: pandas.DataFrame or sequence[dict]

    :returns: None.
    :rtype: None
    """
    cfg_dir = simulated_bams_dir(dataset) / "configs"
    cfg_dir.mkdir(parents=True, exist_ok=True)
    header = ["SAMPLE", "CHR1", "START1", "END1", "CHR2", "START2", "END2", "SVTYPE", "SVID", "PLOIDY",
              "SV_MECHANISM", "NTINS", "HOMOLOGY", "CLONE", "CLONAL_PROPORTION", "ADDITIONAL_INFO", "HAPLOTYPE"]
    for sample, ev in truth.groupby("sample"):
        rows = ["\t".join(header)]
        for e in ev.itertuples():
            rows.append("\t".join(map(str, [e.bam, e.chr, e.start + 1, e.end, ".", ".", ".", e.svtype,
                                            e.event_id, e.cn, "random", ".", ".", "germline", "1.0", ".",
                                            HAPLOTYPE])))
        (cfg_dir / f"{sample}.tsv").write_text("\n".join(rows) + "\n")


def step_inject(args, dataset):
    """
    Inject truth events into every selected sample and record stage completion.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace
    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path

    :returns: None.
    :rtype: None
    """
    truth = pd.read_csv(Path(dataset) / "truth.tsv", sep="\t")
    # --redo inject removes the simulated BAMs and their configs: write them again
    write_configs(dataset, truth)
    pairs = truth[["sample", "bam"]].drop_duplicates()
    # samples without events are copied as-is (they still act as references)
    sheet = sample_sheet(dataset)
    for row in sheet[~sheet["sample"].isin(pairs["sample"])].itertuples():
        folder = simulated_bams_dir(dataset) / row.sample
        folder.mkdir(parents=True, exist_ok=True)
        for src, dst in [(row.bam, f"{row.sample}.bam"), (f"{row.bam}.bai", f"{row.sample}.bam.bai")]:
            if not (folder / dst).exists():
                os.symlink(src, folder / dst)
        (folder / "complete.json").write_text(json.dumps({"no_events": True}))
    log.info("Injecting CNVs into %d BAMs with BAMulator (%d in parallel)", len(pairs), args.jobs)
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        futures = []
        for r in pairs.itertuples():
            futures.append(pool.submit(inject_one, args, dataset, r.sample, r.bam))
        for i, future in enumerate(concurrent.futures.as_completed(futures), 1):
            log.info("  [%d/%d] %s injected", i, len(futures), future.result())
    mark_done(dataset, "inject", samples=len(pairs))


# ---------------------------------------------------------------------------
# 6. evaluate
# ---------------------------------------------------------------------------

def rows_in(ratios_by_chr, chrom, start, end, min_fraction=0.5):
    """
    Indices of ratio rows overlapping [start, end) by >= min_fraction of their length.

    :param ratios_by_chr: Target log2 ratios and coordinates grouped by chromosome.
    :type ratios_by_chr: dict
    :param chrom: Chromosome name, with or without the chr prefix where supported.
    :type chrom: str
    :param start: Start coordinate of the genomic interval.
    :type start: int
    :param end: End coordinate of the genomic interval.
    :type end: int
    :param min_fraction: Minimum required overlap fraction. Defaults to ``0.5``.
    :type min_fraction: float

    :returns: Indices of ratio rows overlapping [start, end) by >= min_fraction of their
        length.
    :rtype: list
    """
    rows = ratios_by_chr.get(chrom)
    if rows is None:
        return []
    starts, ends, idx = rows
    lo = bisect_left(ends, start)
    hits = []
    for k in range(lo, len(starts)):
        if starts[k] >= end:
            break
        ov = min(end, ends[k]) - max(start, starts[k])
        if ov > 0 and ov >= min_fraction * (ends[k] - starts[k]):
            hits.append(idx[k])
    return hits


def index_ratio_rows(ratios):
    """
    Group target-ratio rows by chromosome for repeated event-overlap queries.

    :param ratios: Log2 ratios or residuals aligned with the model's target rows.
    :type ratios: numpy.ndarray

    :returns: Group target-ratio rows by chromosome for repeated event-overlap queries.
    :rtype: dict
    """
    out = {}
    for chrom, g in ratios.groupby("chr"):
        g = g.sort_values("start")
        out[chrom] = (g["start"].tolist(), g["end"].tolist(), g.index.tolist())
    return out


def sexchrom_burden(calls, base):
    """
    Calls not due to injection: chrX/chrY before and after it, and autosomal PASS before it.

    :param calls: Caller results or unmatched calls used to calculate benchmark metrics.
    :type calls: pandas.DataFrame or sequence[dict]
    :param base: Base HMM state represented by the requested sub-state.
    :type base: int

    :returns: Calls not due to injection: chrX/chrY before and after it, and autosomal PASS
        before it.
    :rtype: dict
    """
    def count(df, autosomal, only_pass):
        """
        Count benchmark calls after optional autosomal and PASS filtering.

        :param df: Input table; row and column requirements are described above.
        :type df: pandas.DataFrame
        :param autosomal: Mask identifying autosomal target rows used for library-size and GC
            fitting.
        :type autosomal: array-like[bool]
        :param only_pass: Limit the calculation to calls whose FILTER is PASS.
        :type only_pass: bool

        :returns: Count benchmark calls after optional autosomal and PASS filtering.
        :rtype: int
        """
        keep = df["chr"].map(is_autosome).astype(bool) == autosomal
        if only_pass:
            keep &= df["filter"].isin(["PASS", "."])
        return int(keep.sum())

    return {"baseline_autosomal_PASS": count(base, True, True),
            "baseline_chrXY": count(base, False, False), "baseline_chrXY_PASS": count(base, False, True),
            "injected_chrXY": count(calls, False, False), "injected_chrXY_PASS": count(calls, False, True)}


def step_evaluate(args, dataset, out, methods):
    """
    Match simulated truth to calls and write benchmark evaluation tables.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace or sequence[str]
    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path
    :param methods: Caller configurations or method names included in the benchmark.
    :type methods: dict or sequence[str]

    :returns: None.
    :rtype: None
    """
    sheet = sample_sheet(dataset).set_index("sample")
    truth = pd.read_csv(Path(dataset) / "truth.tsv", sep="\t")
    warned = set()
    for f in (simulated_bams_dir(dataset)).glob("*/complete.json"):
        warned.update(json.loads(f.read_text()).get("coverage_warnings", []))
    event_rows, call_rows, sample_rows = [], [], []

    for method in methods:
        for sample in sheet.index:
            res = result_dir(dataset, "injected", method, sample)
            vcf = res / f"{sample}.GRAPES2.vcf"
            if not vcf.exists():
                log.warning("  %s/%s: no injected VCF", method, sample)
                continue
            ratio_file = res / f"{sample}.ratios.bed"
            no_ratios = not ratio_file.exists()
            if no_ratios:
                # GRAPES2 writes no ratios when a sample fails QC (e.g. too few
                # references). Take the target grid from any other run of the
                # same sample; its events then count as missed.
                ratio_file = next((f for c in ["injected", "baseline"] for m in methods
                                   for f in [result_dir(dataset, c, m, sample) / f"{sample}.ratios.bed"]
                                   if f.exists()), None)
                if ratio_file is None:
                    log.warning("  %s/%s: no ratios for any method, skipped", method, sample)
                    continue
                log.warning("  %s/%s: no ratios (QC failure?), its events count as missed", method, sample)
            ratios = read_ratios(ratio_file)
            ratios = ratios[ratios["chr"].map(is_autosome)].reset_index(drop=True)
            index = index_ratio_rows(ratios)
            calls = read_vcf_calls(vcf)
            baseline_vcf = result_dir(dataset, "baseline", baseline_method_of(args, method), sample) / f"{sample}.GRAPES2.vcf"
            base = read_vcf_calls(baseline_vcf)
            # chrX/chrY carry no injected event: counted apart from the metrics
            burden = sexchrom_burden(calls, base)
            calls = calls[calls["chr"].map(is_autosome)].reset_index(drop=True)
            ev = truth[truth["sample"] == sample]
            if (res / f"{sample}.GRAPES2.json").exists():
                qc = json.loads((res / f"{sample}.GRAPES2.json").read_text()).get("qc", {})
            else:
                qc = {}
            trace = read_trace(res / f"{sample}.GRAPES2.single_exon_candidates.tsv")

            call_targets = [set(rows_in(index, c.chr, c.start, c.end, 0.01)) for c in calls.itertuples()]
            if len(calls):
                call_is_pass = calls["filter"].isin(["PASS", "."]).to_numpy()
            else:
                call_is_pass = np.array([])

            # events
            event_rows_idx = set()
            for e in ev.itertuples():
                rows = rows_in(index, e.chr, e.start, e.end)
                event_rows_idx.update(rows_in(index, e.chr, e.start - 1000, e.end + 1000, 0.01))
                rec = {"method": method, "event_id": e.event_id, "sample": sample,
                       "run_id": sheet.loc[sample, "run_id"], "svtype": e.svtype, "cn": e.cn,
                       "size_class": e.size_class, "n_targets": e.n_targets, "span_bp": e.span_bp,
                       "genes": e.genes, "evaluable_targets": len(rows),
                       "observed_log2": round(float(ratios.loc[rows, "log2"].median()), 3) if rows and not no_ratios else np.nan,
                       "sample_no_ratios": no_ratios,
                       "trace_stage": event_trace(trace, e.chr, e.start, e.end)[0],
                       "coverage_warning": e.event_id in warned}
                for cs in CALL_SETS:
                    hit = set()
                    for k, c in enumerate(calls.itertuples()):
                        if c.svtype != e.svtype or (cs == "PASS" and not call_is_pass[k]):
                            continue
                        hit |= call_targets[k] & set(rows)
                    if rows:
                        rec[f"covered_{cs}"] = round(len(hit) / len(rows), 3)
                    else:
                        rec[f"covered_{cs}"] = np.nan
                    rec[f"detected_{cs}"] = bool(rows) and len(hit) >= 0.5 * len(rows)
                event_rows.append(rec)

            # calls
            for k, c in enumerate(calls.itertuples()):
                match = ev[(ev["chr"] == c.chr) & (ev["start"] < c.end) & (ev["end"] > c.start)]
                if len(match):
                    if (match["svtype"] == c.svtype).any():
                        kind = "injected"
                    else:
                        kind = "wrong_type"
                elif any(b.chr == c.chr and overlaps(c.start, c.end, b.start, b.end) for b in base.itertuples()):
                    kind = "pre_existing"
                else:
                    kind = "false"
                call_rows.append({"method": method, "sample": sample, "chr": c.chr, "start": c.start,
                                  "end": c.end, "svtype": c.svtype, "filter": c.filter,
                                  "nregions": c.nregions, "quality": c.quality, "class": kind,
                                  "pass": bool(call_is_pass[k])})

            # targets: specificity
            pre_rows = set()
            for b in base.itertuples():
                pre_rows.update(rows_in(index, b.chr, b.start, b.end, 0.01))
            negative = set(range(len(ratios))) - event_rows_idx - pre_rows
            srec = {"method": method, "sample": sample, "run_id": sheet.loc[sample, "run_id"],
                    "qc": qc.get("status"), "log2_noise": qc.get("metrics", {}).get("log2_noise"),
                    "reference_correlation": qc.get("metrics", {}).get("mean_raw_reference_correlation"),
                    "negative_targets": len(negative), "baseline_calls": len(base),
                    "no_ratios": no_ratios, **burden}
            for cs in CALL_SETS:
                fp_rows = set()
                for k, c in enumerate(calls.itertuples()):
                    if cs == "PASS" and not call_is_pass[k]:
                        continue
                    fp_rows |= call_targets[k] & negative
                srec[f"fp_targets_{cs}"] = len(fp_rows)
                if negative:
                    srec[f"specificity_{cs}"] = 1 - len(fp_rows) / len(negative)
                else:
                    srec[f"specificity_{cs}"] = np.nan
            sample_rows.append(srec)

    events = pd.DataFrame(event_rows)
    calls = pd.DataFrame(call_rows)
    samples = pd.DataFrame(sample_rows)
    for cs in CALL_SETS:
        if cs == "reported":
            sub = calls
        elif len(calls):
            sub = calls[calls["pass"]]
        else:
            sub = calls
        if len(sub):
            counts = sub.groupby(["method", "sample", "class"]).size().unstack(fill_value=0)
        else:
            counts = pd.DataFrame()
        for kind in ["false", "pre_existing", "injected", "wrong_type"]:
            if kind in counts:
                col = counts[kind]
            else:
                col = pd.Series(dtype=float)
            samples[f"{kind}_calls_{cs}"] = [int(col.get((m, s), 0)) for m, s in zip(samples["method"], samples["sample"])]

    events.to_csv(out / "events.tsv", sep="\t", index=False)
    single = events[events["size_class"] == "1 exon"]
    if len(single):
        stages = single.groupby(["trace_stage", "method", "svtype"]).size().unstack(["method", "svtype"], fill_value=0)
        stages.to_csv(out / "single_exon_stages.tsv", sep="\t")
    calls.to_csv(out / "calls.tsv", sep="\t", index=False)
    samples.to_csv(out / "samples_metrics.tsv", sep="\t", index=False)
    summary(events, samples, calls).to_csv(out / "summary.tsv", sep="\t", index=False)
    mark_done(out, "evaluate", events=len(events), calls=len(calls))


def summary(events, samples, calls):
    """
    Aggregate detection, call burden and sample results for the benchmark.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]
    :param samples: Sample metadata, ordered sample identifiers or sample objects, as
        described above.
    :type samples: pandas.DataFrame or sequence
    :param calls: Caller results or unmatched calls used to calculate benchmark metrics.
    :type calls: pandas.DataFrame or sequence[dict]

    :returns: Aggregate detection, call burden and sample results for the benchmark.
    :rtype: pandas.DataFrame
    """
    rows = []
    ev = events[events["evaluable_targets"] > 0]
    for method in ev["method"].unique():
        for cs in CALL_SETS:
            e = ev[ev["method"] == method]
            s = samples[samples["method"] == method]
            det = e[f"detected_{cs}"]
            row = {"method": method, "call_set": cs, "events": len(e)}
            row["sensitivity"], row["sens_lo"], row["sens_hi"] = wilson(int(det.sum()), len(det))
            for svtype in ["DEL", "DUP"]:
                d = e.loc[e["svtype"] == svtype, f"detected_{cs}"]
                row[f"sens_{svtype}"] = wilson(int(d.sum()), len(d))[0]
            for size in SIZE_CLASSES:
                d = e.loc[e["size_class"] == size, f"detected_{cs}"]
                row[f"sens_{size}"] = wilson(int(d.sum()), len(d))[0]
            row["specificity_median"] = s[f"specificity_{cs}"].median()
            row["false_calls_per_sample"] = s[f"false_calls_{cs}"].mean()
            tp = s[f"injected_calls_{cs}"].sum()
            fp = s[f"false_calls_{cs}"].sum()
            if tp + fp:
                row["ppv"] = tp / (tp + fp)
            else:
                row["ppv"] = np.nan
            if cs == "PASS":
                suffix = "_PASS"
            else:
                suffix = ""
            row["chrXY_calls_per_sample"] = s[f"injected_chrXY{suffix}"].mean()
            row["baseline_PASS_calls_per_sample"] = s["baseline_autosomal_PASS"].mean()
            row["baseline_PASS_calls_max"] = s["baseline_autosomal_PASS"].max()
            row["unevaluable_events"] = int((events[(events["method"] == method)]["evaluable_targets"] == 0).sum())
            rows.append(row)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# 7. report
# ---------------------------------------------------------------------------

def step_report(args, dataset, out, methods):
    """
    Write OUT/report.html and the experiment record (README.md, methods.tsv, INDEX.md).

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace
    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path
    :param methods: Caller configurations or method names included in the benchmark.
    :type methods: dict or sequence[str]

    :returns: None.
    :rtype: None
    """
    version = code_version()
    write_report(out, dataset, methods, version["commit"], args.title)
    mark_done(out, "report")
    write_methods_table(args, dataset, out, methods)
    write_experiment_record(args, dataset, out, methods)
    write_experiment_readme(out)
    write_index(benchmark_root(dataset))
    log.info("Report: %s", Path(out) / "report.html")


# ---------------------------------------------------------------------------
# records: dataset.json, experiment.json, methods.tsv, README.md, INDEX.md
# ---------------------------------------------------------------------------

def read_json(path, default):
    """
    The JSON object in PATH, or DEFAULT when the file does not exist.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path
    :param default: Fallback value when an input is absent or unusable.
    :type default: object

    :returns: The JSON object in PATH, or DEFAULT when the file does not exist.
    :rtype: dict
    """
    if not Path(path).is_file():
        return default
    return json.loads(Path(path).read_text())


def design_baseline_methods(args, methods):
    """
    The methods whose calls on the original BAMs the design keeps away from.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace or sequence[str]
    :param methods: Caller configurations or method names included in the benchmark.
    :type methods: dict or sequence[str]

    :returns: The methods whose calls on the original BAMs the design keeps away from.
    :rtype: list
    """
    names = []
    for name in methods:
        baseline = baseline_method_of(args, name)
        if baseline not in names:
            names.append(baseline)
    return names


def write_dataset_record(args, dataset, methods):
    """
    DATASET/dataset.json: what the dataset holds and how it was designed, so
    every experiment can say which simulated BAMs it used.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace
    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param methods: Caller configurations or method names included in the benchmark.
    :type methods: dict or sequence[str]

    :returns: None.
    :rtype: None
    """
    record_path = Path(dataset) / "dataset.json"
    record = read_json(record_path, {})
    if "created" not in record:
        record["created"] = f"{datetime.date.today().isoformat()}"
    record["title"] = args.title
    if is_done(dataset, "samples"):
        record["samples"] = len(sample_sheet(dataset))
    truth_file = Path(dataset) / "truth.tsv"
    if truth_file.is_file():
        record["events"] = len(pd.read_csv(truth_file, sep="\t"))
    record["design"] = {
        "events_per_sample": args.events_per_sample,
        "size_weights": args.size_weights,
        "seed": args.seed,
        "max_locus_reuse": args.max_locus_reuse,
        "calls_avoided_from": design_baseline_methods(args, methods),
    }
    record["bed"] = str(args.bed)
    record["fasta"] = str(args.fasta)
    record_path.write_text(json.dumps(record | code_version(), indent=2))


def write_experiment_record(args, dataset, out, methods):
    """
    OUT/experiment.json: the question, the dataset, the methods and the
    conclusion. --question and --conclusion replace the saved text; without
    them the saved text is kept.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace
    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path
    :param methods: Caller configurations or method names included in the benchmark.
    :type methods: dict or sequence[str]

    :returns: None.
    :rtype: None
    """
    record_path = Path(out) / "experiment.json"
    record = read_json(record_path, {})
    if "created" not in record:
        record["created"] = f"{datetime.date.today().isoformat()}"
    record["updated"] = f"{datetime.date.today().isoformat()}"
    record["dataset"] = str(Path(dataset).resolve())
    record["title"] = args.title
    if args.question:
        record["question"] = args.question
    if args.conclusion:
        record["conclusion"] = args.conclusion
    record.setdefault("question", "")
    record.setdefault("conclusion", "")
    record["methods"] = list(methods)
    record["baseline_method"] = getattr(args, "baseline_method", None)
    record_path.write_text(json.dumps(record, indent=2))


def write_methods_table(args, dataset, out, methods):
    """
    OUT/methods.tsv: one row per method with its GRAPES2 options, where its
    calls on the original BAMs come from, and the code it ran with.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace or sequence[str]
    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path
    :param methods: Caller configurations or method names included in the benchmark.
    :type methods: dict or sequence[str]

    :returns: None.
    :rtype: None
    """
    rows = []
    for name, method in methods.items():
        finished = read_json(calls_dir(dataset, "injected") / name / "complete.json", {})
        rows.append({
            "method": name,
            "mode": method["mode"],
            "grapes2_options": " ".join(method["args"]),
            "calls_on_original_bams": baseline_method_of(args, name),
            "commit": finished.get("commit", ""),
            "code": finished.get("code", ""),
            "samples": finished.get("samples", ""),
            "minutes": finished.get("minutes", ""),
        })
    pd.DataFrame(rows).to_csv(Path(out) / "methods.tsv", sep="\t", index=False)


def markdown_table(header, rows):
    """
    A Markdown table from a header list and a list of row lists.

    :param header: VCF or table header entries in file order.
    :type header: sequence[str]
    :param rows: Input records in the order used by the operation.
    :type rows: sequence

    :returns: A Markdown table from a header list and a list of row lists.
    :rtype: str
    """
    header_text = " | ".join(header)
    lines = [f"| {header_text} |"]
    separators = []
    for column in header:
        separators.append("---")
    separator_text = " | ".join(separators)
    lines.append(f"| {separator_text} |")
    for row in rows:
        cells = []
        for value in row:
            cells.append(str(value).replace("|", "/"))
        cells_text = " | ".join(cells)
        lines.append(f"| {cells_text} |")
    return "\n".join(lines)


def percent(value):
    """
    A fraction as a percentage with one decimal, or "-" when missing.

    :param value: Value to inspect, convert or format.
    :type value: object

    :returns: A fraction as a percentage with one decimal, or "-" when missing.
    :rtype: str
    """
    if value is None or pd.isna(value):
        return "-"
    return f"{100 * float(value):.1f}%"


def decimal(value):
    """
    A number with two decimals, or "-" when missing.

    :param value: Value to inspect, convert or format.
    :type value: object

    :returns: A number with two decimals, or "-" when missing.
    :rtype: str
    """
    if value is None or pd.isna(value):
        return "-"
    return f"{float(value):.2f}"


def results_rows(summary_table):
    """
    One README row per method: PASS and reported sensitivity, false calls and PPV.

    :param summary_table: Per-sample coverage or benchmark summary table.
    :type summary_table: pandas.DataFrame

    :returns: One README row per method: PASS and reported sensitivity, false calls and PPV.
    :rtype: list
    """
    rows = []
    for method in summary_table["method"].unique():
        method_rows = summary_table[summary_table["method"] == method].set_index("call_set")
        passed = method_rows.loc["PASS"]
        reported = method_rows.loc["reported"]
        rows.append([
            method,
            percent(passed["sensitivity"]),
            decimal(passed["false_calls_per_sample"]),
            percent(passed["ppv"]),
            percent(reported["sensitivity"]),
            decimal(reported["false_calls_per_sample"]),
        ])
    return rows


def write_experiment_readme(out):
    """
    OUT/README.md: the experiment in one page (question, dataset, methods,
    headline results, conclusion, files), built from experiment.json,
    methods.tsv and summary.tsv.

    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path

    :returns: None.
    :rtype: None
    """
    out = Path(out)
    record = read_json(out / "experiment.json", {})
    dataset_record = read_json(Path(record["dataset"]) / "dataset.json", {})
    methods_table = pd.read_csv(out / "methods.tsv", sep="\t", dtype=str).fillna("")
    summary_table = pd.read_csv(out / "summary.tsv", sep="\t")

    method_rows = []
    for row in methods_table.itertuples():
        options = row.grapes2_options
        if not options:
            options = "(defaults)"
        method_rows.append([row.method, f"`{options}`", row.calls_on_original_bams, row.commit])

    question = record.get("question") or "(not given: use --question)"
    conclusion = record.get("conclusion") or "(not written yet: use report --conclusion)"
    samples = dataset_record.get("samples", "?")
    events = dataset_record.get("events", "?")
    dataset_name = Path(record["dataset"]).name
    methods_text = markdown_table(["method", "GRAPES2 options", "calls on original BAMs", "commit"], method_rows)
    results_text = markdown_table(
        ["method", "PASS sensitivity", "PASS false calls/sample", "PASS PPV",
         "reported sensitivity", "reported false calls/sample"],
        results_rows(summary_table),
    )
    lines = [
        f"# {out.name}",
        "",
        f"**Question:** {question}",
        "",
        f"**Dataset:** `{dataset_name}` ({samples} samples, {events} simulated CNVs): {record['dataset']}",
        "",
        f"**Dates:** created {record.get('created', '?')}, report {record.get('updated', '?')}",
        "",
        "## Methods",
        "",
        methods_text,
        "",
        "## Results (autosomes)",
        "",
        results_text,
        "",
        "## Conclusion",
        "",
        conclusion,
        "",
        "## Files",
        "",
        "- `report.html`: the full report (open in a browser)",
        "- `summary.tsv`: every metric per method and call set, including sensitivity per size class",
        "- `events.tsv`: each simulated CNV and whether each method found it",
        "- `calls.tsv`: each call on the simulated BAMs and what it matches",
        "- `samples_metrics.tsv`: metrics per sample",
        "- `methods.tsv`: GRAPES2 options and code of each method",
        f"- `{record['dataset']}/simulated/calls/METHOD/SAMPLE/`: the GRAPES2 VCF, JSON and ratios "
        "of each sample (`raw/calls/` for the original BAMs)",
        "",
    ]
    (out / "README.md").write_text("\n".join(lines))


def benchmark_root(dataset):
    """
    The folder that holds datasets/ and experiments/ (the parent of the dataset's datasets/).

    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path

    :returns: The folder that holds datasets/ and experiments/ (the parent of the dataset's
        datasets/).
    :rtype: pathlib.Path
    """
    return Path(dataset).resolve().parent.parent


def write_index(root):
    """
    ROOT/INDEX.md: every dataset and every experiment under ROOT in two
    tables, so the results of all analyses are found in one place.

    :param root: Benchmark dataset, experiment or output directory, as named.
    :type root: str or pathlib.Path

    :returns: None.
    :rtype: None
    """
    root = Path(root)
    if not (root / "datasets").is_dir():
        log.warning("%s has no datasets/ folder: INDEX.md not written", root)
        return

    dataset_rows = []
    for record_path in sorted((root / "datasets").glob("*/dataset.json")):
        record = json.loads(record_path.read_text())
        design = record.get("design", {})
        dataset_rows.append([
            f"`{record_path.parent.name}`",
            record.get("title", ""),
            record.get("samples", ""),
            record.get("events", ""),
            design.get("size_weights", "") or "all classes equal",
        ])

    experiment_rows = []
    for record_path in sorted((root / "experiments").glob("**/experiment.json")):
        record = json.loads(record_path.read_text())
        folder = record_path.parent.relative_to(root / "experiments")
        methods_text = ", ".join(record.get("methods", []))
        experiment_rows.append([
            f"[{folder}](experiments/{folder}/README.md)",
            f"`{Path(record.get('dataset', '')).name}`",
            methods_text,
            record.get("question", ""),
            record.get("conclusion", ""),
        ])

    dataset_text = markdown_table(["dataset", "what", "samples", "events", "event classes"], dataset_rows)
    experiment_text = markdown_table(["experiment", "dataset", "methods", "question", "conclusion"],
                                     experiment_rows)
    lines = [
        f"# CNV benchmarks: {root}",
        "",
        "Written by cnv_benchmark.py; edit the question and conclusion with "
        "`cnv_benchmark.py report --output EXPERIMENT --question ... --conclusion ...`.",
        "",
        "## Datasets",
        "",
        "Simulated BAMs, the events in them (`truth.tsv`) and the calls on the original BAMs.",
        "",
        dataset_text,
        "",
        "## Experiments",
        "",
        "GRAPES2 configurations compared on one dataset. Each folder has a README.md with the results.",
        "",
        experiment_text,
        "",
    ]
    (root / "INDEX.md").write_text("\n".join(lines))


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def parse_args():
    """
    Parse benchmark command-line options and configuration defaults.

    :returns: Parse benchmark command-line options and configuration defaults.
    :rtype: argparse.Namespace
    """
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=COMMANDS,
                        help="dataset: only build the dataset; run: build it when needed, then run the "
                             "experiment; report: rebuild the report and records; index: rewrite INDEX.md")
    parser.add_argument("--config", type=Path,
                        help="JSON file of options (keys = option names); the command line overrides it")
    parser.add_argument("--dataset_dir", type=Path,
                        help="dataset folder, ROOT/datasets/NAME: simulated BAMs, truth.tsv, calls on the originals")
    parser.add_argument("--output", type=Path, help="experiment folder, ROOT/experiments/DATE_QUESTION")
    parser.add_argument("--root", type=Path, help="index: the folder holding datasets/ and experiments/")
    parser.add_argument("--title", default="real", help='what the BAMs are, for the report (e.g. "CREv4 exome")')
    parser.add_argument("--question", help="what the experiment tests (README.md and INDEX.md)")
    parser.add_argument("--conclusion", help="what the experiment showed (README.md and INDEX.md)")
    samples = parser.add_argument_group("samples")
    samples.add_argument("--samples", help="TSV with a header: bam[, lab_id, run_id]")
    samples.add_argument("--bam_dir", help="folder of the BAMs: every *.bam in it, or where --run_json BAMs are")
    samples.add_argument("--run_json", help='{"run_id": ..., "samples": [lab_id, ...]}')
    samples.add_argument("--run_id", default="run", help="run name of samples without one (report label)")
    samples.add_argument("--server", help="server to download missing --run_json BAMs from")
    samples.add_argument("--local_only", action="store_true", help="do not download; use BAMs already present")
    samples.add_argument("--max_samples", type=int, help="limit the cohort (quick tests)")
    inputs = parser.add_argument_group("reference")
    inputs.add_argument("--bed", help="targets BED (name column: gene, or Agilent ref|GENE,... names)")
    inputs.add_argument("--fasta", help="reference FASTA (indexed; BWA index for BAMulator)")
    inputs.add_argument("--genome", default="hg19")
    design = parser.add_argument_group("design")
    design.add_argument("--events_per_sample", type=int, default=8)
    design.add_argument("--size_weights", default="",
                        help="relative event counts per size class, e.g. '1 exon=10,2 exons=2' "
                             "(unlisted classes 1; default: all equal). Every sample gets "
                             "events_per_sample split in these proportions")
    design.add_argument("--max_locus_reuse", type=int, default=2,
                        help="samples allowed to share a locus when unique loci run out")
    design.add_argument("--seed", type=int, default=SEED)
    simulation = parser.add_argument_group("simulation")
    simulation.add_argument("--bamulator", default=str(DEFAULT_BAMULATOR), help="BAMulator folder")
    simulation.add_argument("--snv_cache", help="where the phased SNVs of each sample are kept "
                                                "(default DATASET/snvs)")
    simulation.add_argument("--jobs", type=int, default=2, help="BAMulator samples in parallel")
    simulation.add_argument("--bamulator_threads", type=int, default=2)
    calling = parser.add_argument_group("GRAPES2")
    calling.add_argument("--method", action="append",
                         help='GRAPES2 configuration NAME[:per_sample]="extra args" (repeatable); '
                              'replaces the methods of the config file. Default: one cohort run with defaults')
    calling.add_argument("--grapes_args", default="", help="extra arguments for every GRAPES2 run")
    calling.add_argument("--sample_groups",
                         help="TSV sample<TAB>group passed to every GRAPES2 run (replicates of one person)")
    calling.add_argument("--threads", type=int, default=4, help="GRAPES2 threads")
    calling.add_argument(
        "--baseline_method", default=None,
        help="use this method's existing calls on the original BAMs for every method: "
        "only the simulated BAMs are run (faster comparisons of calling changes)",
    )
    parser.add_argument("--redo", choices=STEPS, help="redo this step and every later one")
    parser.add_argument("--stop_after", choices=STEPS, help="stop after this step")

    args, extras = parse_with_config(parser, PATH_OPTIONS, extra_keys=("methods",))
    args.methods = extras.get("methods")
    if args.command == "index":
        if args.root is None:
            parser.error("index needs --root")
        return args
    if args.command in ("run", "report") and args.output is None:
        parser.error(f"{args.command} needs --output (the experiment folder)")
    if args.command == "report" and args.dataset_dir is None:
        record = read_json(args.output / "experiment.json", {})
        if record.get("dataset"):
            args.dataset_dir = Path(record["dataset"])
    if args.dataset_dir is None:
        parser.error("--dataset_dir is required (on the command line or in the config)")
    if args.command in ("dataset", "run"):
        missing = []
        for name in ("bed", "fasta"):
            if not getattr(args, name):
                missing.append(name)
        if missing:
            parts = []
            for name in missing:
                parts.append(f"--{name}")
            parser.error(f'missing {", ".join(parts)}')
    return args


def saved_options(args, methods):
    """
    The options of this call as JSON-ready values, with the methods.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace or sequence[str]
    :param methods: Caller configurations or method names included in the benchmark.
    :type methods: dict or sequence[str]

    :returns: The options of this call as JSON-ready values, with the methods.
    :rtype: dict
    """
    saved = {}
    for key, value in vars(args).items():
        if key == "methods":
            continue
        if value is None:
            saved[key] = None
        else:
            saved[key] = str(value)
    saved["methods"] = methods
    return saved


def redo_steps(args, dataset, out, methods):
    """
    --redo STEP: forget STEP and every later one. Calls on the original BAMs
    are removed only for the methods of this call, since other experiments
    share the dataset.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace
    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path
    :param methods: Caller configurations or method names included in the benchmark.
    :type methods: dict or sequence[str]

    :returns: None.
    :rtype: None
    """
    redo_index = STEPS.index(args.redo)
    for step in STEPS[redo_index:]:
        done_path(dataset, step).unlink(missing_ok=True)
        if out is not None:
            done_path(out, step).unlink(missing_ok=True)
    if redo_index <= STEPS.index("baseline"):
        for name in methods:
            shutil.rmtree(raw_calls_dir(dataset) / name, ignore_errors=True)
    if redo_index <= STEPS.index("inject"):
        shutil.rmtree(cohort_dir(dataset, "injected"), ignore_errors=True)
    if redo_index <= STEPS.index("injected"):
        for name in methods:
            shutil.rmtree(calls_dir(dataset, "injected") / name, ignore_errors=True)


def build_dataset(args, dataset, methods):
    """
    The dataset steps (samples, calls on the originals, design, BAMulator), skipped when done.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace
    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param methods: Caller configurations or method names included in the benchmark.
    :type methods: dict or sequence[str]

    :returns: The dataset steps (samples, calls on the originals, design, BAMulator),
        skipped when done.
    :rtype: bool
    """
    actions = {
        "samples": lambda: step_samples(args, dataset),
        "baseline": lambda: step_baseline(args, dataset, methods),
        "design": lambda: step_design(args, dataset, methods),
        "inject": lambda: step_inject(args, dataset),
    }
    for step in DATASET_STEPS:
        if is_done(dataset, step):
            log.info("[%s] done, skipping", step)
        else:
            log.info("[%s]", step)
            actions[step]()
            if step == "baseline":
                mark_done(dataset, "baseline", methods=list(methods))
            write_dataset_record(args, dataset, methods)
        if step == args.stop_after:
            log.info("stopping after [%s] (--stop_after)", step)
            return False
    # Datasets made before dataset.json existed get one from these options
    if not (Path(dataset) / "dataset.json").is_file():
        write_dataset_record(args, dataset, methods)
    return True


def run_experiment(args, dataset, out, methods):
    """
    The experiment steps: calls on the originals still missing, simulated BAMs, evaluation, report.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace
    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path
    :param methods: Caller configurations or method names included in the benchmark.
    :type methods: dict or sequence[str]

    :returns: None.
    :rtype: None
    """
    log.info("[baseline] methods of this experiment")
    step_baseline(args, dataset, methods)
    if is_done(out, "injected"):
        log.info("[injected] done, skipping")
    else:
        log.info("[injected]")
        step_injected(args, dataset, out, methods)
    if args.stop_after == "injected":
        return
    log.info("[evaluate]")
    step_evaluate(args, dataset, out, methods)
    if args.stop_after == "evaluate":
        return
    log.info("[report]")
    step_report(args, dataset, out, methods)


def main():
    """
    Parse settings and build, resume or evaluate the CNV injection benchmark.

    :returns: None.
    :rtype: None
    """
    args = parse_args()
    if args.command == "index":
        logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s", datefmt="%H:%M:%S")
        write_index(args.root)
        return

    dataset = args.dataset_dir
    out = args.output
    if args.command == "dataset":
        log_folder = dataset
    else:
        log_folder = out
    Path(log_folder).mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s", datefmt="%H:%M:%S",
                        handlers=[logging.StreamHandler(),
                                  logging.FileHandler(Path(log_folder) / "benchmark.log")])
    methods = methods_from_args(args)

    if args.command == "report":
        config_file = Path(out) / "config.json"
        saved = read_json(config_file, {})
        if saved.get("methods"):
            methods = normalize_methods(saved["methods"])
        if args.title == "real" and saved.get("title"):
            args.title = saved["title"]
        if not args.baseline_method and saved.get("baseline_method"):
            args.baseline_method = saved["baseline_method"]
        step_report(args, dataset, out, methods)
        return

    Path(dataset).mkdir(parents=True, exist_ok=True)
    if args.command == "dataset":
        (Path(dataset) / "config.json").write_text(json.dumps(saved_options(args, methods), indent=2))
    else:
        (Path(out) / "config.json").write_text(json.dumps(saved_options(args, methods), indent=2))
    if args.redo:
        redo_steps(args, dataset, out, methods)

    dataset_ready = build_dataset(args, dataset, methods)
    if args.command == "dataset" or not dataset_ready:
        return
    write_experiment_record(args, dataset, out, methods)
    run_experiment(args, dataset, out, methods)


if __name__ == "__main__":
    main()
