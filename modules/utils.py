import filecmp
import glob
import gzip
import hashlib
import json
import logging
import math
import numbers
import os
import re
import shutil
import subprocess
import warnings
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pysam


INTERMEDIATE_FILE_PATTERNS = (
    # Per-sample TargetDepth outputs. The coverage files are especially large.
    "*.bam_counts.bed",
    "*.bam_isizes.bed",
    "*.bam_coverage.bed",
    # Cohort matrices used only while normalizing and calling CNVs.
    "*.read.counts.bed",
    "*.per.base.coverage.bed",
    "*.per.base.coverage.bed.gz",
    "*.per.base.coverage.bed.gz.tbi",
    "*.normalized.depth.bed",
    "*.normalized.per.base.bed",
    "*.normalized.per.base.bed.gz",
    "*.normalized.per.base.bed.gz.tbi",
    "*.normalized.offtarget.bed",
    "*.normalized.all.bed",
    "*.ratios.bed",
    "*.pca.depth.bed",
    # Derived BED inputs and temporary call files.
    "*.splitted.gc.bed",
    "*.splitted.map.bed",
    "*.tmp.rawcalls.bed",
    # Off-target analysis intermediates.
    "GRAPES2.offtarget.raw.counts.bed",
    "GRAPES2.offtarget.raw.counts.bed.q*",
    "GRAPES2.offtarget.bins.counts.bed",
    "GRAPES2.offtarget.bins.counts.bed.q*",
    "ontarget_paded_400bp.bed",
    "ontarget_paded_400bp_centromers_patches.bed",
    "offtarget_unprocessed.bed",
    "offTarget.pseudowindowed.bed",
    "offTarget.pseudowindowed.gc.bed",
    "offTarget.pseudowindowed.gc.map.bed",
)

# Per-sample working files, written to <sample>/tmp
WORK_FOLDER_NAME = "tmp"
WORK_FILE_SUFFIXES = (
    ".ratios.noheader.bed", ".pca.depth.bed",
    ".segment.bed", ".segment.noheader.bed", ".segment.map.bed", ".extended.segment.bed",
    ".seg.calls.bed", ".raw.seg.calls.bed", ".raw.single.exon.calls.bed",
    ".filtered.single.exon.calls.bed", ".raw.calls.bed", ".calls.bed", ".calls.tmp.bed",
    ".GRAPES2.depth.vcf",
    ".candidate.targets.bed", ".candidate.per.base.bed.gz", ".candidate.per.base.bed.gz.tbi",
)

STAGE_MANIFEST_NAME = ".grapes2.stage_state.json"

TABIX_INDEX_SUFFIX = ".tbi"

# Lines of a BED file that are not records
BED_HEADER_PREFIXES = ("#", "track", "browser")


def bed_records(path):
    """
    Records of a BED file as lists of fields, without empty lines and the
    header lines that bedtools skips (#, track, browser).

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: Records of a BED file as lists of fields, without empty lines and the header
        lines that bedtools skips (#, track, browser).
    :rtype: list[list[str]]
    """
    records = []
    with open(path) as handle:
        for line in handle:
            if not line.strip():
                continue
            if line.startswith(BED_HEADER_PREFIXES):
                continue
            records.append(line.rstrip("\n").split("\t"))
    return records


def open_text(path, errors="strict"):
    """
    Open a text file for reading, plain or gzip/bgzip-compressed (a name ending in .gz).

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path
    :param errors: Text-decoding error policy passed to the input reader. Defaults to
        ``'strict'``.
    :type errors: str

    :returns: Open text stream; the caller owns closing it or using it as a context manager.
    :rtype: io.TextIOBase
    """
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors=errors)
    else:
        return open(path, "r", encoding="utf-8", errors=errors)


def tabix_index_exists(path):
    """
    True when ``path`` has a tabix index (.tbi) at least as new as the file.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: True when ``path`` has a tabix index (.tbi) at least as new as the file.
    :rtype: bool
    """
    index_path = f"{path}{TABIX_INDEX_SUFFIX}"
    if not os.path.isfile(path) or not os.path.isfile(index_path):
        return False
    return os.path.getmtime(index_path) >= os.path.getmtime(path)


def bed_rows_are_sorted(plain_path):
    """
    True when the rows of a headered BED-like table are in the order tabix
    needs: each chromosome's rows together, starts never decreasing.

    :param plain_path: Path to the uncompressed BED-like table.
    :type plain_path: str or pathlib.Path

    :returns: True when the rows of a headered BED-like table are in the order tabix needs:
        each chromosome's rows together, starts never decreasing.
    :rtype: bool
    """
    finished_chromosomes = set()
    current_chromosome = None
    previous_start = None
    with open_text(plain_path) as handle:
        handle.readline()
        for line in handle:
            fields = line.split("\t", 2)
            chromosome = fields[0]
            start = int(fields[1])
            if chromosome != current_chromosome:
                if chromosome in finished_chromosomes:
                    return False
                if current_chromosome is not None:
                    finished_chromosomes.add(current_chromosome)
                current_chromosome = chromosome
            elif start < previous_start:
                return False
            previous_start = start
    return True


def sorted_bed_lines(plain_path):
    """
    The data lines of a headered BED-like table grouped by chromosome (in the
    order chromosomes first appear) and sorted by start and end. Ties keep
    their order in the file.

    :param plain_path: Path to the uncompressed BED-like table.
    :type plain_path: str or pathlib.Path

    :returns: The data lines of a headered BED-like table grouped by chromosome (in the
        order chromosomes first appear) and sorted by start and end. Ties keep their order
        in the file.
    :rtype: list
    """
    chromosome_rank = {}
    keyed_lines = []
    with open_text(plain_path) as handle:
        handle.readline()
        for position, line in enumerate(handle):
            fields = line.split("\t", 3)
            chromosome = fields[0]
            if chromosome not in chromosome_rank:
                chromosome_rank[chromosome] = len(chromosome_rank)
            sort_key = (chromosome_rank[chromosome], int(fields[1]), int(fields[2]), position)
            keyed_lines.append((sort_key, line))
    keyed_lines.sort(key=sort_key_of)

    lines = []
    for sort_key, line in keyed_lines:
        lines.append(line)
    return lines


def sort_key_of(keyed_line):
    """
    Sort key of a (key, line) pair of sorted_bed_lines.

    :param keyed_line: Sort-key and original-line pair from the input table.
    :type keyed_line: object

    :returns: Sort key of a (key, line) pair of sorted_bed_lines.
    :rtype: tuple
    """
    return keyed_line[0]


def compress_and_index_bed(plain_path, output_path):
    """
    Write the headered BED-like table ``plain_path`` as a bgzipped,
    tabix-indexed ``output_path`` (index: ``output_path``.tbi) and remove
    ``plain_path``. Returns ``output_path``.

    The header gets a leading "#" so tabix skips it. Rows are sorted only
    when they are not in tabix order already, so a sorted table (any panel
    BED sorted by position) keeps its row order exactly.

    :param plain_path: Path to the uncompressed BED-like table.
    :type plain_path: str or pathlib.Path
    :param output_path: Destination path for the generated output.
    :type output_path: str or pathlib.Path

    :returns: Write the headered BED-like table ``plain_path`` as a bgzipped, tabix-indexed
        ``output_path`` (index: ``output_path``.tbi) and remove ``plain_path``. Returns
        ``output_path``.
    :rtype: str or pathlib.Path
    """
    is_sorted = bed_rows_are_sorted(plain_path)
    with open_text(plain_path) as handle:
        header = handle.readline().rstrip("\n")
    if not header.startswith("#"):
        header = f"#{header}"

    with atomic_output_path(output_path) as temporary_path:
        compressed = pysam.BGZFile(temporary_path, "wb")
        compressed.write(f"{header}\n".encode("utf-8"))
        if is_sorted:
            with open_text(plain_path) as handle:
                handle.readline()
                for line in handle:
                    compressed.write(line.encode("utf-8"))
        else:
            for line in sorted_bed_lines(plain_path):
                compressed.write(line.encode("utf-8"))
        compressed.close()

    # The index is built on the final name: pysam would try to compress a
    # file whose name does not end in .gz
    pysam.tabix_index(output_path, seq_col=0, start_col=1, end_col=2, meta_char="#",
                      zerobased=True, force=True)
    os.remove(plain_path)
    return output_path


def validate_delimited_file(
    file_path,
    required_columns=None,
    min_columns=None,
    min_data_rows=1,
    has_header=True,
    delimiter="\t",
):
    """
    Validate a delimited stage output without loading the complete file.

    :param file_path: Path to the file read or written by this operation.
    :type file_path: str or pathlib.Path
    :param required_columns: Column names that must be present in the table header. Defaults
        to ``None``.
    :type required_columns: sequence[str] or None
    :param min_columns: Minimum accepted number of fields per row. Defaults to ``None``.
    :type min_columns: int or None
    :param min_data_rows: Minimum required number of data rows or VCF records. Defaults to
        ``1``.
    :type min_data_rows: int
    :param has_header: Whether the first non-empty line is a table header. Defaults to
        ``True``.
    :type has_header: bool
    :param delimiter: Field separator used by the table. Defaults to ``'\\t'``.
    :type delimiter: str

    :returns: Validate a delimited stage output without loading the complete file.
    :rtype: bool
    """
    if not os.path.isfile(file_path) or os.path.getsize(file_path) == 0:
        return False

    if not os.access(file_path, os.R_OK):
        return False

    required_columns = set(required_columns or [])
    data_rows = 0
    # Undecodable bytes become U+FFFD instead of raising: a corrupt file then
    # fails the column checks below.
    with open_text(file_path, errors="replace") as handle:
        first_line = handle.readline().rstrip("\r\n")
        if not first_line:
            return False

        first_fields = first_line.lstrip("#").split(delimiter)
        if min_columns is not None and len(first_fields) < min_columns:
            return False
        if has_header and not required_columns.issubset(first_fields):
            return False
        if not has_header:
            data_rows = 1

        for line in handle:
            if not line.strip():
                continue
            fields = line.rstrip("\r\n").split(delimiter)
            if min_columns is not None and len(fields) < min_columns:
                return False
            data_rows += 1
            if data_rows >= min_data_rows:
                break

    return data_rows >= min_data_rows


def validate_vcf_file(file_path, min_records=0):
    """
    Validate that a VCF has a complete column header and enough records.

    :param file_path: Path to the file read or written by this operation.
    :type file_path: str or pathlib.Path
    :param min_records: Minimum required number of data rows or VCF records. Defaults to
        ``0``.
    :type min_records: int

    :returns: Validate that a VCF has a complete column header and enough records.
    :rtype: bool
    """
    if not os.path.isfile(file_path) or os.path.getsize(file_path) == 0:
        return False

    if not os.access(file_path, os.R_OK):
        return False

    found_header = False
    record_count = 0
    with open(file_path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM\t"):
                if len(line.rstrip("\r\n").split("\t")) < 10:
                    return False
                found_header = True
                continue
            if not line.strip():
                continue
            if not found_header or len(line.rstrip("\r\n").split("\t")) < 10:
                return False
            record_count += 1

    return found_header and record_count >= min_records


@contextmanager
def atomic_output_path(final_path):
    """
    Yield a temporary path next to ``final_path`` and move it over
    ``final_path`` only when the block finishes without error, so a failed
    write never replaces the previous file.

    The temporary file is .<name>.tmp. If a run is interrupted it stays
    behind, and the next write of the same output removes it first.

    :param final_path: Destination path for the generated output.
    :type final_path: str or pathlib.Path

    :yields: Temporary output pathname; normal context exit publishes it at the final path.
    :rtype: contextlib.AbstractContextManager[str]
    :raises RuntimeError: Atomic output was not created: ``temporary_path``.
    """
    final_path = Path(final_path)
    final_path.parent.mkdir(parents=True, exist_ok=True)
    temporary_path = final_path.parent / f".{final_path.name}.tmp"
    if temporary_path.exists():
        temporary_path.unlink()

    yield str(temporary_path)

    if not temporary_path.is_file():
        raise RuntimeError(f"Atomic output was not created: {temporary_path}")
    os.replace(temporary_path, final_path)


def atomic_write_dataframe(dataframe, output_path, **to_csv_kwargs):
    """
    Write a DataFrame through a temporary file and atomically replace output.

    :param dataframe: Input table; row and column requirements are described above.
    :type dataframe: pandas.DataFrame
    :param output_path: Destination path for the generated output.
    :type output_path: str or pathlib.Path
    :param to_csv_kwargs: Keyword arguments passed to ``pandas.DataFrame.to_csv``.
    :type to_csv_kwargs: dict

    :returns: None.
    :rtype: None
    """
    with atomic_output_path(output_path) as temporary_path:
        dataframe.to_csv(temporary_path, **to_csv_kwargs)


def manifest_file_record(file_path, output_root):
    """
    Path (relative to ``output_root`` when inside it), size and mtime of a file.

    :param file_path: Path to the file read or written by this operation.
    :type file_path: str or pathlib.Path
    :param output_root: Directory containing the operation's inputs or outputs.
    :type output_root: str or pathlib.Path

    :returns: Path (relative to ``output_root`` when inside it), size and mtime of a file.
    :rtype: dict
    """
    path = Path(file_path)
    resolved_path = path.resolve()
    if resolved_path.is_relative_to(output_root):
        display_path = str(resolved_path.relative_to(output_root))
    else:
        display_path = str(resolved_path)
    stat = path.stat()
    return {
        "path": display_path,
        "size": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
    }


def read_stage_manifest(manifest_path):
    """
    The stage manifest as a dict with "version" and "stages". A missing file,
    or one that does not hold a JSON object, gives an empty manifest. The
    manifest is always written atomically, so it is never half-written.

    :param manifest_path: Path to the JSON manifest recording stage identities and outputs.
    :type manifest_path: str or pathlib.Path

    :returns: The stage manifest as a dict with "version" and "stages". A missing file, or
        one that does not hold a JSON object, gives an empty manifest. The manifest is
        always written atomically, so it is never half-written.
    :rtype: dict
    """
    manifest = {"version": 1, "stages": {}}
    if not Path(manifest_path).is_file():
        return manifest

    with open(manifest_path, "r", encoding="utf-8") as handle:
        loaded_manifest = json.load(handle)
    if not isinstance(loaded_manifest, dict):
        msg = f" WARNING: Replacing invalid GRAPES2 stage manifest {manifest_path}"
        logging.warning(msg)
        return manifest

    manifest = loaded_manifest
    manifest.setdefault("version", 1)
    manifest.setdefault("stages", {})
    return manifest


def stage_manifest_matches(
    output_dir,
    stage_name,
    output_paths,
    input_paths=None,
    metadata=None,
):
    """
    Return True when a recorded stage still matches its inputs and outputs.

    :param output_dir: Directory containing the operation's inputs or outputs.
    :type output_dir: str or pathlib.Path
    :param stage_name: Stage status or explanation recorded in the analysis diagnostics.
    :type stage_name: str
    :param output_paths: Paths whose file identities participate in stage reuse checks.
    :type output_paths: sequence[str or pathlib.Path]
    :param input_paths: Paths whose file identities participate in stage reuse checks.
        Defaults to ``None``.
    :type input_paths: sequence[str or pathlib.Path] or None
    :param metadata: Additional settings and identities recorded in the stage manifest.
        Defaults to ``None``.
    :type metadata: dict or None

    :returns: True when a recorded stage still matches its inputs and outputs.
    :rtype: bool
    """
    manifest_path = Path(output_dir) / STAGE_MANIFEST_NAME
    manifest = read_stage_manifest(manifest_path)
    stages = manifest["stages"]
    if not isinstance(stages, dict):
        return False
    record = stages.get(stage_name)
    if not isinstance(record, dict):
        return False

    normalized_metadata = json.loads(json.dumps(metadata or {}, sort_keys=True))
    if record.get("metadata", {}) != normalized_metadata:
        return False

    output_root = Path(output_dir).resolve()
    recorded_outputs = {}
    for item in record.get("outputs", []):
        recorded_outputs[item.get("path")] = item
    recorded_inputs = {}
    for item in record.get("inputs", []):
        recorded_inputs[item.get("path")] = item

    for paths, recorded in (
        (output_paths, recorded_outputs),
        (input_paths or [], recorded_inputs),
    ):
        for file_path in paths:
            path = Path(file_path)
            if not path.is_file():
                return False
            current = manifest_file_record(path, output_root)
            if recorded.get(current["path"]) != current:
                return False

    return True


def update_stage_manifest(
    output_dir,
    stage_name,
    output_paths,
    metadata=None,
    input_paths=None,
):
    """
    Record a validated stage completion using an atomic JSON manifest update.

    :param output_dir: Directory containing the operation's inputs or outputs.
    :type output_dir: str or pathlib.Path
    :param stage_name: Stage status or explanation recorded in the analysis diagnostics.
    :type stage_name: str
    :param output_paths: Paths whose file identities participate in stage reuse checks.
    :type output_paths: sequence[str or pathlib.Path]
    :param metadata: Additional settings and identities recorded in the stage manifest.
        Defaults to ``None``.
    :type metadata: dict or None
    :param input_paths: Paths whose file identities participate in stage reuse checks.
        Defaults to ``None``.
    :type input_paths: sequence[str or pathlib.Path] or None

    :returns: None.
    :rtype: None
    """
    manifest_path = Path(output_dir) / STAGE_MANIFEST_NAME
    manifest = read_stage_manifest(manifest_path)

    output_root = Path(output_dir).resolve()
    recorded_outputs = []
    for output_path in output_paths:
        if Path(output_path).is_file():
            recorded_outputs.append(manifest_file_record(output_path, output_root))
    recorded_inputs = []
    for input_path in input_paths or []:
        if Path(input_path).is_file():
            recorded_inputs.append(manifest_file_record(input_path, output_root))

    stage_record = {
        "completed_at": datetime.now(timezone.utc).isoformat(),
        "outputs": recorded_outputs,
        "inputs": recorded_inputs,
        "metadata": metadata or {},
    }
    manifest["stages"][stage_name] = stage_record

    with (
        atomic_output_path(manifest_path) as temporary_path,
        open(temporary_path, "w", encoding="utf-8") as handle,
    ):
        json.dump(manifest, handle, indent=2, sort_keys=True)
        handle.write("\n")


def replace_if_changed(tmp_path, final_path):
    """
    Move ``tmp_path`` over ``final_path`` unless both have identical content
    (then the temp file is discarded and ``final_path`` keeps its mtime).

    :param tmp_path: Temporary file to publish or discard after content comparison.
    :type tmp_path: str or pathlib.Path
    :param final_path: Destination path for the generated output.
    :type final_path: str or pathlib.Path

    :returns: Move ``tmp_path`` over ``final_path`` unless both have identical content (then
        the temp file is discarded and ``final_path`` keeps its mtime).
    :rtype: bool
    """

    if os.path.isfile(final_path) and filecmp.cmp(tmp_path, final_path, shallow=False):
        os.remove(tmp_path)
        return False
    os.replace(tmp_path, final_path)
    return True


def work_folder(sample):
    """
    <sample>/tmp: the sample's working files, removed at the end of the run.

    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample

    :returns: <sample>/tmp: the sample's working files, removed at the end of the run.
    :rtype: pathlib.Path
    """
    folder = Path(sample.sample_folder) / WORK_FOLDER_NAME
    folder.mkdir(parents=True, exist_ok=True)
    return folder


def remove_tmp_files(input_dir, keep=(), sample_names=()):
    """
    Remove reproducible intermediates and report files/bytes reclaimed.

    ``keep`` lists glob patterns that are preserved even if they match
    INTERMEDIATE_FILE_PATTERNS. For ``sample_names``, the working files in
    <sample>/tmp are removed too, and those that earlier versions left in
    <sample>/.

    :param input_dir: Directory containing the operation's inputs or outputs.
    :type input_dir: str or pathlib.Path
    :param keep: Glob patterns identifying intermediate files to preserve. Defaults to
        ``()``.
    :type keep: sequence[str]
    :param sample_names: Sample identifiers in the order of the associated matrix columns.
        Defaults to ``()``.
    :type sample_names: sequence[str]

    :returns: Remove reproducible intermediates and report files/bytes reclaimed.
    :rtype: tuple[list, int]
    """
    removed_files = []
    reclaimed_bytes = 0
    matched_files = set()

    for pattern in INTERMEDIATE_FILE_PATTERNS:
        matched_files.update(glob.glob(os.path.join(input_dir, pattern)))
    for pattern in keep:
        matched_files.difference_update(glob.glob(os.path.join(input_dir, pattern)))
    for name in sample_names:
        for suffix in WORK_FILE_SUFFIXES:
            matched_files.add(os.path.join(input_dir, name, WORK_FOLDER_NAME, name + suffix))
            matched_files.add(os.path.join(input_dir, name, name + suffix))

    for file_path in sorted(matched_files):
        if not os.path.isfile(file_path):
            continue

        # Removing a file needs write permission on its folder
        folder = os.path.dirname(file_path)
        if not os.access(folder, os.W_OK):
            msg = f" WARNING: Could not remove GRAPES2 intermediate {file_path}: folder is not writable"
            logging.warning(msg)
            continue

        file_size = os.path.getsize(file_path)
        os.remove(file_path)
        removed_files.append(file_path)
        reclaimed_bytes += file_size

    # <sample>/tmp is removed only when it is empty
    for name in sample_names:
        work_dir = os.path.join(input_dir, name, WORK_FOLDER_NAME)
        if os.path.isdir(work_dir) and not os.listdir(work_dir):
            os.rmdir(work_dir)

    return removed_files, reclaimed_bytes



def sort_bed_file(input_bed):
    """
    Sort a 4-column BED file in place by chromosome (M, 1-22, X, Y) and position.

    :param input_bed: Path to the BED intervals used by this operation.
    :type input_bed: str or pathlib.Path

    :returns: Sort a 4-column BED file in place by chromosome (M, 1-22, X, Y) and position.
    :rtype: pandas.DataFrame
    """

    output_bed = input_bed.replace(".bed", ".tmp.bed")

    # Load the BED file into a DataFrame
    df = pd.read_csv(input_bed, sep='\t', names=['chr', 'start', 'end', 'name'], header=None)

    if df.empty:
        return df

    df['name'] = df['name'].replace(";", "_")
    # Replace 'chrX' and 'chrY' with temporary placeholders
    df['chr'] = df['chr'].replace({'chrM': 'chr0', 'chrX': 'chr23', 'chrY': 'chr24'})

    # Remove 'chr' prefix for sorting but keep it in a separate column
    df['chr_num'] = df['chr'].str.replace('chr', '').astype(int)

    # Sort by chromosomal position
    df = df.sort_values(['chr_num', 'start', 'end'])

    # Drop the temporary column
    df = df.drop(columns=['chr_num'])

    # Replace temporary placeholders with 'chrX' and 'chrY'
    df['chr'] = df['chr'].replace({'chr0':'chrM', 'chr23': 'chrX', 'chr24': 'chrY'})

    # Save the sorted DataFrame back to a BED file
    df.to_csv(output_bed, sep='\t', header=False, index=False)

    os.remove(input_bed)
    os.rename(output_bed, input_bed)


def signal_to_noise(data):
    """
    |median / SD| of the values, rounded to 3 decimals; 0 when the SD is 0.

    :param data: Values used by the calculation, in their original order.
    :type data: array-like

    :returns: |median / SD| of the values, rounded to 3 decimals; 0 when the SD is 0.
    :rtype: int or float
    """
    median = np.median(data)
    std = np.std(data)
    if std == 0:
        s2n = 0
    else:
        s2n = abs(median / std)
    return round(s2n, 3)


# Per-sample files written after reference selection. A sample that is not
# analysable is skipped by those stages, so files left by an earlier run in the
# same output folder would otherwise be exported as if they were current.
ANALYSIS_STAGE_SUFFIXES = WORK_FILE_SUFFIXES + (
    ".ratios.bed", ".genomewide.png", ".GRAPES2.cnv.bed", ".GRAPES2.bed", ".GRAPES2.pass.bed", ".GRAPES2.rf.bed",
    ".GRAPES2.vcf", ".GRAPES2.json", ".GRAPES2.single_exon_candidates.tsv",
)


def clear_unanalysable_outputs(sample_list, output_dir):
    """
    Delete earlier-run analysis files of samples that are not analysable now.

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param output_dir: Directory containing the operation's inputs or outputs.
    :type output_dir: str or pathlib.Path

    :returns: None.
    :rtype: None
    """
    for sample in sample_list:
        if str(getattr(sample, "analyzable", "True")) != "False":
            continue
        paths = []
        for suffix in ANALYSIS_STAGE_SUFFIXES:
            paths.append(os.path.join(output_dir, sample.name, sample.name + suffix))
        for work_suffix in WORK_FILE_SUFFIXES:
            paths.append(os.path.join(output_dir, sample.name, WORK_FOLDER_NAME, f"{sample.name}{work_suffix}"))
        # Merged calls of earlier versions, next to the sample folders
        for suffix in (".bed", ".rf.bed"):
            paths.append(os.path.join(output_dir, f"{sample.name}.GRAPES2{suffix}"))
        removed = []
        for path in paths:
            if os.path.isfile(path):
                removed.append(path)
        for path in removed:
            os.remove(path)
        if removed:
            n_removed = len(removed)
            msg = f" WARNING: {sample.name} is not analysable; removed {n_removed} output files of an earlier run"
            logging.warning(msg)


def remove_bed_header(file, pattern, output_dir):
    """
    Write a headerless copy of ``file`` in ``output_dir``.

    :param file: Path to the file read or written by this operation.
    :type file: str or pathlib.Path
    :param pattern: Header prefix or matching pattern used to select records.
    :type pattern: str
    :param output_dir: Directory containing the operation's inputs or outputs.
    :type output_dir: str or pathlib.Path

    :returns: Write a headerless copy of ``file`` in ``output_dir``.
    :rtype: str
    """
    no_header_name = os.path.basename(file).replace(".bed", ".noheader.bed")
    no_header_file = os.path.join(output_dir, no_header_name)
    with (
        open(file) as source,
        open(no_header_file, "w") as out,
    ):
        for line in source:
            line = line.rstrip("\n")
            if line.startswith(pattern):
                continue
            out.write(f"{line}\n")
    return no_header_file


class MissingInputBamFiles(Exception):
    pass


class NgsUtilsError(Exception):
    pass


def check_executable(program, dump_messages=True):
    """
    Raise NgsUtilsError unless ``program`` is an executable on PATH (or a path to one).

    :param program: Executable name or path to locate.
    :type program: str
    :param dump_messages: Whether executable discovery emits diagnostic messages. Defaults
        to ``True``.
    :type dump_messages: bool

    :returns: None.
    :rtype: None
    :raises NgsUtilsError: If an input or intermediate result violates the requirements
        described above.
    """
    program_name = os.path.basename(program)
    if shutil.which(program) is None:
        msg = f" ERROR: Unable to execute {program_name}"
        raise NgsUtilsError(msg)

    msg = f" INFO: Found executable for {program_name}"
    logging.info(msg)


def get_bam_files(input_dir):
    """
    Get bam files from input dir

    :param input_dir: Directory containing the operation's inputs or outputs.
    :type input_dir: str or pathlib.Path

    :returns: Get bam files from input dir.
    :rtype: list[str]
    :raises MissingInputBamFiles: If an input or intermediate result violates the
        requirements described above.
    """
    bam_list = glob.glob(f"{input_dir}/*.bam")

    if not bam_list:
        msg = f" ERROR: missing input bam files from {input_dir} directory"
        raise MissingInputBamFiles(msg)

    return bam_list


def calculate_bed_md5(bed: str)-> str:
    """
    Calculate an MD5 over BED coordinates without creating a temporary file.

    :param bed: Path to the BED intervals used by this operation.
    :type bed: str

    :returns: Calculate an MD5 over BED coordinates without creating a temporary file.
    :rtype: str
    :raises ValueError: Invalid BED line while calculating MD5: ``line``.
    """
    md5_hash = hashlib.md5()
    with open(bed, "r", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 3:
                raise ValueError(f"Invalid BED line while calculating MD5: {line!r}")
            md5_hash.update(f"{fields[0]}\t{fields[1]}\t{fields[2]}\n".encode("utf-8"))

    return md5_hash.hexdigest()

# ---------------------------------------------------------------------------
# General helpers (numbers, chromosome names, files, processes)
# ---------------------------------------------------------------------------


# Text that float() accepts: decimal or scientific notation, inf, nan
FLOAT_PATTERN = re.compile(
    r"[+-]?((\d+(\.\d*)?|\.\d+)([eE][+-]?\d+)?|inf|infinity|nan)",
    re.IGNORECASE,
)


def safe_float(value):
    """
    Return a float or None for missing / malformed numeric fields.

    :param value: Value to inspect, convert or format.
    :type value: object

    :returns: A float or None for missing / malformed numeric fields.
    :rtype: float or None
    """
    if value is None:
        return None

    value = str(value).strip()
    if value == "" or value == ".":
        return None

    if not FLOAT_PATTERN.fullmatch(value):
        return None
    return float(value)


INTEGER_PATTERN = re.compile(r"[+-]?\d+")


def float_or_none(value):
    """
    float(value), or None where float() would raise: numbers (Python or
    NumPy) are converted directly, text must look like a number.

    :param value: Value to inspect, convert or format.
    :type value: object

    :returns: Float(value), or None where float() would raise: numbers (Python or NumPy) are
        converted directly, text must look like a number.
    :rtype: float or None
    """
    if isinstance(value, numbers.Real):
        return float(value)
    if not isinstance(value, str):
        return None
    if not FLOAT_PATTERN.fullmatch(value.strip()):
        return None
    return float(value)


def int_or_none(value):
    """
    int(value), or None where int() would raise: finite numbers are
    truncated as int() does, text must be a whole number ("12", not "12.0").

    :param value: Value to inspect, convert or format.
    :type value: object

    :returns: Int(value), or None where int() would raise: finite numbers are truncated as
        int() does, text must be a whole number ("12", not "12.0").
    :rtype: int or None
    """
    if isinstance(value, numbers.Real):
        if not math.isfinite(value):
            return None
        return int(value)
    if not isinstance(value, str):
        return None
    if not INTEGER_PATTERN.fullmatch(value.strip()):
        return None
    return int(value)


def safe_int(value):
    """
    Return an int or None for missing / malformed numeric fields.

    :param value: Value to inspect, convert or format.
    :type value: object

    :returns: An int or None for missing / malformed numeric fields.
    :rtype: int or None
    """
    numeric_value = safe_float(value)
    if numeric_value is None:
        return None

    # nan and inf have no integer value
    if not math.isfinite(numeric_value):
        return None
    return int(numeric_value)


def info_fields_to_dict(info_fields):
    """
    INFO items (KEY=VALUE) as a dict; flags are left out.

    :param info_fields: VCF INFO entries before joining them into a single field.
    :type info_fields: sequence[str]

    :returns: INFO items (KEY=VALUE) as a dict; flags are left out.
    :rtype: dict
    """
    values = {}
    for field in info_fields:
        if "=" in field:
            key, value = field.split("=", 1)
            values[key] = value
    return values


def parse_info_field(info_field):
    """
    KEY=VALUE items of an INFO field as a dict (flags are left out).

    :param info_field: Semicolon-separated VCF INFO text.
    :type info_field: str

    :returns: KEY=VALUE items of an INFO field as a dict (flags are left out).
    :rtype: dict
    """
    info_dict = {}
    for token in info_field.split(";"):
        if "=" not in token:
            continue
        key, value = token.split("=", 1)
        info_dict[key] = value
    return info_dict


def clamp01(value):
    """
    ``value`` limited to the range [0, 1].

    :param value: Value to inspect, convert or format.
    :type value: object

    :returns: ``value`` limited to the range [0, 1].
    :rtype: float
    """
    return min(max(value, 0.0), 1.0)


def log_sum_exp(values):
    """
    log(sum(exp(values))) without underflow.

    :param values: Values used by the calculation, in their original order.
    :type values: array-like

    :returns: Log(sum(exp(values))) without underflow.
    :rtype: float
    """
    largest = max(values)
    if largest == -math.inf:
        return -math.inf
    total = 0.0
    for value in values:
        total += math.exp(value - largest)
    return largest + math.log(total)


def vector_field(values):
    """
    Keep NumPy vectors on one TSV line, regardless of print line width.

    :param values: Values used by the calculation, in their original order.
    :type values: array-like

    :returns: Keep NumPy vectors on one TSV line, regardless of print line width.
    :rtype: str
    """
    return json.dumps(np.asarray(values).tolist(), separators=(",", ":"))


def nan_median(values):
    """
    Median ignoring rows without a ratio (no references); nan if none.

    :param values: Values used by the calculation, in their original order.
    :type values: array-like

    :returns: Median ignoring rows without a ratio (no references); nan if none.
    :rtype: float
    """
    finite = []
    for v in values:
        if np.isfinite(v):
            finite.append(v)
    if finite:
        return round(float(np.median(finite)), 3)
    else:
        return float("nan")


def file_md5(path, block=1 << 20):
    """
    MD5 of a file, read in blocks.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path
    :param block: Number of bytes read per hashing block. Defaults to ``1 << 20``.
    :type block: int

    :returns: MD5 of a file, read in blocks.
    :rtype: str
    """
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        chunk = handle.read(block)
        while chunk:
            digest.update(chunk)
            chunk = handle.read(block)
    return digest.hexdigest()


def file_digest(path):
    """
    Stream an output file into SHA256 without loading large evidence tables.

    These content digests detect corrupt or partially replaced cached outputs.
    File access failures propagate to the caller.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: Stream an output file into SHA256 without loading large evidence tables.
    :rtype: str
    """
    block_size = 1024 * 1024
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        block = handle.read(block_size)
        while block:
            digest.update(block)
            block = handle.read(block_size)
    return digest.hexdigest()


def bam_index_exists(bam_path):
    """
    True when ``bam_path`` has a BAI, CSI or CRAI index next to it (either naming style).

    :param bam_path: Path to the sample's BAM or CRAM alignment file.
    :type bam_path: str or pathlib.Path

    :returns: True when ``bam_path`` has a BAI, CSI or CRAI index next to it (either naming
        style).
    :rtype: bool
    """
    alignment = Path(bam_path)
    candidates = [
        Path(f"{alignment}.bai"), alignment.with_suffix(".bai"),
        Path(f"{alignment}.csi"), alignment.with_suffix(".csi"),
        Path(f"{alignment}.crai"), alignment.with_suffix(".crai"),
    ]
    for candidate in candidates:
        if candidate.is_file():
            return True
    return False


def file_identity(path):
    """
    Return a cheap cache identity from the resolved path, size, and mtime.

    Input contents are not hashed: callers must preserve normal modification-time
    updates when replacing large BAM/FASTA files. Missing inputs raise OSError.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: A cheap cache identity from the resolved path, size, and mtime.
    :rtype: dict
    """
    path = Path(path).resolve()
    st = path.stat()
    return {"path": str(path), "size": st.st_size, "mtime_ns": st.st_mtime_ns}


def run_with_log(command, log_path):
    """
    Run COMMAND with stdout and stderr streamed to LOG_PATH (not kept in
    memory: the diagnostic log can be large). Returns the CompletedProcess.

    :param command: Command and arguments passed to the external process.
    :type command: str or sequence[str]
    :param log_path: Output path used by the operation.
    :type log_path: str or pathlib.Path

    :returns: Run COMMAND with stdout and stderr streamed to LOG_PATH (not kept in memory:
        the diagnostic log can be large). Returns the CompletedProcess.
    :rtype: subprocess.CompletedProcess
    """
    with open(log_path, "w") as handle:
        return subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, text=True)


def weighted_median(values, weights=None):
    """
    Value where the cumulative weight (values sorted) reaches half the total.

    :param values: Values used by the calculation, in their original order.
    :type values: array-like
    :param weights: Non-negative weights aligned with the values. Defaults to ``None``.
    :type weights: array-like or None

    :returns: Value where the cumulative weight (values sorted) reaches half the total.
    :rtype: float
    """
    if weights is None:
        return float(np.median(values))
    return weighted_quantile(values, weights, 0.5)


def median_absolute_deviation(values):
    """
    MAD of the finite values, scaled by 1.4826 to estimate an SD; None if there are none.

    :param values: Values used by the calculation, in their original order.
    :type values: array-like

    :returns: MAD of the finite values, scaled by 1.4826 to estimate an SD; None if there
        are none.
    :rtype: float or None
    """
    finite = values[np.isfinite(values)]
    if len(finite):
        return float(1.4826 * np.median(np.abs(finite - np.median(finite))))
    else:
        return None


def weighted_quantile(values, weights, quantile):
    """
    Value where the cumulative weight (values sorted) reaches ``quantile`` of the total.

    :param values: Values used by the calculation, in their original order.
    :type values: array-like
    :param weights: Non-negative weights aligned with the values.
    :type weights: array-like
    :param quantile: Requested cumulative-weight fraction, between zero and one.
    :type quantile: float

    :returns: Value where the cumulative weight (values sorted) reaches ``quantile`` of the
        total.
    :rtype: float
    """
    order = np.argsort(values)
    cumulative_weight = np.cumsum(weights[order])
    position = np.searchsorted(cumulative_weight, weights.sum() * quantile)
    return float(values[order[position]])


def weighted_mad(values, weights):
    """
    Weighted MAD around the weighted median, scaled by 1.4826 to estimate an SD.

    :param values: Values used by the calculation, in their original order.
    :type values: array-like
    :param weights: Non-negative weights aligned with the values.
    :type weights: array-like

    :returns: Weighted MAD around the weighted median, scaled by 1.4826 to estimate an SD.
    :rtype: float
    """
    center = weighted_median(values, weights)
    return 1.4826 * weighted_median(np.abs(values - center), weights)


def autosome_mask(chrom):
    """
    True for chromosomes 1-22 (with or without the chr prefix).

    :param chrom: Chromosome names to classify, aligned with the input rows.
    :type chrom: array-like[str]

    :returns: True for chromosomes 1-22 (with or without the chr prefix).
    :rtype: numpy.ndarray
    """
    autosomes = []
    for number in range(1, 23):
        autosomes.append(str(number))
    bare_names = pd.Series(chrom).astype(str).str.replace("chr", "", regex=False)
    return bare_names.isin(autosomes).to_numpy()


def non_sex_chromosome_mask(chrom):
    """
    True for every chromosome except X, Y and the mitochondrial genome.

    :param chrom: Chromosome names to classify, aligned with the input rows.
    :type chrom: array-like[str]

    :returns: True for every chromosome except X, Y and the mitochondrial genome.
    :rtype: numpy.ndarray
    """
    plain = pd.Series(chrom).astype(str).str.replace("chr", "", regex=False)
    return ~plain.isin(["X", "Y", "M", "MT"]).to_numpy()


def call_quietly(func, *args, **kwargs):
    """
    Call ``func`` with NumPy and runtime warnings silenced (expected nan/inf steps).

    :param func: Callable used to evaluate values or format labels.
    :type func: callable
    :param args: Additional positional arguments forwarded to the wrapped operation.
    :type args: tuple
    :param kwargs: Additional keyword arguments forwarded to the wrapped operation.
    :type kwargs: dict

    :returns: The wrapped callable result, with its normal return type preserved.
    :rtype: object
    """
    with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        return func(*args, **kwargs)


def chromosome_is(chrom_series, name):
    """
    True where the chromosome, without the chr prefix, equals ``name``.

    :param chrom_series: Chromosome names aligned with the input rows.
    :type chrom_series: pandas.Series
    :param name: Identifier used for the sample, field or output.
    :type name: str

    :returns: True where the chromosome, without the chr prefix, equals ``name``.
    :rtype: numpy.ndarray
    """
    return (chrom_series.astype(str).str.replace("chr", "", regex=False) == name).to_numpy()


def bare_chromosome(chrom):
    """
    Chromosome name without the chr prefix.

    :param chrom: Chromosome name from which to remove a leading chr prefix.
    :type chrom: str

    :returns: Chromosome name without the chr prefix.
    :rtype: str
    """
    chrom = str(chrom)
    if chrom.startswith("chr"):
        return chrom[3:]
    else:
        return chrom


def divide_or_none(numerator, denominator):
    """
    numerator / denominator, or None when the numerator is None or the denominator 0.

    :param numerator: Numerator or denominator of the requested ratio.
    :type numerator: float or numpy.ndarray
    :param denominator: Numerator or denominator of the requested ratio.
    :type denominator: float or numpy.ndarray

    :returns: Numerator / denominator, or None when the numerator is None or the denominator
        0.
    :rtype: float or None
    """
    if numerator is None or not denominator:
        return None
    return numerator / denominator


def write_chunk(file_name, chunk_number, lines):
    """
    Write LINES to FILE_NAME_chunk_N.bed and return that name.

    :param file_name: Path to the file read or written by this operation.
    :type file_name: str or pathlib.Path
    :param chunk_number: Sequential index appended to the chunk filename.
    :type chunk_number: int
    :param lines: Text lines to write, preserving their order.
    :type lines: sequence[str]

    :returns: Write LINES to FILE_NAME_chunk_N.bed and return that name.
    :rtype: str
    """
    chunk_file_name = f"{file_name}_chunk_{chunk_number}.bed"
    with open(chunk_file_name, "w") as chunk_file:
        chunk_file.write("".join(lines))
    return chunk_file_name


def split_file(file_name, lines_per_chunk):
    """
    Split a file into chunks, each containing a certain number of lines.
    Returns a list of the chunk file names.

    :param file_name: Path to the file read or written by this operation.
    :type file_name: str or pathlib.Path
    :param lines_per_chunk: Maximum number of lines written to each chunk.
    :type lines_per_chunk: int

    :returns: Split a file into chunks, each containing a certain number of lines. Returns a
        list of the chunk file names.
    :rtype: list
    """
    chunk_files = []
    chunk = []
    with open(file_name, "r") as source:
        for line in source:
            chunk.append(line)
            if len(chunk) >= lines_per_chunk:
                chunk_files.append(write_chunk(file_name, len(chunk_files), chunk))
                chunk = []
    # Leftover lines go to a last, shorter chunk
    if chunk:
        chunk_files.append(write_chunk(file_name, len(chunk_files), chunk))
    return chunk_files


def safe_name(name):
    """
    ``name`` with every character other than letters, digits, '.', '_' and '-' replaced by '_'.

    :param name: Identifier used for the sample, field or output.
    :type name: str

    :returns: ``name`` with every character other than letters, digits, '.', '_' and '-'
        replaced by '_'.
    :rtype: str
    """
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(name).strip()).strip("_")


def reverse_complement(sequence):
    """Reverse and complement uppercase DNA while preserving unknown symbols.

    :param sequence: DNA sequence with uppercase A, C, G and T bases.
    :type sequence: str
    :returns: Reverse complement; other symbols retain their original character.
    :rtype: str
    """
    translation = str.maketrans("ACGT", "TGCA")
    result = sequence.translate(translation)[::-1]
    return result
