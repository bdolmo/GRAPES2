#!/usr/bin/env python3

import logging
import os
from pathlib import Path

import pandas as pd
import pybedtools

from modules.utils import split_file


def annotate_gc_bed(input_bed, output_dir, genome_fasta):
    """
    Compute GC content for a large BED file in chunks.
    Writes the results for each chunk to a separate file in the output directory.

    :param input_bed: Path to the BED intervals used by this operation.
    :type input_bed: str or pathlib.Path
    :param output_dir: Directory containing the operation's inputs or outputs.
    :type output_dir: str or pathlib.Path
    :param genome_fasta: Indexed reference FASTA matching the alignments and selected genome
        build.
    :type genome_fasta: str or pathlib.Path

    :returns: Computed GC content for a large BED file in chunks. Writes the results for
        each chunk to a separate file in the output directory.
    :rtype: str
    """
    # Split the input BED file into chunks

    output_bed = input_bed.replace(".bed", ".gc.bed")
    # Reuse only when the GC file matches the current windows exactly
    if annotation_is_current(output_bed, input_bed, key_columns=4):
        return output_bed

    lines_per_chunk = 100
    chunk_files = split_file(input_bed, lines_per_chunk)

    chunks_with_gc_list = []
    # Compute GC content for each chunk
    for chunk_file in chunk_files:
        a = pybedtools.BedTool(chunk_file)
        b = a.nucleotide_content(fi=genome_fasta, pattern="CG", C=True)

        # Write the results to a file in the output directory
        output_file = os.path.join(output_dir, os.path.basename(chunk_file).replace(".bed", ".gc.bed"))
        b.saveas(output_file)

        chunks_with_gc_list.append(output_file)

    df_list = []
    for file in chunks_with_gc_list:
        df = pd.read_csv(file, sep="\t", header=None)
        
        df = df.iloc[:, [0,1,2,3,5]]
        df_list.append(df)

    master_df = pd.concat(df_list, ignore_index=True)
    master_df.to_csv(output_bed, sep="\t", header=False, index=False)
    
    tmp_bed = output_bed.replace(".bed", ".tmp.bed")
    o = open(tmp_bed, "w")
    with open(output_bed) as f:
        for line in f:
            if line.startswith("#"):
                continue
            line = line.rstrip("\t")
            tmp = line.split("\t")
            tmp[4] = str(round(float(tmp[4])*100,2))
            out_str = '\t'.join(tmp)
            o.write(f"{out_str}\n")
    o.close()
    os.remove(output_bed)
    os.rename(tmp_bed, output_bed)

    # Delete the chunk files to clean up
    for chunk_file in chunk_files:
        os.remove(chunk_file)

    for chunk_file in chunks_with_gc_list:
        os.remove(chunk_file)

    return output_bed 



# def annotate_gc_bed(input_bed, genome_fasta):

#     msg = " INFO: Extracting gc content"
#     logging.info(msg)
#     print(msg)


#     output_bed = os.path.basename(input_bed).replace(".bed", ".gc.bed")
#     a = pybedtools.BedTool(input_bed)
#     b = a.nucleotide_content(fi=genome_fasta, pattern="CG", C=True)


#     o = open(output_bed, "w")
#     for line in iter(b):
#         line = str(line)
#         line = line.rstrip()
#         tmp = line.split("\t")
#         tmp[5] = str(round(100 * float(tmp[5]), 2))
#         indices = [0, 1, 2, 3, 5]
#         new_line = "\t".join([tmp[i] for i in indices])
#         o.write(new_line + "\n")
#     o.close()
#     print("done")

#     return output_bed

def bed_rows(path, columns):
    """
    The non-empty rows of a BED file, each breakpoint to its first ``columns`` fields.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path
    :param columns: Column names to select, in output order.
    :type columns: sequence[str]

    :returns: The non-empty rows of a BED file, each breakpoint to its first ``columns``
        fields.
    :rtype: list
    """
    with open(path) as handle:
        result = []
        for line in handle:
            if line.strip():
                result.append(tuple(line.rstrip("\n").split("\t")[:columns]))
        return result


def annotation_is_current(annotated_bed, source_bed, key_columns=4):
    """
    True when ``annotated_bed`` is newer than ``source_bed`` and has exactly
    the same rows (first ``key_columns`` fields, untruncated, same order).

    :param annotated_bed: Input or output BED carrying the annotation named by the
        parameter.
    :type annotated_bed: str or pathlib.Path
    :param source_bed: Input or output BED carrying the annotation named by the parameter.
    :type source_bed: str or pathlib.Path
    :param key_columns: Number of leading BED columns used to compare target identity.
        Defaults to ``4``.
    :type key_columns: int

    :returns: True when ``annotated_bed`` is newer than ``source_bed`` and has exactly the
        same rows (first ``key_columns`` fields, untruncated, same order).
    :rtype: bool
    """
    if not os.path.isfile(annotated_bed):
        return False
    if not os.path.isfile(source_bed):
        return False
    if not os.access(annotated_bed, os.R_OK):
        return False
    if not os.access(source_bed, os.R_OK):
        return False

    annotated_time = os.path.getmtime(annotated_bed)
    source_time = os.path.getmtime(source_bed)
    if annotated_time < source_time:
        return False

    annotated_rows = bed_rows(annotated_bed, key_columns)
    source_rows = bed_rows(source_bed, key_columns)
    if annotated_rows != source_rows:
        return False
    return True


def annotate_gc(analysis_dict):
    """
    Add gc content

    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: Add gc content.
    :rtype: dict
    """
    bed = analysis_dict["bed"]

    gc_bed_name = os.path.basename(bed).replace(".bed", ".gc.bed")
    gc_bed = str(Path(analysis_dict["output_dir"]) / gc_bed_name)

    if annotation_is_current(gc_bed, bed):
        msg = f" INFO: Reusing GC annotation {gc_bed}"
        logging.info(msg)
        analysis_dict["gc_bed"] = gc_bed
        return analysis_dict

    msg = f" INFO: Extracting gc content for roi file {bed}"
    logging.info(msg)
    a = pybedtools.BedTool(bed)
    b = a.nucleotide_content(fi=analysis_dict["reference"], pattern="CG", C=True)

    # chr, start, end, name and GC (%)
    indices = [0, 1, 2, 3, 5]
    with open(gc_bed, "w") as o:
        for line in iter(b):
            line = str(line)
            line = line.rstrip()
            tmp = line.split("\t")
            tmp[5] = str(round(100 * float(tmp[5]), 2))
            new_line_parts = []
            for i in indices:
                new_line_parts.append(tmp[i])
            new_line = "\t".join(new_line_parts)
            o.write(f"{new_line}\n")

    analysis_dict["gc_bed"] = gc_bed
    return analysis_dict
