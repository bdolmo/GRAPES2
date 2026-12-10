#!/usr/bin/env python3

import logging
import os
from pathlib import Path

import numpy as np
import pybedtools

from modules.gc_content import annotation_is_current



def compute_target_mappability(gc_bed, mappability_bedgraph, map_bed):
    """
    Append the mean mappability (%) of each target to ``gc_bed``.

    Only coordinates and a row index go through bedtools: bedtools truncates
    records at ~1000 characters, and long target names (e.g. Agilent
    transcript lists) used to corrupt the GC field and split targets across
    several rows. Output keeps the input order and every target (0 when the
    target has no mappability data).

    :param gc_bed: Input or output BED carrying the annotation named by the parameter.
    :type gc_bed: str or pathlib.Path
    :param mappability_bedgraph: Mappability intervals or compressed uniquely mappable
        blocks.
    :type mappability_bedgraph: str or pathlib.Path
    :param map_bed: Input or output BED carrying the annotation named by the parameter.
    :type map_bed: str or pathlib.Path

    :returns: Append the mean mappability (%) of each target to ``gc_bed``.
    :rtype: str or pathlib.Path
    """
    with open(gc_bed) as handle:
        rows = []
        for line in handle:
            if line.strip():
                rows.append(line.rstrip("\n").split("\t"))

    coordinate_lines = []
    for i, r in enumerate(rows):
        coordinate_lines.append(f"{r[0]}\t{r[1]}\t{r[2]}\t{i}\n")
    coords = "".join(coordinate_lines)
    targets = pybedtools.BedTool(coords, from_string=True)
    overlaps = pybedtools.BedTool(mappability_bedgraph).intersect(targets, wo=True, stream=True)

    mappability = np.zeros(len(rows))
    for interval in overlaps:
        fields = interval.fields
        # bedgraph (chr, start, end, value) + target (chr, start, end, idx) + overlap
        idx = int(fields[7])
        size = int(fields[6]) - int(fields[5])
        if size > 0:
            mappability[idx] += float(fields[3]) * int(fields[8]) / size * 100

    with open(map_bed, "w") as out:
        for row, value in zip(rows, mappability):
            annotation = "\t".join(row[:5])
            out.write(f"{annotation}\t{min(value, 100.0)}\n")
    return map_bed


def annotate_mappability(analysis_dict, ann_dict):
    """
    Add mean mappability to the GC-annotated targets (reused when still current) and
    record the file as analysis_dict["map_bed"] and ["ready_bed"].

    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict
    :param ann_dict: Genome annotation paths, including relevant exclusion or mappability
        resources.
    :type ann_dict: dict[str, str]

    :returns: Add mean mappability to the GC-annotated targets (reused when still current)
        and record the file as analysis_dict["map_bed"] and ["ready_bed"].
    :rtype: dict
    """

    msg = " INFO: Extracting mappability"
    logging.info(msg)

    gc_bed = analysis_dict["gc_bed"]

    map_bed_name = os.path.basename(gc_bed).replace(".gc.bed", ".map.bed")
    map_bed = str(Path(analysis_dict["output_dir"]) / map_bed_name)

    # The key includes the GC column, so files from older versions with
    # truncated names / corrupted GC fail this check and are rebuilt.
    if not annotation_is_current(map_bed, gc_bed, key_columns=5):
        compute_target_mappability(gc_bed, ann_dict["mappability"], map_bed)
    else:
        msg = " INFO: Skipping mappability extraction"
        logging.info(msg)

    analysis_dict["map_bed"] = map_bed
    analysis_dict["ready_bed"] = map_bed

    return analysis_dict
