"""
Exon length correction of normalized target depth.

When a sample's DNA fragments are longer than those of its references, bins
inside long exons get relatively more reads than short exons and exon edges,
which long fragments overhang (and the reverse when they are shorter). GC
normalization does not see this. In one exome (median insert 347 bp,
references 255-309 bp) bins in the middle of long exons read +0.20 log2,
short exons -0.03, and half of the duplication calls fell in long exons.

Each sample's normalized depth is compared with the median of the reference
pool (run samples plus reference panel samples). The median log2 ratio of
every (exon length, distance to the exon edge) cell, fitted on autosomes, is
divided out, so all samples share the pool's exon length profile. A real CNV
covers a small part of any cell and barely moves its median.
"""
import logging
import warnings

import numpy as np
import pandas as pd

from modules.noise_filter import pool_columns
from modules.utils import autosome_mask

# Exon length classes (bp): (0, 100], (100, 150], ... , (2500, inf)
EXON_LENGTH_EDGES = np.array([0, 100, 150, 200, 250, 350, 500, 750, 1000, 1500, 2500, np.inf])
# Distance (bp) from the middle of a bin to the nearest edge of its exon
EDGE_DISTANCE_EDGES = np.array([0, 150, 300, 500, np.inf])
# Fewest autosomal bins a cell needs for its own median; smaller cells use
# the median of their exon length class
MIN_ROWS_PER_CELL = 200
# Fewest samples in the pool for a meaningful pool median
MIN_POOL_SAMPLES = 5


def exon_blocks(df):
    """
    Exon number of every row: consecutive rows of the same chromosome and
    name that touch (split bins of one target) share a number.

    :param df: Normalized depth table with chr, start, end and exon columns, in
        target order.
    :type df: pandas.DataFrame

    :returns: Exon number of every row.
    :rtype: numpy.ndarray
    """
    chromosomes = df["chr"].astype(str).to_numpy()
    names = df["exon"].astype(str).to_numpy()
    starts = df["start"].to_numpy()
    ends = df["end"].to_numpy()

    blocks = np.zeros(len(df), dtype=int)
    current = 0
    for i in range(1, len(df)):
        if chromosomes[i] != chromosomes[i - 1]:
            current += 1
        elif names[i] != names[i - 1]:
            current += 1
        elif starts[i] != ends[i - 1]:
            current += 1
        blocks[i] = current
    return blocks


def exon_context(df):
    """
    Length of the exon each row belongs to, and the distance from the middle
    of the row to the nearest edge of that exon.

    :param df: Normalized depth table with chr, start, end and exon columns, in
        target order.
    :type df: pandas.DataFrame

    :returns: (exon length, edge distance) per row, in bp.
    :rtype: tuple[numpy.ndarray, numpy.ndarray]
    """
    starts = df["start"].to_numpy(dtype=float)
    ends = df["end"].to_numpy(dtype=float)
    frame = pd.DataFrame({"block": exon_blocks(df), "start": starts, "end": ends})
    exon_start = frame.groupby("block")["start"].transform("min").to_numpy()
    exon_end = frame.groupby("block")["end"].transform("max").to_numpy()

    exon_length = exon_end - exon_start
    middle = (starts + ends) / 2
    edge_distance = np.minimum(middle - exon_start, exon_end - middle)
    context = (exon_length, edge_distance)
    return context


def context_classes(exon_length, edge_distance):
    """
    Exon length class and (exon length, edge distance) cell of every row.

    :param exon_length: Length of the exon of every row, in bp.
    :type exon_length: numpy.ndarray
    :param edge_distance: Distance from the middle of every row to its exon edge, in bp.
    :type edge_distance: numpy.ndarray

    :returns: (length class, cell) per row.
    :rtype: tuple[numpy.ndarray, numpy.ndarray]
    """
    # right=True gives the classes (a, b] of the edges above
    length_class = np.digitize(exon_length, EXON_LENGTH_EDGES[1:-1], right=True)
    distance_class = np.digitize(edge_distance, EDGE_DISTANCE_EDGES[1:-1], right=True)
    n_distance_classes = len(EDGE_DISTANCE_EDGES) - 1
    cell = length_class * n_distance_classes + distance_class
    classes = (length_class, cell)
    return classes


def class_medians(values, classes):
    """
    Median of ``values`` per class, for classes with at least MIN_ROWS_PER_CELL values.

    :param values: Values to summarize.
    :type values: numpy.ndarray
    :param classes: Class of every value.
    :type classes: numpy.ndarray

    :returns: Median per class, indexed by class.
    :rtype: pandas.Series
    """
    frame = pd.DataFrame({"class": classes, "value": values})
    stats = frame.groupby("class")["value"].agg(["median", "size"])
    stats = stats[stats["size"] >= MIN_ROWS_PER_CELL]
    medians = stats["median"]
    return medians


def exon_length_log2_correction(log2_ratio, length_class, cell, fit_rows):
    """
    Log2 correction of every row: the median log2 ratio of its cell (or of its
    exon length class when the cell is small) minus the overall median, so the
    sample's overall level does not change.

    :param log2_ratio: Log2 of the sample depth over the pool median, per row.
    :type log2_ratio: numpy.ndarray
    :param length_class: Exon length class of every row.
    :type length_class: numpy.ndarray
    :param cell: (exon length, edge distance) cell of every row.
    :type cell: numpy.ndarray
    :param fit_rows: Rows used to fit the correction (autosomal, finite ratio).
    :type fit_rows: numpy.ndarray

    :returns: Log2 correction per row (0 when nothing can be fitted).
    :rtype: numpy.ndarray
    """
    correction = np.zeros(len(log2_ratio))
    if fit_rows.sum() < MIN_ROWS_PER_CELL:
        return correction

    fit_values = log2_ratio[fit_rows]
    overall = np.median(fit_values)
    cell_medians = class_medians(fit_values, cell[fit_rows])
    length_medians = class_medians(fit_values, length_class[fit_rows])

    by_cell = pd.Series(cell).map(cell_medians).to_numpy(dtype=float)
    by_length = pd.Series(length_class).map(length_medians).to_numpy(dtype=float)
    correction = np.where(np.isfinite(by_cell), by_cell, by_length)
    correction = np.where(np.isfinite(correction), correction, overall)
    correction = correction - overall
    return correction


def correct_exon_length_bias(df):
    """
    Normalized depth table with the exon length bias of every sample divided out.

    Every ``*_normalized_final`` column (run and panel samples) is compared
    with the row median of all of them; see the module docstring. Pools with
    fewer than MIN_POOL_SAMPLES samples are returned unchanged.

    :param df: Normalized depth table with chr, start, end, exon and
        ``*_normalized_final`` columns, in target order.
    :type df: pandas.DataFrame

    :returns: Copy of ``df`` with corrected depth columns.
    :rtype: pandas.DataFrame
    """
    columns = pool_columns(df)
    if len(columns) < MIN_POOL_SAMPLES:
        msg = f" INFO: Exon length correction skipped: fewer than {MIN_POOL_SAMPLES} samples in the reference pool"
        logging.info(msg)
        return df

    exon_length, edge_distance = exon_context(df)
    length_class, cell = context_classes(exon_length, edge_distance)
    autosomal = np.asarray(autosome_mask(df["chr"]), dtype=bool)

    matrix = df[columns].to_numpy(dtype=float)
    # Rows without any depth give an all-NaN median: they get no correction
    with (
        np.errstate(invalid="ignore"),
        warnings.catch_warnings(),
    ):
        warnings.simplefilter("ignore", category=RuntimeWarning)
        pool_median = np.nanmedian(matrix, axis=1)

    corrected = df.copy()
    corrected.attrs.update(df.attrs)
    largest_correction = 0.0
    largest_sample = ""
    for index, column in enumerate(columns):
        depth = matrix[:, index]
        usable = np.isfinite(depth) & np.isfinite(pool_median)
        usable &= depth > 0
        usable &= pool_median > 0

        log2_ratio = np.full(len(depth), np.nan)
        log2_ratio[usable] = np.log2(depth[usable] / pool_median[usable])
        fit_rows = usable & autosomal

        correction = exon_length_log2_correction(log2_ratio, length_class, cell, fit_rows)
        corrected[column] = np.round(depth / np.power(2.0, correction), 6)

        sample_range = float(np.max(correction) - np.min(correction))
        if sample_range > largest_correction:
            largest_correction = sample_range
            largest_sample = column[: -len("_normalized_final")]

    n_samples = len(columns)
    msg = (
        f" INFO: Exon length correction applied to {n_samples} samples"
        f" (largest range {largest_correction:.3f} log2, {largest_sample})"
    )
    logging.info(msg)
    return corrected
