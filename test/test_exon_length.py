"""Exon length correction of normalized target depth (modules.exon_length)."""
import unittest

import numpy as np
import pandas as pd

from modules.exon_length import correct_exon_length_bias, exon_context

# Synthetic exome: many short exons and some long exons split into 250 bp bins
N_SHORT_EXONS = 3000
N_LONG_EXONS = 300
LONG_EXON_BINS = 8
N_SAMPLES = 8
NOISE_SD = 0.05
# log2 excess of the biased sample in the middle of long exons
LONG_EXON_BIAS = 0.25


def synthetic_targets():
    """
    Target rows of a synthetic exome on chr1: 150 bp exons, then long exons
    split into touching 250 bp bins that share their exon name.

    :returns: Table with chr, start, end and exon columns, and whether each row
        lies in the middle of a long exon.
    :rtype: tuple[pandas.DataFrame, numpy.ndarray]
    """
    chromosomes = []
    starts = []
    ends = []
    names = []
    interior = []
    interior_bins = range(2, LONG_EXON_BINS - 2)
    position = 1000
    for k in range(N_SHORT_EXONS):
        chromosomes.append("chr1")
        starts.append(position)
        ends.append(position + 150)
        names.append(f"SHORT{k}")
        interior.append(False)
        position += 1000
    for k in range(N_LONG_EXONS):
        for b in range(LONG_EXON_BINS):
            chromosomes.append("chr1")
            starts.append(position)
            ends.append(position + 250)
            names.append(f"LONG{k}")
            # Bins whose middle is more than 500 bp from both exon edges
            if b in interior_bins:
                interior.append(True)
            else:
                interior.append(False)
            position += 250
        position += 1000
    targets = pd.DataFrame({"chr": chromosomes, "start": starts, "end": ends, "exon": names})
    synthetic = (targets, np.array(interior))
    return synthetic


def synthetic_pool(gain_rows=None):
    """
    Normalized depth of N_SAMPLES samples; S0 reads LONG_EXON_BIAS higher in
    the middle of long exons, and has a single-copy gain in ``gain_rows``.

    :param gain_rows: Rows where S0 carries a gain (log2 +0.585). Defaults to ``None``.
    :type gain_rows: numpy.ndarray or None

    :returns: Normalized depth table and the interior-of-long-exon row mask.
    :rtype: tuple[pandas.DataFrame, numpy.ndarray]
    """
    rng = np.random.default_rng(0)
    df, interior = synthetic_targets()
    for i in range(N_SAMPLES):
        log2_depth = rng.normal(0, NOISE_SD, len(df))
        if i == 0:
            log2_depth[interior] += LONG_EXON_BIAS
            if gain_rows is not None:
                log2_depth[gain_rows] += np.log2(1.5)
        df[f"S{i}_normalized_final"] = np.power(2.0, log2_depth)
    pool = (df, interior)
    return pool


def median_log2_ratio(df, column, rows):
    """
    Median log2 of ``column`` over the median of the other samples, on ``rows``.

    :param df: Normalized depth table.
    :type df: pandas.DataFrame
    :param column: Depth column of the sample.
    :type column: str
    :param rows: Rows to summarize.
    :type rows: numpy.ndarray

    :returns: Median log2 ratio.
    :rtype: float
    """
    others = []
    for i in range(1, N_SAMPLES):
        others.append(f"S{i}_normalized_final")
    reference = df[others].median(axis=1).to_numpy()
    log2_ratio = np.log2(df[column].to_numpy() / reference)
    result = float(np.median(log2_ratio[rows]))
    return result


class ExonLengthCorrectionTests(unittest.TestCase):
    def test_exon_context_joins_split_bins(self):
        """
        Verify touching bins with one name form one exon, and edge distances.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df = pd.DataFrame({
            "chr": ["chr1", "chr1", "chr1", "chr1"],
            "start": [100, 350, 600, 2000],
            "end": [350, 600, 850, 2150],
            "exon": ["A", "A", "A", "B"],
        })
        exon_length, edge_distance = exon_context(df)
        self.assertEqual(list(exon_length), [750, 750, 750, 150])
        self.assertEqual(list(edge_distance), [125, 375, 125, 75])

    def test_long_exon_bias_is_removed(self):
        """
        Verify the biased sample's long-exon excess disappears.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, interior = synthetic_pool()
        before = median_log2_ratio(df, "S0_normalized_final", interior)
        corrected = correct_exon_length_bias(df)
        after = median_log2_ratio(corrected, "S0_normalized_final", interior)
        self.assertGreater(before, 0.2)
        self.assertLess(abs(after), 0.03)

    def test_real_gain_on_short_exons_is_kept(self):
        """
        Verify a gain over 40 short exons keeps its log2 ratio.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        gain_rows = np.zeros(N_SHORT_EXONS + N_LONG_EXONS * LONG_EXON_BINS, dtype=bool)
        gain_rows[1000:1040] = True
        df, interior = synthetic_pool(gain_rows)
        corrected = correct_exon_length_bias(df)
        after = median_log2_ratio(corrected, "S0_normalized_final", gain_rows)
        self.assertGreater(after, 0.5)

    def test_unbiased_samples_barely_change(self):
        """
        Verify samples without bias are left almost unchanged.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, interior = synthetic_pool()
        corrected = correct_exon_length_bias(df)
        change = np.log2(corrected["S3_normalized_final"] / df["S3_normalized_final"])
        self.assertLess(float(np.max(np.abs(change))), 0.05)

    def test_small_pool_is_unchanged(self):
        """
        Verify pools with fewer than 5 samples are returned unchanged.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, interior = synthetic_pool()
        small = df[["chr", "start", "end", "exon", "S0_normalized_final", "S1_normalized_final"]]
        corrected = correct_exon_length_bias(small)
        self.assertTrue(corrected.equals(small))


if __name__ == "__main__":
    unittest.main()
