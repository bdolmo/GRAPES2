"""Readable segmentation reports: genes, copy numbers and probabilities."""

import io
import unittest

import numpy as np

from modules.segment_report import (
    copy_number_probabilities,
    report_target,
    target_genes,
    write_segment_reports,
)

# Posteriors of the five HMM states: mostly state 1, then state 2
LOSS_POSTERIORS = [0.01, 0.90, 0.08, 0.01, 0.0]
NEUTRAL_POSTERIORS = [0.0, 0.02, 0.96, 0.02, 0.0]


def region(chromosome, start, name, log2_ratio):
    """
    Ratio-file fields of a 100 bp target.

    :param chromosome: Chromosome name.
    :type chromosome: str
    :param start: Target start.
    :type start: int
    :param name: Target name.
    :type name: str
    :param log2_ratio: log2 ratio of the target.
    :type log2_ratio: float

    :returns: chr, start, end, name, GC, mappability and log2 ratio as text.
    :rtype: list[str]
    """
    fields = [chromosome, str(start), str(start + 100), name, "50.0", "100.0", str(log2_ratio)]
    return fields


class TargetGeneTests(unittest.TestCase):
    def test_names(self):
        """
        Verify gene symbols from pipeline, vendor and generic target names.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertEqual(target_genes("ENST00000432791.7_1_2_KANSL1"), ["KANSL1"])
        self.assertEqual(target_genes("NM_000138.5_3_4_FBN1"), ["FBN1"])
        self.assertEqual(target_genes("SRRM1/SRRM1-AS"), ["SRRM1", "SRRM1-AS"])
        self.assertEqual(target_genes("BRCA1_ex2"), ["BRCA1_ex2"])
        self.assertEqual(target_genes("ROI"), [])


class CopyNumberTests(unittest.TestCase):
    def test_diploid(self):
        """
        Verify that in diploid regions state n is copy number n.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        probabilities = copy_number_probabilities(LOSS_POSTERIORS, 2.0)
        np.testing.assert_allclose(probabilities, LOSS_POSTERIORS)

    def test_haploid(self):
        """
        Verify that in haploid regions the states stand for CN0, CN4, CN1, CN2 and CN3.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        probabilities = copy_number_probabilities(NEUTRAL_POSTERIORS, 1.0)
        # The neutral state (2) is one copy in a haploid region
        self.assertAlmostEqual(probabilities[1], 0.96)
        self.assertAlmostEqual(probabilities[4], 0.02)
        target = report_target(region("chrX", 5000000, "ROI", 0.0), 2, NEUTRAL_POSTERIORS, 1.0, "hg19")
        self.assertEqual(target["cn"], 1)
        self.assertEqual(target["call"], "NEUTRAL")

    def test_no_expected_copies(self):
        """
        Verify that targets without expected copies get no copy number.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        target = report_target(region("chrY", 3000000, "SRY", 0.0), 2, NEUTRAL_POSTERIORS, 0.0, "hg19")
        self.assertIsNone(target["cn"])
        self.assertEqual(target["call"], ".")


class ReportTests(unittest.TestCase):
    def test_segments_and_targets(self):
        """
        Verify that a loss between neutral targets gives three segments, with unique
        genes, the copy number and the mean posterior, and that every target points to
        its segment.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        targets = [
            report_target(region("chr1", 1000, "ENST1.1_0_1_GENEA", 0.0), 2, NEUTRAL_POSTERIORS, 2.0, "hg19"),
            report_target(region("chr1", 2000, "ENST2.1_0_1_GENEB", -1.0), 1, LOSS_POSTERIORS, 2.0, "hg19"),
            report_target(region("chr1", 3000, "ENST2.1_1_2_GENEB", -0.9), 1, LOSS_POSTERIORS, 2.0, "hg19"),
            report_target(region("chr1", 4000, "ROI", 0.1), 2, NEUTRAL_POSTERIORS, 2.0, "hg19"),
        ]
        segments_handle = io.StringIO()
        targets_handle = io.StringIO()
        n_segments = write_segment_reports(targets, segments_handle, targets_handle)
        self.assertEqual(n_segments, 3)

        segment_lines = segments_handle.getvalue().splitlines()
        self.assertTrue(segment_lines[0].startswith("#chr\tstart\tend\tsegment_id"))
        loss_fields = segment_lines[2].split("\t")
        self.assertEqual(loss_fields[:9], ["chr1", "2000", "3100", "2", "2", "GENEB", "2", "1", "DEL"])
        self.assertAlmostEqual(float(loss_fields[9]), -0.95)
        self.assertAlmostEqual(float(loss_fields[10]), 0.9)
        # p_cn1 of the loss segment
        self.assertAlmostEqual(float(loss_fields[13]), 0.9)
        self.assertEqual(segment_lines[3].split("\t")[5], ".")

        target_lines = targets_handle.getvalue().splitlines()
        self.assertEqual(len(target_lines), 5)
        segment_ids = []
        for line in target_lines[1:]:
            segment_ids.append(line.split("\t")[-1])
        self.assertEqual(segment_ids, ["1", "2", "2", "3"])


if __name__ == "__main__":
    unittest.main()
