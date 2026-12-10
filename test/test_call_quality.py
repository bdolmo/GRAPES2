"""QUAL of the CNV calls (modules/call_quality.py)."""

import unittest

from modules.call_quality import (
    MAX_QUALITY,
    call_quality,
    is_low_quality,
    phred_quality,
    single_exon_probability,
)


class PhredQualityTest(unittest.TestCase):
    def test_probabilities_to_phred(self):
        """
        Verify probabilities to phred.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertEqual(phred_quality(0.9), 10)
        self.assertEqual(phred_quality(0.99), 20)
        self.assertEqual(phred_quality(0.5), 3)
        self.assertEqual(phred_quality(0.0), 0)

    def test_certainty_is_capped(self):
        """
        Verify certainty is capped.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertEqual(phred_quality(1.0), MAX_QUALITY)
        self.assertEqual(phred_quality(1 - 1e-200), MAX_QUALITY)

    def test_missing_values_have_no_quality(self):
        """
        Verify missing values have no quality.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertIsNone(phred_quality(None))
        self.assertIsNone(phred_quality("."))
        self.assertIsNone(phred_quality(float("nan")))


class SingleExonProbabilityTest(unittest.TestCase):
    def test_deletion_that_fits_one_copy_lost_is_confident(self):
        # A shift of -0.9 log2 with a quiet target (SD 0.1): one copy lost
        """
        Verify deletion that fits one copy lost is confident.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        probability = single_exon_probability(-9.0, 0.1, 10, "DEL")
        self.assertGreater(probability, 0.99)

    def test_small_shift_of_a_noisy_target_is_not_confident(self):
        # A shift of -0.45 log2 with a noisy target (SD 0.15): half-way to one copy lost
        """
        Verify small shift of a noisy target is not confident.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        probability = single_exon_probability(-3.0, 0.15, 10, "DEL")
        self.assertLess(probability, 0.9)

    def test_duplication(self):
        # A shift of +0.55 log2 (three copies predict +0.58)
        """
        Verify duplication.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        probability = single_exon_probability(5.5, 0.1, 10, "DUP")
        self.assertGreater(probability, 0.9)

    def test_fewer_references_give_less_confidence(self):
        """
        Verify fewer references give less confidence.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        many = single_exon_probability(-4.0, 0.15, 20, "DEL")
        few = single_exon_probability(-4.0, 0.15, 3, "DEL")
        self.assertLess(few, many)

    def test_missing_values(self):
        """
        Verify missing values.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertIsNone(single_exon_probability(".", 0.1, 10, "DEL"))
        self.assertIsNone(single_exon_probability(-5.0, 0.0, 10, "DEL"))
        self.assertIsNone(single_exon_probability(-5.0, 0.1, 10, "INV"))


class CallQualityTest(unittest.TestCase):
    def test_multi_exon_call_uses_the_hmm_posterior(self):
        """
        Verify multi exon call uses the hmm posterior.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        info = {"SVTYPE": "DEL", "NREGIONS": "5", "HMM_POSTERIOR": "0.99"}
        self.assertEqual(call_quality(info), 20)

    def test_single_exon_call_uses_the_target_test(self):
        # The HMM posterior of a single exon is ignored: the target test decides
        """
        Verify single exon call uses the target test.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        info = {"SVTYPE": "DEL", "NREGIONS": "1", "HMM_POSTERIOR": "0.3",
                "TARGET_Z": "-9.0", "TARGET_SD": "0.1", "TARGET_REFS": "10",
                "EXPECTED_CN": "2"}
        self.assertGreaterEqual(call_quality(info), 20)

    def test_record_without_a_model_has_no_quality(self):
        """
        Verify record without a model has no quality.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        info = {"SVTYPE": "DEL", "PE": "10"}
        self.assertIsNone(call_quality(info))

    def test_low_quality(self):
        """
        Verify low quality.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertTrue(is_low_quality(9))
        self.assertFalse(is_low_quality(10))
        self.assertFalse(is_low_quality(None))


if __name__ == "__main__":
    unittest.main()
