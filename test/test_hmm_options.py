"""Experimental HMM options: transition presets and leaving out low-mappability targets."""

import unittest

import numpy as np

from modules.hmmnb import TRANSITION_WEIGHTS, normalized_rows, preset_transitions
from modules.segment import targets_for_hmm


def target(start, mappability):
    """
    A target as load_observations_by_chr gives it (region text, log2 ratio).

    :param start: Start coordinate of the genomic interval.
    :type start: int
    :param mappability: Target mappability percentage supplied to the fixture.
    :type mappability: object

    :returns: A target as load_observations_by_chr gives it (region text, log2 ratio).
    :rtype: dict
    """
    region = f"chr22\t{start}\t{start + 100}\tGENE\t50.0\t{mappability}\t0.5"
    return {"region": region, "log2_ratio": "0.5"}


class TransitionPresetTests(unittest.TestCase):
    def test_presets(self):
        """
        Verify presets.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        standard, standard_start = preset_transitions("standard")
        conservative, conservative_start = preset_transitions("conservative")
        # Both are proper probability matrices
        np.testing.assert_allclose(standard.sum(axis=1), np.ones(5))
        np.testing.assert_allclose(conservative.sum(axis=1), np.ones(5))
        self.assertAlmostEqual(float(standard_start.sum()), 1.0)
        self.assertAlmostEqual(float(conservative_start.sum()), 1.0)
        np.testing.assert_allclose(standard, normalized_rows(TRANSITION_WEIGHTS))
        self.assertAlmostEqual(conservative[2, 2], 0.99)
        with self.assertRaises(ValueError):
            preset_transitions("legacy")


class LowMappabilityTargetTests(unittest.TestCase):
    def test_low_mappability_targets_are_left_out(self):
        """
        Verify low mappability targets are left out.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        targets = [target(100, 98.0), target(300, 33.3), target(500, 33.3), target(700, 97.0)]
        observations = ["a", "b", "c", "d"]
        kept_targets, kept_observations = targets_for_hmm(targets, observations, 50.0)
        self.assertEqual(kept_observations, ["a", "d"])
        self.assertEqual(kept_targets, [targets[0], targets[3]])

    def test_off_keeps_everything(self):
        """
        Verify off keeps everything.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        targets = [target(100, 98.0), target(300, 33.3)]
        observations = ["a", "b"]
        kept_targets, kept_observations = targets_for_hmm(targets, observations, 0.0)
        self.assertIs(kept_targets, targets)
        self.assertIs(kept_observations, observations)


if __name__ == "__main__":
    unittest.main()
