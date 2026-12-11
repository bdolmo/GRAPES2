"""Experimental HMM options: transition presets and leaving out low-mappability targets."""

import unittest

import numpy as np

from modules.hmmnb import (
    TRANSITION_WEIGHTS,
    CustomHMM,
    normalized_rows,
    outlier_robust_emissions,
    persistent_transitions,
    preset_transitions,
)
from modules.segment import hmm_decoding_settings, targets_for_hmm

# Synthetic chromosome: 300 neutral targets, a 30-target deletion with one
# discordant target in the middle (it reads like 2 copies), 300 neutral targets.
# Most targets are neutral, as on a real chromosome, so the fitted dispersion
# is not inflated by the deletion.
NEUTRAL_TARGETS = 300
DELETION_TARGETS = 30
OUTLIER_INDEX = NEUTRAL_TARGETS + DELETION_TARGETS // 2
NEUTRAL_DEPTH = 1.0
DELETION_DEPTH = 0.5
OUTLIER_DEPTH = 0.95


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


def deletion_observations():
    """
    Observations of one sample on one chromosome with a deletion that holds one
    discordant target, in the obs_dict layout of calculate_positional_mean_variance.

    :returns: Chromosome-indexed target observations.
    :rtype: dict
    """
    depths = []
    for index in range(NEUTRAL_TARGETS):
        depths.append(NEUTRAL_DEPTH)
    for index in range(DELETION_TARGETS):
        depths.append(DELETION_DEPTH)
    depths[OUTLIER_INDEX] = OUTLIER_DEPTH
    for index in range(NEUTRAL_TARGETS):
        depths.append(NEUTRAL_DEPTH)

    regions = []
    for depth in depths:
        values = {
            "normalized_depth": depth,
            "bg_mean": 1.0,
            "bg_std": 0.1,
            "expected_cn": 2.0,
        }
        regions.append({"S1": values})
    observations = {"chr1": regions}
    return observations


def deletion_pieces(states):
    """
    Number of separate runs of the one-copy state (1) in a Viterbi path.

    :param states: Viterbi states, one per target.
    :type states: list[str]

    :returns: Number of runs of state 1.
    :rtype: int
    """
    pieces = 0
    previous = None
    for state in states:
        if state == "1":
            if previous != "1":
                pieces += 1
        previous = state
    return pieces


def decode_deletion(persistence, outlier_weight):
    """
    Viterbi path of the synthetic deletion, decoded as the segmentation stage
    does (maximum-likelihood dispersion first).

    :param persistence: Persistence of the gain and loss states, or None for the default.
    :type persistence: float or None
    :param outlier_weight: Weight of the outlier component.
    :type outlier_weight: float

    :returns: Viterbi states, one per target.
    :rtype: list[str]
    """
    transitions, start_prob = preset_transitions("standard", persistence)
    model = CustomHMM(deletion_observations(), "S1", "chr1", transitions=transitions,
                      start_prob=start_prob, outlier_weight=outlier_weight)
    model.fit_dispersion()
    states, scores = model.decode()
    return states


class PersistenceTests(unittest.TestCase):
    def test_default_is_the_transition_matrix(self):
        """
        Verify that without a persistence the matrix is exactly the standard one.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        transitions, start_prob = preset_transitions("standard", None)
        np.testing.assert_array_equal(transitions, normalized_rows(TRANSITION_WEIGHTS))

    def test_default_persistence_is_in_the_matrix(self):
        """
        Verify that gain and loss states of TRANSITION_WEIGHTS stay with 0.95, so a
        persistence of 0.95 changes nothing.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        standard = normalized_rows(TRANSITION_WEIGHTS)
        for state in (0, 1, 3, 4):
            self.assertAlmostEqual(standard[state, state], 0.95)
        np.testing.assert_allclose(persistent_transitions(standard, 0.95), standard)

    def test_rows_and_proportions(self):
        """
        Verify that gain and loss states stay with the persistence, leave in the same
        proportions as before, and that the neutral row is unchanged.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        standard = normalized_rows(TRANSITION_WEIGHTS)
        transitions = persistent_transitions(standard, 0.99)
        np.testing.assert_allclose(transitions.sum(axis=1), np.ones(5))
        np.testing.assert_array_equal(transitions[2], standard[2])
        for state in (0, 1, 3, 4):
            self.assertAlmostEqual(transitions[state, state], 0.99)
        # CN3 leaves to the neutral state and to CN4 in the ratio 0.45 : 0.05
        self.assertAlmostEqual(transitions[3, 2] / transitions[3, 4], 9.0)

    def test_invalid_persistence(self):
        """
        Verify that persistences outside (0, 1) are refused.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        standard = normalized_rows(TRANSITION_WEIGHTS)
        with self.assertRaises(ValueError):
            persistent_transitions(standard, 1.0)
        with self.assertRaises(ValueError):
            persistent_transitions(standard, 0.0)


class OutlierEmissionTests(unittest.TestCase):
    def test_off_returns_the_emissions(self):
        """
        Verify that a weight of 0 leaves the emissions unchanged.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        emissions = np.array([[-50.0, -3.0, -1.0, -6.0, -9.0]])
        np.testing.assert_array_equal(outlier_robust_emissions(emissions, 0.0), emissions)

    def test_penalty_is_capped(self):
        """
        Verify that no state is more than log(1 / w) below the best state, that the
        best state keeps its likelihood and that impossible states stay impossible.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        emissions = np.array([[-500.0, -40.0, -1.0, -3.0, -np.inf]])
        robust = outlier_robust_emissions(emissions, 0.01)
        best = robust[0, 2]
        self.assertAlmostEqual(best, -1.0, places=6)
        for state in (0, 1, 3):
            self.assertLessEqual(best - robust[0, state], np.log(100.0) + 1e-9)
        # A state close to the best one barely changes
        self.assertAlmostEqual(robust[0, 3], -3.0, delta=0.1)
        self.assertEqual(robust[0, 4], -np.inf)

    def test_invalid_weight(self):
        """
        Verify that weights outside [0, 1) are refused.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        emissions = np.zeros((1, 5))
        with self.assertRaises(ValueError):
            outlier_robust_emissions(emissions, 1.0)
        with self.assertRaises(ValueError):
            outlier_robust_emissions(emissions, -0.1)


class LongDeletionTests(unittest.TestCase):
    def test_persistence_of_1_2_1_splits_at_the_outlier(self):
        """
        Verify the behaviour up to 1.2.1 (persistence 0.5): one discordant target
        splits the deletion.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        states = decode_deletion(0.5, 0.0)
        self.assertEqual(deletion_pieces(states), 2)
        self.assertEqual(states[OUTLIER_INDEX], "2")

    def test_persistence_and_outlier_weight_keep_one_piece(self):
        """
        Verify that with both options the deletion is one piece and keeps its edges.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        states = decode_deletion(0.99, 0.01)
        self.assertEqual(deletion_pieces(states), 1)
        self.assertEqual(states[NEUTRAL_TARGETS - 1], "2")
        self.assertEqual(states[NEUTRAL_TARGETS], "1")
        self.assertEqual(states[NEUTRAL_TARGETS + DELETION_TARGETS - 1], "1")
        self.assertEqual(states[NEUTRAL_TARGETS + DELETION_TARGETS], "2")

    def test_settings_from_the_run(self):
        """
        Verify how the segmentation stage reads the two options.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        defaults = hmm_decoding_settings({"hmm_cnv_persistence": None, "hmm_outlier_weight": 0.0})
        self.assertEqual(defaults, {"persistence": None, "outlier_weight": 0.0})
        settings = hmm_decoding_settings({"hmm_cnv_persistence": "0.95", "hmm_outlier_weight": 0.01})
        self.assertEqual(settings, {"persistence": 0.95, "outlier_weight": 0.01})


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
