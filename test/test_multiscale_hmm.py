"""Experimental multiscale HMM (--segmentation multiscale)."""

import unittest

import numpy as np

from modules.hmmnb import (
    MULTISCALE_PERSISTENCE,
    NEUTRAL_STATE,
    START_WEIGHTS,
    TRANSITION_WEIGHTS,
    CustomHMM,
    MultiscaleHMM,
    multiscale_model,
    normalized_rows,
)

N_TARGETS = 120
DELETION_START = 40
DELETION_END = 80


def toy_observations():
    """
    One sample on one chromosome: depth 1 with a 40-target heterozygous deletion.

    :returns: One sample on one chromosome: depth 1 with a 40-target heterozygous deletion.
    :rtype: dict
    """
    regions = []
    for i in range(N_TARGETS):
        depth = 1.0
        if DELETION_START <= i < DELETION_END:
            depth = 0.5
        regions.append({
            "S": {
                "normalized_depth": depth,
                "bg_mean": 1.0,
                "bg_std": 0.1,
                "coordinate": f"chr1:{1000 + i * 100}-{1100 + i * 100}",
                "is_offtarget": False,
            }
        })
    return {"chr1": regions}


class MultiscaleModelTests(unittest.TestCase):
    def test_expanded_model_is_a_proper_markov_chain(self):
        """
        Verify expanded model is a proper markov chain.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        substate_base, transitions, start = multiscale_model(
            normalized_rows(TRANSITION_WEIGHTS), normalized_rows(START_WEIGHTS), MULTISCALE_PERSISTENCE
        )
        n_scales = len(MULTISCALE_PERSISTENCE)
        # One neutral state, one sub-state per scale for the other four
        self.assertEqual(len(substate_base), 1 + 4 * n_scales)
        self.assertEqual(int(np.sum(substate_base == NEUTRAL_STATE)), 1)
        np.testing.assert_allclose(transitions.sum(axis=1), np.ones(len(substate_base)))
        self.assertAlmostEqual(float(start.sum()), 1.0)
        # Each CNV sub-state stays with its own persistence
        cn1_states = np.flatnonzero(substate_base == 1)
        for scale, index in enumerate(cn1_states):
            self.assertAlmostEqual(transitions[index, index], MULTISCALE_PERSISTENCE[scale])

    def test_results_are_given_per_base_state(self):
        """
        Verify results are given per base state.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        observations = toy_observations()
        model = MultiscaleHMM(observations, "S", "chr1")
        posteriors = model.posterior_decoding()
        states, scores = model.decode()

        self.assertEqual(posteriors.shape, (N_TARGETS, 5))
        np.testing.assert_allclose(posteriors.sum(axis=1), np.ones(N_TARGETS), atol=1e-6)
        self.assertEqual(scores.shape, (N_TARGETS, 5))
        for state in states:
            self.assertIn(state, ("0", "1", "2", "3", "4"))
        # The deletion is called CN1 by both HMMs
        standard_states, _ = CustomHMM(observations, "S", "chr1").decode()
        self.assertEqual(states[DELETION_START + 20], "1")
        self.assertEqual(standard_states[DELETION_START + 20], "1")
        self.assertEqual(states[10], "2")


if __name__ == "__main__":
    unittest.main()
