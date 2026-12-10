"""Default HMM transitions: proper probabilities and graded gains."""

import unittest

import numpy as np

from modules.hmmnb import START_WEIGHTS, TRANSITION_WEIGHTS, normalized_rows


class HmmTransitionTests(unittest.TestCase):
    def test_rows_are_probabilities(self):
        """
        Verify rows are probabilities.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        transitions = normalized_rows(TRANSITION_WEIGHTS)
        np.testing.assert_allclose(transitions.sum(axis=1), np.ones(5))
        self.assertAlmostEqual(float(normalized_rows(START_WEIGHTS).sum()), 1.0)
        # The odds between the neutral state's transitions are kept
        self.assertAlmostEqual(transitions[2, 2] / transitions[2, 3], 0.99 / 0.025)

    def test_gains_step_between_states_3_and_4_only(self):
        """
        Verify gains step between states 3 and 4 only.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        transitions = normalized_rows(TRANSITION_WEIGHTS)
        self.assertGreater(transitions[3, 4], 0)
        self.assertGreater(transitions[4, 3], 0)
        # States 0 and 1 are CN0 and CN4 in haploid regions: no direct step
        self.assertEqual(transitions[0, 1], 0)
        self.assertEqual(transitions[1, 0], 0)


if __name__ == "__main__":
    unittest.main()
