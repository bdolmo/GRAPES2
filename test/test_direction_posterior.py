"""QUAL of multi-exon calls from the HMM probability of a change in the call's direction."""

import json
import os
import tempfile
import unittest

from modules.call import direction_posterior, read_target_posteriors
from modules.call_quality import call_quality


# Posterior vectors over the states CN0..CN4 of a diploid region
TARGET_ROWS = [
    # The HMM hesitates between CN3 and CN4: the gain is sure
    ("chr1", 100, 200, [0.0, 0.0, 0.02, 0.49, 0.49]),
    ("chr1", 300, 400, [0.0, 0.0, 0.04, 0.48, 0.48]),
    # Outside the call
    ("chr1", 900, 1000, [0.0, 0.0, 1.0, 0.0, 0.0]),
    ("chr2", 100, 200, [0.3, 0.6, 0.1, 0.0, 0.0]),
]


def write_extended_segment_file(path):
    """
    An extended segment file: the target fields, then the posterior vector last.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: None.
    :rtype: None
    """
    with open(path, "w", encoding="utf-8") as handle:
        for chromosome, start, end, posterior in TARGET_ROWS:
            vector = json.dumps(posterior, separators=(",", ":"))
            handle.write(f"{chromosome}\t{start}\t{end}\tGENE\t50.0\t100.0\t0.5\t3\t0.49\t3\t{vector}\n")


class DirectionPosteriorTests(unittest.TestCase):
    def test_gain_and_loss_probabilities(self):
        """
        Verify gain and loss probabilities.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as folder:
            extended_file = os.path.join(folder, "sample.extended.segment.bed")
            write_extended_segment_file(extended_file)
            targets = read_target_posteriors(extended_file)

        gain = direction_posterior(targets, "chr1", 100, 400, "DUP", 2)
        self.assertAlmostEqual(gain, 0.97)
        loss = direction_posterior(targets, "chr2", 100, 200, "DEL", 2)
        self.assertAlmostEqual(loss, 0.9)
        self.assertIsNone(direction_posterior(targets, "chr1", 500, 800, "DUP", 2))
        self.assertIsNone(direction_posterior(targets, "chr3", 100, 200, "DUP", 2))
        self.assertEqual(read_target_posteriors(None), {})

    def test_quality_of_multi_exon_calls(self):
        # The assigned state (CN3) has posterior 0.49: QUAL 3 on its own
        """
        Verify quality of multi exon calls.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        assigned_only = {"SVTYPE": "DUP", "HMM_POSTERIOR": "0.49"}
        self.assertEqual(call_quality(assigned_only), 3)
        # P(any gain) = 0.97 gives QUAL 15
        with_direction = {"SVTYPE": "DUP", "HMM_POSTERIOR": "0.49", "CN_POSTERIOR": "0.97"}
        self.assertEqual(call_quality(with_direction), 15)


if __name__ == "__main__":
    unittest.main()
