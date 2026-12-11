import os
import tempfile
import unittest
from types import SimpleNamespace

import numpy as np
import pandas as pd

from modules.hmmnb import CustomHMM, calculate_positional_mean_variance
from modules.segment import load_observations_by_chr, merge_segments


def _observation(depth, start, std=0.10, sample="sample"):
    return {
        sample: {
            "normalized_depth": depth,
            "bg_mean": 1.0,
            "bg_std": std,
            "coordinate": f"chr1:{start}-{start + 50}",
            "target_key": ("chr1", start, start + 50),
            "start": start,
            "end": start + 50,
            "is_offtarget": False,
        }
    }


class HmmTransitionTestCase(unittest.TestCase):
    def test_default_probabilities_are_valid_and_persistent(self):
        observations = {
            "chr1": [_observation(1.0, 100), _observation(1.0, 200)]
        }
        model = CustomHMM(observations, "sample", "chr1")

        np.testing.assert_allclose(model.transitions.sum(axis=1), 1.0)
        self.assertAlmostEqual(model.start_probabilities.sum(), 1.0)
        self.assertAlmostEqual(model.transitions[2, 2], 0.99)
        for state in (0, 1, 3, 4):
            self.assertAlmostEqual(model.transitions[state, state], 0.80)
            self.assertAlmostEqual(model.transitions[state, 2], 0.20)

    def test_large_capture_gap_resets_hmm_continuity(self):
        observations = {
            "chr1": [
                _observation(0.5, 100),
                _observation(0.5, 200),
                _observation(0.5, 2_000_300),
            ]
        }
        model = CustomHMM(
            observations,
            "sample",
            "chr1",
            max_target_gap=1_000_000,
        )

        np.testing.assert_allclose(model.transition_matrices[0], model.transitions)
        expected_reset = np.repeat(
            model.start_probabilities[np.newaxis, :], 5, axis=0
        )
        np.testing.assert_allclose(model.transition_matrices[1], expected_reset)

    def test_short_mild_wave_stays_diploid_but_true_events_are_retained(self):
        mild_depths = [1.0] * 5 + [0.62, 0.62] + [1.0] * 5
        deletion_depths = [1.0] * 5 + [0.50, 0.50] + [1.0] * 5
        duplication_depths = [1.0] * 5 + [1.50, 1.50] + [1.0] * 5

        def decode(depths):
            rows = [
                _observation(depth, 100 + index * 100)
                for index, depth in enumerate(depths)
            ]
            return CustomHMM({"chr1": rows}, "sample", "chr1").decode()[0]

        self.assertEqual(set(decode(mild_depths)), {"2"})
        self.assertEqual(decode(deletion_depths)[5:7], ["1", "1"])
        self.assertEqual(decode(duplication_depths)[5:7], ["3", "3"])

    def test_unstable_target_has_weaker_abnormal_emission_evidence(self):
        observations = {
            "chr1": [
                _observation(0.62, 100, std=0.10),
                _observation(0.62, 200, std=0.40),
            ]
        }
        model = CustomHMM(observations, "sample", "chr1")
        log_likelihoods = model.log_likelihoods
        stable_log_odds = log_likelihoods[0, 1] - log_likelihoods[0, 2]
        unstable_log_odds = log_likelihoods[1, 1] - log_likelihoods[1, 2]
        self.assertGreater(stable_log_odds, unstable_log_odds)


class HmmTargetHandlingTestCase(unittest.TestCase):
    def test_duplicate_coordinates_are_collapsed_in_ratios_and_depths(self):
        with tempfile.TemporaryDirectory() as output_dir:
            ratio_path = os.path.join(output_dir, "sample.ratios.bed")
            with open(ratio_path, "w", encoding="utf-8") as handle:
                handle.write("chr\tstart\tend\texon\tgc\tmap\tsample_ratio\n")
                handle.write("chr1\t100\t200\tTX1;GENE\t40\t90\t-1.0\n")
                handle.write("chr1\t100\t200\tTX2;GENE\t60\t100\t-0.8\n")
                handle.write("chr1\t300\t400\tTX3;GENE\t50\t100\t0.0\n")

            ratio_observations = load_observations_by_chr(ratio_path)
            self.assertEqual(len(ratio_observations["chr1"]), 2)
            first = ratio_observations["chr1"][0]
            self.assertEqual(first["source_region_count"], 2)
            self.assertAlmostEqual(first["log2_ratio"], -0.9)
            self.assertIn("TX1;GENE|TX2;GENE", first["region"])

            normalized_path = os.path.join(output_dir, "normalized.bed")
            pd.DataFrame(
                {
                    "chr": ["chr1", "chr1", "chr1"],
                    "start": [100, 100, 300],
                    "end": [200, 200, 400],
                    "exon": ["TX1;GENE", "TX2;GENE", "TX3;GENE"],
                    "sample_normalized_final": [0.50, 0.70, 1.00],
                    "ref1_normalized_final": [1.00, 1.00, 1.00],
                    "ref2_normalized_final": [1.10, 1.10, 0.90],
                }
            ).to_csv(normalized_path, sep="\t", index=False)
            sample = SimpleNamespace(
                name="sample",
                references=[("ref1", 0.95), ("ref2", 0.94)],
            )
            depth_observations = calculate_positional_mean_variance(
                [sample],
                {"normalized_depth": normalized_path, "offtarget": False},
            )
            self.assertEqual(len(depth_observations["chr1"]), 2)
            first_depth = depth_observations["chr1"][0]["sample"]
            self.assertEqual(first_depth["target_key"], ("chr1", 100, 200))
            self.assertAlmostEqual(first_depth["normalized_depth"], 0.60)

    def test_segments_do_not_merge_across_large_unobserved_gap(self):
        rows = [
            {
                "chr": "chr1",
                "start": "100",
                "end": "200",
                "region": "GENE1",
                "log2_ratio": "-1.0",
                "state": "1",
                "hmm_posterior": 0.95,
            },
            {
                "chr": "chr1",
                "start": "2000300",
                "end": "2000400",
                "region": "GENE2",
                "log2_ratio": "-1.0",
                "state": "1",
                "hmm_posterior": 0.95,
            },
        ]
        self.assertEqual(len(merge_segments(rows, max_target_gap=1_000_000)), 2)
        self.assertEqual(len(merge_segments(rows, max_target_gap=None)), 1)


if __name__ == "__main__":
    unittest.main()
