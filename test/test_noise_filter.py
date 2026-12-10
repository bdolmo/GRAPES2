import os
import tempfile
import unittest

import numpy as np
import pandas as pd

from modules import call, noise_filter


def _pool(n_samples=8, noisy_row=1, seed=0):
    """
    Build or evaluate the pool fixture for the regression case.

    :param n_samples: Number of sample columns in the synthetic cohort. Defaults to ``8``.
    :type n_samples: int
    :param noisy_row: Include a noisy target in the generated depth fixture. Defaults to
        ``1``.
    :type noisy_row: bool
    :param seed: Random seed making sampling or model fitting reproducible. Defaults to
        ``0``.
    :type seed: int

    :returns: Constructed or evaluate the pool fixture for the regression case.
    :rtype: tuple[pandas.DataFrame, dict]
    """
    rng = np.random.default_rng(seed)
    df = pd.DataFrame({"chr": ["chr1"] * 4 + ["chrX"], "start": range(0, 500, 100),
                       "end": range(50, 550, 100), "exon": [f"T{i}" for i in range(5)]})
    sexes = {}
    for i in range(n_samples):
        name = f"S{i}"
        sexes[name] = "Male" if i % 2 else "Female"
        values = 1.0 + rng.normal(0, 0.03, 5)
        values[noisy_row] = rng.uniform(0.2, 2.0)
        values[4] *= 0.5 if sexes[name] == "Male" else 1.0   # chrX copy level
        df[f"{name}_normalized_final"] = values
    return df, sexes


class NoiseFilterTests(unittest.TestCase):
    def test_noisy_rows_removed_and_chrX_sex_difference_is_not_noise(self):
        """
        Verify noisy rows removed and chrX sex difference is not noise.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, sexes = _pool()
        kept, removed = noise_filter.drop_noisy_rows(df, sexes, max_cv=0.25)
        self.assertEqual(list(removed["exon"]), ["T1"])
        self.assertIn("T4", list(kept["exon"]))   # male 0.5 vs female 1.0 is not noise

    def test_small_pool_is_not_judged(self):
        """
        Verify small pool is not judged.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, sexes = _pool(n_samples=3)
        kept, removed = noise_filter.drop_noisy_rows(df, sexes, max_cv=0.25)
        self.assertEqual((len(kept), len(removed)), (5, 0))

    def test_disabled(self):
        """
        Verify disabled.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, sexes = _pool()
        kept, _ = noise_filter.drop_noisy_rows(df, sexes, max_cv=None)
        self.assertEqual(len(kept), 5)


class SegmentGcTests(unittest.TestCase):
    def test_long_target_names_do_not_corrupt_gc(self):
        """
        Verify long target names do not corrupt gc.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        long_name = ",".join(f"ref|NM_{i:09d}" for i in range(120))
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "r.bed")
            with open(path, "w") as handle:
                handle.write(f"chr1\t100\t220\t{long_name}\t40.83\t100\t-1.0\n")
                handle.write("chr1\t300\t400\tB\t60.0\t50\t-0.9\n")
                handle.write("chr2\t100\t220\tC\t10.0\t10\t0.0\n")
            self.assertEqual(call.get_gc_map_from_segment("chr1", 150, 350, path), (50.415, 75.0))
            gc, mapv = call.get_gc_map_from_segment("chr3", 0, 10, path)
        self.assertTrue(np.isnan(gc) and np.isnan(mapv))


if __name__ == "__main__":
    unittest.main()
