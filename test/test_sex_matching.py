import unittest

import numpy as np
import pandas as pd

from modules.ratio import sex_matched_reference_matrix
from modules.reference_panel import chrX_dispersion_by_sex, compute_target_stats, sex_adjusted_matrix, NORM_PREFIX


def _df(columns):
    """
    Build or evaluate the df fixture for the regression case.

    :param columns: Column names to select, in output order.
    :type columns: sequence[str]

    :returns: Constructed or evaluate the df fixture for the regression case.
    :rtype: pandas.DataFrame
    """
    df = pd.DataFrame({"chr": ["chr1", "chrX", "chrY"]})
    for name, values in columns.items():
        df[f"{name}_normalized_final"] = values
    return df


class SameSexReferenceTests(unittest.TestCase):
    def test_uses_only_same_sex_refs_when_enough(self):
        """
        Verify uses only same sex refs when enough.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        cols = {"M1": [1, 0.5, 0.5], "M2": [1, 0.52, 0.5], "M3": [1, 0.48, 0.5], "F1": [1, 1.0, 0.0]}
        df = _df(cols)
        sexes = {"M1": "Male", "M2": "Male", "M3": "Male", "F1": "Female"}
        m = sex_matched_reference_matrix(df, list(df.columns[1:]), "Male", sexes)
        np.testing.assert_allclose(m[1, :3], [0.5, 0.52, 0.48])  # unscaled
        self.assertTrue(np.isnan(m[1, 3]))                        # female dropped on X
        self.assertTrue(np.isnan(m[2, 3]))                        # and on Y
        np.testing.assert_allclose(m[0], [1, 1, 1, 1])            # autosome untouched

    def test_falls_back_to_scaling(self):
        """
        Verify falls back to scaling.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        cols = {"M1": [1, 0.5, 0.5], "F1": [1, 1.0, 0.0], "F2": [1, 1.0, 0.0], "U1": [1, 0.8, 0.2]}
        df = _df(cols)
        sexes = {"M1": "Male", "F1": "Female", "F2": "Female", "U1": "Undefined"}
        m = sex_matched_reference_matrix(df, list(df.columns[1:]), "Male", sexes)
        np.testing.assert_allclose(m[1, :3], [0.5, 0.5, 0.5])     # females x0.5
        self.assertTrue(np.isnan(m[1, 3]))                        # undefined never on X

    def test_female_chrY_has_no_reference(self):
        """
        Verify female chrY has no reference.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        cols = {"M1": [1, 0.5, 0.5], "F1": [1, 1.0, 0.0], "F2": [1, 1.0, 0.01], "F3": [1, 1.0, 0.0]}
        df = _df(cols)
        sexes = {"M1": "Male", "F1": "Female", "F2": "Female", "F3": "Female"}
        m = sex_matched_reference_matrix(df, list(df.columns[1:]), "Female", sexes)
        self.assertTrue(np.isnan(m[2]).all())
        np.testing.assert_allclose(m[1, 1:], [1.0, 1.0, 1.0])

    def test_undefined_sample_untouched(self):
        """
        Verify undefined sample untouched.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df = _df({"M1": [1, 0.5, 0.5], "F1": [1, 1.0, 0.0]})
        m = sex_matched_reference_matrix(df, list(df.columns[1:]), "Undefined", {"M1": "Male", "F1": "Female"})
        np.testing.assert_allclose(m, df.iloc[:, 1:].to_numpy())


class PerSexDispersionTests(unittest.TestCase):
    def test_imperfect_two_to_one_ratio_does_not_inflate_cv(self):
        """
        Verify imperfect two to one ratio does not inflate cv.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        rng = np.random.default_rng(0)
        n = 4
        males = [f"M{i}" for i in range(n)]
        females = [f"F{i}" for i in range(n)]
        table = pd.DataFrame({"chr": ["chr1", "chrX"]})
        for s in males:   # male chrX at 0.6 rather than 0.5 on this target
            table[f"{NORM_PREFIX}{s}"] = [1.0, 0.6 * (1 + rng.normal(0, 0.01))]
        for s in females:
            table[f"{NORM_PREFIX}{s}"] = [1.0, 1.0 * (1 + rng.normal(0, 0.01))]
        samples = males + females
        sexes = {**{s: "Male" for s in males}, **{s: "Female" for s in females}}
        matrix = sex_adjusted_matrix(table, samples, sexes)
        pooled = compute_target_stats(matrix)
        self.assertGreater(pooled.loc[1, "cv"], 0.08)
        fixed = chrX_dispersion_by_sex(pooled.copy(), table, matrix, samples, sexes)
        self.assertLess(fixed.loc[1, "cv"], 0.05)
        self.assertEqual(fixed.loc[0, "cv"], pooled.loc[0, "cv"])


if __name__ == "__main__":
    unittest.main()
