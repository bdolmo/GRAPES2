import unittest

import numpy as np

from modules.call import PERBASE_MAX_REFERENCE_SD, exon_reference_spread


def _refs(n_bases=200, n_refs=8, offsets=None, noise=0.05, seed=0):
    """
    Build or evaluate the refs fixture for the regression case.

    :param n_bases: Number of covered bases in the synthetic exon. Defaults to ``200``.
    :type n_bases: int
    :param n_refs: Number of reference samples in the fixture. Defaults to ``8``.
    :type n_refs: int
    :param offsets: Per-reference offsets used to construct the coverage fixture. Defaults
        to ``None``.
    :type offsets: int or None
    :param noise: Spread of synthetic normalized-depth variation. Defaults to ``0.05``.
    :type noise: int
    :param seed: Random seed making sampling or model fitting reproducible. Defaults to
        ``0``.
    :type seed: int

    :returns: Constructed or evaluate the refs fixture for the regression case.
    :rtype: numpy.ndarray
    """
    rng = np.random.default_rng(seed)
    shape = 50 + 40 * np.sin(np.linspace(0, 3, n_bases))       # capture profile
    offsets = np.zeros(n_refs) if offsets is None else np.asarray(offsets, float)
    rows = shape[:, None] * np.exp2(offsets[None, :] + rng.normal(0, noise, (n_bases, n_refs)))
    return rows


class ExonReferenceSpreadTests(unittest.TestCase):
    def test_shared_coverage_shape_is_not_noise(self):
        """
        Verify shared coverage shape is not noise.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        out = exon_reference_spread(np.ones(200), _refs())
        self.assertLess(out["ref_sd"], 0.05)
        self.assertEqual(out["frac_informative"], 1.0)

    def test_exon_level_disagreement_between_references_is_noise(self):
        """
        Verify exon level disagreement between references is noise.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        offsets = [0.0, 0.4, -0.4, 0.3, -0.3, 0.2, -0.2, 0.0]
        out = exon_reference_spread(np.ones(200), _refs(offsets=offsets))
        self.assertGreater(out["ref_sd"], PERBASE_MAX_REFERENCE_SD)

    def test_last_base_outlier_does_not_decide(self):
        """
        Verify last base outlier does not decide.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        refs = _refs()
        refs[-1] = [1, 200, 3, 150, 2, 90, 5, 300]               # wild last base
        out = exon_reference_spread(np.ones(200), refs)
        self.assertLess(out["ref_sd"], 0.05)

    def test_low_coverage_bases_are_not_informative(self):
        """
        Verify low coverage bases are not informative.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        refs = _refs()
        refs[:50] *= 0.05
        out = exon_reference_spread(np.ones(200), refs)
        self.assertAlmostEqual(out["frac_informative"], 0.75)

    def test_too_few_references(self):
        """
        Verify too few references.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        out = exon_reference_spread(np.ones(10), _refs(n_bases=10, n_refs=2))
        self.assertTrue(np.isinf(out["ref_sd"]))


if __name__ == "__main__":
    unittest.main()
