import argparse
import unittest
from unittest import mock

import grapes2


def _args(flag, target_count=50000, limit=10000):
    """
    Build or evaluate the args fixture for the regression case.

    :param flag: Alignment flag bits or feature flag used by the fixture.
    :type flag: bool
    :param target_count: Number of target regions used to choose the single-exon mode.
        Defaults to ``50000``.
    :type target_count: int
    :param limit: Maximum number of rows, samples or targets to process. Defaults to
        ``10000``.
    :type limit: int

    :returns: Constructed or evaluate the args fixture for the regression case.
    :rtype: tuple[object, object]
    """
    args = argparse.Namespace(single_exon_cnv=flag, single_exon_cnv_target_limit=limit)
    analysis = vars(args)  # params.initialize shares storage the same way
    analysis["target_count"] = target_count
    return args, analysis


class SingleExonSettingsTests(unittest.TestCase):
    def test_exome_has_no_single_exon_calls(self):
        """
        Verify that panels above the target limit (exomes) get no single-exon calls by
        default, and that --single_exon_cnv still turns them on.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        args, analysis = _args(None)
        self.assertEqual(grapes2.apply_single_exon_settings(args, analysis), (False, False))
        self.assertFalse(analysis["single_exon_cnv"])
        self.assertFalse(analysis["single_exon_calling"])

        args, analysis = _args(True)
        self.assertEqual(grapes2.apply_single_exon_settings(args, analysis), (True, True))

    def test_small_panel_adds_per_base(self):
        """
        Verify small panel adds per base.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        args, analysis = _args(None, target_count=4000)
        self.assertEqual(grapes2.apply_single_exon_settings(args, analysis), (True, True))

    def test_zero_limit_disables_per_base(self):
        """
        Verify zero limit disables per base.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        for count in (0, 4000, 50000):
            args, analysis = _args(None, target_count=count, limit=0)
            self.assertEqual(grapes2.apply_single_exon_settings(args, analysis), (True, False))

    def test_default_limit(self):
        """
        Verify default limit.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        argv = ["grapes2.py", "--bam_dir", "x", "--bed", "y", "-o", "z", "-f", "r", "-g", "hg19"]
        with mock.patch("sys.argv", argv):
            args = grapes2.parse_arguments()
        self.assertEqual(args.single_exon_cnv_target_limit, 10000)
        self.assertIsNone(args.single_exon_cnv)

    def test_force_and_skip(self):
        """
        Verify force and skip.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertEqual(grapes2.apply_single_exon_settings(*_args(True)), (True, True))
        self.assertEqual(grapes2.apply_single_exon_settings(*_args(False, target_count=10)), (False, False))


if __name__ == "__main__":
    unittest.main()
