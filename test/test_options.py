import contextlib
import io
import os
import re
import sys
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import grapes2


class OptionNameTests(unittest.TestCase):
    def test_option_names_use_underscores(self):
        """
        Verify option names use underscores.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        output = io.StringIO()
        with (
            mock.patch.object(sys, "argv", ["grapes2.py", "--help"]),
            contextlib.redirect_stdout(output),
            self.assertRaises(SystemExit),
        ):
            grapes2.parse_arguments()
        self.assertIn("--sv_min_size", output.getvalue())
        self.assertEqual(re.findall(r"--[a-z]+-[a-z-]+", output.getvalue()), [])

    def test_call_word_is_optional(self):
        """
        Verify ``grapes2.py call ...`` and ``grapes2.py ...`` give the same options.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        options = ["--bam_dir", "bams", "--bed", "t.bed", "-o", "out", "-f", "g.fa", "-g", "hg19"]
        parsed = []
        for prefix in (["call"], []):
            argv = ["grapes2.py"] + prefix + options
            with mock.patch.object(sys, "argv", argv):
                parsed.append(vars(grapes2.parse_arguments()))
        self.assertEqual(parsed[0], parsed[1])
        self.assertEqual(parsed[0]["bam_dir"], "bams")

    def test_old_spelling_still_works_and_values_do_not_change(self):
        """
        Verify old spelling still works and values do not change.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertEqual(
            grapes2.with_underscores(["--min-cnv-quality", "0.5", "--sample-groups=a-b.tsv", "-o", "my-run"]),
            ["--min_cnv_quality", "0.5", "--sample_groups=a-b.tsv", "-o", "my-run"],
        )


if __name__ == "__main__":
    unittest.main()
