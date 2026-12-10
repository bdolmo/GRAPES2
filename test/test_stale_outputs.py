import os
import tempfile
import unittest
from types import SimpleNamespace

from modules.merge_calls import write_sorted_cnv_calls
from modules.utils import clear_unanalysable_outputs


class StaleOutputTests(unittest.TestCase):
    def test_only_unanalysable_samples_are_cleared(self):
        """
        Verify only unanalysable samples are cleared.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as tmp:
            for name in ("bad", "good"):
                os.mkdir(os.path.join(tmp, name))
                for path in (f"{name}/{name}.GRAPES2.cnv.bed", f"{name}/{name}.ratios.bed",
                             f"{name}/{name}.GRAPES2.breakpoints.bed", f"{name}.GRAPES2.bed"):
                    open(os.path.join(tmp, path), "w").write("old\n")
            clear_unanalysable_outputs([SimpleNamespace(name="bad", analyzable="False"),
                                        SimpleNamespace(name="good", analyzable="True")], tmp)
            self.assertEqual(os.listdir(os.path.join(tmp, "bad")), ["bad.GRAPES2.breakpoints.bed"])
            self.assertEqual(len(os.listdir(os.path.join(tmp, "good"))), 3)
            self.assertFalse(os.path.exists(os.path.join(tmp, "bad.GRAPES2.bed")))

    def test_merge_without_inputs_truncates_old_output(self):
        """
        Verify merge without inputs truncates old output.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "o.bed")
            open(out, "w").write("chr1\t1\t2\told\n")
            write_sorted_cnv_calls(os.path.join(tmp, "none.bed"), out)
            self.assertEqual(os.path.getsize(out), 0)


if __name__ == "__main__":
    unittest.main()
