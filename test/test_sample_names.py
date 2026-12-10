import os
import tempfile
import unittest
from types import SimpleNamespace

import pysam

from modules import params, readcount


def _bam(path, sms):
    """
    Build or evaluate the bam fixture for the regression case.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path
    :param sms: Number of sample columns included in the test fixture.
    :type sms: int

    :returns: None.
    :rtype: None
    """
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    if sms:
        header["RG"] = [{"ID": f"rg{i}", "SM": sm} for i, sm in enumerate(sms)]
    with pysam.AlignmentFile(path, "wb", header=header):
        pass
    pysam.index(path)


class SampleNameTests(unittest.TestCase):
    def test_names_from_sm_with_fallbacks(self):
        """
        Verify names from sm with fallbacks.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as tmp:
            paths = {k: os.path.join(tmp, f"{k}.rmdup.bam") for k in ["a", "b", "c", "d", "e"]}
            _bam(paths["a"], ["RB44292"])
            _bam(paths["b"], ["HG002"])           # same SM as c -> file stems
            _bam(paths["c"], ["HG002"])
            _bam(paths["d"], [])                  # no read groups -> stem
            _bam(paths["e"], ["X1", "X2"])        # several SMs -> stem
            names = params.resolve_sample_names([paths[k] for k in "abcde"])
        self.assertEqual([names[paths[k]] for k in "abcde"],
                         ["RB44292", "b.rmdup", "c.rmdup", "d.rmdup", "e.rmdup"])

    def test_bam_links_use_sample_names(self):
        """
        Verify bam links use sample names.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as tmp:
            bam = os.path.join(tmp, "x.rmdup.bam")
            _bam(bam, ["S1"])
            links = readcount.link_bams_by_sample_name([SimpleNamespace(name="S1", bam=bam)])
            try:
                self.assertEqual(sorted(os.listdir(links)), ["S1.bam", "S1.bam.bai"])
                self.assertEqual(os.path.realpath(os.path.join(links, "S1.bam")), os.path.realpath(bam))
            finally:
                import shutil
                shutil.rmtree(links)


if __name__ == "__main__":
    unittest.main()
