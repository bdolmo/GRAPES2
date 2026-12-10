import json
import unittest
from types import SimpleNamespace

import numpy as np

from modules import identity


def _sample(**kw):
    """
    Build or evaluate the sample fixture for the regression case.

    :param kw: Additional keyword arguments forwarded to the wrapped operation.
    :type kw: dict

    :returns: Constructed or evaluate the sample fixture for the regression case.
    :rtype: object
    """
    base = dict(name="S1", analyzable="True", mean_raw_reference_correlation=0.97, log2_mad=0.15,
                gender="Male", karyotype="XY", analysis_json={"reference_count": 10})
    base.update(kw)
    return SimpleNamespace(**base)


class VerdictTests(unittest.TestCase):
    def test_pass(self):
        """
        Verify pass.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        v = identity.sample_qc_verdict(_sample(), {})
        self.assertEqual((v["status"], v["reasons"]), ("PASS", []))

    def test_warn_and_fail_reasons(self):
        """
        Verify warn and fail reasons.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        v = identity.sample_qc_verdict(_sample(mean_raw_reference_correlation=0.85, log2_mad=0.4,
                                                karyotype="XXY"), {})
        self.assertEqual(v["status"], "WARN")
        self.assertEqual(v["reasons"], ["low_reference_correlation", "high_noise", "atypical_sex_chromosomes"])
        v = identity.sample_qc_verdict(_sample(analyzable="False", gender="Undefined"), {"offtarget": True})
        self.assertEqual(v["status"], "FAIL")
        self.assertIn("sex_undetermined", v["reasons"])
        v = identity.sample_qc_verdict(_sample(offtarget_references=[]), {"offtarget": True})
        self.assertEqual(v["reasons"], ["no_offtarget_references"])


class HeaderTests(unittest.TestCase):
    def test_header_lines_have_no_spaces(self):
        """
        Verify header lines have no spaces.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        s = _sample()
        s.method_signature = {"grapes_version": "2.1", "normalization": "gc_smooth_v3", "ratio": "r4",
                              "reference_panel": {"name": "CREV4", "md5": "abc"}}
        s.qc_verdict = identity.sample_qc_verdict(_sample(mean_raw_reference_correlation=0.8), {})
        lines = identity.vcf_header_lines(s)
        self.assertTrue(lines[0].startswith("##GRAPES2=<Version=2.1,Normalization=gc_smooth_v3"))
        self.assertIn("ReferencePanel=CREV4,PanelMD5=abc", lines[0])
        self.assertIn("QC=WARN,QCReasons=low_reference_correlation", lines[1])
        self.assertTrue(all(" " not in line for line in lines))

    def test_json_default_handles_numpy(self):
        """
        Verify json default handles numpy.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        text = json.dumps({"a": np.int64(3), "b": np.float32(0.5), "c": np.arange(2)}, default=identity.json_default)
        self.assertEqual(json.loads(text), {"a": 3, "b": 0.5, "c": [0, 1]})


if __name__ == "__main__":
    unittest.main()
