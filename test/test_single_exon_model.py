import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import numpy as np

from modules import call
from modules.single_exon_model import FEATURES, trace_features, score_records


class _PerBaseZModel:
    """Score = 1 if |per-base z| >= 3 else 0."""
    def predict_proba(self, X):
        """
        Build or evaluate the predict proba fixture for the regression case.

        :param X: Feature matrix passed to the test classifier.
        :type X: object

        :returns: Constructed or evaluate the predict proba fixture for the regression case.
        :rtype: numpy.ndarray
        """
        p = (X["abs_perbase_z"].to_numpy() >= 3).astype(float)
        return np.column_stack([1 - p, p])


def _record(start, perbase_z):
    """
    Build or evaluate the record fixture for the regression case.

    :param start: Start coordinate of the genomic interval.
    :type start: int
    :param perbase_z: Standardized per-base signal supplied to the test candidate.
    :type perbase_z: int

    :returns: Constructed or evaluate the record fixture for the regression case.
    :rtype: dict
    """
    return {"chr": "chr1", "start": start, "end": start + 100, "svtype": "DEL", "log2_ratio": -1.0,
            "target_z": -5.0, "target_sd": 0.1, "n_refs": 8, "target_posterior": 0.99, "hmm_state": 1,
            "hmm_posterior": 0.9, "recurrence_fraction": 0.0, "gc": 50.0, "map": 100.0, "length": 100,
            "z_left": 0.0, "z_right": 0.0, "sample_sd": 0.1, "perbase_z": perbase_z,
            "perbase_ref_sd": 0.1, "perbase_informative": 1.0, "perbase_cv": 0.1, "stage": "per_base"}


class SingleExonModelTests(unittest.TestCase):
    def test_features_are_direction_aware(self):
        """
        Verify features are direction aware.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        rec = _record(0, -4.0)
        rec["z_left"] = -2.0
        f = trace_features(__import__("pandas").DataFrame([rec]))
        self.assertEqual(list(f.columns), FEATURES)
        self.assertEqual(f.loc[0, "z_left_dir"], 2.0)       # same direction as the deletion
        self.assertEqual(f.loc[0, "abs_perbase_z"], 4.0)

    def test_model_overrides_per_base_gate(self):
        """
        Verify model overrides per base gate.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        bundle = {"model": _PerBaseZModel(), "features": FEATURES, "threshold": 0.5}
        with tempfile.TemporaryDirectory() as tmp:
            raw, filtered = Path(tmp) / "raw.bed", Path(tmp) / "filtered.bed"
            line = "\t".join(["chr1", "{s}", "{e}", "E", "50", "100", "-5", "1", "-1.0", "1", "0.9", "0.99|.|.", "DEL"])
            raw.write_text("\n".join(line.format(s=s, e=s + 100) for s in (0, 1000, 2000)) + "\n")
            filtered.write_text("")                        # per-base gate rejected everything
            trace = {("chr1", 0, 100): _record(0, -4.0), ("chr1", 1000, 1100): _record(1000, -1.0)}
            sample = SimpleNamespace(name="s", raw_single_exon_calls=str(raw),
                                     filtered_single_exon_calls=str(filtered),
                                     single_exon_trace=trace, single_exon_evidence={}, analysis_json={})
            with mock.patch.object(call, "load_single_exon_model", return_value=bundle):
                call.apply_single_exon_model(sample)
            kept = [l.split("\t")[1] for l in filtered.read_text().splitlines()]
        self.assertEqual(kept, ["0"])                      # high per-base z rescued; no-evidence row unchanged
        self.assertEqual(trace[("chr1", 1000, 1100)]["stage"], "single_exon_rf")
        self.assertEqual(sample.analysis_json["single_exon_cnv"], "target_level+single_exon_rf")

    def test_no_model_changes_nothing(self):
        """
        Verify no model changes nothing.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        sample = SimpleNamespace(single_exon_trace={"x": 1})
        with mock.patch.object(call, "load_single_exon_model", return_value=None):
            self.assertIsNone(call.apply_single_exon_model(sample))

    def test_infinite_reference_sd_is_not_scored(self):
        # Too few informative reference bases leave the reference SD infinite
        """
        Verify infinite reference sd is not scored.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        finite = {"perbase_z": 3.2, "perbase_ref_sd": 0.12, "perbase_informative": 0.9}
        infinite = {"perbase_z": 3.2, "perbase_ref_sd": float("inf"), "perbase_informative": 0.0}
        missing = {"perbase_z": None}
        self.assertTrue(call.has_finite_perbase_evidence(finite))
        self.assertFalse(call.has_finite_perbase_evidence(infinite))
        self.assertFalse(call.has_finite_perbase_evidence(missing))


if __name__ == "__main__":
    unittest.main()
