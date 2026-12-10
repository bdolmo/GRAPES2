import unittest

import numpy as np
import pandas as pd

from modules import single_exon as se


class _Sample:
    def __init__(self, name, refs, gender="Female"):
        """
        Initialize the instance and retain the supplied configuration.

        :param name: Identifier used for the sample, field or output.
        :type name: str
        :param refs: Selected reference columns or reference data; see the function's matrix
            layout.
        :type refs: sequence or numpy.ndarray
        :param gender: Sample sex or chromosome-complement label used to select the regional
            baseline. Defaults to ``'Female'``.
        :type gender: str

        :returns: None.
        :rtype: None
        """
        self.name = name
        self.references = [(r, 0.99) for r in refs]
        self.gender = gender
        self.offtarget_references = None

    def add(self, key, value):
        """
        Attach a named analysis attribute to the sample fixture.

        :param key: Field or column name to retrieve or update.
        :type key: str
        :param value: Value to inspect, convert or format.
        :type value: object

        :returns: None.
        :rtype: None
        """
        setattr(self, key, value)


def _table(n_targets=200, n_samples=12, noisy_rows=(), seed=0):
    """
    Build or evaluate the table fixture for the regression case.

    :param n_targets: Number of target regions in the synthetic cohort. Defaults to ``200``.
    :type n_targets: int
    :param n_samples: Number of sample columns in the synthetic cohort. Defaults to ``12``.
    :type n_samples: int
    :param noisy_rows: Target indices assigned additional reference-depth noise. Defaults to
        ``()``.
    :type noisy_rows: object
    :param seed: Random seed making sampling or model fitting reproducible. Defaults to
        ``0``.
    :type seed: int

    :returns: Constructed or evaluate the table fixture for the regression case.
    :rtype: tuple[pandas.DataFrame, list]
    """
    rng = np.random.default_rng(seed)
    names = [f"S{i}" for i in range(n_samples)]
    noise = np.full(n_targets, 0.05)
    noise[list(noisy_rows)] = 0.35
    depth = np.exp(rng.normal(0.0, noise[:, None], size=(n_targets, n_samples)))
    df = pd.DataFrame({
        "chr": ["chr1"] * n_targets,
        "start": np.arange(n_targets) * 1000,
        "end": np.arange(n_targets) * 1000 + 150,
        "exon": [f"E{i}" for i in range(n_targets)],
    })
    for j, name in enumerate(names):
        df[f"{name}_normalized_final"] = depth[:, j]
    return df, names


def _case_log2(df, sample):
    """
    Build or evaluate the case log2 fixture for the regression case.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample

    :returns: Constructed or evaluate the case log2 fixture for the regression case.
    :rtype: float or numpy.ndarray
    """
    refs = df[[f"{r[0]}_normalized_final" for r in sample.references]].to_numpy()
    return np.log2(df[f"{sample.name}_normalized_final"].to_numpy() / np.median(refs, axis=1))


class TargetNoiseTests(unittest.TestCase):
    def test_noisy_target_gets_larger_sd(self):
        """
        Verify noisy target gets larger sd.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, names = _table(noisy_rows=[5])
        matrix = df[[f"{n}_normalized_final" for n in names[1:]]].to_numpy()
        _, sd, n_refs, prior = se.target_noise(matrix)
        self.assertGreater(sd[5], 3 * np.median(sd))
        self.assertTrue(np.all(n_refs == len(names) - 1))
        self.assertLess(prior, 0.15)

    def test_posteriors_sum_to_one(self):
        """
        Verify posteriors sum to one.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        post = se.cn_posteriors(np.array([-1.0, 0.0, 0.6, np.nan]), np.zeros(4), np.full(4, 0.1))
        np.testing.assert_allclose(post[:3].sum(axis=1), 1.0)
        self.assertEqual(int(np.argmax(post[0])), 1)
        self.assertEqual(int(np.argmax(post[1])), 2)
        self.assertTrue(np.all(np.isnan(post[3])))


class CandidateTests(unittest.TestCase):
    def _run(self, df, names, hmm_rows=None, intervals=None):
        """
        Build or evaluate the run fixture for the regression case.

        :param df: Input table; row and column requirements are described above.
        :type df: pandas.DataFrame
        :param names: Sample identifiers in the order of the associated matrix columns.
        :type names: sequence[str]
        :param hmm_rows: Target coordinates mapped to HMM state and posterior probability.
            Defaults to ``None``.
        :type hmm_rows: dict or None
        :param intervals: Intervals indexed by chromosome or kept in genomic order. Defaults to
            ``None``.
        :type intervals: dict or sequence[tuple] or None

        :returns: Constructed or evaluate the run fixture for the regression case.
        :rtype: tuple[object, list[dict]]
        """
        sample = _Sample(names[0], names[1:])
        sexes = {n: "Female" for n in names}
        calls = se.call_single_exon_candidates(
            sample, df, sexes, se.cohort_log2(df, sexes), _case_log2(df, sample),
            hmm_rows or {}, intervals or {}, -0.4, 0.3,
        )
        return sample, calls

    def test_quiet_deletion_called_noisy_one_not(self):
        """
        Verify quiet deletion called noisy one not.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, names = _table(noisy_rows=[20])
        col = f"{names[0]}_normalized_final"
        df.loc[10, col] *= 0.5   # quiet target: real het deletion
        df.loc[20, col] *= 0.5   # noisy target: same drop, not significant
        _, calls = self._run(df, names)
        rows = {c["index"]: c for c in calls}
        self.assertIn(10, rows)
        self.assertEqual((rows[10]["cnvtype"], rows[10]["cn"]), ("DEL", 1))
        self.assertNotIn(20, rows)

    def test_hmm_state_two_does_not_block_call(self):
        """
        Verify hmm state two does not block call.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, names = _table()
        df.loc[30, f"{names[0]}_normalized_final"] *= 1.5
        key = ("chr1", int(df.loc[30, "start"]), int(df.loc[30, "end"]))
        sample, calls = self._run(df, names, hmm_rows={key: (2, 0.95)})
        call = [c for c in calls if c["index"] == 30][0]
        self.assertEqual(call["cnvtype"], "DUP")
        self.assertAlmostEqual(call["hmm_posterior"], 0.05)
        self.assertEqual(sample.single_exon_evidence[key]["hmm_state"], 2)

    def test_overlap_with_multi_exon_call_is_skipped(self):
        """
        Verify overlap with multi exon call is skipped.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, names = _table()
        df.loc[10, f"{names[0]}_normalized_final"] *= 0.5
        start = int(df.loc[10, "start"])
        _, calls = self._run(df, names, intervals={"chr1": [(start - 10, start + 10)]})
        self.assertNotIn(10, [c["index"] for c in calls])

    def test_recurrent_deletion_flagged(self):
        """
        Verify recurrent deletion flagged.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, names = _table()
        for name in names[:4]:          # case + 3 of 11 others
            df.loc[40, f"{name}_normalized_final"] *= 0.5
        df.loc[50, f"{names[0]}_normalized_final"] *= 0.5   # private event
        sample, calls = self._run(df, names)
        rows = {c["index"]: c for c in calls}
        self.assertTrue(rows[40]["recurrent"])
        self.assertFalse(rows[50]["recurrent"])
        key = ("chr1", int(df.loc[40, "start"]), int(df.loc[40, "end"]))
        self.assertEqual(sample.single_exon_evidence[key]["recurrence"], "3/11")

    def test_trace_records_reasons_and_stages(self):
        """
        Verify trace records reasons and stages.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, names = _table(noisy_rows=[20])
        col = f"{names[0]}_normalized_final"
        df.loc[10, col] *= 0.5   # quiet target: candidate
        df.loc[20, col] *= 0.3   # noisy target: strong drop, z ~ -3.6, posterior ~ 0.8
        sample, _ = self._run(df, names)
        quiet = sample.single_exon_trace[("chr1", 10000, 10150)]
        noisy = sample.single_exon_trace[("chr1", 20000, 20150)]
        self.assertEqual((quiet["stage"], quiet["svtype"]), ("candidate", "DEL"))
        self.assertEqual((noisy["stage"], noisy["reason"]), ("target_test", "posterior<0.9"))

    def test_finalize_trace_reads_vcf_filter(self):
        """
        Verify finalize trace reads vcf filter.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        import os
        import tempfile
        df, names = _table()
        df.loc[10, f"{names[0]}_normalized_final"] *= 0.5
        df.loc[30, f"{names[0]}_normalized_final"] *= 0.5
        sample, _ = self._run(df, names)
        se.trace_update(sample, "chr1", 10000, 10150, stage="reported")
        se.trace_update(sample, "chr1", 30000, 30150, stage="quality", reason="CNV_QUALITY<0.5")
        with tempfile.TemporaryDirectory() as tmp:
            vcf = os.path.join(tmp, "s.vcf")
            with open(vcf, "w") as handle:
                handle.write("##fileformat=VCFv4.2\n")
                handle.write("chr1\t10000\t.\tN\t<DEL>\t6\tLowQual\t"
                             "SVTYPE=DEL;END=10150;NREGIONS=1;SE_SCORE=0.8\tGT\t0/1\n")
            out = os.path.join(tmp, "trace.tsv")
            counts = se.finalize_trace(sample, vcf, out)
            table = pd.read_csv(out, sep="\t")
        self.assertEqual(counts["vcf:LowQual"], 1)
        self.assertEqual(counts["quality"], 1)
        row = table[table["start"] == 10000].iloc[0]
        self.assertEqual((row["stage"], row["filter"], str(row["qual"])), ("vcf", "LowQual", "6"))

    def test_too_few_references_not_called(self):
        """
        Verify too few references not called.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, names = _table(n_samples=3)
        df.loc[10, f"{names[0]}_normalized_final"] *= 0.3
        _, calls = self._run(df, names)
        self.assertEqual(calls, [])


if __name__ == "__main__":
    unittest.main()
