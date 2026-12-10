import os
import tempfile
import unittest
from types import SimpleNamespace

import numpy as np
import pandas as pd

from modules import cluster


class SampleStub(SimpleNamespace):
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


def _cohort(seed=0, n_targets=4000):
    """
    Two batches, a noisy library, a technical replicate of A0, and chrX/Y rows.

    :param seed: Random seed making sampling or model fitting reproducible. Defaults to
        ``0``.
    :type seed: int
    :param n_targets: Number of target regions in the synthetic cohort. Defaults to
        ``4000``.
    :type n_targets: int

    :returns: Two batches, a noisy library, a technical replicate of A0, and chrX/Y rows.
    :rtype: tuple[pandas.DataFrame, list]
    """
    rng = np.random.default_rng(seed)
    n_auto = n_targets - 200
    chroms = ["chr1"] * n_auto + ["chrX"] * 150 + ["chrY"] * 50
    profile = rng.lognormal(0, 0.5, n_targets)
    batch = {"A": rng.normal(0, 1, n_targets), "B": rng.normal(0, 1, n_targets)}

    def make(b, noise=0.08):
        """
        Build or evaluate the make fixture for the regression case.

        :param b: Interbase reference coordinate used to construct the synthetic junction.
        :type b: object
        :param noise: Spread of synthetic normalized-depth variation. Defaults to ``0.08``.
        :type noise: int

        :returns: Constructed or evaluate the make fixture for the regression case.
        :rtype: object
        """
        return profile * np.exp(0.10 * batch[b] + rng.normal(0, noise, n_targets))

    samples = {f"A{i}": make("A") for i in range(4)}
    samples.update({f"B{i}": make("B") for i in range(4)})
    samples["A0rep"] = samples["A0"] * np.exp(rng.normal(0, 0.03, n_targets))
    samples["noisy"] = profile * np.exp(rng.normal(0, 0.25, n_targets))

    df = pd.DataFrame({"chr": chroms, "start": np.arange(n_targets) * 100, "end": np.arange(n_targets) * 100 + 50})
    for name, values in samples.items():
        df[f"{name}_normalized_final"] = values
    return df, list(samples)


class CorrelationTests(unittest.TestCase):
    def test_correlation_uses_autosomes_only(self):
        """
        Verify correlation uses autosomes only.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, names = _cohort()
        data = cluster.depth_matrix_for_correlation(df)
        self.assertEqual(list(data.columns), names)
        self.assertEqual(len(data), (df["chr"] == "chr1").sum())

    def test_sex_chromosomes_do_not_change_correlation(self):
        """
        Verify sex chromosomes do not change correlation.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, _ = _cohort()
        before = cluster.depth_matrix_for_correlation(df).corr(method="spearman")
        sexy = df.copy()
        sexy.loc[sexy["chr"] == "chrX", "A1_normalized_final"] *= 0.5
        sexy.loc[sexy["chr"] == "chrY", "A1_normalized_final"] = 0.0
        after = cluster.depth_matrix_for_correlation(sexy).corr(method="spearman")
        pd.testing.assert_frame_equal(before, after)

    def test_residual_correlation_separates_batches(self):
        """
        Verify residual correlation separates batches.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, _ = _cohort()
        residual = cluster.residual_correlation(cluster.depth_matrix_for_correlation(df))
        self.assertGreater(residual.loc["A1", "A2"], 0.2)
        self.assertLess(residual.loc["A1", "B1"], 0.0)

    def test_detects_technical_replicate_only(self):
        """
        Verify detects technical replicate only.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, _ = _cohort()
        residual = cluster.residual_correlation(cluster.depth_matrix_for_correlation(df))
        self.assertEqual(cluster.detect_replicate_pairs(residual), {frozenset(("A0", "A0rep"))})

    @staticmethod
    def _residual(n_main, n_batch, batch_corr, replicate=None):
        """
        Build or evaluate the residual fixture for the regression case.

        :param n_main: Number of reference samples in the main batch.
        :type n_main: int
        :param n_batch: Number of reference samples in the minority batch.
        :type n_batch: int
        :param batch_corr: Residual correlation assigned to the minority batch.
        :type batch_corr: int
        :param replicate: Include a technical replicate in the synthetic reference pool.
            Defaults to ``None``.
        :type replicate: bool or None

        :returns: Constructed or evaluate the residual fixture for the regression case.
        :rtype: pandas.DataFrame
        """
        names = [f"M{i}" for i in range(n_main)] + [f"B{i}" for i in range(n_batch)]
        table = pd.DataFrame(0.05, index=names, columns=names)
        batch = [f"B{i}" for i in range(n_batch)]
        table.loc[batch, batch] = batch_corr
        if replicate:
            table.loc[replicate[0], replicate[1]] = table.loc[replicate[1], replicate[0]] = 0.99
        for name in names:
            table.loc[name, name] = 1.0
        return table

    def test_minority_batch_is_not_replicates(self):
        """
        Verify minority batch is not replicates.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertEqual(cluster.detect_replicate_pairs(self._residual(40, 9, 0.9)), set())

    def test_replicates_inside_a_batch_are_found(self):
        """
        Verify replicates inside a batch are found.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        residual = self._residual(40, 9, 0.9, replicate=("B2", "B5"))
        self.assertEqual(cluster.detect_replicate_pairs(residual), {frozenset(("B2", "B5"))})

    def test_replicate_triplet_is_still_excluded(self):
        """
        Verify replicate triplet is still excluded.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertEqual(len(cluster.detect_replicate_pairs(self._residual(40, 3, 0.95))), 3)

    def test_sample_groups_file(self):
        """
        Verify sample groups file.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "groups.tsv")
            with open(path, "w") as fh:
                fh.write("# sample\tindividual\nA1\tHG002\nB1\tHG002\nA2\tHG003\n")
            pairs = cluster.load_sample_groups(path)
        self.assertIn(frozenset(("A1", "B1")), pairs)
        self.assertIn(frozenset(("A1", "panel:B1")), pairs)
        self.assertNotIn(frozenset(("A1", "A2")), pairs)


class SelectionTests(unittest.TestCase):
    def _run(self, groups=None):
        """
        Build or evaluate the run fixture for the regression case.

        :param groups: Genomic-block or region-group assignments aligned with target indices.
            Defaults to ``None``.
        :type groups: array-like or None

        :returns: Constructed or evaluate the run fixture for the regression case.
        :rtype: tuple[dict, list]
        """
        df, names = _cohort()
        with tempfile.TemporaryDirectory() as tmp:
            depth = os.path.join(tmp, "n.bed")
            df.to_csv(depth, sep="\t", index=False)
            analysis = {
                "normalized_depth": depth,
                "output_dir": tmp,
                "sample_groups": groups,
            }
            samples = [SampleStub(name=n, analysis_json={}) for n in names]
            cluster.calculate_depth_correlation(samples, analysis)
            residual = pd.read_csv(analysis["residual_correlation_tsv"], sep="\t", index_col=0)
            analysis["excluded_reference_pairs"] = cluster.load_sample_groups(groups) | cluster.detect_replicate_pairs(residual)
            cluster.cluster_samples(analysis["correlation_tsv"], samples, analysis, min_correlation=0.85, min_refs=3, max_refs=3)
        return {s.name: [r[0] for r in s.references] for s in samples}, samples

    def test_replicate_is_never_selected(self):
        """
        Verify replicate is never selected.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        refs, _ = self._run()
        self.assertNotIn("A0rep", refs["A0"])
        self.assertNotIn("A0", refs["A0rep"])

    def test_groups_exclude_same_individual(self):
        """
        Verify groups exclude same individual.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as tmp:
            groups = os.path.join(tmp, "g.tsv")
            with open(groups, "w") as fh:
                fh.write("B0\tP1\nB1\tP1\n")
            refs, _ = self._run(groups=groups)
        self.assertNotIn("B1", refs["B0"])
        self.assertNotIn("B0", refs["B1"])


class OfftargetReferenceTests(unittest.TestCase):
    def test_offtarget_references_exclude_panel_samples(self):
        """
        Verify offtarget references exclude panel samples.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        names = ["A", "B", "C", "D", "panel:P1", "panel:P2"]
        raw = pd.DataFrame(0.95, index=names, columns=names)
        raw.loc["A", ["panel:P1", "panel:P2"]] = raw.loc[["panel:P1", "panel:P2"], "A"] = 0.99
        np.fill_diagonal(raw.values, 1.0)
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "corr.tsv")
            ((raw + 1) / 2).to_csv(path, sep="\t")
            samples = [SampleStub(name=n, analysis_json={}) for n in "ABCD"]
            analysis = {"offtarget": True}
            cluster.cluster_samples(path, samples, analysis, min_correlation=0.85, min_refs=3, max_refs=3)
        a = samples[0]
        self.assertEqual([r[0] for r in a.references][:2], ["panel:P1", "panel:P2"])
        self.assertEqual(sorted(r[0] for r in a.offtarget_references), ["B", "C", "D"])
        self.assertEqual(a.analysis_json["offtarget_reference_count"], 3)

if __name__ == "__main__":
    unittest.main()
