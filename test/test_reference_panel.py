import os
import tempfile
import unittest
from types import SimpleNamespace

import numpy as np
import pandas as pd

from modules import reference_panel as rp


def _normalized_df(n_samples=8, n_targets=60, seed=0, sexes=None):
    """
    Synthetic output of normalize_exon_level: raw `{s}` + `{s}_normalized_final`.

    :param n_samples: Number of sample columns in the synthetic cohort. Defaults to ``8``.
    :type n_samples: int
    :param n_targets: Number of target regions in the synthetic cohort. Defaults to ``60``.
    :type n_targets: int
    :param seed: Random seed making sampling or model fitting reproducible. Defaults to
        ``0``.
    :type seed: int
    :param sexes: Sample identifiers mapped to Male, Female or Undefined reference-sex
        labels. Defaults to ``None``.
    :type sexes: dict[str, str] or None

    :returns: Synthetic output of normalize_exon_level: raw `{s}` + `{s}_normalized_final`.
    :rtype: tuple[pandas.DataFrame, list, dict[str, str] or None]
    """
    rng = np.random.default_rng(seed)
    chroms = ["chr1"] * (n_targets - 10) + ["chrX"] * 6 + ["chrY"] * 4
    df = pd.DataFrame(
        {
            "chr": chroms,
            "start": np.arange(n_targets) * 1000,
            "end": np.arange(n_targets) * 1000 + 150,
            "exon": [f"T{i}" for i in range(n_targets)],
            "gc": np.full(n_targets, 50.0),
            "map": np.full(n_targets, 100.0),
        }
    )
    # These fixtures model non-PAR haploid X/Y, rather than low-coordinate PARs.
    sex_rows = df["chr"].isin(["chrX", "chrY"])
    df.loc[sex_rows, ["start", "end"]] += 10_000_000
    profile = rng.uniform(0.6, 1.4, n_targets)
    samples = [f"S{i}" for i in range(n_samples)]
    sexes = sexes or {s: ("Male" if i % 2 else "Female") for i, s in enumerate(samples)}
    for s in samples:
        values = profile * rng.normal(1.0, 0.03, n_targets)
        is_x = df["chr"] == "chrX"
        is_y = df["chr"] == "chrY"
        if sexes[s] == "Male":
            values[is_x | is_y] *= 0.5
        else:
            values[is_y] = 0.0
        df[f"{s}_normalized_final"] = values
        df[s] = (values * 100).round()
    return df, samples, sexes


PARAMS = {
    "cv_metric": "robust_cv",
    "max_cv": 0.25,
    "min_median_depth": 0.2,
    "min_gc": 20,
    "max_gc": 80,
    "min_mappability": 50,
    "min_target_samples": 3,
}


class ReferencePanelTests(unittest.TestCase):
    def test_sex_adjustment_removes_sex_driven_variability(self):
        """
        Verify sex adjustment removes sex driven variability.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, samples, sexes = _normalized_df()
        table = rp.build_panel_table(df, samples, sexes, samples, PARAMS)

        sex_chroms = table["chr"].isin(["chrX", "chrY"])
        # Without adjustment, mixed-sex chrX CV would be ~0.35.
        self.assertTrue((table.loc[sex_chroms, "cv"] < 0.1).all())
        self.assertTrue((table.loc[table["chr"] == "chrY", "n_samples"] == 4).all())
        self.assertTrue((table["filter"] == rp.FILTER_PASS).all())

    def test_noisy_gc_and_low_coverage_targets_are_flagged(self):
        """
        Verify noisy gc and low coverage targets are flagged.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, samples, sexes = _normalized_df()
        rng = np.random.default_rng(1)
        for s in samples:
            df.loc[0, f"{s}_normalized_final"] = rng.uniform(0.2, 2.0)
            df.loc[1, f"{s}_normalized_final"] = 0.05
        df.loc[2, "gc"] = 85
        df.loc[3, "map"] = 10

        table = rp.build_panel_table(df, samples, sexes, samples, PARAMS)
        self.assertIn(rp.FILTER_HIGH_CV, table.loc[0, "filter"])
        self.assertIn(rp.FILTER_LOW_COVERAGE, table.loc[1, "filter"])
        self.assertEqual(table.loc[2, "filter"], rp.FILTER_EXTREME_GC)
        self.assertEqual(table.loc[3, "filter"], rp.FILTER_LOW_MAPPABILITY)
        self.assertEqual(table.loc[4, "filter"], rp.FILTER_PASS)

    def test_robust_cv_tolerates_a_single_cnv_carrier(self):
        """
        Verify robust cv tolerates a single cnv carrier.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, samples, sexes = _normalized_df()
        df.loc[0, f"{samples[0]}_normalized_final"] *= 0.5  # heterozygous deletion

        table = rp.build_panel_table(df, samples, sexes, samples, PARAMS)
        self.assertEqual(table.loc[0, "filter"], rp.FILTER_PASS)
        self.assertGreater(table.loc[0, "cv"], table.loc[0, "robust_cv"])

    def test_undefined_sex_is_excluded_from_sex_chromosomes(self):
        """
        Verify undefined sex is excluded from sex chromosomes.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, samples, sexes = _normalized_df()
        sexes = dict(sexes, S0="Undefined")
        table = rp.build_panel_table(df, samples, sexes, samples, PARAMS)
        self.assertTrue((table.loc[table["chr"] == "chr1", "n_samples"] == 8).all())
        self.assertTrue((table.loc[table["chr"] == "chrX", "n_samples"] == 7).all())

    def test_few_samples_flag(self):
        """
        Verify few samples flag.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, samples, sexes = _normalized_df(n_samples=4)
        table = rp.build_panel_table(df, samples, sexes, samples, PARAMS)
        # Only 2 males -> chrY cannot be characterised.
        self.assertTrue((table.loc[table["chr"] == "chrY", "filter"] == rp.FILTER_FEW_SAMPLES).all())

    def test_sample_qc_flags_outlier_sample(self):
        """
        Verify sample qc flags outlier sample.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, samples, sexes = _normalized_df(n_samples=10)
        rng = np.random.default_rng(2)
        df["S3_normalized_final"] = rng.uniform(0.2, 2.0, len(df))

        table = rp.build_panel_table(df, samples, sexes, samples, PARAMS)
        qc = rp.sample_qc(table, samples)
        failed = qc.loc[qc["qc"] != rp.FILTER_PASS, "sample"].tolist()
        self.assertEqual(failed, ["S3"])

    def test_parquet_roundtrip_and_info(self):
        """
        Verify parquet roundtrip and info.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, samples, sexes = _normalized_df()
        table = rp.build_panel_table(df, samples, sexes, samples, PARAMS)
        meta = {
            "name": "unit",
            "created": "2026-11-26T00:00:00",
            "grapes_version": rp.grapes_version(),
            "genome_version": "hg38",
            "bed": "panel.bed",
            "bed_md5": "abc",
            "normalization": rp.NORMALIZATION_METHOD,
            "n_targets": len(table),
            "n_targets_pass": int((table["filter"] == "PASS").sum()),
            "params": PARAMS,
            "samples": [
                {"name": s, "sex": sexes[s], "mean_coverage": 100.0, "mean_correlation": 0.99,
                 "noise": 0.03, "qc": "PASS", "included": True}
                for s in samples
            ],
        }
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "unit.grapes2.ref.parquet")
            rp.write_reference_panel(table, meta, path)
            loaded, loaded_meta = rp.read_reference_panel(path)
            rp.reference_info(SimpleNamespace(panel=path))
            rp.plot_target_variability(loaded, "robust_cv", 0.25, os.path.join(tmp, "cv.png"))
            self.assertTrue(os.path.getsize(os.path.join(tmp, "cv.png")) > 0)

        self.assertEqual(loaded_meta["bed_md5"], "abc")
        self.assertEqual(list(loaded.columns), list(table.columns))
        np.testing.assert_allclose(loaded["norm:S1"], table["norm:S1"])


class NoiseOnlyDefaultTests(unittest.TestCase):
    def test_gc_and_mappability_do_not_filter_by_default(self):
        """
        Verify gc and mappability do not filter by default.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        from modules.reference_panel import flag_targets

        targets = pd.DataFrame({"gc": [10.0, 50.0], "map": [5.0, 100.0]})
        stats = pd.DataFrame({"robust_cv": [0.1, 0.4], "median": [1.0, 1.0], "n_samples": [10, 10]})
        self.assertEqual(list(flag_targets(targets, stats)), ["PASS", "HIGH_CV"])
        flagged = flag_targets(targets, stats, min_gc=20, min_mappability=50)
        self.assertEqual(flagged.iloc[0], "EXTREME_GC;LOW_MAPPABILITY")

class ReadCountCoverageTests(unittest.TestCase):
    def test_coverage_flags_use_raw_reads(self):
        """
        Verify coverage flags use raw reads.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        from modules.reference_panel import flag_targets

        targets = pd.DataFrame({"gc": [50.0] * 4, "map": [100.0] * 4})
        stats = pd.DataFrame(
            {
                "robust_cv": [0.1, np.nan, 0.6, 0.12],
                "median": [1.0, 0.0, 0.05, 0.15],
                "n_samples": [10] * 4,
                "median_reads": [200.0, 0.0, 8.0, 40.0],
            }
        )
        self.assertEqual(
            list(flag_targets(targets, stats)),
            ["PASS", "HIGH_CV;NO_COVERAGE", "HIGH_CV;LOW_COVERAGE", "PASS"],  # last: low but stable
        )
        self.assertEqual(flag_targets(targets, stats, min_median_depth=0.2).iloc[3], "LOW_COVERAGE")

    def test_median_reads_skips_female_chrY(self):
        """
        Verify median reads skips female chrY.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        table = pd.DataFrame({"chr": ["chr1", "chrY"]})
        for s, values in {"m": [100, 30], "f1": [100, 0], "f2": [100, 1]}.items():
            table[f"{rp.RAW_PREFIX}{s}"] = values
            table[f"{rp.NORM_PREFIX}{s}"] = [1.0, 0.3 if s == "m" else 0.0]
        sexes = {"m": "Male", "f1": "Female", "f2": "Female"}
        matrix = rp.sex_adjusted_matrix(table, list(sexes), sexes)
        np.testing.assert_allclose(rp.median_raw_reads(table, list(sexes), matrix), [100, 30])

class CorrelationClusterTests(unittest.TestCase):
    def test_two_batches_are_separated(self):
        """
        Verify two batches are separated.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        names = [f"A{i}" for i in range(4)] + [f"B{i}" for i in range(4)]
        corr = pd.DataFrame(0.90, index=names, columns=names)
        for group in ("A", "B"):
            members = [n for n in names if n.startswith(group)]
            corr.loc[members, members] = 0.98
        np.fill_diagonal(corr.values, 1.0)
        _, clusters = rp.correlation_clusters(corr)
        self.assertEqual(len(set(clusters.values())), 2)
        self.assertEqual(len({clusters[n] for n in names[:4]}), 1)
        self.assertNotEqual(clusters["A0"], clusters["B0"])

    def test_single_outlier_is_not_a_cluster(self):
        """
        Verify single outlier is not a cluster.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        names = [f"A{i}" for i in range(4)] + [f"B{i}" for i in range(4)] + ["X"]
        corr = pd.DataFrame(0.90, index=names, columns=names)
        for group in ("A", "B"):
            members = [n for n in names if n.startswith(group)]
            corr.loc[members, members] = 0.98
        corr.loc["X", :] = corr.loc[:, "X"] = 0.70
        np.fill_diagonal(corr.values, 1.0)
        _, clusters = rp.correlation_clusters(corr)
        self.assertEqual(clusters["X"], 0)
        self.assertEqual({clusters[n] for n in names[:8]}, {1, 2})

if __name__ == "__main__":
    unittest.main()


class PanelCallingIntegrationTests(unittest.TestCase):
    def _panel(self, tmp):
        """
        Build or evaluate the panel fixture for the regression case.

        :param tmp: Temporary directory provided by the test fixture.
        :type tmp: object

        :returns: Constructed or evaluate the panel fixture for the regression case.
        :rtype: tuple[str, str, object, pandas.DataFrame]
        """
        df, samples, sexes = _normalized_df()
        df.loc[5, "gc"] = 90  # -> EXTREME_GC
        table = rp.build_panel_table(df, samples, sexes, samples, PARAMS)
        bed = os.path.join(tmp, "panel.splitted.bed")
        table[["chr", "start", "end", "exon"]].to_csv(bed, sep="\t", header=False, index=False)
        from modules.utils import calculate_bed_md5

        meta = {
            "format_version": rp.REFERENCE_FORMAT_VERSION,
            "normalization": rp.NORMALIZATION_METHOD,
            "genome_version": "hg38",
            "bed": bed,
            "processed_bed_md5": calculate_bed_md5(bed),
            "samples": [{"name": s, "sex": sexes[s], "included": s != "S7"} for s in samples],
        }
        path = os.path.join(tmp, "p.parquet")
        rp.write_reference_panel(table, meta, path)
        return path, bed, df, table

    def test_load_validates_bed_and_genome(self):
        """
        Verify load validates bed and genome.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as tmp:
            path, bed, _, _ = self._panel(tmp)
            rp.load_panel_for_calling(path, bed, "hg38")
            with self.assertRaisesRegex(ValueError, "genome"):
                rp.load_panel_for_calling(path, bed, "hg19")
            other = os.path.join(tmp, "other.bed")
            with open(other, "w") as fh:
                fh.write("chr1\t1\t100\tX\n")
            with self.assertRaisesRegex(ValueError, "BED targets differ"):
                rp.load_panel_for_calling(path, other, "hg38")

    def test_apply_panel_adds_samples_and_drops_filtered_targets(self):
        """
        Verify apply panel adds samples and drops filtered targets.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as tmp:
            path, bed, df, table = self._panel(tmp)
            loaded, meta = rp.load_panel_for_calling(path, bed, "hg38")

        run = df[rp.META_COLUMNS].copy()
        run["S1_normalized_final"] = df["S1_normalized_final"]
        run = run.sample(frac=1.0, random_state=0)  # order must not matter

        merged, excluded = rp.apply_panel_to_normalized_depth(run, loaded, meta, ["S1"])
        panel_cols = [c for c in merged.columns if c.startswith(rp.PANEL_SAMPLE_PREFIX)]
        # S1 is in the run (overlap), S7 not included in the panel.
        self.assertEqual(
            sorted(panel_cols),
            sorted(f"panel:S{i}_normalized_final" for i in (0, 2, 3, 4, 5, 6)),
        )
        self.assertEqual(excluded["start"].tolist(), [5000])
        self.assertEqual(len(merged), len(df) - 1)
        row = merged.loc[merged["start"] == 3000].iloc[0]
        expected = table.loc[table["start"] == 3000, "norm:S2"].iloc[0]
        self.assertAlmostEqual(row["panel:S2_normalized_final"], expected)

        kept, _ = rp.apply_panel_to_normalized_depth(run, loaded, meta, ["S1"], filter_targets=False)
        self.assertEqual(len(kept), len(df))


class SexMatchedRatioTests(unittest.TestCase):
    def _df(self):
        """
        Build or evaluate the df fixture for the regression case.

        :returns: Constructed or evaluate the df fixture for the regression case.
        :rtype: pandas.DataFrame
        """
        return pd.DataFrame(
            {
                "chr": ["chr1", "chr2", "chrX", "chrY"],
                "case": [1.0, 0.5, 0.5, 0.5],      # male, het deletion on chr2
                "m1": [1.0, 1.0, 0.5, 0.5],
                "m2": [1.0, 1.0, 0.5, 0.5],
                "f1": [1.0, 1.0, 1.0, 0.0],
                "f2": [1.0, 1.0, 1.0, 0.0],
                "f3": [1.0, 1.0, 1.0, 0.0],
            }
        )

    def test_matches_legacy_on_autosomes_and_undefined_sex(self):
        """
        Verify matches legacy on autosomes and undefined sex.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        from modules.ratio import compute_log2_ratios, do_ratio_ref

        df = self._df()
        refs = ["m1", "m2", "f1", "f2", "f3"]
        legacy = df.apply(do_ratio_ref, baseline=refs, sample="case", axis=1).to_numpy()
        new = compute_log2_ratios(df, "case", refs, sample_sex="Undefined").to_numpy()
        np.testing.assert_allclose(new, legacy)

    def test_male_sample_against_mostly_female_references(self):
        """
        Verify male sample against mostly female references.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        from modules.ratio import compute_log2_ratios

        df = self._df()
        sexes = {"m1": "Male", "m2": "Male", "f1": "Female", "f2": "Female", "f3": "Female"}
        refs = ["m1", "m2", "f1", "f2", "f3"]
        log2 = compute_log2_ratios(df, "case", refs, "Male", sexes).to_numpy()
        np.testing.assert_allclose(log2, [0.0, -1.0, 0.0, 0.0])

    def test_female_sample_against_male_references(self):
        """
        Verify female sample against male references.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        from modules.ratio import compute_log2_ratios

        df = self._df()
        df["case"] = [1.0, 1.0, 1.0, 0.0]
        sexes = {"m1": "Male", "m2": "Male"}
        log2 = compute_log2_ratios(df, "case", ["m1", "m2"], "Female", sexes).to_numpy()
        self.assertEqual(log2[2], 0.0)

