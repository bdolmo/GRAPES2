import copy
import json
from pathlib import Path
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd

from modules import hmmnb, pca_denoise as pca, ratio, segment
from modules import pca_calibration as calibration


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


def cohort(seed=17, targets=1200):
    """
    Independent reference factor, plus case-only deletion and duplication.

    :param seed: Random seed making sampling or model fitting reproducible. Defaults to
        ``17``.
    :type seed: int
    :param targets: Number of synthetic target rows to generate. Defaults to ``1200``.
    :type targets: int

    :returns: Independent reference factor, plus case-only deletion and duplication.
    :rtype: tuple[pandas.DataFrame, list, dict]
    """
    rng = np.random.default_rng(seed)
    n = targets + 12
    df = pd.DataFrame({
        "chr": ["chr1"] * targets + ["chrX"] * 6 + ["chrY"] * 4 + ["chr1"] * 2,
        "start": np.arange(n) * 300, "end": np.arange(n) * 300 + 200,
        "exon": [f"T{i}" for i in range(n)], "gc": 50.0, "map": 100.0,
    })
    # Haploid sex-chromosome fixtures belong outside either build's PARs.
    df.loc[df["chr"].isin(["chrX", "chrY"]), ["start", "end"]] += 10_000_000
    df.loc[n - 2:, "exon"] = ["pwindow_1", "pwindow_2"]
    profile = rng.normal(0, 0.8, n)
    factor = rng.normal(0, 0.15, n)
    references = []
    sexes = {"case": "Male"}
    for i, score in enumerate([-1.0, -0.6, -0.2, 0.2, 0.6, 1.0]):
        name = f"panel:R{i}"
        column = f"{name}_normalized_final"
        depths = np.exp2(profile + score * factor + rng.normal(0, 0.015, n))
        male = i < 3
        depths[targets:targets + 6] = 0.5 if male else 1.0
        depths[targets + 6:targets + 10] = 0.5 if male else 0.0
        df[column] = depths
        references.append(column)
        sexes[name] = "Male" if male else "Female"
    case = np.exp2(profile + 1.2 * factor + rng.normal(0, 0.015, n))
    case[100:120] *= 0.5
    case[650:670] *= 1.5
    case[targets:targets + 10] = 0.5
    df["case_normalized_final"] = case
    return df, references, sexes


def denoise(df, references, sexes, settings=None):
    """
    Build or evaluate the denoise fixture for the regression case.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param references: Selected reference columns or reference data; see the function's
        matrix layout.
    :type references: sequence or numpy.ndarray
    :param sexes: Sample identifiers mapped to Male, Female or Undefined reference-sex
        labels.
    :type sexes: dict[str, str]
    :param settings: Settings controlling filtering, normalization or the current operation.
        Defaults to ``None``.
    :type settings: dict or None

    :returns: Constructed or evaluate the denoise fixture for the regression case.
    :rtype: tuple[pandas.DataFrame, dict]
    """
    settings = settings or pca.pca_settings({"experimental_pca": True})
    background = ratio.sex_matched_reference_matrix(df, references, "Male", sexes)
    return pca.denoise_sample(df, "case_normalized_final", references, background, settings)


class ProjectionTests(unittest.TestCase):
    def test_reduces_independent_batch_noise_and_preserves_focal_cnvs(self):
        """
        Verify reduces independent batch noise and preserves focal cnvs.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, references, sexes = cohort()
        result, qc = denoise(df, references, sexes)
        clean = np.ones(1200, dtype=bool)
        clean[100:120] = False
        clean[650:670] = False
        before = result.loc[:1199, "raw_log2_ratio"].to_numpy()[clean]
        after = result.loc[:1199, "corrected_log2_ratio"].to_numpy()[clean]
        self.assertLess(np.std(after), np.std(before) * 0.2)
        self.assertAlmostEqual(result.loc[100:119, "corrected_log2_ratio"].median(), -1.0, delta=0.06)
        self.assertAlmostEqual(result.loc[650:669, "corrected_log2_ratio"].median(), np.log2(1.5), delta=0.06)
        self.assertEqual(qc["components_removed"], 1)
        self.assertEqual(qc["status"], "applied")

    def test_reference_fit_is_independent_of_case_and_unselected_samples(self):
        """
        Verify reference fit is independent of case and unselected samples.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, references, _ = cohort()
        settings = pca.pca_settings({})
        model, _ = pca.fit_reference_pca(df, references, settings)
        altered = df.copy()
        altered["case_normalized_final"] = np.nan
        altered["unselected_normalized_final"] = 1e100
        other, _ = pca.fit_reference_pca(altered, references, settings)
        np.testing.assert_array_equal(model.indices, other.indices)
        np.testing.assert_array_equal(model.center, other.center)
        np.testing.assert_array_equal(model.components, other.components)

    def test_accidental_self_reference_is_excluded(self):
        """
        Verify accidental self reference is excluded.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, references, sexes = cohort()
        correct, _ = denoise(df, references, sexes)
        result, qc = denoise(df, ["case_normalized_final", *references], sexes)
        self.assertNotIn("case_normalized_final", qc["reference_columns"])
        pd.testing.assert_frame_equal(result, correct)

    def test_sex_chromosomes_and_offtargets_are_not_corrected(self):
        """
        Verify sex chromosomes and offtargets are not corrected.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, references, sexes = cohort()
        result, _ = denoise(df, references, sexes)
        excluded = result.iloc[1200:]
        np.testing.assert_array_equal(excluded["pca_applied"], False)
        np.testing.assert_array_equal(excluded["normalized_depth"], df["case_normalized_final"].iloc[1200:])
        np.testing.assert_array_equal(excluded["raw_log2_ratio"], excluded["corrected_log2_ratio"])
        np.testing.assert_allclose(excluded["bg_mean"].iloc[:10], 0.5)

    def test_invalid_low_coverage_and_low_quality_targets_are_unchanged(self):
        """
        Verify invalid low coverage and low quality targets are unchanged.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, references, sexes = cohort()
        df.loc[0, references[0]] = np.nan
        df.loc[1, references[0]] = 0
        df.loc[2, references] = 0.01
        df.loc[3, "case_normalized_final"] = 0
        df.loc[4, "gc"] = 90
        df.loc[5, "map"] = 10
        result, _ = denoise(df, references, sexes)
        self.assertFalse(result.loc[:5, "pca_applied"].any())
        np.testing.assert_array_equal(result.loc[:5, "raw_log2_ratio"], result.loc[:5, "corrected_log2_ratio"])

    def test_zero_components_is_a_noop(self):
        """
        Verify zero components is a noop.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, references, sexes = cohort()
        settings = pca.pca_settings({"pca_components": 0})
        result, qc = denoise(df, references, sexes, settings)
        np.testing.assert_array_equal(result["raw_log2_ratio"], result["corrected_log2_ratio"])
        np.testing.assert_array_equal(result["normalized_depth"], df["case_normalized_final"])
        self.assertEqual(qc["reason"], "zero_components_requested")
        self.assertIsNotNone(qc["raw_log2_mad"])
        self.assertEqual(qc["raw_log2_mad"], qc["corrected_log2_mad"])

    def test_reference_panel_fit_can_be_reused_for_a_second_case(self):
        """
        Verify reference panel fit can be reused for a second case.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, references, sexes = cohort()
        settings = pca.pca_settings({})
        cache = {}
        background = ratio.sex_matched_reference_matrix(df, references, "Male", sexes)
        pca.denoise_sample(df, "case_normalized_final", references, background, settings, cache)
        df["second_normalized_final"] = df["case_normalized_final"] * 1.01
        with patch.object(pca, "fit_reference_pca", side_effect=AssertionError("Unexpected refit")):
            _, qc = pca.denoise_sample(df, "second_normalized_final", references, background, settings, cache)
        self.assertEqual(qc["status"], "applied")

    def test_insufficient_targets_falls_back(self):
        """
        Verify insufficient targets falls back.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, references, sexes = cohort(targets=20)
        result, qc = denoise(df, references, sexes)
        self.assertEqual(qc["reason"], "insufficient_qualified_targets")
        np.testing.assert_array_equal(result["raw_log2_ratio"], result["corrected_log2_ratio"])

    def test_too_few_references_falls_back_without_changing_ratios(self):
        """
        Verify too few references falls back without changing ratios.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, references, sexes = cohort()
        result, qc = denoise(df, references[:3], sexes)
        self.assertEqual(qc["reason"], "insufficient_references")
        np.testing.assert_array_equal(result["raw_log2_ratio"], result["corrected_log2_ratio"])

    def test_constant_references_do_not_remove_a_case_deletion(self):
        """
        Verify constant references do not remove a case deletion.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, references, sexes = cohort()
        df.loc[:1199, references] = 1.0
        result, qc = denoise(df, references, sexes)
        self.assertEqual(qc["reason"], "no_reference_variation")
        np.testing.assert_array_equal(result["raw_log2_ratio"], result["corrected_log2_ratio"])

    def test_component_count_keeps_a_reference_residual_degree_of_freedom(self):
        """
        Verify component count keeps a reference residual degree of freedom.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, references, sexes = cohort()
        settings = pca.pca_settings({"pca_components": 20})
        _, qc = denoise(df, references, sexes, settings)
        self.assertEqual(qc["components_removed"], len(references) - 2)

    def test_configuration_rejects_invalid_limits(self):
        """
        Verify configuration rejects invalid limits.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        for settings in [{"pca_components": -1}, {"pca_min_reference_samples": 2}, {"pca_min_targets": 9}]:
            with self.subTest(settings=settings), self.assertRaises(ValueError):
                pca.pca_settings(settings)


class AdaptiveTests(unittest.TestCase):
    def settings(self, **overrides):
        """
        Build or evaluate the settings fixture for the regression case.

        :param overrides: Additional keyword arguments forwarded to the wrapped operation.
        :type overrides: dict

        :returns: Constructed or evaluate the settings fixture for the regression case.
        :rtype: dict
        """
        return pca.pca_settings(dict(pca_components="auto", **overrides))

    def test_selects_one_component_and_preserves_case_cnvs(self):
        """
        Verify selects one component and preserves case cnvs.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, refs, sexes = cohort()
        result, qc = denoise(df, refs, sexes, self.settings())
        self.assertEqual(qc["components_removed"], 1)
        self.assertEqual(qc["sample_validation"]["reason"], "validated")
        self.assertAlmostEqual(result.loc[100:119, "corrected_log2_ratio"].median(), -1, delta=0.06)
        self.assertAlmostEqual(result.loc[650:669, "corrected_log2_ratio"].median(), np.log2(1.5), delta=0.06)
        selected = qc["calibration"]["candidates"][1]
        self.assertGreater(selected["median_noise_reduction"], 0.7)
        self.assertGreaterEqual(selected["min_amplitude_retention"], 0.90)
        self.assertEqual(len(selected["fold_metrics"]), 18)
        self.assertEqual(len(selected["injection_metrics"]), 48)
        # QC must be serializable without NaNs or NumPy scalar objects.
        json.dumps(qc, allow_nan=False)

    def test_two_independent_factors_can_select_two_components(self):
        """
        Verify two independent factors can select two components.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, refs, sexes = cohort()
        rng = np.random.default_rng(18)
        profile = rng.normal(0, 0.3, len(df))
        factors = rng.normal(0, 0.15, (2, len(df)))
        scores = [[1, 0], [-1, 0], [0, 1], [0, -1], [0.7, 0.7], [-0.7, -0.7]]
        for col, score in zip(refs, scores):
            df[col] = np.exp2(profile + np.array(score) @ factors + rng.normal(0, 0.015, len(df)))
        df["case_normalized_final"] = np.exp2(profile + factors.sum(axis=0) + rng.normal(0, 0.015, len(df)))
        _, qc = denoise(df, refs, sexes, self.settings())
        self.assertEqual(qc["components_removed"], 2)
        self.assertGreater(qc["calibration"]["candidates"][2]["median_noise_reduction"], 0.8)

    def test_independent_noise_selects_zero_without_altering_depths(self):
        """
        Verify independent noise selects zero without altering depths.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, refs, sexes = cohort()
        rng = np.random.default_rng(18)
        profile = rng.normal(0, 0.8, len(df))
        for col in refs + ["case_normalized_final"]:
            df[col] = np.exp2(profile + rng.normal(0, 0.08, len(df)))
        result, qc = denoise(df, refs, sexes, self.settings())
        self.assertEqual(qc["reason"], "no_validated_component_count")
        np.testing.assert_array_equal(result["normalized_depth"], df["case_normalized_final"])
        np.testing.assert_array_equal(result["raw_log2_ratio"], result["corrected_log2_ratio"])

    def test_component_aligned_with_a_cnv_fails_injection_preservation(self):
        """
        Verify component aligned with a cnv fails injection preservation.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, refs, sexes = cohort()
        rng = np.random.default_rng(18)
        profile = rng.normal(0, 0.3, len(df))
        factor = rng.normal(0, 0.001, len(df))
        factor[334:667] = 0.4
        for col, score in zip(refs, [-1, -0.6, -0.2, 0.2, 0.6, 1]):
            df[col] = np.exp2(profile + score * factor + rng.normal(0, 0.01, len(df)))
        df["case_normalized_final"] = np.exp2(profile + 0.8 * factor + rng.normal(0, 0.01, len(df)))
        result, qc = denoise(df, refs, sexes, self.settings(pca_max_components=1))
        candidate = qc["calibration"]["candidates"][1]
        self.assertIn("cnv_preservation_failed", candidate["rejection_reasons"])
        self.assertLess(candidate["min_amplitude_retention"], 0.10)
        self.assertEqual(qc["components_removed"], 0)
        np.testing.assert_array_equal(result["normalized_depth"], df["case_normalized_final"])

    def test_validation_keeps_minimum_training_reference_count(self):
        """
        Verify validation keeps minimum training reference count.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, refs, sexes = cohort()
        _, qc = denoise(df, refs[:5], sexes, self.settings())
        self.assertEqual(qc["reason"], "insufficient_validation_references")

    def test_many_windows_in_one_region_do_not_satisfy_panel_breadth(self):
        """
        Verify many windows in one region do not satisfy panel breadth.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, refs, sexes = cohort()
        df.loc[:1199, "start"] = np.arange(1200) * 1000
        df.loc[:1199, "end"] = (np.arange(1200) + 1) * 1000
        df.loc[:1199, "exon"] = "one_original_region"
        result, qc = denoise(df, refs, sexes, self.settings())
        self.assertEqual(qc["reason"], "insufficient_independent_regions_or_blocks")
        self.assertEqual(qc["calibration"]["panel"]["original_regions"], 1)
        np.testing.assert_array_equal(result["raw_log2_ratio"], result["corrected_log2_ratio"])

    def test_many_regions_in_one_genomic_block_are_insufficient(self):
        """
        Verify many regions in one genomic block are insufficient.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, refs, sexes = cohort()
        df.loc[:1199, "start"] = np.arange(1200) * 20
        df.loc[:1199, "end"] = np.arange(1200) * 20 + 10
        _, qc = denoise(df, refs, sexes, self.settings())
        self.assertEqual(qc["reason"], "insufficient_independent_regions_or_blocks")
        self.assertEqual(qc["calibration"]["panel"]["genomic_blocks"], 1)

    def test_grouping_does_not_merge_distant_regions_with_the_same_label(self):
        """
        Verify grouping does not merge distant regions with the same label.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        frame = pd.DataFrame({"chr": ["chr1"] * 4 + ["chr2"],
                              "start": [100, 0, 200, 1000, 0],
                              "end": [200, 100, 300, 1100, 100], "exon": "same"})
        groups = pca.target_groups(frame)
        self.assertEqual(len(set(groups[:3])), 1)
        self.assertEqual(len(set(groups)), 3)
        _, blocks, _ = calibration.panel_layout(frame, np.arange(len(frame)))
        self.assertEqual(len(set(blocks[:3])), 1)

    def test_split_windows_do_not_change_the_weight_of_their_region(self):
        """
        Verify split windows do not change the weight of their region.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, refs, sexes = cohort()
        result, qc = denoise(df, refs, sexes, self.settings())
        split = pd.concat([df.iloc[[0]]] * 20 + [df.iloc[1:]], ignore_index=True)
        split.loc[:19, "start"] = np.arange(20) * 10
        split.loc[:19, "end"] = (np.arange(20) + 1) * 10
        expanded, other = denoise(split, refs, sexes, self.settings())
        self.assertEqual(other["components_removed"], qc["components_removed"])
        self.assertEqual(other["calibration"]["panel"]["original_regions"], 1200)
        np.testing.assert_allclose(result["technical_log2"].iloc[1:], expanded["technical_log2"].iloc[20:], atol=1e-5)

    def test_calibration_never_uses_the_case_or_unselected_samples(self):
        """
        Verify calibration never uses the case or unselected samples.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, refs, _ = cohort()
        model, report = calibration.calibrate_reference_pca(df, refs, self.settings())
        altered = df.copy()
        altered["case_normalized_final"] = np.nan
        altered["unused_normalized_final"] = 1e30
        other, other_report = calibration.calibrate_reference_pca(altered, refs, self.settings())
        self.assertEqual(report, other_report)
        np.testing.assert_array_equal(model.components, other.components)

    def test_held_out_reference_does_not_determine_training_target_mask(self):
        """
        Verify held out reference does not determine training target mask.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, refs, _ = cohort()
        df.loc[0, refs[0]] = 0
        original = calibration.reference_basis
        calls = []

        def record(frame, columns, settings, weighted=False):
            """
            Build or evaluate the record fixture for the regression case.

            :param frame: Input table; row and column requirements are described above.
            :type frame: pandas.DataFrame
            :param columns: Column names to select, in output order.
            :type columns: sequence[str]
            :param settings: Settings controlling filtering, normalization or the current operation.
            :type settings: dict
            :param weighted: Weight target groups or observations when fitting the reference
                decomposition. Defaults to ``False``.
            :type weighted: bool

            :returns: Constructed or evaluate the record fixture for the regression case.
            :rtype: tuple[object, object]
            """
            basis, reason = original(frame, columns, settings, weighted)
            calls.append((list(columns), basis.indices.copy()))
            return basis, reason

        with patch.object(calibration, "reference_basis", side_effect=record):
            calibration.calibrate_reference_pca(df, refs, self.settings(pca_max_components=1))
        self.assertNotIn(0, calls[0][1])  # Full reference fit excludes the zero.
        held_out_fit = next(indices for columns, indices in calls if columns == refs[1:])
        self.assertIn(0, held_out_fit)  # The held-out zero cannot exclude a training feature.
        self.assertTrue(all("case_normalized_final" not in columns for columns, _ in calls))

    def test_clean_case_declines_a_validated_reference_model(self):
        """
        Verify clean case declines a validated reference model.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, refs, sexes = cohort()
        df["case_normalized_final"] = np.median(df[refs].to_numpy(), axis=1)
        result, qc = denoise(df, refs, sexes, self.settings())
        self.assertEqual(qc["calibration"]["selected_components"], 1)
        self.assertEqual(qc["reason"], "sample_has_no_validated_noise_benefit")
        np.testing.assert_array_equal(result["raw_log2_ratio"], result["corrected_log2_ratio"])

    def test_zero_noise_does_not_count_as_noise_reduction(self):
        """
        Verify zero noise does not count as noise reduction.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        count = 300
        model = pca.ReferencePCA(
            np.arange(count), np.zeros(count), np.ones((1, count)) / np.sqrt(count),
            np.ones(count), np.zeros(count), np.ones(1), np.ones(count), np.ones(1))
        folds = calibration.validate_projection(
            model, np.zeros(count), np.ones(count), np.repeat([0, 1, 2], 100), self.settings())
        self.assertTrue(all(row["noise_reduction"] == 0 for row in folds))

    def test_case_windows_cannot_replace_independent_projection_regions(self):
        """
        Verify case windows cannot replace independent projection regions.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, refs, sexes = cohort()
        df.loc[:1199, "exon"] = [f"G{i // 2}" for i in range(1200)]
        df.loc[:1199, "end"] = df.loc[:1199, "start"] + 300
        keep = np.zeros(1200, dtype=bool)
        for start in (0, 334, 668):
            keep[start:start + 40] = True
        df.loc[np.flatnonzero(~keep), "case_normalized_final"] = 0
        _, qc = denoise(df, refs, sexes, self.settings())
        self.assertEqual(qc["reason"], "insufficient_block_validation_support")
        self.assertEqual(qc["components_removed"], 0)

    def test_case_outside_reference_support_declines_correction(self):
        """
        Verify case outside reference support declines correction.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, refs, sexes = cohort()
        valid = df[refs[-1]].to_numpy() > 0
        center = np.log2(np.median(df[refs].to_numpy()[valid], axis=1))
        logs = np.log2(df[refs[-1]].to_numpy()[valid])
        df.loc[valid, "case_normalized_final"] = np.exp2(center + 20 * (logs - center))
        _, qc = denoise(df, refs, sexes, self.settings())
        self.assertEqual(qc["reason"], "projection_outside_reference_support")

    def test_calibration_reused_for_another_case_with_the_same_references(self):
        """
        Verify calibration reused for another case with the same references.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, refs, sexes = cohort()
        background = ratio.sex_matched_reference_matrix(df, refs, "Male", sexes)
        cache = {}
        settings = self.settings()
        pca.denoise_sample(df, "case_normalized_final", refs, background, settings, cache)
        df["second_normalized_final"] = df["case_normalized_final"] * 1.01
        with patch.object(calibration, "calibrate_reference_pca", side_effect=AssertionError("Unexpected calibration")):
            _, qc = pca.denoise_sample(df, "second_normalized_final", refs[::-1], background[:, ::-1], settings, cache)
        self.assertEqual(qc["components_removed"], 1)

    def test_invalid_adaptive_settings_are_rejected(self):
        """
        Verify invalid adaptive settings are rejected.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        for values in [{"pca_components": "bad"}, {"pca_max_components": 0},
                       {"pca_min_noise_reduction": np.nan}, {"pca_min_noise_reduction": 1},
                       {"pca_min_cnv_retention": 0}, {"pca_min_cnv_retention": np.inf}]:
            with self.subTest(values=values), self.assertRaises(ValueError):
                pca.pca_settings(values)


class PipelineTests(unittest.TestCase):
    def setUp(self):
        """
        Create isolated inputs and reference data for each test case.

        :returns: None.
        :rtype: None
        """
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.df, self.references, self.sexes = cohort(targets=1000)
        path = self.root / "normalized.bed"
        self.df.to_csv(path, sep="\t", index=False)
        self.sample = SampleStub(
            name="case", sample_folder=str(self.root), analyzable="True", gender="Male",
            references=[(column.removesuffix("_normalized_final"), 0.99) for column in self.references],
            analysis_json={},
        )
        self.analysis = {
            "output_dir": str(self.root), "output_name": "cohort", "offtarget": False,
            "normalized_depth": str(path), "reference_sexes": self.sexes,
            "experimental_pca": True,
        }

    def test_corrected_ratios_and_hmm_use_the_same_depths_and_background(self):
        """
        Verify corrected ratios and hmm use the same depths and background.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        ratio.calculate_coverage_ratios([self.sample], self.analysis)
        sidecar = pca.load_pca_depth(self.analysis["pca_depth_files"]["case"], self.df)
        ratios = pd.read_csv(self.sample.ratio_file, sep="\t")
        np.testing.assert_array_equal(ratios["case_ratio"], sidecar["corrected_log2_ratio"])
        observations = hmmnb.calculate_positional_mean_variance([self.sample], self.analysis)
        for i in [0, 100, 110, 650, 660]:
            item = observations["chr1"][i]["case"]
            self.assertAlmostEqual(item["normalized_depth"], sidecar.loc[i, "normalized_depth"])
            self.assertAlmostEqual(item["bg_mean"], sidecar.loc[i, "bg_mean"], places=6)
            self.assertAlmostEqual(item["bg_std"], sidecar.loc[i, "bg_std"], places=6)
        with open(self.analysis["pca_qc"]) as handle:
            self.assertEqual(json.load(handle)["samples"]["case"]["status"], "applied")
        self.assertIn("pca_denoising", self.sample.analysis_json)

    def test_unchanged_inputs_reuse_pca_fit_and_restore_report(self):
        """
        Verify unchanged inputs reuse pca fit and restore report.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        ratio.calculate_coverage_ratios([self.sample], self.analysis)
        report = copy.deepcopy(self.sample.analysis_json["pca_denoising"])
        before = Path(self.sample.ratio_file).stat().st_mtime_ns
        self.sample.analysis_json.clear()
        with patch.object(pca, "fit_reference_pca", side_effect=AssertionError("Unexpected PCA refit")):
            ratio.calculate_coverage_ratios([self.sample], self.analysis)
        self.assertEqual(self.sample.analysis_json["pca_denoising"], report)
        self.assertEqual(Path(self.sample.ratio_file).stat().st_mtime_ns, before)

    def test_component_changes_invalidate_cached_ratios(self):
        """
        Verify component changes invalidate cached ratios.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        ratio.calculate_coverage_ratios([self.sample], self.analysis)
        self.analysis["pca_components"] = 0
        ratio.calculate_coverage_ratios([self.sample], self.analysis)
        actual = pd.read_csv(self.sample.ratio_file, sep="\t")["case_ratio"]
        original = ratio.compute_log2_ratios(self.df, "case_normalized_final", self.references, "Male", self.sexes)
        np.testing.assert_array_equal(actual, original)
        self.assertEqual(self.sample.analysis_json["pca_denoising"]["components_removed"], 0)

    def test_disabling_pca_restores_original_pipeline(self):
        """
        Verify disabling pca restores original pipeline.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        ratio.calculate_coverage_ratios([self.sample], self.analysis)
        self.analysis["experimental_pca"] = False
        ratio.calculate_coverage_ratios([self.sample], self.analysis)
        self.assertEqual(self.analysis["pca_depth_files"], {})
        self.assertNotIn("pca_denoising", self.sample.analysis_json)
        actual = pd.read_csv(self.sample.ratio_file, sep="\t")["case_ratio"]
        original = ratio.compute_log2_ratios(self.df, "case_normalized_final", self.references, "Male", self.sexes)
        np.testing.assert_array_equal(actual, original)
        observations = hmmnb.calculate_positional_mean_variance([self.sample], self.analysis)
        self.assertAlmostEqual(observations["chr1"][0]["case"]["normalized_depth"], self.df.loc[0, "case_normalized_final"])

    def test_target_alignment_is_checked_before_reusing_depths(self):
        """
        Verify target alignment is checked before reusing depths.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        ratio.calculate_coverage_ratios([self.sample], self.analysis)
        with self.assertRaisesRegex(RuntimeError, "target order"):
            pca.load_pca_depth(self.analysis["pca_depth_files"]["case"], self.df.iloc[::-1])

    def test_disabled_mode_does_not_fit_pca_or_write_experimental_files(self):
        """
        Verify disabled mode does not fit pca or write experimental files.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.analysis["experimental_pca"] = False
        with patch.object(pca, "fit_reference_pca", side_effect=AssertionError("Unexpected PCA fit")):
            ratio.calculate_coverage_ratios([self.sample], self.analysis)
        self.assertEqual(list(self.root.glob("*.pca.*")), [])

    def test_hmm_honors_all_selected_references(self):
        """
        Verify hmm honors all selected references.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        refs = [f"R{i}_normalized_final" for i in range(15)]
        df = self.df.copy()
        for i, col in enumerate(refs):
            df[col] = i + 1.0
        df.to_csv(self.analysis["normalized_depth"], sep="\t", index=False)
        self.sample.references = [(col.removesuffix("_normalized_final"), 1.0) for col in refs]
        observations = hmmnb.calculate_positional_mean_variance([self.sample], self.analysis)
        self.assertEqual(observations["chr1"][0]["case"]["bg_mean"], 8.0)

    def test_real_hmm_segments_injected_cnvs_with_one_tsv_row_per_target(self):
        """
        Verify real hmm segments injected cnvs with one tsv row per target.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        ratio.calculate_coverage_ratios([self.sample], self.analysis)
        segment.custom_hmm_seg([self.sample], self.analysis)
        with open(self.sample.segment_extended_file) as handle:
            extended = [line.rstrip("\n").split("\t") for line in handle]
        with open(self.sample.segment_file_map) as handle:
            mapped = [line.rstrip("\n").split("\t") for line in handle]
        self.assertEqual(len(extended), len(self.df))
        self.assertEqual(len(mapped), len(self.df))
        self.assertTrue(all(len(row) == 11 for row in extended))
        self.assertTrue(all(len(row) == 10 for row in mapped))
        for row in extended:
            posterior = json.loads(row[-1])
            self.assertAlmostEqual(sum(posterior), 1.0, places=6)
        states = {row[3]: int(row[-2]) for row in mapped}
        self.assertTrue(all(states[f"T{i}"] == 1 for i in range(100, 120)))
        self.assertTrue(all(states[f"T{i}"] == 3 for i in range(650, 670)))

    def test_auto_mode_reaches_the_hmm_and_cache_preserves_selection(self):
        """
        Verify auto mode reaches the hmm and cache preserves selection.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.analysis["pca_components"] = "auto"
        ratio.calculate_coverage_ratios([self.sample], self.analysis)
        first = copy.deepcopy(self.sample.analysis_json["pca_denoising"])
        self.assertEqual(first["components_removed"], 1)
        with patch.object(calibration, "calibrate_reference_pca", side_effect=AssertionError("Unexpected calibration")):
            ratio.calculate_coverage_ratios([self.sample], self.analysis)
        self.assertEqual(self.sample.analysis_json["pca_denoising"], first)
        segment.custom_hmm_seg([self.sample], self.analysis)
        with open(self.sample.segment_file_map) as handle:
            rows = [line.rstrip("\n").split("\t") for line in handle]
        states = {row[3]: int(row[-2]) for row in rows}
        self.assertTrue(all(states[f"T{i}"] == 1 for i in range(100, 120)))
        self.assertTrue(all(states[f"T{i}"] == 3 for i in range(650, 670)))

    def test_auto_threshold_change_invalidates_cached_pca_and_ratios(self):
        """
        Verify auto threshold change invalidates cached pca and ratios.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.analysis["pca_components"] = "auto"
        ratio.calculate_coverage_ratios([self.sample], self.analysis)
        self.analysis["pca_min_noise_reduction"] = 0.99
        ratio.calculate_coverage_ratios([self.sample], self.analysis)
        self.assertEqual(self.sample.analysis_json["pca_denoising"]["components_removed"], 0)
        actual = pd.read_csv(self.sample.ratio_file, sep="\t")["case_ratio"]
        original = ratio.compute_log2_ratios(self.df, "case_normalized_final", self.references, "Male", self.sexes)
        np.testing.assert_array_equal(actual, original)

    def test_auto_mode_does_not_create_cnv_states_in_a_negative_case(self):
        """
        Verify auto mode does not create cnv states in a negative case.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.analysis["pca_components"] = "auto"
        self.df.loc[100:119, "case_normalized_final"] *= 2
        self.df.loc[650:669, "case_normalized_final"] /= 1.5
        self.df.to_csv(self.analysis["normalized_depth"], sep="\t", index=False)
        ratio.calculate_coverage_ratios([self.sample], self.analysis)
        self.assertEqual(self.sample.analysis_json["pca_denoising"]["components_removed"], 1)
        segment.custom_hmm_seg([self.sample], self.analysis)
        with open(self.sample.segment_file_map) as handle:
            rows = [line.rstrip("\n").split("\t") for line in handle]
        states = {row[3]: int(row[-2]) for row in rows}
        self.assertTrue(all(states[f"T{i}"] == 2 for i in range(1000)))


if __name__ == "__main__":
    unittest.main()


class SingleExonHeldoutTests(unittest.TestCase):
    """Single-exon noise must live in the same PCA space as the case."""

    def test_heldout_residuals_remove_the_factor_only_where_corrected(self):
        """
        Verify heldout residuals remove the factor only where corrected.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, references, _ = cohort()
        settings = pca.pca_settings({"experimental_pca": True})
        held = pca.heldout_reference_log2(df, references, settings, 1)
        auto = slice(0, 1200)
        self.assertTrue(np.isfinite(held[auto]).all())
        self.assertTrue(np.isnan(held[1200:]).all())          # chrX/chrY/windows untouched
        from modules import single_exon as se
        raw = se.leave_one_out_log2(df[references].to_numpy())
        self.assertLess(np.nanstd(held[auto]), 0.5 * np.nanstd(raw[auto]))
        # predictive, not in-sample: held-out spread is not below the pure noise
        self.assertGreater(np.nanstd(held[auto]), 0.015)

    def test_single_exon_stats_use_heldout_spread(self):
        """
        Verify single exon stats use heldout spread.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        from modules import single_exon as se
        df, references, sexes = cohort()
        frame, report = denoise(df, references, sexes)
        sample = SampleStub(name="case", gender="Male", offtarget_references=None,
                            references=[(c[: -len("_normalized_final")], 0.99) for c in references],
                            analysis_json={"pca_denoising": report})
        heldout = pca.single_exon_heldout(df, sample, {"experimental_pca": True})
        self.assertIsNotNone(heldout)
        case_log2 = frame["corrected_log2_ratio"].to_numpy()
        plain = se.sample_target_stats(df, sample, sexes, case_log2)
        held = se.sample_target_stats(df, sample, sexes, case_log2, heldout)
        self.assertEqual(held.attrs["noise_model"], "pca_heldout")
        self.assertEqual(plain.attrs["noise_model"], "leave_one_out")
        self.assertLess(held.attrs["typical_sd"], plain.attrs["typical_sd"])
        deletion = slice(100, 120)
        self.assertGreater(np.median(np.abs(held["target_z"].to_numpy()[deletion])),
                           np.median(np.abs(plain["target_z"].to_numpy()[deletion])))

    def test_no_heldout_without_applied_pca(self):
        """
        Verify no heldout without applied pca.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df, references, _ = cohort()
        sample = SampleStub(name="case", analysis_json={"pca_denoising": {"status": "skipped"}})
        self.assertIsNone(pca.single_exon_heldout(df, sample, {"experimental_pca": True}))
