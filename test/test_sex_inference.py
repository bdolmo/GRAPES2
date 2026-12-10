import os
import tempfile
import unittest
from types import SimpleNamespace

import pandas as pd

from modules import sex_inference as si


def _ontarget(auto=(1000.0, 1000, 50), x=(0, 0, 0), y=(0, 0, 0)):
    """
    Build or evaluate the ontarget fixture for the regression case.

    :param auto: Use automatic rather than fixed PCA component selection. Defaults to
        ``(1000.0, 1000, 50)``.
    :type auto: bool
    :param x: Observed values used by the numerical calculation. Defaults to ``(0, 0, 0)``.
    :type x: array-like
    :param y: Response labels used by the test classifier. Defaults to ``(0, 0, 0)``.
    :type y: array-like

    :returns: Constructed or evaluate the ontarget fixture for the regression case.
    :rtype: dict
    """
    return {"autosome": list(auto), "chrX": list(x), "chrY": list(y)}


def _offtarget(auto=(5000, 1_000_000), x=(0, 0), y=(0, 0)):
    """
    Build or evaluate the offtarget fixture for the regression case.

    :param auto: Use automatic rather than fixed PCA component selection. Defaults to
        ``(5000, 1000000)``.
    :type auto: bool
    :param x: Observed values used by the numerical calculation. Defaults to ``(0, 0)``.
    :type x: array-like
    :param y: Response labels used by the test classifier. Defaults to ``(0, 0)``.
    :type y: array-like

    :returns: Constructed or evaluate the offtarget fixture for the regression case.
    :rtype: dict
    """
    return {"autosome": list(auto), "chrX": list(x), "chrY": list(y)}


class ClassificationTests(unittest.TestCase):
    def test_typical_and_atypical_complements(self):
        """
        Verify typical and atypical complements.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        cases = {
            (1.0, 0.0): ("Female", "XX"),
            (0.5, 0.5): ("Male", "XY"),
            (1.0, 0.5): ("Male", "XXY"),
            (0.5, 0.01): ("Female", "X"),
            (1.5, 0.0): ("Female", "XXX"),
        }
        for (x, y), (sex, karyotype) in cases.items():
            result = si.classify_sex(x, y)
            self.assertEqual((result["sex"], result["karyotype"]), (sex, karyotype), (x, y))
            self.assertEqual(result["sex_basis"], "chrY")

    def test_falls_back_to_chrX_when_chrY_is_unavailable_or_ambiguous(self):
        """
        Verify falls back to chrX when chrY is unavailable or ambiguous.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        result = si.classify_sex(0.52, None)
        self.assertEqual((result["sex"], result["sex_basis"], result["karyotype"]), ("Male", "chrX_only", "unknown"))
        result = si.classify_sex(0.98, 0.1)
        self.assertEqual((result["sex"], result["chrY_state"]), ("Female", "ambiguous"))
        result = si.classify_sex(0.7, None)
        self.assertEqual(result["sex"], "Undefined")

    def test_ambiguous_x_ratio_has_no_copy_number(self):
        """
        Verify ambiguous x ratio has no copy number.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        copies, probabilities = si.predict_chrX_copies(0.75)
        self.assertIsNone(copies)
        self.assertAlmostEqual(sum(probabilities.values()), 1.0)

    def test_reference_sex_requires_typical_karyotype(self):
        """
        Verify reference sex requires typical karyotype.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertEqual(si.reference_sex("Male", "XY"), "Male")
        self.assertEqual(si.reference_sex("Male", "XXY"), "Undefined")
        self.assertEqual(si.reference_sex("Female", "unknown"), "Undefined")


class SourceSelectionTests(unittest.TestCase):
    def test_prefers_ontarget_x_and_uses_offtarget_y(self):
        """
        Verify prefers ontarget x and uses offtarget y.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        result = si.infer_sex(
            _ontarget(x=(250.0, 500, 20)),          # on-target X ratio 0.5
            _offtarget(x=(2600, 1_000_000), y=(2400, 1_000_000)),
        )
        self.assertEqual(result["chrX_source"], "on_target")
        self.assertEqual(result["chrY_source"], "off_target")
        self.assertEqual(result["karyotype"], "XY")

    def test_offtarget_x_when_panel_lacks_chrX_targets(self):
        """
        Verify offtarget x when panel lacks chrX targets.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        result = si.infer_sex(_ontarget(x=(10.0, 10, 2)), _offtarget(x=(5000, 1_000_000), y=(10, 1_000_000)))
        self.assertEqual(result["chrX_source"], "off_target")
        self.assertEqual(result["karyotype"], "XX")

    def test_too_few_offtarget_reads(self):
        """
        Verify too few offtarget reads.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        result = si.infer_sex(_ontarget(x=(1000.0, 1000, 20)), _offtarget(auto=(100, 1_000_000), y=(50, 1_000)))
        self.assertEqual(result["chrY_source"], "unavailable")
        self.assertEqual((result["sex"], result["sex_basis"]), ("Female", "chrX_only"))


class RegionTests(unittest.TestCase):
    def test_remove_par(self):
        """
        Verify remove par.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        par = si.PAR_REGIONS["hg38"]["X"]
        self.assertEqual(
            si.remove_par("chrX", 0, 3_000_000, par),
            [("chrX", 0, 10_000), ("chrX", 2_781_479, 3_000_000)],
        )

    def test_exclude_near_targets_handles_chr_prefix(self):
        """
        Verify exclude near targets handles chr prefix.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        windows = [("chr1", 0, 1000, "autosome"), ("chr1", 10_000, 11_000, "autosome"), ("chrY", 0, 500, "chrY")]
        kept = si.exclude_near_targets(windows, [("1", 2500, 2600)], padding=2000)
        self.assertEqual(kept, windows[1:])

    def test_ontarget_depths_skip_par_and_count_groups(self):
        """
        Verify ontarget depths skip par and count groups.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        raw = pd.DataFrame(
            {
                "chr": ["chr1", "chrX", "chrX", "chrY"],
                "start": [100, 1_000_000, 50_000_000, 3_000_000],
                "end": [200, 1_000_100, 50_000_100, 3_000_100],
                "S": [40, 99, 20, 20],
            }
        )
        totals = si.ontarget_depths(raw, "S", "hg38")
        self.assertEqual(totals["autosome"], [40.0, 100, 1])
        self.assertEqual(totals["chrX"], [20.0, 100, 1])  # PAR target skipped
        self.assertEqual(totals["chrY"], [20.0, 100, 1])


class OfftargetCountTests(unittest.TestCase):
    def test_counts_filter_reads(self):
        """
        Verify counts filter reads.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        import pysam

        with tempfile.TemporaryDirectory() as tmp:
            bam_path = os.path.join(tmp, "t.bam")
            header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 100_000}, {"SN": "chrY", "LN": 100_000}]}
            with pysam.AlignmentFile(bam_path, "wb", header=header) as out:
                specs = [  # (contig, pos, mapq, flag)
                    (0, 1000, 60, 0), (0, 1100, 60, 0), (0, 1200, 5, 0),       # one low MAPQ
                    (0, 1300, 60, 1024), (0, 1400, 60, 256),                  # duplicate, secondary
                    (0, 50, 60, 0),                                           # starts before window
                    (1, 2000, 60, 0),
                ]
                for i, (tid, pos, mapq, flag) in enumerate(sorted(specs, key=lambda s: (s[0], s[1]))):
                    read = pysam.AlignedSegment()
                    read.query_name = f"r{i}"
                    read.query_sequence = "A" * 100
                    read.flag = flag
                    read.reference_id = tid
                    read.reference_start = pos
                    read.mapping_quality = mapq
                    read.cigarstring = "100M"
                    read.query_qualities = pysam.qualitystring_to_array("I" * 100)
                    out.write(read)
            pysam.index(bam_path)

            windows = [("chr1", 900, 2000, "autosome"), ("Y", 1500, 2500, "chrY")]
            totals = si.count_offtarget_reads(bam_path, windows)
        self.assertEqual(totals["autosome"], [2, 1100])
        self.assertEqual(totals["chrY"], [0, 0])  # 'Y' is not a contig here: skipped

    def test_infer_sample_sexes_without_bams_uses_ontarget(self):
        """
        Verify infer sample sexes without bams uses ontarget.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as tmp:
            raw_path = os.path.join(tmp, "raw.bed")
            rows = [("chr1", i * 1000, i * 1000 + 100, 100) for i in range(30)]
            rows += [("chrX", 10_000_000 + i * 1000, 10_000_000 + i * 1000 + 100, 50) for i in range(12)]
            pd.DataFrame(rows, columns=["chr", "start", "end", "S"]).to_csv(raw_path, sep="\t", index=False)

            class Stub(SimpleNamespace):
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

            sample = Stub(name="S", bam=os.path.join(tmp, "missing.bam"), analysis_json={})
            si.infer_sample_sexes(
                [sample], {"unified_raw_depth": raw_path, "genome_version": "hg38", "threads": 1}
            )
        self.assertEqual(sample.gender, "Male")
        self.assertEqual(sample.sex_inference["sex_basis"], "chrX_only")
        self.assertIn("sex_inference", sample.analysis_json)


class CalibrationTests(unittest.TestCase):
    # Observed on-target chrX/autosome ratios from an Agilent CRE V4 cohort,
    # with chrY/autosome (male ~1.25, female ~0.01)
    OBSERVED = [(1.391, 0.0093), (0.8165, 1.2507), (0.7712, 1.2561), (0.7121, 1.2087),
                (0.7259, 1.2165), (0.8566, 1.30), (1.5515, 0.0117), (0.7759, 1.343),
                (1.4765, 0.0114), (1.4559, 0.0116), (0.7458, 1.2992), (1.5207, 0.0107)]

    def _results(self):
        """
        Build or evaluate the results fixture for the regression case.

        :returns: Constructed or evaluate the results fixture for the regression case.
        :rtype: list
        """
        out = []
        for x, y in self.OBSERVED:
            r = si.classify_sex(x, y)
            r.update({"chrX_source": "on_target", "chrX_ratio_observed": x})
            out.append(r)
        return out

    def test_uncalibrated_scale_gives_atypical_karyotypes(self):
        """
        Verify uncalibrated scale gives atypical karyotypes.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        karyotypes = {r["karyotype"] for r in self._results()}
        self.assertNotIn("XX", karyotypes)
        self.assertIn("XXX", karyotypes)

    def test_cohort_calibration_recovers_xx_and_xy(self):
        """
        Verify cohort calibration recovers xx and xy.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        results = self._results()
        calibration = si.estimate_chrX_calibration(results)
        self.assertAlmostEqual(calibration["on_target"]["factor"], 0.67, delta=0.03)
        karyotypes = [si.apply_chrX_calibration(r, calibration)["karyotype"] for r in results]
        expected = ["XX" if y < 0.05 else "XY" for _, y in self.OBSERVED]
        self.assertEqual(karyotypes, expected)
        fixed = si.apply_chrX_calibration(results[0], calibration)
        self.assertEqual(fixed["chrX_ratio_observed"], 1.391)
        self.assertEqual(fixed["chrX_source"], "on_target")

    def test_no_calibration_with_too_few_anchored_samples(self):
        """
        Verify no calibration with too few anchored samples.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertEqual(si.estimate_chrX_calibration(self._results()[:2]), {})

    def test_reference_sex_uses_chrY_when_chrX_copies_unknown(self):
        """
        Verify reference sex uses chrY when chrX copies unknown.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertEqual(si.reference_sex("Male", "unknown", "chrY"), "Male")
        self.assertEqual(si.reference_sex("Male", "unknown", "chrX_only"), "Undefined")
        self.assertEqual(si.reference_sex("Female", "XXX", "chrY"), "Undefined")


if __name__ == "__main__":
    unittest.main()


class OfftargetChrYTests(unittest.TestCase):
    """Off-target chrY overlaps between sexes, so chrX decides in between."""

    def test_overlapping_chrY_follows_chrX(self):
        # observed on AGILENT_GLOBAL_V2: (chrX, chrY) of known males/females
        """
        Verify overlapping chrY follows chrX.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        cases = {(0.50, 0.196): "XY", (0.47, 0.259): "XY", (0.49, 0.2255): "XY",
                 (0.95, 0.2707): "XX", (0.96, 0.15): "XX", (0.88, 0.0333): "XX", (0.47, 0.60): "XY"}
        for (x, y), karyotype in cases.items():
            r = si.classify_sex(x, y, "off_target")
            self.assertEqual(r["karyotype"], karyotype, (x, y))
            self.assertEqual(r["sex"], "Male" if karyotype == "XY" else "Female")

    def test_clear_chrY_still_decides(self):
        """
        Verify clear chrY still decides.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertEqual(si.classify_sex(1.0, 0.55, "off_target")["karyotype"], "XXY")
        self.assertEqual(si.classify_sex(0.5, 0.01, "off_target")["karyotype"], "X")

    def test_ambiguous_chrX_and_chrY_stay_undetermined(self):
        """
        Verify ambiguous chrX and chrY stay undetermined.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        r = si.classify_sex(0.74, 0.2, "off_target")
        self.assertEqual((r["sex"], r["karyotype"]), ("Undefined", "unknown"))

    def test_ontarget_threshold_is_unchanged(self):
        """
        Verify ontarget threshold is unchanged.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertEqual(si.classify_chrY(0.2, "on_target"), "present")
        self.assertEqual(si.classify_chrY(0.2, "off_target"), "ambiguous")

    def test_calibration_keeps_the_chrY_source(self):
        """
        Verify calibration keeps the chrY source.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        r = si.classify_sex(0.47, 0.2, "off_target")
        r.update(chrX_source="on_target", chrY_source="off_target", chrX_ratio_observed=0.47)
        out = si.apply_chrX_calibration(r, {"on_target": {"factor": 1.06}})
        self.assertEqual((out["sex"], out["karyotype"], out["chrY_state"]), ("Male", "XY", "ambiguous"))


