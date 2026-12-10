"""Regression cases for PAR boundaries, sex scaling and biological CN."""

import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd

from modules import ploidy
from modules.call import call_raw_cnvs
from modules.hmmnb import CustomHMM
from modules.normalize import gc_normalize_matrix, normalized_per_base_value, per_base_divisors
from modules.ratio import compute_log2_ratios, sex_matched_reference_matrix
from modules.reference_panel import sex_adjusted_matrix
from modules.segment import merge_segments
from modules.sex_inference import PAR_REGIONS
from modules.single_exon import assess, cn_posteriors, cohort_log2
from modules.vcf import define_genotype_based_on_cn
from modules.utils import compress_and_index_bed


def targets(build="hg38"):
    """
    One interval per requested region, plus unsupported representations.

    :param build: Reference build used to select PAR coordinates: hg19 or hg38. Defaults to
        ``'hg38'``.
    :type build: str

    :returns: One interval per requested region, plus unsupported representations.
    :rtype: pandas.DataFrame
    """
    df = pd.DataFrame({
        "chr": ["chr1", "chrX", "chrX", "chrX", "chrY", "chrY", "chrX"],
        "start": [100, 10_000_000, 100_000, 155_800_000, 10_000_000, 100_000, 2_781_470],
        "end": [200, 10_000_100, 100_100, 155_800_100, 10_000_100, 100_100, 2_781_490],
    })
    df.attrs["genome_version"] = build
    return df


class RegionalPloidyTests(unittest.TestCase):
    def test_requested_copy_number_table(self):
        """
        Verify requested copy number table.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df = targets()
        np.testing.assert_equal(ploidy.expected_copies(df, "XX"), [2, 2, 2, 2, 0, np.nan, np.nan])
        np.testing.assert_equal(ploidy.expected_copies(df, "XY"), [2, 1, 2, 2, 1, np.nan, np.nan])

    def test_half_open_boundaries_both_builds_and_aliases(self):
        """
        Verify half open boundaries both builds and aliases.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        for build, chromosomes in PAR_REGIONS.items():
            for chrom, intervals in chromosomes.items():
                for i, (start, end) in enumerate(intervals, 1):
                    left = start - 1
                    with self.subTest(build=build, chrom=chrom, par=i):
                        for alias in (chrom, f"chr{chrom}"):
                            self.assertEqual(ploidy.region(alias, left, end, build), f"{chrom}_PAR{i}")
                            self.assertEqual(ploidy.region(alias, left - 1, left, build), f"{chrom}_NONPAR")
                            self.assertEqual(ploidy.region(alias, end, end + 1, build), f"{chrom}_NONPAR")
                            self.assertEqual(ploidy.region(alias, left - 1, left + 1, build), "BOUNDARY")
                            self.assertEqual(ploidy.region(alias, end - 1, end + 1, build), "BOUNDARY")

    def test_build_is_used_rather_than_assumed(self):
        """
        Verify build is used rather than assumed.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertEqual(ploidy.region("X", 2_750_000, 2_750_100, "hg38"), "X_PAR1")
        self.assertEqual(ploidy.region("X", 2_750_000, 2_750_100, "hg19"), "X_NONPAR")
        with self.assertRaises(ValueError):
            ploidy.region("X", 1, 2, "unsupported")

    def test_cross_sex_scaling_leaves_par_diploid(self):
        """
        Verify cross sex scaling leaves par diploid.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df = targets()
        df["F_normalized_final"] = [1, 1, 1, 1, 0, 0, 1]
        df["M_normalized_final"] = [1, .5, 1, 1, .5, .5, .75]
        matrix = sex_matched_reference_matrix(df, ["F_normalized_final", "M_normalized_final"], "Male", {"F": "Female", "M": "Male"})
        np.testing.assert_allclose(matrix[:4], [[1, 1], [.5, .5], [np.nan, 1], [np.nan, 1]], equal_nan=True)
        self.assertTrue(np.isnan(matrix[4, 0]))
        self.assertEqual(matrix[4, 1], .5)
        self.assertTrue(np.isnan(matrix[5:]).all())
        ratio = compute_log2_ratios(df, "M_normalized_final", [], matrix=matrix)
        np.testing.assert_equal(ratio.to_numpy()[:5], [0, 0, 0, 0, 0])

    def test_no_incompatible_fallback_for_y_or_undefined_sex(self):
        """
        Verify no incompatible fallback for y or undefined sex.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df = targets()
        df["F_normalized_final"] = 1.
        matrix = sex_matched_reference_matrix(df, ["F_normalized_final"], "Male", {"F": "Female"})
        self.assertTrue(np.isnan(matrix[4:]).all())
        unknown = sex_matched_reference_matrix(df, ["F_normalized_final"], "Undefined", {"F": "Female"})
        self.assertTrue(np.isnan(unknown[1]).all())
        self.assertEqual(unknown[0, 0], 1.)
        self.assertTrue(np.isnan(unknown[[2, 3]]).all())

    def test_panel_and_recurrence_do_not_double_xy_par(self):
        """
        Verify panel and recurrence do not double xy par.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df = targets().iloc[:5].copy()
        for name, depth in (("M", [1, .5, 1, 1, .5]), ("F", [1, 1, 1, 1, 0])):
            df[f"norm:{name}"] = depth
            df[f"{name}_normalized_final"] = depth
        sexes = {"M": "Male", "F": "Female"}
        matrix = sex_adjusted_matrix(df, ["M", "F"], sexes)
        np.testing.assert_equal(matrix[:4], np.ones((4, 2)))
        self.assertTrue(np.isnan(matrix[4, 1]))
        _, recurrence = cohort_log2(df, sexes)
        np.testing.assert_equal(recurrence[:4], np.zeros((4, 2)))

    def test_unmasked_par_depth_difference_does_not_create_false_deletion(self):
        # Both complements have two PAR copies, but ambiguous alignments
        # can distribute XY reads between X and Y. Biological CN alone is
        # insufficient to scale the observed X counts across sexes.
        """
        Verify unmasked par depth difference does not create false deletion.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        df = targets().iloc[[2]].copy()
        df["F_normalized_final"] = 1.
        df["M_normalized_final"] = .5
        df["case_normalized_final"] = .5
        matrix = sex_matched_reference_matrix(df, ["F_normalized_final", "M_normalized_final"], "Male", {"F": "Female", "M": "Male"})
        ratio = compute_log2_ratios(df, "case_normalized_final", [], matrix=matrix)
        self.assertEqual(ratio.iloc[0], 0.)
        _, recurrence = cohort_log2(df, {"F": "Female", "M": "Male", "case": "Male"})
        np.testing.assert_equal(recurrence, np.zeros((1, 3)))

    def test_noise_filter_retains_coordinates_and_uses_within_sex_par_variation(self):
        """
        Verify noise filter retains coordinates and uses within sex par variation.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        from modules.noise_filter import row_robust_cv
        df = targets().iloc[[2]].copy()
        sexes = {}
        for sex, baseline in (("Male", .5), ("Female", 1.)):
            for i, noise in enumerate((-.01, 0., .01)):
                name = f"{sex}{i}"
                df[f"{name}_normalized_final"] = baseline * (1 + noise)
                sexes[name] = sex
        cv, n = row_robust_cv(df, sexes)
        self.assertEqual(n[0], 6)
        self.assertLess(cv[0], .05)

    def test_gc_fit_preserves_regional_copy_levels(self):
        # Enough autosomal rows to fit a GC bin. Chromosome-wide X loss must
        # not change the autosomal scale or be normalized back to baseline.
        """
        Verify gc fit preserves regional copy levels.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        auto = np.array([True] * 60 + [False] * 4)
        counts = np.array([100.] * 60 + [50., 100., 25., 0.])
        _, normalized = gc_normalize_matrix(counts, np.full(64, 50.), np.full(64, 100.), auto)
        np.testing.assert_allclose(normalized[-4:, 0], [.5, 1., .25, 0.])
        with self.assertRaisesRegex(ValueError, "autosomal"):
            gc_normalize_matrix([50, 100], [50, 50], [100, 100], [False, False])

    def test_perbase_does_not_normalize_x_by_its_own_mean(self):
        # TargetDepth -a sums autosomal bases only, so chrX keeps its own level
        """
        Verify perbase does not normalize x by its own mean.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as folder:
            table = Path(folder) / "run.autosomal.coverage.tsv"
            table.write_text("sample\tcoverage_sum\tbases\n"
                             "M\t100\t1\n"
                             "F\t100\t1\n")
            divisors = per_base_divisors(str(table))
        self.assertEqual(divisors, {"M": 100.0, "F": 100.0})
        # Male chrX at half the autosomal depth, female at full depth
        self.assertEqual(normalized_per_base_value(25, divisors["M"]), "0.25")
        self.assertEqual(normalized_per_base_value(50, divisors["F"]), "0.5")
        self.assertEqual(normalized_per_base_value(100, divisors["M"]), "1.0")

    def test_incompatible_perbase_references_preserve_valid_panel_target_call(self):
        """
        Verify incompatible perbase references preserve valid panel target call.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        from modules.call import filter_single_exon_cnv

        class Sample(SimpleNamespace):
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

        with tempfile.TemporaryDirectory() as folder:
            raw, coverage = [Path(folder) / name for name in ("raw.bed", "coverage.bed")]
            raw.write_text("chrX\t100000\t100002\tPAR\t50\t100\t5\t1\t.585\t3\t.99\t.99|.|.\tDUP\n")
            coverage.write_text("chr\tstart\tend\texon\tgc\tmap\tM\tF1\tF2\tF3\n"
                                "chrX\t100000\t100001\tPAR\t50\t100\t1.5\t1\t1\t1\n"
                                "chrX\t100001\t100002\tPAR\t50\t100\t1.5\t1\t1\t1\n")
            coverage = Path(compress_and_index_bed(str(coverage), f"{coverage}.gz"))
            key = ("chrX", 100000, 100002)
            sample = Sample(name="M", gender="Male", analyzable="True", sample_folder=folder,
                            raw_single_exon_calls=str(raw), analysis_json={},
                            references=[(f"F{i}", .99) for i in range(1, 4)],
                            single_exon_evidence={key: {"target_cv": .03}})
            sample.bam = "M.bam"
            references = []
            for i in range(1, 4):
                references.append(Sample(name=f"F{i}", bam=f"F{i}.bam", analyzable="False"))
            divisors = {"M": 1.0, "F1": 1.0, "F2": 1.0, "F3": 1.0}
            analysis = {"per_base_divisors": divisors, "genome_version": "hg38",
                        "reference_sexes": {f"F{i}": "Female" for i in range(1, 4)}}
            # The candidate table is built from the BAMs; here it is the table above
            with patch("modules.call.load_single_exon_model", return_value=None), \
                    patch("modules.call.shared_candidate_depth", return_value={}), \
                    patch("modules.call.write_candidate_per_base_table", return_value=str(coverage)):
                filter_single_exon_cnv([sample] + references, -.4, .3, analysis)
            fields = Path(sample.filtered_single_exon_calls).read_text().strip().split("\t")
            self.assertEqual(fields[9], "3")
            self.assertEqual(fields[-2:], ["DUP", "0.03"])

    def test_single_exon_posterior_reports_biological_cn(self):
        """
        Verify single exon posterior reports biological cn.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        log2 = np.array([0., 1., -3., np.log2(1.5), 0.])
        baseline = np.array([1., 1., 1., 2., 0.])
        post = cn_posteriors(log2, np.zeros(5), np.full(5, .06), baseline)
        np.testing.assert_equal(np.argmax(post[:4], axis=1), [1, 2, 0, 3])
        self.assertTrue(np.isnan(post[4]).all())
        for idx, expected in ((1, ("DUP", 2)), (2, ("DEL", 0)), (3, ("DUP", 3))):
            row = {"log2_ratio": log2[idx], "target_z": log2[idx] / .06, "n_refs": 6, "expected_cn": baseline[idx]}
            row.update({f"p_cn{cn}": post[idx, cn] for cn in range(5)})
            decision, _, _ = assess(row, -.4, .3)
            self.assertEqual(decision[:2], expected)

    def test_hmm_haploid_emissions_keep_neutral_state_two(self):
        """
        Verify hmm haploid emissions keep neutral state two.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        obs = {"chrX": [{"M": {"normalized_depth": value, "bg_mean": .5,
                                 "bg_std": .02, "is_offtarget": False, "expected_cn": baseline}}
                         for value, baseline in ((.5, 1), (1., 1), (.75, 2), (2., 1))]}
        model = CustomHMM(obs, "M", "chrX")
        likelihood = np.asarray(model.compute_log_likelihood())
        np.testing.assert_equal(np.argmax(likelihood, axis=1), [2, 3, 3, 1])
        self.assertEqual(ploidy.state_copy_number(1, 1), 4)
        with np.errstate(invalid="raise"):
            model.decode()
            self.assertTrue(np.isfinite(model.posterior_decoding()).all())
        self.assertEqual(ploidy.state_copy_number(3, 1), 2)
        from modules.single_exon import hmm_support
        self.assertEqual(hmm_support("DUP", 1, .99, 1), .99)

    def test_segments_stop_at_par_boundaries(self):
        """
        Verify segments stop at par boundaries.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        rows = [dict(chr="chrX", start=s, end=s + 100, region=str(s), state="3",
                     log2_ratio=1., hmm_posterior=.99, ploidy_region=label)
                for s, label in ((100_000, "X_PAR1"), (100_100, "X_PAR1"), (10_000_000, "X_NONPAR"))]
        segments = merge_segments(rows)
        self.assertEqual([s["n_regions"] for s in segments], ["2", "1"])
        self.assertNotEqual(ploidy.region_block("X", 100, 200, "hg38"),
                            ploidy.region_block("X", 10_000_000, 10_000_100, "hg38"))

    def test_segmented_calls_convert_internal_state_to_biological_cn(self):
        """
        Verify segmented calls convert internal state to biological cn.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        class Sample(SimpleNamespace):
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

        with tempfile.TemporaryDirectory() as folder:
            sample = Sample(name="M", gender="Male", analyzable="True", sample_folder=folder,
                            mean_log2_ratio=0., std_log2_ratio=.1)
            sample.ratio_file = str(Path(folder) / "ratios.bed")
            Path(sample.ratio_file).write_text(
                "chr\tstart\tend\texon\tgc\tmap\tM_ratio\n"
                "chrX\t10000000\t10000200\tx\t50\t100\t1\n"
                "chrX\t100000\t100200\tpar\t50\t100\t0.585\n")
            sample.segment_file = str(Path(folder) / "segments.bed")
            Path(sample.segment_file).write_text(
                "chrX\t10000000\t10000200\tx1,x2\t2\t1\t3\t0.999\n"
                "chrX\t100000\t100200\tp1,p2\t2\t0.585\t3\t0.999\n"
                "chrX\t11000000\t11000200\tneutral\t2\t0\t2\t0.999\n")
            call_raw_cnvs([sample], {"genome_version": "hg38", "offtarget": False}, -.4, .3, False)
            records = [line.split("\t") for line in Path(sample.seg_calls_bed).read_text().splitlines()]
            self.assertEqual(len(records), 2)
            self.assertEqual([int(row[9]) for row in records], [2, 3])
            self.assertTrue(all(row[-2] == "DUP" for row in records))

    def test_final_vcf_carries_regional_baseline_and_haploid_gt(self):
        """
        Verify final vcf carries regional baseline and haploid gt.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        import pysam
        from modules.vcf import bed_to_vcf

        with tempfile.TemporaryDirectory() as folder:
            bed, roi, output = [Path(folder) / name for name in ("calls.bed", "roi.bed", "out.vcf")]
            bed.write_text("chrX\t10000000\t10000200\tIMPRECISE;SVTYPE=DUP;CN=2;AF=0.5\n"
                           "chrX\t11000000\t11000200\tIMPRECISE;SVTYPE=DEL;CN=0;AF=0.5\n"
                           "chrX\t100000\t100200\tIMPRECISE;SVTYPE=DUP;CN=3;AF=0.5\n")
            roi.write_text("chrX\t0\t20000000\tX\n")
            sample = SimpleNamespace(name="M", gender="Male", analysis_json={})
            with patch("modules.vcf.get_reference_contigs_from_bam", return_value=(["chrX,length=156040895"], "hg38")), \
                    patch("modules.vcf.annotate_ontarget_overlaps"), \
                    patch("modules.vcf.prefetch_pileup_snvs"), \
                    patch("modules.vcf.snv_evidence", return_value=([], ".", ".")):
                bed_to_vcf(str(bed), str(roi), "unused.bam", "unused.fa", str(output), sample,
                           None, None, None, 1, genome_version="hg38")
            with pysam.VariantFile(output) as handle:
                records = {record.pos: record for record in handle}
            for pos, cn in ((10_000_000, 2), (11_000_000, 0)):
                self.assertEqual(records[pos].info["EXPECTED_CN"], 1)
                self.assertEqual(records[pos].info["CN"], cn)
                self.assertEqual(records[pos].info["PLOIDY_REGION"], "X_NONPAR")
                self.assertEqual(records[pos].samples["M"]["GT"], (1,))
            self.assertEqual(records[100_000].info["EXPECTED_CN"], 2)
            self.assertEqual(records[100_000].info["PLOIDY_REGION"], "X_PAR1")
            self.assertEqual(records[100_000].samples["M"]["GT"], (0, 1))

    def test_genotypes_use_regional_ploidy(self):
        """
        Verify genotypes use regional ploidy.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertEqual(define_genotype_based_on_cn(0, 1), "1")
        self.assertEqual(define_genotype_based_on_cn(1, 1), "0")
        self.assertEqual(define_genotype_based_on_cn(2, 1), "1")
        self.assertEqual(define_genotype_based_on_cn(1, 2), "0/1")
        self.assertEqual(define_genotype_based_on_cn(3, 2), "0/1")
