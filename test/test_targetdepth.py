"""Regression checks for the bundled TargetDepth coverage calculation."""

import os
import math
from pathlib import Path
import subprocess
import tempfile
import unittest

import pysam


BINARY = Path(
    os.environ.get(
        "TARGETDEPTH_BINARY",
        Path(__file__).resolve().parents[1] / "bin" / "TargetDepth" / "TargetDepth",
    )
).resolve()
X_CHROMS = {"chrX", "X", "chr23", "23"}


@unittest.skipUnless(BINARY.is_file(), "TargetDepth binary is unavailable")
class TargetDepthTestCase(unittest.TestCase):
    def setUp(self):
        """
        Create isolated inputs and reference data for each test case.

        :returns: None.
        :rtype: None
        """
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary_directory.cleanup)
        self.root = Path(self.temporary_directory.name)
        chroms = ["chr1", "chrX", "X", "chr23", "23", "chrY"]
        self.reference = self.root / "reference.fa"
        self.reference.write_text(
            "".join(f">{chrom}\n{'ACGT' * 500}\n" for chrom in chroms)
        )
        pysam.faidx(str(self.reference))
        self.bam = self.root / "sample.bam"
        header = {"HD": {"SO": "coordinate"}, "SQ": [
            {"SN": chrom, "LN": 2000} for chrom in chroms
        ]}
        with pysam.AlignmentFile(str(self.bam), "wb", header=header) as bam:
            for tid, chrom in enumerate(chroms):
                # Mixed lengths, clipping, indels, skipped reference bases and
                # duplicate/secondary/supplementary records are intentional.
                records = [
                    (70, [(0, 20)], 0),
                    (80, [(0, 40)], 1024),
                    (100, [(4, 5), (0, 20)], 256),
                    (110, [(0, 10), (1, 2), (0, 10)], 2048),
                    (140, [(0, 10), (2, 5), (0, 10)], 0),
                    (180, [(0, 10), (3, 20), (0, 10)], 0),
                    (199, [(0, 37)], 0),
                    (200, [(0, 15)], 0),
                    (250, [(0, 20)], 0),
                ]
                for idx, (start, cigar, flag) in enumerate(records):
                    read = pysam.AlignedSegment()
                    read.query_name = f"{chrom}_{idx}"
                    read.flag = flag
                    read.reference_id = tid
                    read.reference_start = start
                    read.mapping_quality = 0 if idx % 2 else 60
                    read.cigartuples = cigar
                    length = sum(n for op, n in cigar if op in {0, 1, 4, 7, 8})
                    read.query_sequence = "A" * length
                    read.query_qualities = pysam.qualitystring_to_array("I" * length)
                    read.template_length = 200 + idx
                    if idx in {0, 2, 3, 6}:
                        read.flag |= pysam.FPAIRED
                        read.next_reference_id = tid
                        read.next_reference_start = start + 80 + (idx % 3) * 20
                    elif idx == 4:
                        read.flag |= pysam.FPAIRED | pysam.FMUNMAP
                    elif idx == 5:
                        read.flag |= pysam.FPAIRED
                        read.next_reference_id = (tid + 1) % len(chroms)
                        read.next_reference_start = start
                    bam.write(read)
        pysam.index(str(self.bam))
        # Keep unsorted, overlapping and empty targets to check output order
        # and independent counting of a read in every target it overlaps.
        self.regions = [(chrom, 190, 250) for chrom in reversed(chroms)]
        self.regions += [(chrom, 80, 200) for chrom in chroms]
        self.regions += [("chr1", 700, 750), ("chrX", 700, 750)]
        self.regions += [("chr1", 0, 100)]
        self.bed = self.root / "targets.bed"
        self.bed.write_text("".join(
            f"{chrom}\t{start}\t{end}\tregion_{idx}\t50\t100\n"
            for idx, (chrom, start, end) in enumerate(self.regions)
        ))

    def run_targetdepth(self, *options, bam_file=None, cwd=None):
        """
        Build or evaluate the run targetdepth fixture for the regression case.

        :param bam_file: Path to the sample's BAM or CRAM alignment file. Defaults to ``None``.
        :type bam_file: str or pathlib.Path or None
        :param cwd: Directory containing the operation's inputs or outputs. Defaults to
            ``None``.
        :type cwd: str or pathlib.Path or None
        :param options: Additional positional arguments forwarded to the wrapped operation.
        :type options: tuple

        :returns: Constructed or evaluate the run targetdepth fixture for the regression case.
        :rtype: float
        """
        output = self.root / "out"
        output.mkdir()
        subprocess.run(
            [str(BINARY), "-i", str(bam_file or self.bam), "-b", str(self.bed),
             "-g", str(self.reference), "-o", str(output), *options],
            check=True, capture_output=True, text=True, cwd=cwd,
        )
        return output

    def legacy_expected_outputs(self):
        """
        Build or evaluate the legacy expected outputs fixture for the regression case.

        :returns: Constructed or evaluate the legacy expected outputs fixture for the regression
            case.
        :rtype: tuple[str, str, dict]
        """
        coverage = []
        counts = []
        totals = {False: 0, True: 0}
        with pysam.AlignmentFile(str(self.bam), "rb") as bam:
            for idx, (chrom, start, end) in enumerate(self.regions):
                reads = list(bam.fetch(chrom, start, end))
                fields = f"\tregion_{idx}\t50.000000\t100.000000\t"
                counts.append(f"{chrom}\t{start}\t{end}{fields}{len(reads)}\n")
                totals[chrom in X_CHROMS] += len(reads)
                # Preserve the original definition: inclusive endpoints and
                # the final fetched read's query length for every read.
                length = reads[-1].query_length if reads else 0
                for pos in range(start, end + 1):
                    depth = sum(
                        read.reference_start <= pos <= read.reference_start + length
                        for read in reads
                    )
                    coverage.append(f"{chrom}\t{pos}\t{pos + 1}{fields}{depth}\n")
        return "".join(coverage), "".join(counts), totals

    def test_coverage_counts_and_summary_match_legacy_calculation(self):
        """
        Verify coverage counts and summary match legacy calculation.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        output = self.run_targetdepth("-c", "-d")
        coverage, counts, totals = self.legacy_expected_outputs()
        self.assertEqual((output / "sample.bam_coverage.bed").read_text(), coverage)
        self.assertEqual((output / "sample.bam_counts.bed").read_text(), counts)
        summary = (output / "summary_metrics.log").read_text().strip().split("\t")
        self.assertEqual(int(summary[1]), sum(totals.values()))
        self.assertEqual(int(summary[2]), totals[True])
        rows = [line.split("\t") for line in coverage.splitlines()]
        for is_x, column in [(False, 3), (True, 7)]:
            depths = [int(row[-1]) for row in rows if (row[0] in X_CHROMS) == is_x]
            self.assertAlmostEqual(float(summary[column]), sum(depths) / len(depths), places=4)

    def test_coverage_only_matches_legacy_calculation(self):
        """
        Verify coverage only matches legacy calculation.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        output = self.run_targetdepth("-d")
        coverage, _, _ = self.legacy_expected_outputs()
        self.assertEqual((output / "sample.bam_coverage.bed").read_text(), coverage)
        self.assertFalse((output / "sample.bam_counts.bed").exists())

    def test_counts_only_omits_coverage_and_initializes_coverage_metrics(self):
        """
        Verify counts only omits coverage and initializes coverage metrics.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        output = self.run_targetdepth("-c")
        _, counts, _ = self.legacy_expected_outputs()
        self.assertEqual((output / "sample.bam_counts.bed").read_text(), counts)
        self.assertFalse((output / "sample.bam_coverage.bed").exists())
        summary = (output / "summary_metrics.log").read_text().strip().split("\t")
        self.assertEqual(float(summary[3]), 0.0)
        self.assertEqual(float(summary[7]), 0.0)

    def test_paired_read_insert_sizes_preserve_seqlib_definition(self):
        """
        Verify paired read insert sizes preserve seqlib definition.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        output = self.run_targetdepth("-c", "-d")
        expected = []
        all_sizes = []
        with pysam.AlignmentFile(str(self.bam), "rb") as bam:
            for chrom, start, end in self.regions:
                sizes = []
                for read in bam.fetch(chrom, start, end):
                    size = 0
                    if (read.reference_id == read.next_reference_id and read.is_paired
                            and not read.is_unmapped and not read.mate_is_unmapped):
                        query_consumed = sum(
                            n for op, n in read.cigartuples if op in {0, 1, 4, 7, 8}
                        )
                        size = abs(read.reference_start - read.next_reference_start) + query_consumed
                    if size < 1000:
                        sizes.append(size)
                all_sizes.extend(sizes)
                mean = sum(sizes) / len(sizes) if sizes else math.nan
                sd = (math.sqrt(sum((size - mean) ** 2 for size in sizes) / (len(sizes) - 1))
                      if len(sizes) > 1 else (math.nan if sizes else 0.0))
                expected.append((mean, sd))
        rows = (output / "sample.bam_isizes.bed").read_text().splitlines()
        self.assertEqual(len(rows), len(expected))
        for row, metrics in zip(rows, expected):
            for actual, value in zip(row.split("\t")[-2:], metrics):
                if math.isnan(value):
                    self.assertTrue(math.isnan(float(actual)))
                else:
                    self.assertTrue(math.isclose(float(actual), value, rel_tol=1e-5))
        summary = (output / "summary_metrics.log").read_text().strip().split("\t")
        mean = sum(all_sizes) / len(all_sizes)
        # Retain the legacy population-SD formula, including its final -1.
        sd = math.sqrt(sum((size - mean) ** 2 for size in all_sizes) / len(all_sizes) - 1)
        self.assertTrue(math.isclose(float(summary[5]), mean, rel_tol=1e-5))
        self.assertTrue(math.isclose(float(summary[6]), sd, rel_tol=1e-5))

    def test_missing_index_returns_an_error(self):
        """
        Verify missing index returns an error.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        Path(str(self.bam) + ".bai").unlink()
        with self.assertRaises(subprocess.CalledProcessError) as raised:
            self.run_targetdepth("-c")
        self.assertIn("Cannot load alignment index", raised.exception.stderr)

    def test_missing_target_chromosome_returns_an_error(self):
        """
        Verify missing target chromosome returns an error.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.bed.write_text("chrAbsent\t80\t200\tmissing\t50\t100\n")
        with self.assertRaises(subprocess.CalledProcessError) as raised:
            self.run_targetdepth("-c")
        self.assertIn("Target chromosome absent", raised.exception.stderr)

    def test_relative_bam_name_produces_named_output(self):
        """
        Verify relative bam name produces named output.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        output = self.run_targetdepth("-c", bam_file=self.bam.name, cwd=self.root)
        _, counts, _ = self.legacy_expected_outputs()
        self.assertEqual((output / "sample.bam_counts.bed").read_text(), counts)

    def test_version_reports_htslib_and_libdeflate(self):
        """
        Verify version reports htslib and libdeflate.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        result = subprocess.run(
            [str(BINARY), "--version"], check=True, capture_output=True, text=True
        )
        self.assertRegex(result.stdout, r"HTSlib: 1\.(?:1[7-9]|[2-9][0-9])")
        self.assertRegex(result.stdout, r"libdeflate: (yes|no)")


if __name__ == "__main__":
    unittest.main()
