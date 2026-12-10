"""Per-base coverage rows of single-exon candidates, read from the indexed table."""

import tempfile
import unittest
from pathlib import Path

from modules.call import single_exon_coverage_overlaps
from modules.utils import compress_and_index_bed, open_text, tabix_index_exists


CANDIDATE = "chr1\t100\t102\tEXON\t50\t100\t-5\t1\t-1\t1\t.99\t.\tDEL\n"
COVERAGE_ROWS = (
    "chr1\t100\t101\tEXON\t50\t100\t.5\t1\t1\t1\n"
    "chr1\t101\t102\tEXON\t50\t100\t.5\t1\t1\t1\n"
    # Outside the candidate
    "chr1\t102\t103\tEXON\t50\t100\t.5\t1\t1\t1\n"
    "chr2\t100\t101\tEXON\t50\t100\t.5\t1\t1\t1\n"
)


class ConfirmationCoverageTests(unittest.TestCase):
    def test_plain_and_commented_headers_give_the_candidate_rows(self):
        """
        Verify plain and commented headers give the candidate rows.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        for prefix in ("", "#"):
            with tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                candidate = root / "candidate.bed"
                coverage = root / "coverage.bed"
                candidate.write_text(CANDIDATE)
                coverage.write_text(f"{prefix}chr\tstart\tend\texon\tgc\tmap\tcase\tR1\tR2\tR3\n{COVERAGE_ROWS}")
                indexed = compress_and_index_bed(str(coverage), f"{coverage}.gz")

                lines = list(single_exon_coverage_overlaps(str(candidate), indexed))
                self.assertEqual(len(lines), 2)
                self.assertEqual(len(lines[0].rstrip().split("\t")), 23)
                self.assertTrue(lines[0].startswith(CANDIDATE.rstrip("\n")))
                self.assertTrue(tabix_index_exists(indexed))
                self.assertFalse(coverage.exists())
                with open_text(indexed) as handle:
                    self.assertTrue(handle.readline().startswith("#chr\tstart"))

    def test_unsorted_rows_are_sorted_and_sorted_rows_keep_their_order(self):
        """
        Verify unsorted rows are sorted and sorted rows keep their order.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as directory:
            coverage = Path(directory) / "coverage.bed"
            coverage.write_text("chr\tstart\tend\tx\n"
                                "chr2\t5\t6\ta\n"
                                "chr1\t20\t21\tb\n"
                                "chr2\t1\t2\tc\n"
                                "chr1\t10\t11\td\n")
            indexed = compress_and_index_bed(str(coverage), f"{coverage}.gz")
            with open_text(indexed) as handle:
                names = []
                for line in handle:
                    names.append(line.rstrip("\n").split("\t")[3])
        # Chromosomes in the order they first appear, then by start
        self.assertEqual(names, ["x", "c", "a", "d", "b"])

    def test_malformed_rows_stop_the_run(self):
        """
        Verify malformed rows stop the run.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as directory:
            coverage = Path(directory) / "coverage.bed"
            coverage.write_text("chr\tstart\tend\texon\tgc\tmap\tcase\nchr1\tBROKEN\t102\tEXON\t50\t100\t1\n")
            with self.assertRaises(ValueError):
                compress_and_index_bed(str(coverage), f"{coverage}.gz")


if __name__ == "__main__":
    unittest.main()
