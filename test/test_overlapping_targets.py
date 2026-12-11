"""Duplicated and overlapping BED targets are merged before splitting."""
import os
import tempfile
import unittest

from modules.params import collapse_overlapping_targets, count_overlapping_targets, split_large_exons


def split_rows(bed_text):
    """
    Rows of the split BED written for ``bed_text``.

    :param bed_text: Content of the input BED.
    :type bed_text: str

    :returns: Rows of the split BED, each a list of its fields.
    :rtype: list[list[str]]
    """
    with tempfile.TemporaryDirectory() as tmp:
        bed = os.path.join(tmp, "p.bed")
        out = os.path.join(tmp, "p.splitted.bed")
        with open(bed, "w") as handle:
            handle.write(bed_text)
        split_large_exons(bed, out)
        rows = []
        with open(out) as handle:
            for line in handle:
                rows.append(line.rstrip("\n").split("\t"))
    return rows


class OverlappingTargetTests(unittest.TestCase):
    def test_duplicated_exon_keeps_first_name(self):
        """
        Verify the same exon listed twice becomes one target with the first name.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        rows = split_rows("chr1\t100\t200\tENST1_GENE1\nchr1\t100\t200\tROI\n")
        self.assertEqual(rows, [["chr1", "100", "200", "ENST1_GENE1"]])

    def test_overlapping_targets_are_merged_and_book_ended_are_not(self):
        """
        Verify overlapping targets merge into one span and book-ended targets stay apart.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        targets = [
            ("chr1", 100, 200, "A"),
            ("chr1", 150, 240, "B"),
            ("chr1", 240, 300, "C"),
            ("chr2", 10, 50, "D"),
        ]
        self.assertEqual(count_overlapping_targets(targets), 1)
        expected = [
            ("chr1", 100, 240, "A"),
            ("chr1", 240, 300, "C"),
            ("chr2", 10, 50, "D"),
        ]
        self.assertEqual(collapse_overlapping_targets(targets), expected)

    def test_clean_bed_keeps_its_order(self):
        """
        Verify a BED without overlaps is written in its own order, even unsorted.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        rows = split_rows("chr2\t500\t600\tB\nchr1\t300\t400\tA\nchr1\t100\t200\tC\n")
        expected = [
            ["chr2", "500", "600", "B"],
            ["chr1", "300", "400", "A"],
            ["chr1", "100", "200", "C"],
        ]
        self.assertEqual(rows, expected)

    def test_merged_long_target_is_split(self):
        """
        Verify a merged target longer than 250 bp is split like any other target.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        rows = split_rows("chr1\t0\t300\tA\nchr1\t200\t500\tA\n")
        expected = [
            ["chr1", "0", "250", "A"],
            ["chr1", "250", "500", "A"],
        ]
        self.assertEqual(rows, expected)


if __name__ == "__main__":
    unittest.main()
