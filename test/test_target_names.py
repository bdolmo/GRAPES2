import os
import tempfile
import unittest

from modules.params import clean_target_name, split_large_exons


class TargetNameTests(unittest.TestCase):
    def test_vendor_transcript_lists_become_gene_symbols(self):
        """
        Verify vendor transcript lists become gene symbols.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertEqual(clean_target_name("ref|SRRM1,ref|NM_005839,ens|ENST00000323848"), "SRRM1")
        self.assertEqual(clean_target_name("ref|RNR2,ref|RNR1,ref|NR_137295"), "RNR2/RNR1")
        self.assertEqual(clean_target_name("BRCA1_ex2"), "BRCA1_ex2")
        self.assertEqual(clean_target_name("a b;c"), "a_b_c")

    def test_long_lists_are_capped(self):
        """
        Verify long lists are capped.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        name = clean_target_name(",".join(f"ref|GENE{i}" for i in range(30)))
        self.assertLessEqual(len(name), 60)
        self.assertTrue(name.endswith("+21"))

    def test_split_bed_uses_clean_names_and_tolerates_3_columns(self):
        """
        Verify split bed uses clean names and tolerates 3 columns.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as tmp:
            bed = os.path.join(tmp, "p.bed")
            out = os.path.join(tmp, "p.splitted.bed")
            with open(bed, "w") as handle:
                handle.write("track x\nchr1\t100\t200\tref|WASH7P,ens|ENST1\textra\nchr1\t300\t400\n")
            split_large_exons(bed, out)
            rows = [line.rstrip("\n").split("\t") for line in open(out)]
        self.assertEqual(rows, [["chr1", "100", "200", "WASH7P"], ["chr1", "300", "400", "chr1:300-400"]])


if __name__ == "__main__":
    unittest.main()
