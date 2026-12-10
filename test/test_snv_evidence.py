"""SNVs inside CNV calls from a VCF of the sample (--snv_vcf)."""

import os
import tempfile
import unittest

import pysam

from modules.snv_evidence import (
    compatible_fraction,
    encode_snvs,
    is_baf_incompatible,
    is_vaf_compatible_with_cnv,
    snv_vcf_for_sample,
    snv_vcf_problems,
    vcf_snvs,
)


VCF_HEADER = [
    "##fileformat=VCFv4.2",
    "##contig=<ID=chr1,length=100000>",
    "##contig=<ID=chr2,length=100000>",
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##FILTER=<ID=LowQual,Description="Low quality">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2",
]

VCF_RECORDS = [
    # Just before the call: a flanking SNV, never used
    "chr1\t999\t.\tA\tG\t50\tPASS\t.\tGT:AD\t0/1:15,15\t0/0:30,0",
    # Homozygous inside the deletion: fits CN1
    "chr1\t1500\t.\tA\tG\t50\tPASS\t.\tGT:AD\t1/1:0,30\t0/1:15,15",
    # Still heterozygous: does not fit CN1
    "chr1\t1600\t.\tC\tT\t50\tPASS\t.\tGT:AD\t0/1:15,15\t0/0:30,0",
    # An indel, too few reads, a filtered record: all left out
    "chr1\t1700\t.\tA\tAT\t50\tPASS\t.\tGT:AD\t0/1:15,15\t0/0:30,0",
    "chr1\t1800\t.\tG\tC\t50\tPASS\t.\tGT:AD\t0/1:3,3\t0/0:6,0",
    "chr1\t1900\t.\tG\tC\t50\tLowQual\t.\tGT:AD\t0/1:15,15\t0/0:30,0",
    # The last base of the call is inside it
    "chr1\t2000\t.\tT\tC\t50\tPASS\t.\tGT:AD\t1/1:1,29\t0/0:30,0",
]


def write_indexed_vcf(folder, name, header, records):
    """
    Write a bgzipped, tabix-indexed VCF and return its path.

    :param folder: Directory containing the operation's inputs or outputs.
    :type folder: str or pathlib.Path
    :param name: Identifier used for the sample, field or output.
    :type name: str
    :param header: VCF or table header entries in file order.
    :type header: sequence[str]
    :param records: Input records in the order used by the operation.
    :type records: sequence

    :returns: Write a bgzipped, tabix-indexed VCF and return its path.
    :rtype: object
    """
    plain_path = os.path.join(folder, name)
    with open(plain_path, "w", encoding="utf-8") as handle:
        for line in header + records:
            handle.write(f"{line}\n")
    return pysam.tabix_index(plain_path, preset="vcf", force=True)


def single_sample_header(sample):
    """
    VCF_HEADER with one sample column named ``sample``.

    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample

    :returns: VCF_HEADER with one sample column named ``sample``.
    :rtype: list
    """
    header = list(VCF_HEADER[:-1])
    header.append(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}")
    return header


def single_sample_records():
    """
    VCF_RECORDS with the S1 column only.

    :returns: VCF_RECORDS with the S1 column only.
    :rtype: list
    """
    records = []
    for record in VCF_RECORDS:
        fields = record.split("\t")
        records.append("\t".join(fields[:10]))
    return records


class SnvEvidenceTests(unittest.TestCase):
    def test_only_snvs_between_pos_and_end(self):
        """
        Verify only snvs between pos and end.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as folder:
            vcf_path = write_indexed_vcf(folder, "snvs.vcf", VCF_HEADER, VCF_RECORDS)
            snvs = vcf_snvs(vcf_path, "S1", "chr1", 1000, 2000, "DEL", 1)

        positions = []
        for snv in snvs:
            positions.append(snv["pos"] + 1)
        self.assertEqual(positions, [1500, 1600, 2000])
        self.assertEqual(encode_snvs(snvs), "1500_A_G_0_30_1,1600_C_T_15_15_0,2000_T_C_1_29_1")
        compatible = compatible_fraction(snvs)
        self.assertAlmostEqual(compatible, 0.667)
        self.assertTrue(is_baf_incompatible(2, 1, snvs, compatible))

    def test_narrower_span_and_other_column(self):
        """
        Verify narrower span and other column.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as folder:
            vcf_path = write_indexed_vcf(folder, "snvs.vcf", VCF_HEADER, VCF_RECORDS)
            inside = vcf_snvs(vcf_path, "S1", "chr1", 1550, 1999, "DEL", 1)
            second_sample = vcf_snvs(vcf_path, "S2", "chr1", 1000, 2000, "DEL", 1)
            no_records = vcf_snvs(vcf_path, "S1", "chr2", 1, 5000, "DEL", 1)

        self.assertEqual(len(inside), 1)
        self.assertEqual(inside[0]["pos"] + 1, 1600)
        # S2 carries only the SNV at 1500; GT 0/0 records are not its SNVs
        self.assertEqual(len(second_sample), 1)
        self.assertEqual(second_sample[0]["pos"] + 1, 1500)
        self.assertEqual(no_records, [])

    def test_sample_columns(self):
        """
        Verify sample columns.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as folder:
            cohort_vcf = write_indexed_vcf(folder, "cohort.vcf", VCF_HEADER, VCF_RECORDS)
            single_vcf = write_indexed_vcf(folder, "single.vcf", single_sample_header("LAB_ID_7"),
                                           single_sample_records())
            table = os.path.join(folder, "snv_vcfs.tsv")
            with open(table, "w", encoding="utf-8") as handle:
                handle.write("S9\tsingle.vcf.gz\n")
                handle.write("S3\tcohort.vcf.gz\n")

            self.assertEqual(snv_vcf_for_sample(cohort_vcf, "S2"), (cohort_vcf, "S2"))
            self.assertEqual(snv_vcf_for_sample(cohort_vcf, "S3"), (None, None))
            # A VCF listed for the sample with a single column is used whatever its name
            self.assertEqual(snv_vcf_for_sample(table, "S9"), (single_vcf, "LAB_ID_7"))
            # Several columns and none with the sample's name: the BAM is used
            self.assertEqual(snv_vcf_for_sample(table, "S3"), (None, None))
            self.assertEqual(snv_vcf_for_sample(table, "S4"), (None, None))
            self.assertEqual(snv_vcf_for_sample(None, "S1"), (None, None))
            self.assertEqual(snv_vcf_problems(table), [])

    def test_unusable_vcfs(self):
        """
        Verify unusable vcfs.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as folder:
            plain_vcf = os.path.join(folder, "plain.vcf")
            with open(plain_vcf, "w", encoding="utf-8") as handle:
                handle.write("##fileformat=VCFv4.2\n")
            missing = os.path.join(folder, "missing.vcf.gz")
            self.assertEqual(len(snv_vcf_problems(plain_vcf)), 1)
            self.assertEqual(len(snv_vcf_problems(missing)), 1)

    def test_compatibility_rules(self):
        """
        Verify compatibility rules.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertTrue(is_vaf_compatible_with_cnv(0.95, "DEL", 1))
        self.assertFalse(is_vaf_compatible_with_cnv(0.5, "DEL", 1))
        self.assertTrue(is_vaf_compatible_with_cnv(0.33, "DUP", 3))
        self.assertFalse(is_vaf_compatible_with_cnv(0.5, "DUP", 3))
        self.assertTrue(is_vaf_compatible_with_cnv(0.5, "DUP", 4))
        self.assertTrue(is_vaf_compatible_with_cnv(0.4, "DUP", 5))
        self.assertFalse(is_vaf_compatible_with_cnv(0.5, "DUP", 2))
        # Gains and non-diploid regions are not filtered
        snvs = [{"compatible": False}]
        self.assertFalse(is_baf_incompatible(2, 3, snvs, 0.0))
        self.assertFalse(is_baf_incompatible(1, 1, snvs, 0.0))
        self.assertFalse(is_baf_incompatible(2, 1, [], 0))


if __name__ == "__main__":
    unittest.main()
