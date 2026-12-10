"""The GRAPES2 CNV VCF follows the VCF 4.3 specification."""

import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pysam

from modules.snv_evidence import encode_snvs
from modules.vcf import bed_to_vcf, breakpoint_intervals


class CnvVcfTest(unittest.TestCase):
    def write_vcf(self, folder, snvs, calls=None):
        """
        Build or evaluate the write vcf fixture for the regression case.

        :param folder: Directory containing the operation's inputs or outputs.
        :type folder: str or pathlib.Path
        :param snvs: SNVs with allele depths, allele fractions and compatibility annotations.
        :type snvs: sequence[dict]
        :param calls: Caller results or unmatched calls used to calculate benchmark metrics.
            Defaults to ``None``.
        :type calls: pandas.DataFrame or sequence[dict] or None

        :returns: Constructed or evaluate the write vcf fixture for the regression case.
        :rtype: float
        """
        folder = Path(folder)
        fasta = folder / "ref.fa"
        fasta.write_text(">chr1\n" + "ACGT" * 2500 + "\n")
        pysam.faidx(str(fasta))
        bed = folder / "calls.bed"
        if calls is None:
            calls = ("chr1\t1000\t3000\tIMPRECISE;SVTYPE=DEL;CN=1\n"
                     "chr1\t5000\t6000\tIMPRECISE;SVTYPE=DUP;CN=3\n")
        bed.write_text(calls)
        roi = folder / "roi.bed"
        roi.write_text("chr1\t600\t700\tA\nchr1\t1000\t1100\tB\nchr1\t2900\t3000\tC\n"
                       "chr1\t3500\t3600\tD\nchr1\t5000\t6000\tE\n")
        output = folder / "out.vcf"
        sample = SimpleNamespace(name="S", gender="Female", analysis_json={})
        with patch("modules.vcf.get_reference_contigs_from_bam",
                   return_value=(["chr1,length=10000"], "hg19")), \
                patch("modules.vcf.annotate_ontarget_overlaps"), \
                patch("modules.vcf.prefetch_pileup_snvs"), \
                patch("modules.vcf.snv_evidence", return_value=(snvs, 0.5, 1.0)):
            bed_to_vcf(str(bed), str(roi), "unused.bam", str(fasta), str(output), sample,
                       None, None, None, 1, genome_version="hg19")
        return output

    def test_standard_fields(self):
        """
        Verify standard fields.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        snvs = [{"pos": 1499, "ref": "T", "alt": "C", "ref_depth": 1, "alt_depth": 49,
                 "allele_fraction": 0.98, "compatible": True}]
        with tempfile.TemporaryDirectory() as folder:
            output = self.write_vcf(folder, snvs)
            # pysam parses every record with the declared types
            with pysam.VariantFile(str(output)) as vcf:
                records = {record.pos: record for record in vcf}
            deletion = records[1000]
            duplication = records[5000]

            # REF is the reference base at POS (1-based)
            self.assertEqual(deletion.ref, "ACGT"[(1000 - 1) % 4])
            # SVLEN: negative for a deletion, positive for a duplication
            self.assertEqual(deletion.info["SVLEN"], -2000)
            self.assertEqual(duplication.info["SVLEN"], 1000)
            # The start lies after the previous target (ends at 700), the end before
            # the next target (starts at 3500)
            self.assertEqual(deletion.info["CIPOS"], (-300, 0))
            self.assertEqual(deletion.info["CIEND"], (0, 500))
            # Copy number in FORMAT as well as INFO
            self.assertEqual(deletion.samples["S"]["CN"], 1)
            self.assertEqual(duplication.samples["S"]["CN"], 3)
            self.assertEqual(deletion.info["CN"], 1)
            # SNVs as a list without spaces
            self.assertEqual(deletion.info["SNV"], ("1500_T_C_1_49_1",))

    def test_quality_and_low_quality_filter(self):
        # QUAL is the Phred-scaled HMM posterior; below 10 the call is LowQual
        """
        Verify quality and low quality filter.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        calls = ("chr1\t1000\t3000\tIMPRECISE;SVTYPE=DEL;CN=1;HMM_POSTERIOR=0.99\n"
                 "chr1\t5000\t6000\tIMPRECISE;SVTYPE=DUP;CN=3;HMM_POSTERIOR=0.6\n")
        with tempfile.TemporaryDirectory() as folder:
            output = self.write_vcf(folder, [], calls)
            with pysam.VariantFile(str(output)) as vcf:
                self.assertIn("LowQual", vcf.header.filters)
                records = {record.pos: record for record in vcf}
            self.assertEqual(records[1000].qual, 20)
            self.assertEqual(list(records[1000].filter), ["PASS"])
            self.assertEqual(records[5000].qual, 4)
            self.assertEqual(list(records[5000].filter), ["LowQual"])
            # Only the PASS call goes to the table of PASS calls
            pass_bed = Path(folder) / "calls.pass.bed"
            self.assertEqual(len(pass_bed.read_text().splitlines()), 1)

    def test_call_without_a_quality_model_has_no_qual(self):
        """
        Verify call without a quality model has no qual.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as folder:
            output = self.write_vcf(folder, [])
            with pysam.VariantFile(str(output)) as vcf:
                records = {record.pos: record for record in vcf}
            self.assertIsNone(records[1000].qual)
            self.assertEqual(list(records[1000].filter), ["PASS"])

    def test_breakpoint_intervals_without_neighbours(self):
        """
        Verify breakpoint intervals without neighbours.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        targets = {"chr1": [(100, 200)]}
        self.assertEqual(breakpoint_intervals(targets, "chr1", 100, 200), ((0, 0), (0, 0)))

    def test_no_snvs(self):
        """
        Verify no snvs.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertEqual(encode_snvs([]), ".")


if __name__ == "__main__":
    unittest.main()
