import os
import tempfile
import unittest
from unittest.mock import patch

import pysam

from modules.merge_calls import (
    depth_filters_with_baf,
    merge_breakpoint_calls,
    merged_filter,
    merged_quality,
    reciprocal_overlap,
    summed_filter,
    summed_quality,
)


DEPTH_HEADER = [
    "##fileformat=VCFv4.3",
    "##source=GRAPES2",
    "##contig=<ID=chr1>",
    "##contig=<ID=chr2>",
    '##FILTER=<ID=LowQual,Description="QUAL below 10">',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length">',
    '##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise">',
    '##INFO=<ID=PRECISE,Number=0,Type=Flag,Description="Precise">',
    '##INFO=<ID=CN,Number=1,Type=Integer,Description="Copy number">',
    '##INFO=<ID=LOG2RATIO,Number=1,Type=Float,Description="Log2 ratio">',
    '##INFO=<ID=MAPQ,Number=1,Type=Float,Description="Old mapping quality">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
]

BREAKPOINT_HEADER = [
    "##fileformat=VCFv4.3",
    "##source=GRAPES-SV2-2.19.0",
    "##grapes_sv_assembler=fermi",
    "##contig=<ID=chr1>",
    "##contig=<ID=chr2>",
    '##ALT=<ID=DEL,Description="Deletion">',
    '##FILTER=<ID=LowSupport,Description="Too few fragments">',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length">',
    '##INFO=<ID=CHR2,Number=1,Type=String,Description="Partner chromosome">',
    '##INFO=<ID=POS2,Number=1,Type=Integer,Description="Partner position">',
    '##INFO=<ID=SR,Number=1,Type=Integer,Description="Split reads">',
    '##INFO=<ID=SC,Number=1,Type=Integer,Description="Soft clips">',
    '##INFO=<ID=PE,Number=1,Type=Integer,Description="Pairs">',
    '##INFO=<ID=INDEL,Number=1,Type=Integer,Description="CIGAR">',
    '##INFO=<ID=MAPQ,Number=1,Type=Integer,Description="Mapping quality">',
    '##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Breakpoint genotype">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
]

DEPTH_RECORDS = [
    # A 1,000 bp deletion that the breakpoint caller also finds (950 bp, inside it)
    "chr1\t1000\t.\tA\t<DEL>\t4\tLowQual\tIMPRECISE;SVTYPE=DEL;END=2000;SVLEN=-1000;CN=1;LOG2RATIO=-0.9\tGT:CN\t0/1:1",
    # A duplication with no breakpoint call
    "chr2\t5000\t.\tC\t<DUP>\t30\tPASS\tIMPRECISE;SVTYPE=DUP;END=9000;SVLEN=4000;CN=3;LOG2RATIO=0.55\tGT:CN\t0/1:3",
]

BREAKPOINT_RECORDS = [
    "chr1\t1020\tGRAPES_SV1\tA\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=1970;SVLEN=-950;SR=4;SC=2;PE=0;INDEL=0;MAPQ=60\tGT:GQ:DP:AD\t0/1:60:20:10,10",
    "chr1\t50000\tGRAPES_SV2\tG\tG]chr2:700]\t.\tLowSupport\tSVTYPE=BND;CHR2=chr2;POS2=700;SR=0;SC=1;PE=2;INDEL=0;MAPQ=40\tGT:GQ:DP:AD\t0/1:5:9:8,1",
    "chr2\t20000\tGRAPES_SV3\tT\t<DEL>\t25\tPASS\tSVTYPE=DEL;END=20300;SVLEN=-300;SR=0;SC=0;PE=3;INDEL=0;MAPQ=50;IMPRECISE\tGT:GQ:DP:AD\t0/1:25:12:8,4",
]


def write_vcf(path, header, records):
    """
    Write header lines and record lines to ``path``.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path
    :param header: VCF or table header entries in file order.
    :type header: sequence[str]
    :param records: Input records in the order used by the operation.
    :type records: sequence

    :returns: None.
    :rtype: None
    """
    with open(path, "w", encoding="utf-8") as handle:
        for line in header + records:
            handle.write(f"{line}\n")


def read_records(path):
    """
    Data lines of a VCF split into fields.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: Data lines of a VCF split into fields.
    :rtype: list
    """
    records = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith("#"):
                records.append(line.rstrip("\n").split("\t"))
    return records


class MergeCallsTests(unittest.TestCase):
    def merge(self, folder, min_overlap=0.5, snv_source=None, depth_records=None, breakpoint_records=None):
        """
        Merge the test VCFs in ``folder``; returns (number merged, output path).

        :param folder: Directory containing the operation's inputs or outputs.
        :type folder: str or pathlib.Path
        :param min_overlap: Minimum required overlap fraction. Defaults to ``0.5``.
        :type min_overlap: float
        :param snv_source: Sample-specific SNV source, including BAM/reference or VCF/sample
            metadata and optional cached pileups. Defaults to ``None``.
        :type snv_source: dict or None
        :param depth_records: VCF records from the read-depth or breakpoint caller. Defaults to
            ``None``.
        :type depth_records: sequence[list[str]] or None
        :param breakpoint_records: VCF records of the breakpoint caller. Defaults to ``None``
            (BREAKPOINT_RECORDS).
        :type breakpoint_records: sequence[str] or None

        :returns: Merge the test VCFs in ``folder``; returns (number merged, output path).
        :rtype: tuple[int, str]
        """
        if depth_records is None:
            depth_records = DEPTH_RECORDS
        if breakpoint_records is None:
            breakpoint_records = BREAKPOINT_RECORDS
        depth_vcf = os.path.join(folder, "depth.vcf")
        breakpoint_vcf = os.path.join(folder, "breakpoints.vcf")
        output_vcf = os.path.join(folder, "merged.vcf")
        write_vcf(depth_vcf, DEPTH_HEADER, depth_records)
        write_vcf(breakpoint_vcf, BREAKPOINT_HEADER, breakpoint_records)
        n_merged = merge_breakpoint_calls(depth_vcf, breakpoint_vcf, output_vcf, min_overlap=min_overlap,
                                          snv_source=snv_source)
        return n_merged, output_vcf

    def test_snvs_of_a_merged_event_are_measured_between_its_breakpoints(self):
        # The depth call was Incompatible_BAF over its own span (1000-2000)
        """
        Verify snvs of a merged event are measured between its breakpoints.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        depth_records = [
            "chr1\t1000\t.\tA\t<DEL>\t4\tIncompatible_BAF;LowQual\tIMPRECISE;SVTYPE=DEL;END=2000;"
            "MBAF=0.6;SNV=1010_A_G_15_15_0;BAF_COMPAT_SNV=0.0;CN=1;EXPECTED_CN=2\tGT:CN\t0/1:1",
            DEPTH_RECORDS[1],
        ]
        snvs = [{"pos": 1499, "ref": "T", "alt": "C", "ref_depth": 0, "alt_depth": 30,
                 "allele_fraction": 1.0, "compatible": True}]
        with tempfile.TemporaryDirectory() as folder:
            with patch("modules.merge_calls.snv_evidence", return_value=(snvs, 1.0, 1.0)) as lookup:
                self.merge(folder, snv_source={"bam": "S1.bam"}, depth_records=depth_records)
                depth_vcf = os.path.join(folder, "depth.vcf")
                output_vcf = os.path.join(folder, "merged.vcf")
                merged = read_records(output_vcf)[0]
                # Without a breakpoint call nothing is measured again
                merge_breakpoint_calls(depth_vcf, os.path.join(folder, "breakpoints.vcf"),
                                       output_vcf, min_overlap=0.99, snv_source={"bam": "S1.bam"})
                unmerged = read_records(output_vcf)[0]

        lookup.assert_called_once_with({"bam": "S1.bam"}, "chr1", 1020, 1970, "DEL", 1)
        info = merged[7].split(";")
        self.assertIn("SNV=1500_T_C_0_30_1", info)
        self.assertIn("MBAF=1.0", info)
        self.assertIn("BAF_COMPAT_SNV=1.0", info)
        # The breakpoint call passes, so the event does; its depth filters are LowQual only now
        self.assertEqual(merged[6], "PASS")
        self.assertEqual(unmerged[6], "Incompatible_BAF;LowQual")

    def test_filtered_breakpoint_call_keeps_the_cnv_coordinates(self):
        """
        Verify that a filtered breakpoint call is merged with the CNV it
        confirms, but does not move the CNV to its own coordinates.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        # Precise, but LowQual, with the junction keys of its own breakpoints
        filtered_call = ("chr1\t1020\tGRAPES_SV1\tA\t<DEL>\t8\tLowQual\tSVTYPE=DEL;END=1970;SVLEN=-950;"
                         "SR=2;SC=1;PE=0;INDEL=0;MAPQ=60;CIPOS=0,0;CIEND=0,0;HOMLEN=2;HOMSEQ=AC"
                         "\tGT:GQ:DP:AD\t0/1:8:20:17,3")
        depth_record = ("chr1\t1000\t.\tA\t<DEL>\t4\tLowQual\tSVTYPE=DEL;SVLEN=-1000;END=2000;"
                        "CIPOS=-300,0;CIEND=0,400;IMPRECISE;CN=1;LOG2RATIO=-0.9\tGT:CN\t0/1:1")

        with tempfile.TemporaryDirectory() as folder:
            with patch("modules.merge_calls.snv_evidence") as lookup:
                n_merged, output_vcf = self.merge(folder, snv_source={"bam": "S1.bam"},
                                                  depth_records=[depth_record],
                                                  breakpoint_records=[filtered_call])
                records = read_records(output_vcf)
        # With the CNV coordinates, the SNVs of the CNV call are already the right ones
        lookup.assert_not_called()

        self.assertEqual(n_merged, 1)
        self.assertEqual(len(records), 1)
        merged = records[0]
        self.assertEqual(merged[1], "1000")
        self.assertEqual(merged[2], "GRAPES_SV1")
        self.assertEqual(merged[6], "LowQual")
        # A filtered breakpoint call: the higher QUAL, PASS if either call passes
        self.assertEqual(merged[5], "8")
        info = merged[7].split(";")
        self.assertIn("END=2000", info)
        self.assertIn("SVLEN=-1000", info)
        self.assertIn("CIPOS=-300,0", info)
        self.assertIn("CIEND=0,400", info)
        self.assertIn("IMPRECISE", info)
        self.assertNotIn("PRECISE", info)
        self.assertNotIn("HOMLEN=2", info)
        self.assertNotIn("HOMSEQ=AC", info)
        self.assertIn("ALGORITHMS=depth,breakpoint", info)
        self.assertIn("DEPTH_QUAL=4", info)
        self.assertIn("CN=1", info)
        # Every key is written once
        keys = []
        for item in info:
            keys.append(item.split("=")[0])
        self.assertEqual(len(keys), len(set(keys)))

    def test_imprecise_pass_breakpoint_call_gives_its_coordinates(self):
        """
        Verify that a PASS breakpoint call from discordant pairs only gives the
        coordinates of the merged event, flagged IMPRECISE with its own
        confidence intervals, that the QUALs are summed and that the SNVs are
        measured between its breakpoints.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        imprecise_call = ("chr1\t1020\tGRAPES_SV1\tA\t<DEL>\t40\tPASS\tSVTYPE=DEL;END=1970;SVLEN=-950;"
                          "SR=0;SC=0;PE=6;INDEL=0;MAPQ=60;CIPOS=-150,150;CIEND=-150,150;IMPRECISE"
                          "\tGT:GQ:DP:AD\t0/1:40:20:14,6")
        depth_record = ("chr1\t1000\t.\tA\t<DEL>\t4\tLowQual\tSVTYPE=DEL;SVLEN=-1000;END=2000;"
                        "CIPOS=-300,0;CIEND=0,400;IMPRECISE;CN=1;LOG2RATIO=-0.9\tGT:CN\t0/1:1")

        with tempfile.TemporaryDirectory() as folder:
            with patch("modules.merge_calls.snv_evidence", return_value=([], 0.0, 1.0)) as lookup:
                n_merged, output_vcf = self.merge(folder, snv_source={"bam": "S1.bam"},
                                                  depth_records=[depth_record],
                                                  breakpoint_records=[imprecise_call])
                records = read_records(output_vcf)
        lookup.assert_called_once_with({"bam": "S1.bam"}, "chr1", 1020, 1970, "DEL", 1)

        self.assertEqual(n_merged, 1)
        self.assertEqual(len(records), 1)
        merged = records[0]
        self.assertEqual(merged[1], "1020")
        self.assertEqual(merged[2], "GRAPES_SV1")
        # 4 + 40: LowQual of the depth call is decided again from the sum
        self.assertEqual(merged[5], "44")
        self.assertEqual(merged[6], "PASS")
        info = merged[7].split(";")
        self.assertIn("END=1970", info)
        self.assertIn("SVLEN=-950", info)
        self.assertIn("CIPOS=-150,150", info)
        self.assertIn("CIEND=-150,150", info)
        self.assertIn("IMPRECISE", info)
        self.assertNotIn("PRECISE", info)
        self.assertNotIn("CIPOS=-300,0", info)
        self.assertIn("EVIDENCE=RD,PE", info)
        self.assertIn("DEPTH_QUAL=4", info)
        self.assertIn("BREAKPOINT_QUAL=40", info)
        # Every key is written once
        keys = []
        for item in info:
            keys.append(item.split("=")[0])
        self.assertEqual(len(keys), len(set(keys)))

    def test_clear_breakpoint_call_gives_precise_coordinates(self):
        """
        Verify that a PASS, assembled breakpoint call gives the coordinates of
        the merged event, flagged PRECISE, with its junction keys.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        clear_call = ("chr1\t1020\tGRAPES_SV1\tA\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=1970;SVLEN=-950;"
                      "SR=4;SC=2;PE=0;INDEL=0;MAPQ=60;CIPOS=0,0;CIEND=0,0;HOMLEN=2;HOMSEQ=AC"
                      "\tGT:GQ:DP:AD\t0/1:60:20:10,10")
        depth_record = ("chr1\t1000\t.\tA\t<DEL>\t4\tLowQual\tSVTYPE=DEL;SVLEN=-1000;END=2000;"
                        "CIPOS=-300,0;CIEND=0,400;IMPRECISE;CN=1\tGT:CN\t0/1:1")
        with tempfile.TemporaryDirectory() as folder:
            n_merged, output_vcf = self.merge(folder, depth_records=[depth_record],
                                              breakpoint_records=[clear_call])
            merged = read_records(output_vcf)[0]

        self.assertEqual(merged[1], "1020")
        info = merged[7].split(";")
        self.assertIn("END=1970", info)
        self.assertIn("CIPOS=0,0", info)
        self.assertIn("HOMLEN=2", info)
        self.assertIn("PRECISE", info)
        self.assertNotIn("IMPRECISE", info)
        self.assertNotIn("CIPOS=-300,0", info)
        self.assertIn("DEPTH_QUAL=4", info)
        self.assertIn("BREAKPOINT_QUAL=60", info)

    def test_clear_merge_sums_qualities_and_keeps_depth_filters(self):
        """
        Verify that an event confirmed by a clear breakpoint call gets the sum
        of the two QUALs, that LowQual is decided again from that sum, and
        that the other filters of the depth call stay.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        clear_call = ("chr1\t1020\tGRAPES_SV1\tA\t<DEL>\t12\tPASS\tSVTYPE=DEL;END=1970;SVLEN=-950;"
                      "SR=3;SC=0;PE=0;INDEL=0;MAPQ=60\tGT:GQ:DP:AD\t0/1:12:20:17,3")
        cases = (
            # A weak CNV (LowQual) and a breakpoint call: 4 + 12
            ("LowQual", "4", "16", "PASS"),
            # A recurrent CNV stays Recurrent, although the QUAL rises
            ("Recurrent;LowQual", "4", "16", "Recurrent"),
            # Capped at 999
            ("PASS", "995", "999", "PASS"),
        )
        for depth_filter, depth_quality, expected_quality, expected_filter in cases:
            depth_record = (f"chr1\t1000\t.\tA\t<DEL>\t{depth_quality}\t{depth_filter}\tSVTYPE=DEL;"
                            "SVLEN=-1000;END=2000;IMPRECISE;CN=1\tGT:CN\t0/1:1")
            with tempfile.TemporaryDirectory() as folder:
                n_merged, output_vcf = self.merge(folder, depth_records=[depth_record],
                                                  breakpoint_records=[clear_call])
                merged = read_records(output_vcf)[0]
            with self.subTest(depth_filter=depth_filter, depth_quality=depth_quality):
                self.assertEqual(merged[5], expected_quality)
                self.assertEqual(merged[6], expected_filter)
                info = merged[7].split(";")
                self.assertIn(f"DEPTH_QUAL={depth_quality}", info)
                self.assertIn("BREAKPOINT_QUAL=12", info)

    def test_summed_quality_and_filter(self):
        """
        Verify summed quality and filter.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertEqual(summed_quality("4", "8"), "12")
        self.assertEqual(summed_quality(".", "8"), "8")
        self.assertEqual(summed_quality(".", "."), ".")
        self.assertEqual(summed_quality("2.5", "999"), "999")
        self.assertEqual(summed_filter("LowQual", "12"), "PASS")
        self.assertEqual(summed_filter("PASS", "9"), "LowQual")
        self.assertEqual(summed_filter("Incompatible_BAF;LowQual", "30"), "Incompatible_BAF")
        self.assertEqual(summed_filter(".", "."), "PASS")

    def test_depth_filters_with_baf(self):
        """
        Verify depth filters with baf.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertEqual(depth_filters_with_baf("Incompatible_BAF;LowQual", False), "LowQual")
        self.assertEqual(depth_filters_with_baf("PASS", True), "Incompatible_BAF")
        self.assertEqual(depth_filters_with_baf("Incompatible_BAF", False), "PASS")
        self.assertEqual(depth_filters_with_baf("Recurrent", True), "Incompatible_BAF;Recurrent")

    def test_matching_deletion_becomes_one_record(self):
        """
        Verify matching deletion becomes one record.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as folder:
            n_merged, output_vcf = self.merge(folder)
            records = read_records(output_vcf)

        self.assertEqual(n_merged, 1)
        # 2 depth + 3 breakpoint records, one pair merged
        self.assertEqual(len(records), 4)
        merged = records[0]
        self.assertEqual(merged[1], "1020")
        self.assertEqual(merged[2], "GRAPES_SV1")
        # A clear breakpoint call: the QUALs add up (4 + 60)
        self.assertEqual(merged[5], "64")
        self.assertEqual(merged[6], "PASS")
        info = merged[7].split(";")
        self.assertIn("END=1970", info)
        self.assertIn("PRECISE", info)
        self.assertNotIn("IMPRECISE", info)
        self.assertIn("LOG2RATIO=-0.9", info)
        self.assertIn("CN=1", info)
        self.assertIn("ALGORITHMS=depth,breakpoint", info)
        self.assertIn("EVIDENCE=RD,SR", info)
        self.assertIn("DEPTH_QUAL=4", info)
        self.assertIn("BREAKPOINT_QUAL=60", info)
        self.assertEqual(merged[8], "GT:CN:GQ:DP:AD")
        self.assertEqual(merged[9], "0/1:1:60:20:10,10")

    def test_unmatched_records_are_kept_with_their_source(self):
        """
        Verify unmatched records are kept with their source.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as folder:
            n_merged, output_vcf = self.merge(folder)
            records = read_records(output_vcf)

        by_id = {}
        for record in records:
            by_id[(record[0], record[1])] = record
        duplication = by_id[("chr2", "5000")]
        self.assertIn("ALGORITHMS=depth", duplication[7])
        self.assertIn("EVIDENCE=RD", duplication[7])
        self.assertIn("DEPTH_QUAL=30", duplication[7].split(";"))
        self.assertNotIn("BREAKPOINT_QUAL", duplication[7])
        junction = by_id[("chr1", "50000")]
        self.assertEqual(junction[6], "LowSupport")
        self.assertIn("ALGORITHMS=breakpoint", junction[7])
        self.assertIn("EVIDENCE=SR,PE", junction[7])
        # A record without QUAL gets no BREAKPOINT_QUAL
        self.assertNotIn("BREAKPOINT_QUAL", junction[7])
        small_deletion = by_id[("chr2", "20000")]
        self.assertIn("EVIDENCE=PE", small_deletion[7])
        self.assertIn("BREAKPOINT_QUAL=25", small_deletion[7].split(";"))
        self.assertNotIn("DEPTH_QUAL", small_deletion[7])
        # Sorted by contig, then position
        positions = []
        for record in records:
            positions.append((record[0], int(record[1])))
        self.assertEqual(positions, sorted(positions))

    def test_min_overlap_controls_the_match(self):
        """
        Verify min overlap controls the match.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as folder:
            # The pair overlaps by 950 / 1000 = 0.95
            n_merged, output_vcf = self.merge(folder, min_overlap=0.96)
            records = read_records(output_vcf)
        self.assertEqual(n_merged, 0)
        self.assertEqual(len(records), 5)

    def test_merged_vcf_is_readable_and_keeps_both_headers(self):
        """
        Verify merged vcf is readable and keeps both headers.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as folder:
            n_merged, output_vcf = self.merge(folder)
            with open(output_vcf, encoding="utf-8") as handle:
                header_text = handle.read()
            with pysam.VariantFile(output_vcf) as vcf:
                self.assertEqual(list(vcf.header.samples), ["S1"])
                self.assertEqual(vcf.header.info["MAPQ"].type, "Integer")
                self.assertIn("ALGORITHMS", vcf.header.info)
                self.assertEqual(vcf.header.info["DEPTH_QUAL"].type, "Float")
                self.assertEqual(vcf.header.info["BREAKPOINT_QUAL"].type, "Float")
                self.assertIn("LowSupport", vcf.header.filters)
                self.assertIn("CN", vcf.header.formats)
                n_records = 0
                for record in vcf:
                    n_records += 1
        self.assertEqual(n_records, 4)
        self.assertTrue(header_text.startswith("##fileformat=VCFv4.3\n"))
        self.assertIn("##grapes_sv_assembler=fermi", header_text)
        self.assertEqual(header_text.count("##contig=<ID=chr1>"), 1)

    def test_filter_quality_and_overlap_rules(self):
        """
        Verify filter quality and overlap rules.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.assertEqual(merged_filter("LowQual", "PASS"), "PASS")
        self.assertEqual(merged_filter("LowQual", "LowSupport;LowQual"), "LowQual;LowSupport")
        self.assertEqual(merged_quality("4", "."), "4")
        self.assertEqual(merged_quality(".", "."), ".")
        self.assertAlmostEqual(reciprocal_overlap(1000, 2000, 1020, 1970), 0.95)
        self.assertEqual(reciprocal_overlap(1000, 2000, 3000, 4000), 0.0)


if __name__ == "__main__":
    unittest.main()
