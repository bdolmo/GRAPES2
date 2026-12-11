import os
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

from modules.vcf import annotate_ontarget_overlaps, bed_to_vcf


class OnTargetAnnotationTestCase(unittest.TestCase):
    def annotate(self, records, targets):
        with tempfile.TemporaryDirectory() as directory:
            bed = os.path.join(directory, "calls.bed")
            roi_bed = os.path.join(directory, "targets.bed")
            with open(bed, "w") as handle:
                handle.write(records)
            with open(roi_bed, "w") as handle:
                handle.write(targets)
            annotate_ontarget_overlaps(bed, roi_bed)
            with open(bed) as handle:
                return handle.read()

    def test_long_info_preserves_score_copy_number_and_all_regions(self):
        info = (
            "IMPRECISE;SVTYPE=DUP;REGION="
            + ",".join(f"TRANSCRIPT_{i}_GENE" for i in range(600))
            + ";NREGIONS=318;LOG2RATIO=0.596;CN=3;"
            "CNV_QUALITY=0.9221;CNV_SCORE=0.9221"
        )
        record = f"chr22\t18659539\t20380351\t{info}"
        result = self.annotate(
            record + "\n",
            "chr22\t18659539\t18659609\nchr22\t19000000\t19000100\n",
        )
        self.assertEqual(result, record + ";ON_TARGET=1\n")

    def test_partial_overlap_uses_any_target_and_preserves_distinct_calls(self):
        records = (
            "chr1\t100\t400\tSVTYPE=DUP;CN=3\n"
            "chr1\t100\t400\tSVTYPE=DEL;CN=1\n"
            "chr1\t500\t600\tSVTYPE=DUP;CN=3\n"
        )
        # Only part of each large call overlaps; the last call merely touches.
        result = self.annotate(records, "chr1\t200\t300\nchr1\t600\t700\n")
        self.assertEqual(
            result,
            "chr1\t100\t400\tSVTYPE=DUP;CN=3;ON_TARGET=1\n"
            "chr1\t100\t400\tSVTYPE=DEL;CN=1;ON_TARGET=1\n"
            "chr1\t500\t600\tSVTYPE=DUP;CN=3;ON_TARGET=0\n",
        )

    def test_existing_annotation_is_idempotent(self):
        record = "chr1\t100\t200\tSVTYPE=DUP;CN=3;ON_TARGET=1\n"
        self.assertEqual(self.annotate(record, "chr1\t100\t200\n"), record)

    def test_empty_calls(self):
        self.assertEqual(self.annotate("", "chr1\t100\t200\n"), "")

    def test_vcf_export_keeps_long_call_quality_and_genotype(self):
        with tempfile.TemporaryDirectory() as directory:
            bed = os.path.join(directory, "calls.bed")
            targets = os.path.join(directory, "targets.bed")
            vcf = os.path.join(directory, "calls.vcf")
            region = ",".join(f"TRANSCRIPT_{i}_GENE" for i in range(600))
            with open(bed, "w") as handle:
                handle.write(
                    f"chr22\t18659539\t20380351\tIMPRECISE;SVTYPE=DUP;REGION={region};"
                    "GC=60.087;CN=3;CNV_QUALITY=0.9221;CNV_SCORE=0.9221\n"
                )
            with open(targets, "w") as handle:
                handle.write("chr22\t19000000\t19000100\n")
            sample = SimpleNamespace(analysis_json={})
            with patch(
                "modules.vcf.get_reference_contigs_from_bam",
                return_value=(["chr22,length=51304566"], "hg19"),
            ), patch(
                "modules.vcf.annotate_snv_baf", return_value=([], 0.5, 1.0)
            ) as annotate_baf:
                bed_to_vcf(bed, targets, "sample.bam", "ref.fa", vcf, sample,
                           min_gc=0, max_gc=100, min_map=0, min_size=0)
            with open(vcf) as handle:
                records = [line.rstrip().split("\t") for line in handle
                           if not line.startswith("#")]
            self.assertEqual(len(records), 1)
            self.assertEqual(records[0][9], "0/1")
            self.assertIn(f"REGION={region};", records[0][7])
            self.assertIn("CNV_QUALITY=0.9221;CNV_SCORE=0.9221", records[0][7])
            self.assertIn("ON_TARGET=1", records[0][7])
            annotate_baf.assert_called_once_with(
                "sample.bam", "ref.fa", "chr22", 18659539, 20380351, "DUP", 3
            )


if __name__ == "__main__":
    unittest.main()
