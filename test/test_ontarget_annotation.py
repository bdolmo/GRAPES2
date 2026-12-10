"""ON_TARGET annotation of the CNV calls before they are written to the VCF."""

import os
import tempfile
import unittest

from modules.vcf import annotate_ontarget_overlaps


def write_lines(path, lines):
    """
    Write each line followed by a newline.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path
    :param lines: Text lines to write, preserving their order.
    :type lines: sequence[str]

    :returns: None.
    :rtype: None
    """
    with open(path, "w", encoding="utf-8") as handle:
        for line in lines:
            handle.write(f"{line}\n")


def read_lines(path):
    """
    Lines of a file without newlines.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: Lines of a file without newlines.
    :rtype: list
    """
    lines = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            lines.append(line.rstrip("\n"))
    return lines


class OnTargetAnnotationTests(unittest.TestCase):
    def test_long_records_are_kept_whole(self):
        # A call spanning many genes: its INFO is far longer than the ~1000
        # characters that bedtools keeps of a record
        """
        Verify long records are kept whole.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        gene_names = []
        for i in range(200):
            gene_names.append(f"GENE{i}")
        region = ",".join(gene_names)
        long_info = f"SVTYPE=DEL;REGION={region};HMM_POSTERIOR=0.99;CNV_QUALITY=0.8"
        self.assertGreater(len(long_info), 1000)

        with tempfile.TemporaryDirectory() as folder:
            calls_bed = os.path.join(folder, "calls.bed")
            targets_bed = os.path.join(folder, "targets.bed")
            write_lines(calls_bed, [
                f"chr1\t1000\t5000\t{long_info}",
                "chr1\t9000\t9500\tSVTYPE=DUP",
                # The same record twice is written once
                "chr1\t9000\t9500\tSVTYPE=DUP",
            ])
            target_name = ",".join(gene_names)
            write_lines(targets_bed, [
                "#chr\tstart\tend\tname",
                f"chr1\t1500\t1600\t{target_name}",
                "chr2\t9000\t9500\tOTHER",
            ])
            annotate_ontarget_overlaps(calls_bed, targets_bed)
            annotated = read_lines(calls_bed)

        self.assertEqual(annotated, [
            f"chr1\t1000\t5000\t{long_info};ON_TARGET=1",
            "chr1\t9000\t9500\tSVTYPE=DUP;ON_TARGET=0",
        ])


if __name__ == "__main__":
    unittest.main()
