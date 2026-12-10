"""
A female sample has no chrY: no CNV may be called there, by depth (HMM
segments and single-exon targets) or by breakpoints. The same calls on a male
are kept, so the tests show that the sex, and nothing else, removes them.
"""
import os
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

from modules import ploidy
from modules.call import call_raw_cnvs
from modules.merge_calls import breakpoint_records_for_sex, merge_breakpoint_calls
from modules.single_exon import assess, cn_posteriors


# hg38 chrY outside the PARs, and inside PAR1
Y_NONPAR_START = 10_000_000
Y_PAR_START = 100_000
TARGET_LENGTH = 200

DEPTH_HEADER = [
    "##fileformat=VCFv4.3",
    "##contig=<ID=chrX>",
    "##contig=<ID=chrY>",
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
]

BREAKPOINT_HEADER = [
    "##fileformat=VCFv4.3",
    "##contig=<ID=chrX>",
    "##contig=<ID=chrY>",
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##INFO=<ID=CHR2,Number=1,Type=String,Description="Partner chromosome">',
    '##INFO=<ID=POS2,Number=1,Type=Integer,Description="Partner position">',
    '##INFO=<ID=SR,Number=1,Type=Integer,Description="Split reads">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
]

BREAKPOINT_RECORDS = [
    # A deletion on chrY
    "chrY\t15000000\tGRAPES_SV1\tA\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=15002000;SR=5\tGT\t0/1",
    # A translocation from chrX to chrY: the chrY breakend is the partner
    "chrX\t50000000\tGRAPES_SV2\tG\tG]chrY:20000000]\t60\tPASS\tSVTYPE=BND;CHR2=chrY;POS2=20000000;SR=4\tGT\t0/1",
    # A deletion on chrX, which every sample keeps
    "chrX\t60000000\tGRAPES_SV3\tT\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=60003000;SR=6\tGT\t0/1",
]


class Sample(SimpleNamespace):
    """A sample fixture with the ``add`` method of modules.sample.Sample."""

    def add(self, key, value):
        """
        Attach a named analysis attribute to the sample fixture.

        :param key: Attribute name.
        :type key: str
        :param value: Attribute value.
        :type value: object

        :returns: None.
        :rtype: None
        """
        setattr(self, key, value)


def write_lines(path, lines):
    """
    Write ``lines`` to ``path``, one per line.

    :param path: Output file.
    :type path: str or pathlib.Path
    :param lines: Lines without their newline.
    :type lines: list[str]

    :returns: None.
    :rtype: None
    """
    with open(path, "w", encoding="utf-8") as handle:
        for line in lines:
            handle.write(f"{line}\n")


def record_ids(path):
    """
    IDs of the records of a VCF, in their order.

    :param path: VCF file.
    :type path: str or pathlib.Path

    :returns: The ID column of every record.
    :rtype: list[str]
    """
    ids = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            ids.append(line.split("\t")[2])
    return ids


def chry_segment_calls(sex, folder):
    """
    Segmented calls of a sample of ``sex`` with a clear gain and a clear loss
    on chrY outside the PARs, and a gain inside PAR1.

    :param sex: Sample sex (Female or Male).
    :type sex: str
    :param folder: Directory for the sample's files.
    :type folder: str

    :returns: The call rows of the sample's segmented-calls BED.
    :rtype: list[list[str]]
    """
    gain_start = Y_NONPAR_START
    gain_end = gain_start + TARGET_LENGTH
    loss_start = Y_NONPAR_START + 1_000_000
    loss_end = loss_start + TARGET_LENGTH
    par_start = Y_PAR_START
    par_end = par_start + TARGET_LENGTH

    sample = Sample(name="S1", gender=sex, analyzable="True", sample_folder=folder,
                    mean_log2_ratio=0.0, std_log2_ratio=0.1)
    sample.ratio_file = str(Path(folder) / "ratios.bed")
    write_lines(sample.ratio_file, [
        "chr\tstart\tend\texon\tgc\tmap\tS1_ratio",
        f"chrY\t{par_start}\t{par_end}\tpar\t50\t100\t1",
        f"chrY\t{gain_start}\t{gain_end}\tgain\t50\t100\t1",
        f"chrY\t{loss_start}\t{loss_end}\tloss\t50\t100\t-3",
    ])
    # chr, start, end, targets, n targets, log2 ratio, HMM state, posterior
    sample.segment_file = str(Path(folder) / "segments.bed")
    write_lines(sample.segment_file, [
        f"chrY\t{par_start}\t{par_end}\tp1,p2\t2\t1\t4\t0.999",
        f"chrY\t{gain_start}\t{gain_end}\tg1,g2\t2\t1\t3\t0.999",
        f"chrY\t{loss_start}\t{loss_end}\tl1,l2\t2\t-3\t0\t0.999",
    ])
    analysis_dict = {"genome_version": "hg38", "offtarget": False}
    call_raw_cnvs([sample], analysis_dict, -0.4, 0.3, False)

    calls = []
    with open(sample.seg_calls_bed, encoding="utf-8") as handle:
        for line in handle:
            calls.append(line.rstrip("\n").split("\t"))
    return calls


class FemaleChrYTests(unittest.TestCase):
    def test_hmm_segments_on_female_chry_are_not_called(self):
        """
        Verify that the HMM segments of a female on chrY give no call, while
        the same segments of a male give a gain and a loss (not in the PAR,
        which has no expected copy number on chrY).

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as folder:
            female_calls = chry_segment_calls("Female", folder)
        with tempfile.TemporaryDirectory() as folder:
            male_calls = chry_segment_calls("Male", folder)

        self.assertEqual(female_calls, [])
        male_types = []
        for call in male_calls:
            male_types.append((call[1], call[-2]))
        self.assertEqual(male_types, [(str(Y_NONPAR_START), "DUP"), (str(Y_NONPAR_START + 1_000_000), "DEL")])

    def test_single_exon_targets_on_female_chry_are_not_tested(self):
        """
        Verify that a chrY target of a female has no expected copies (0
        outside the PARs, none inside) and so is never a single-exon call.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        targets = pd.DataFrame({
            "chr": ["chrY", "chrY"],
            "start": [Y_NONPAR_START, Y_PAR_START],
            "end": [Y_NONPAR_START + TARGET_LENGTH, Y_PAR_START + TARGET_LENGTH],
        })
        targets.attrs["genome_version"] = "hg38"
        female_copies = ploidy.expected_copies(targets, "Female")
        np.testing.assert_equal(female_copies, [0.0, np.nan])
        male_copies = ploidy.expected_copies(targets, "Male")
        np.testing.assert_equal(male_copies, [1.0, np.nan])

        # A strong gain and a strong loss at a female's chrY target
        for log2_ratio in (1.0, -3.0):
            log2_values = np.array([log2_ratio])
            posteriors = cn_posteriors(log2_values, np.zeros(1), np.full(1, 0.06), female_copies[:1])
            row = {
                "log2_ratio": log2_ratio,
                "target_z": log2_ratio / 0.06,
                "n_refs": 6,
                "expected_cn": female_copies[0],
            }
            for copy_number in range(5):
                row[f"p_cn{copy_number}"] = posteriors[0, copy_number]
            decision, direction, reasons = assess(row, -0.4, 0.3)
            self.assertIsNone(decision)
            self.assertEqual(reasons, ["no_ploidy_baseline"])

    def test_female_breakpoint_calls_on_chry_are_left_out(self):
        """
        Verify that the final VCF of a female has no breakpoint call with a
        breakend on chrY (at POS or at the partner), while a male, or a sample
        of undefined sex, keeps them.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        all_ids = ["GRAPES_SV1", "GRAPES_SV2", "GRAPES_SV3"]
        for sex, expected_ids in (("Female", ["GRAPES_SV3"]), ("XX", ["GRAPES_SV3"]),
                                  ("Male", all_ids), ("Undefined", all_ids), (None, all_ids)):
            with tempfile.TemporaryDirectory() as folder:
                depth_vcf = os.path.join(folder, "depth.vcf")
                breakpoint_vcf = os.path.join(folder, "breakpoints.vcf")
                output_vcf = os.path.join(folder, "merged.vcf")
                write_lines(depth_vcf, DEPTH_HEADER)
                write_lines(breakpoint_vcf, BREAKPOINT_HEADER + BREAKPOINT_RECORDS)
                merge_breakpoint_calls(depth_vcf, breakpoint_vcf, output_vcf, sex=sex)
                ids = record_ids(output_vcf)
            with self.subTest(sex=sex):
                self.assertEqual(sorted(ids), expected_ids)

    def test_breakpoint_filter_reads_bare_chromosome_names(self):
        """
        Verify that chrY is recognised with and without the chr prefix.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        records = [
            ["Y", "100", "A", "N", "<DEL>", "60", "PASS", "SVTYPE=DEL;END=500", "GT", "0/1"],
            ["X", "100", "B", "N", "N]Y:900]", "60", "PASS", "SVTYPE=BND;CHR2=Y;POS2=900", "GT", "0/1"],
            ["X", "100", "C", "N", "<DUP>", "60", "PASS", "SVTYPE=DUP;END=500", "GT", "0/1"],
        ]
        kept = breakpoint_records_for_sex(records, "Female")
        kept_ids = []
        for record in kept:
            kept_ids.append(record[2])
        self.assertEqual(kept_ids, ["C"])


if __name__ == "__main__":
    unittest.main()
