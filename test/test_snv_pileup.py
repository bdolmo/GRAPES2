"""SNVs inside the calls from the C++ pileup (bin/TargetDepth/SnvPileup)."""

import os
import tempfile
import unittest

import pysam

from modules.snv_evidence import SNV_PILEUP_PROGRAM, make_snv_source, pileup_snvs, prefetch_pileup_snvs

REFERENCE_LENGTH = 400
READ_LENGTH = 100
READ_START = 100          # every read covers 100-199 (0-based)
SNV_POSITION = 150        # 0-based
N_REFERENCE_READS = 20
N_ALT_READS = 20
N_LOW_MAPQ_READS = 30     # alternative base, but mapping quality 10: not used


def reference_sequence():
    """
    A reference of repeated ACGT.

    :returns: A reference of repeated ACGT.
    :rtype: str
    """
    bases = []
    for i in range(REFERENCE_LENGTH):
        bases.append("ACGT"[i % 4])
    return "".join(bases)


def write_reference(folder):
    """
    Write and index chr1 of reference_sequence(); returns the FASTA path.

    :param folder: Directory containing the operation's inputs or outputs.
    :type folder: str or pathlib.Path

    :returns: Write and index chr1 of reference_sequence(); returns the FASTA path.
    :rtype: str
    """
    fasta_path = os.path.join(folder, "reference.fa")
    with open(fasta_path, "w", encoding="utf-8") as handle:
        handle.write(">chr1\n")
        handle.write(f"{reference_sequence()}\n")
    pysam.faidx(fasta_path)
    return fasta_path


def make_read(header, name, sequence, mapping_quality):
    """
    An unpaired read at READ_START with a full match and base quality 30.

    :param header: VCF or table header entries in file order.
    :type header: sequence[str]
    :param name: Identifier used for the sample, field or output.
    :type name: str
    :param sequence: Nucleotide sequence of the synthetic read or contig.
    :type sequence: str or sequence
    :param mapping_quality: Minimum or assigned read mapping quality, according to the
        operation.
    :type mapping_quality: int

    :returns: An unpaired read at READ_START with a full match and base quality 30.
    :rtype: object
    """
    read = pysam.AlignedSegment(header)
    read.query_name = name
    read.reference_id = 0
    read.reference_start = READ_START
    read.mapping_quality = mapping_quality
    read.cigarstring = f"{READ_LENGTH}M"
    read.query_sequence = sequence
    # "?" is base quality 30
    read.query_qualities = pysam.qualitystring_to_array("?" * READ_LENGTH)
    return read


def write_bam(folder):
    """
    A sorted, indexed BAM with reference reads, alternative reads and low-MAPQ reads.

    :param folder: Directory containing the operation's inputs or outputs.
    :type folder: str or pathlib.Path

    :returns: A sorted, indexed BAM with reference reads, alternative reads and low-MAPQ
        reads.
    :rtype: str
    """
    header = pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": REFERENCE_LENGTH}],
    })
    reference = reference_sequence()
    read_sequence = reference[READ_START:READ_START + READ_LENGTH]
    offset = SNV_POSITION - READ_START
    alt_base = "A"
    alt_sequence = f"{read_sequence[:offset]}{alt_base}{read_sequence[offset + 1:]}"

    bam_path = os.path.join(folder, "sample.bam")
    with pysam.AlignmentFile(bam_path, "wb", header=header) as bam:
        for i in range(N_REFERENCE_READS):
            bam.write(make_read(header, f"ref{i}", read_sequence, 60))
        for i in range(N_ALT_READS):
            bam.write(make_read(header, f"alt{i}", alt_sequence, 60))
        for i in range(N_LOW_MAPQ_READS):
            bam.write(make_read(header, f"low{i}", alt_sequence, 10))
    pysam.index(bam_path)
    return bam_path


@unittest.skipUnless(os.access(SNV_PILEUP_PROGRAM, os.X_OK), "SnvPileup is not built")
class SnvPileupTests(unittest.TestCase):
    def test_snv_inside_the_call(self):
        """
        Verify snv inside the call.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as folder:
            fasta_path = write_reference(folder)
            bam_path = write_bam(folder)
            snv_source = make_snv_source(bam_path, fasta_path, None, "sample")
            prefetch_pileup_snvs(snv_source, [("chr1", 101, 200), ("chr1", 152, 200)])
            inside = pileup_snvs(snv_source, "chr1", 101, 200, "DUP", 3)
            outside = pileup_snvs(snv_source, "chr1", 152, 200, "DUP", 3)

        self.assertEqual(len(inside), 1)
        snv = inside[0]
        self.assertEqual(snv["pos"], SNV_POSITION)
        self.assertEqual(snv["ref"], reference_sequence()[SNV_POSITION])
        self.assertEqual(snv["alt"], "A")
        # Low mapping quality reads are left out: 20 reference and 20 alternative reads
        self.assertEqual(snv["ref_depth"], N_REFERENCE_READS)
        self.assertEqual(snv["alt_depth"], N_ALT_READS)
        self.assertEqual(snv["depth"], N_REFERENCE_READS + N_ALT_READS)
        self.assertEqual(outside, [])


if __name__ == "__main__":
    unittest.main()
