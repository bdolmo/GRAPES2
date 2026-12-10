"""Direct native assembly checks for consensus, mismatch bounds and read layouts."""

import csv
import random
import subprocess
import tempfile
import unittest
from pathlib import Path

from modules.utils import atomic_output_path, reverse_complement

ROOT = Path(__file__).resolve().parents[1]
ASSEMBLY_OBJECTS = ("Assembly", "AssemblyOverlap", "AssemblyLayout", "AssemblyVotes", "AssemblyFermi", "Sequence")
BASES = "ACGT"


class AssemblyLayoutTests(unittest.TestCase):
    """Exercise the actual C++ assembler independently of focal remapping."""

    @classmethod
    def setUpClass(cls):
        """Link the measurement harness against the freshly built native objects.

        :returns: None.
        :rtype: None
        """
        cls.temporary = tempfile.TemporaryDirectory(prefix="grapes_assembly_test_")
        cls.addClassCleanup(cls.temporary.cleanup)
        cls.root = Path(cls.temporary.name)
        cls.executable = cls.root / "assembly_driver"
        source = ROOT / "bin/grapes_sv/src"
        command = ["g++", "-std=c++17", "-DASSEMBLY_LAYOUT", f"-I{source}",
                   f"-I{ROOT / 'bin/SeqLib/fermi-lite'}",
                   str(ROOT / "benchmarks/sv/assembly_driver.cpp")]
        for name in ASSEMBLY_OBJECTS:
            path = ROOT / f"bin/grapes_sv/.build/grapes_sv2/{name}.o"
            if not path.is_file():
                raise unittest.SkipTest("Build grapes_sv2 before running assembly layout tests")
            command.append(str(path))
        for path in sorted((ROOT / "bin/grapes_sv/.build/fermi-lite").glob("*.o")):
            command.append(str(path))
        command.extend(["-lz", "-lm", "-lpthread", "-o", str(cls.executable)])
        subprocess.run(command, check=True, capture_output=True, text=True)
        cls.merge_executable = cls.root / "assembly_merge"
        merge_command = command.copy()
        driver_index = merge_command.index(str(ROOT / "benchmarks/sv/assembly_driver.cpp"))
        merge_command[driver_index] = str(ROOT / "test/assembly_merge.cpp")
        merge_command[-1] = str(cls.merge_executable)
        subprocess.run(merge_command, check=True, capture_output=True, text=True)
        cls.votes_executable = cls.root / "assembly_votes"
        votes_command = command.copy()
        votes_command[driver_index] = str(ROOT / "test/assembly_votes.cpp")
        votes_command[-1] = str(cls.votes_executable)
        subprocess.run(votes_command, check=True, capture_output=True, text=True)

    def test_fragment_votes_match_direct_counting(self):
        """Check interval voting against original reads across clipped windows.

        :returns: None.
        :rtype: None
        """
        subprocess.run([str(self.votes_executable)], check=True, capture_output=True, text=True)

    def setUp(self):
        """Choose deterministic, high-complexity haplotype sequence.

        :returns: None.
        :rtype: None
        """
        rng = random.Random(331)
        self.haplotype = "".join(rng.choices(BASES, k=400))
        self.run_number = 0

    def assemble(self, reads, mismatches=3, rate=0.03, support=2, length=2000):
        """Run the native implementation and read its contigs, layouts and votes.

        :param reads: Fragment, evidence and sequence tuples.
        :type reads: list[tuple[str, int, str]]
        :param mismatches: Absolute overlap substitution limit.
        :type mismatches: int
        :param rate: Maximum mismatch fraction.
        :type rate: float
        :param support: Independent fragments required to extend each base.
        :type support: int
        :param length: Maximum contig length.
        :type length: int
        :returns: Contig sequences, placement rows and per-base vote rows.
        :rtype: tuple[dict[str, str], list[list[str]], list[list[str]]]
        """
        self.run_number += 1
        name = f"{self.id()}.{self.run_number}"
        prefix = self.root / name
        input_path = self.root / f"{name}.reads.tsv"
        with (
            atomic_output_path(input_path) as input_temporary,
            open(input_temporary, "w") as handle,
        ):
            for fragment, evidence, sequence in reads:
                handle.write(f"{fragment}\t{evidence}\t{sequence}\n")
        command = [str(self.executable), str(input_path), "overlap", "1", str(prefix),
                   str(mismatches), str(rate), str(support), "0.25", str(length)]
        subprocess.run(command, check=True, capture_output=True, text=True)
        contigs_path = Path(f"{prefix}.contigs.tsv")
        layout_path = Path(f"{prefix}.layout.tsv")
        votes_path = Path(f"{prefix}.votes.tsv")
        contigs = {}
        with (
            open(contigs_path) as contigs_handle,
            open(layout_path) as layout_handle,
            open(votes_path) as votes_handle,
        ):
            for row in csv.reader(contigs_handle, delimiter="\t"):
                contigs[row[0]] = row[2]
            layouts = list(csv.reader(layout_handle, delimiter="\t"))
            votes = list(csv.reader(votes_handle, delimiter="\t"))
        result = contigs, layouts, votes
        return result

    def bridge_reads(self, error_positions):
        """Create two read groups whose only connecting overlap carries substitutions.

        :param error_positions: Substitution positions in the right-hand read.
        :type error_positions: list[int]
        :returns: Eight reads from distinct fragments.
        :rtype: list[tuple[str, int, str]]
        """
        right = list(self.haplotype[40:120])
        for position in error_positions:
            right[position] = BASES[(BASES.index(right[position]) + 1) % len(BASES)]
        changed = "".join(right)
        reads = []
        for number in range(5):
            reads.append((f"left{number}", 1, self.haplotype[:80]))
        for number in range(3):
            reads.append((f"right{number}", 0, changed))
        return reads

    def test_substitution_tolerant_bridge_and_consensus(self):
        """Recover a junction that exact overlaps cannot bridge and correct its error.

        :returns: None.
        :rtype: None
        """
        reads = self.bridge_reads([10])
        exact, exact_layout, exact_votes = self.assemble(reads, mismatches=0)
        tolerant, layouts, votes = self.assemble(reads, mismatches=1)
        for sequence in exact.values():
            self.assertLessEqual(len(sequence), 80)
        recovered = False
        for sequence in tolerant.values():
            if sequence == self.haplotype[:120]:
                recovered = True
            if reverse_complement(sequence) == self.haplotype[:120]:
                recovered = True
        self.assertTrue(recovered)
        observed_mismatch = False
        for row in layouts:
            if int(row[5]) == 1:
                observed_mismatch = True
        self.assertTrue(observed_mismatch)

    def test_absolute_and_fractional_mismatch_limits(self):
        """Reject overlaps when either independent mismatch bound is exceeded.

        :returns: None.
        :rtype: None
        """
        reads = self.bridge_reads([5, 15])
        count_limited, layouts, votes = self.assemble(reads, mismatches=1, rate=0.1)
        rate_limited, layouts, votes = self.assemble(reads, mismatches=3, rate=0.01)
        for collection in (count_limited, rate_limited):
            for sequence in collection.values():
                self.assertLessEqual(len(sequence), 80)
        allowed, layouts, votes = self.assemble(reads, mismatches=2, rate=0.05)
        longest = 0
        for sequence in allowed.values():
            longest = max(longest, len(sequence))
        self.assertEqual(longest, 120)

    def test_layout_orientation_mismatches_and_fragment_votes(self):
        """Reconstruct all reported votes from original read identities and orientations.

        :returns: None.
        :rtype: None
        """
        reads = []
        for number, start in enumerate((0, 40, 80, 120, 160, 200)):
            sequence = self.haplotype[start:start + 100]
            fragment = f"fragment{number}"
            if number < 2:
                fragment = "overlapping_pair"
            if number % 2 == 1:
                sequence = reverse_complement(sequence)
            reads.append((fragment, 1, sequence))
            reads.append((f"independent{number}", 1, sequence))
        # Duplicate records of the same fragment must not increase coverage.
        for number in range(10):
            reads.append(reads[0])
        contigs, layouts, votes = self.assemble(reads)
        expected = {}
        seen = set()
        reverse_reads = 0
        for row in layouts:
            contig, key, fragment, start_text, reverse_text, mismatches = row
            sequence = key.split(":", 1)[1]
            if reverse_text == "1":
                sequence = reverse_complement(sequence)
                reverse_reads += 1
            start = int(start_text)
            observed = 0
            for offset, base in enumerate(sequence):
                position = start + offset
                self.assertLess(position, len(contigs[contig]))
                if contigs[contig][position] != base:
                    observed += 1
                vote_key = contig, position, fragment
                if vote_key in seen:
                    continue
                seen.add(vote_key)
                column_key = contig, position
                if column_key not in expected:
                    expected[column_key] = [0, 0, 0, 0]
                expected[column_key][BASES.index(base)] += 1
            self.assertEqual(observed, int(mismatches))
        self.assertGreater(reverse_reads, 0)
        for row in votes:
            key = row[0], int(row[1])
            observed = []
            for text in row[2:6]:
                observed.append(int(text))
            self.assertEqual(observed, expected.get(key, [0, 0, 0, 0]))

    def test_branch_does_not_create_a_chimeric_allele(self):
        """Keep both well-supported extensions without inventing a mixed sequence.

        :returns: None.
        :rtype: None
        """
        left = self.haplotype[:80]
        alternative = reverse_complement(self.haplotype[200:240])
        first = self.haplotype[:120]
        second = f"{left}{alternative}"
        reads = []
        for number in range(6):
            reads.append((f"seed{number}", 1, left))
        for number in range(3):
            reads.append((f"first{number}", 0, first[40:]))
            reads.append((f"second{number}", 0, second[40:]))
        contigs, layouts, votes = self.assemble(reads)
        recovered = set()
        for sequence in contigs.values():
            reverse = reverse_complement(sequence)
            valid = False
            for allele in (first, second):
                if sequence in allele:
                    valid = True
                if reverse in allele:
                    valid = True
                if sequence == allele:
                    recovered.add(allele)
                if reverse == allele:
                    recovered.add(allele)
            self.assertTrue(valid)
        self.assertEqual(len(recovered), 2)

    def test_extension_support_and_length_bounds(self):
        """Require independent extension votes and honor the contig length cap.

        :returns: None.
        :rtype: None
        """
        reads = []
        for number in range(4):
            reads.append((f"seed{number}", 1, self.haplotype[:80]))
        for number in range(20):
            reads.append(("one_fragment", 0, self.haplotype[40:120]))
        contigs, layouts, votes = self.assemble(reads)
        low_support = False
        for row in votes:
            if "LOW_SUPPORT" in row[6:]:
                low_support = True
        self.assertTrue(low_support)
        bounded, layouts, votes = self.assemble(reads, support=1, length=100)
        for sequence in bounded.values():
            self.assertLessEqual(len(sequence), 100)

    def test_singleton_edge_reads_contribute_their_entire_overhangs(self):
        """Retain both complete edge reads without a second read covering their tails.

        :returns: None.
        :rtype: None
        """
        reads = []
        for number in range(5):
            reads.append((f"core{number}", 1, self.haplotype[80:180]))
        reads.append(("left_edge", 0, self.haplotype[:105]))
        reads.append(("right_edge", 0, self.haplotype[155:260]))
        contigs, layouts, votes = self.assemble(reads, support=1)
        self.assertEqual(len(contigs), 1)
        sequence = contigs["0"]
        orientations = (sequence, reverse_complement(sequence))
        self.assertIn(self.haplotype[:260], orientations)
        self.assertEqual(len(layouts), 7)
        self.assertEqual(len(votes), 260)
        for row in (votes[0], votes[-1]):
            coverage = 0
            for value in row[2:6]:
                coverage += int(value)
            self.assertEqual(coverage, 1)

    def test_empty_and_unknown_reads(self):
        """Return no contigs for absent reads and reads rejected by eligibility checks.

        :returns: None.
        :rtype: None
        """
        for reads in ([], [("unknown", 1, "N" * 100)], [("ambiguous", 1, "R" * 100)],
                      [("short", 1, "ACGT")]):
            contigs, layouts, votes = self.assemble(reads)
            self.assertEqual(contigs, {})
            self.assertEqual(layouts, [])
            self.assertEqual(votes, [])

    def test_candidate_merge_preserves_opposite_strand_layouts(self):
        """Keep offsets, mismatch bases and one fragment vote when duplicate candidates merge.

        :returns: None.
        :rtype: None
        """
        subprocess.run([str(self.merge_executable)], check=True, capture_output=True, text=True)

    def test_palindromic_read_is_one_placement(self):
        """Retain a uniquely positioned palindrome despite its indistinguishable strands.

        :returns: None.
        :rtype: None
        """
        left = self.haplotype[:40]
        right = reverse_complement(left)
        sequence = f"{left}{right}"
        reads = []
        for number in range(4):
            reads.append((f"palindrome{number}", 1, sequence))
        contigs, layouts, votes = self.assemble(reads)
        self.assertEqual(len(contigs), 1)
        self.assertEqual(contigs["0"], sequence)
        self.assertEqual(len(layouts), 4)
