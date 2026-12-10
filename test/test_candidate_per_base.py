"""Targets whose per-base rows the single-exon confirmation reads."""

import os
import tempfile
import unittest

from modules.call import candidate_targets


TARGET_LINES = [
    "chr1\t100\t200\tA\t50.0\t100.0\n",
    # Ends where the candidate starts: its last row (base 300) is inside it
    "chr1\t200\t300\tB\t50.0\t100.0\n",
    "chr1\t300\t400\tC\t50.0\t100.0\n",
    # Starts where the candidate ends: no row inside it
    "chr1\t400\t500\tD\t50.0\t100.0\n",
    "chr2\t300\t400\tE\t50.0\t100.0\n",
]

CANDIDATE_LINES = [
    "chr1\t300\t400\tC\t50\t100\t5\t1\t-1\t1\t.99\t.99|.|.\tDEL\n",
]


class CandidateTargetsTests(unittest.TestCase):
    def test_targets_with_rows_inside_the_candidates(self):
        """
        Verify targets with rows inside the candidates.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as folder:
            ready_bed = os.path.join(folder, "targets.bed")
            candidates = os.path.join(folder, "candidates.bed")
            with open(ready_bed, "w", encoding="utf-8") as handle:
                handle.write("".join(TARGET_LINES))
            with open(candidates, "w", encoding="utf-8") as handle:
                handle.write("".join(CANDIDATE_LINES))

            kept = candidate_targets(ready_bed, [candidates])

        expected = []
        for line in (TARGET_LINES[1], TARGET_LINES[2]):
            expected.append(line.rstrip("\n").split("\t"))
        self.assertEqual(kept, expected)


if __name__ == "__main__":
    unittest.main()
