import os
import tempfile
import time
import unittest

from modules.gc_content import annotation_is_current
from modules.mappability import compute_target_mappability
from modules.params import split_large_exons
from modules.utils import remove_tmp_files


def _write(path, text):
    """
    Build or evaluate the write fixture for the regression case.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path
    :param text: Text included in the returned label or report.
    :type text: str

    :returns: None.
    :rtype: None
    """
    with open(path, "w") as handle:
        handle.write(text)


class MappabilityLongNameTests(unittest.TestCase):
    def test_long_names_keep_gc_and_one_row_per_target(self):
        """
        Verify long names keep gc and one row per target.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        long_name = ",".join(f"ref|NM_{i:09d}" for i in range(120))  # > 1000 chars
        self.assertGreater(len(long_name), 1000)
        with tempfile.TemporaryDirectory() as tmp:
            gc_bed = os.path.join(tmp, "t.splitted.gc.bed")
            graph = os.path.join(tmp, "map.bedgraph")
            out = os.path.join(tmp, "t.splitted.map.bed")
            _write(
                gc_bed,
                f"chr1\t100\t220\t{long_name}\t40.83\n"
                "chr1\t500\t600\tSHORT\t55.0\n"
                "chr2\t100\t200\tNOMAP\t50.0\n",
            )
            # First target spans two bedgraph intervals (used to duplicate rows)
            _write(graph, "chr1\t0\t160\t1\nchr1\t160\t1000\t0.5\n")
            compute_target_mappability(gc_bed, graph, out)
            rows = [line.rstrip("\n").split("\t") for line in open(out)]

        self.assertEqual(len(rows), 3)
        self.assertEqual(rows[0][3], long_name)
        self.assertEqual(rows[0][4], "40.83")
        self.assertAlmostEqual(float(rows[0][5]), (60 * 1 + 60 * 0.5) / 120 * 100)
        self.assertAlmostEqual(float(rows[1][5]), 50.0)
        self.assertEqual(float(rows[2][5]), 0.0)  # kept, not dropped


class ReuseTests(unittest.TestCase):
    def test_split_bed_keeps_mtime_when_unchanged(self):
        """
        Verify split bed keeps mtime when unchanged.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as tmp:
            bed = os.path.join(tmp, "p.bed")
            out = os.path.join(tmp, "p.splitted.bed")
            _write(bed, "track name=x\nchr1\t100\t200\tA\n")
            split_large_exons(bed, out)
            first = os.stat(out).st_mtime_ns
            time.sleep(0.01)
            split_large_exons(bed, out)
            self.assertEqual(os.stat(out).st_mtime_ns, first)
            self.assertFalse(os.path.exists(out + ".tmp"))

    def test_annotation_is_current_detects_stale_or_corrupt(self):
        """
        Verify annotation is current detects stale or corrupt.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as tmp:
            src = os.path.join(tmp, "s.bed")
            ann = os.path.join(tmp, "s.gc.bed")
            _write(src, "chr1\t1\t10\tA\n")
            time.sleep(0.01)
            _write(ann, "chr1\t1\t10\tA\t50.0\n")
            self.assertTrue(annotation_is_current(ann, src))
            _write(ann, "chr1\t1\t10\tA_truncated\t50.0\n")
            self.assertFalse(annotation_is_current(ann, src))
            self.assertFalse(annotation_is_current(os.path.join(tmp, "missing"), src))

    def test_remove_tmp_files_keeps_patterns(self):
        """
        Verify remove tmp files keeps patterns.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as tmp:
            for name in ["x.read.counts.bed", "x.splitted.map.bed", "s.bam_counts.bed"]:
                _write(os.path.join(tmp, name), "x")
            remove_tmp_files(tmp, keep=("*.read.counts.bed", "*.splitted.map.bed"))
            self.assertEqual(sorted(os.listdir(tmp)), ["x.read.counts.bed", "x.splitted.map.bed"])


if __name__ == "__main__":
    unittest.main()
