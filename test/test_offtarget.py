import os
import tempfile
import unittest
from types import SimpleNamespace

import numpy as np
import pandas as pd

from modules import offtarget, ratio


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


class PaddingTests(unittest.TestCase):
    def test_padding_is_clipped_to_chromosome(self):
        """
        Verify padding is clipped to chromosome.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as tmp:
            bed = os.path.join(tmp, "t.bed")
            _write(bed, "track x\nchrM\t252\t1100\tRNR2\nchr1\t5000\t5100\tA\nchrUn\t1\t5\tB\nchr1\t9900\t9990\tC\n")
            lines = offtarget.pad_targets(bed, {"chrM": 16571, "chr1": 10000})
        self.assertEqual(
            lines,
            ["chrM\t0\t2100\tpadded_target\n", "chr1\t4000\t6100\tpadded_target\n", "chr1\t8900\t10000\tpadded_target\n"],
        )


class WindowTests(unittest.TestCase):
    def test_windows_use_the_name_downstream_code_expects(self):
        """
        Verify windows use the name downstream code expects.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as tmp:
            _write(os.path.join(tmp, "chroms.txt"), "chr1\t3000000\n")
            _write(os.path.join(tmp, "offtarget_unprocessed.bed"), "chr1\t0\t1500000\tComplement\nchr1\t1600000\t3000000\tComplement\n")
            out = offtarget.create_pseudowindows(tmp, 1_000_000, os.path.join(tmp, "chroms.txt"))
            names = [line.split("\t")[3] for line in open(out)]
        self.assertTrue(names)
        self.assertTrue(all(n.startswith(ratio.WINDOW_PREFIX) for n in names))


class WindowReferenceTests(unittest.TestCase):
    def _df(self):
        """
        Build or evaluate the df fixture for the regression case.

        :returns: Constructed or evaluate the df fixture for the regression case.
        :rtype: pandas.DataFrame
        """
        df = pd.DataFrame({"chr": ["chr1", "chr1"], "start": [0, 100], "end": [10, 200],
                           "exon": ["T1", "pwindow_1;piece_1"]})
        for name, values in {"case": [1.0, 1.0], "panel:P1": [1.0, np.nan], "R1": [1.0, 1.0], "R2": [0.5, 0.5]}.items():
            df[f"{name}_normalized_final"] = values
        return df

    def test_windows_use_in_run_references(self):
        """
        Verify windows use in run references.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        sample = SimpleNamespace(name="case", gender="Undefined",
                                 references=[("panel:P1", 0.99), ("R1", 0.98)],
                                 offtarget_references=[("R1", 0.98), ("R2", 0.9)])
        m = ratio.sample_reference_matrix(self._df(), sample, {})
        # columns: panel:P1, R1, R2 (union, target refs first)
        np.testing.assert_allclose(m[0], [1.0, 1.0, np.nan])
        np.testing.assert_allclose(m[1], [np.nan, 1.0, 0.5])

    def test_windows_without_in_run_references_get_no_ratio(self):
        """
        Verify windows without in run references get no ratio.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        sample = SimpleNamespace(name="case", gender="Undefined",
                                 references=[("panel:P1", 0.99)], offtarget_references=[])
        df = self._df()
        log2 = ratio.compute_log2_ratios(df, "case_normalized_final", [], matrix=ratio.sample_reference_matrix(df, sample, {}))
        self.assertEqual(log2.iloc[0], 0.0)
        self.assertTrue(np.isnan(log2.iloc[1]))

    def test_off_target_disabled_keeps_old_behaviour(self):
        """
        Verify off target disabled keeps old behaviour.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        sample = SimpleNamespace(name="case", gender="Undefined", references=[("R1", 0.98), ("R2", 0.9)])
        df = self._df()
        np.testing.assert_allclose(
            ratio.sample_reference_matrix(df, sample, {}),
            df[["R1_normalized_final", "R2_normalized_final"]].to_numpy(),
        )


class EmptyWindowTests(unittest.TestCase):
    def test_gap_and_female_chrY_windows_are_dropped(self):
        """
        Verify gap and female chrY windows are dropped.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        windows = pd.DataFrame({
            "chr": ["chr1", "chr1", "chr13", "chrY", "chrX"],
            "S1": [1000, 1100, 3, 0, 500], "S2": [900, 1000, 0, 0, 520], "S3": [1200, 950, 10, 400, 480],
        })
        kept = offtarget.drop_empty_windows(windows, ["S1", "S2", "S3"])
        self.assertEqual(list(kept["chr"]), ["chr1", "chr1", "chrX"])


def _bam(path, reads):
    """
    Build or evaluate the bam fixture for the regression case.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path
    :param reads: Read sequences or synthetic alignment records used by the fixture.
    :type reads: str or sequence

    :returns: None.
    :rtype: None
    """
    import pysam

    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1_000_000}, {"SN": "chr2", "LN": 1_000_000}]}
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for i, (tid, pos, mapq, flag) in enumerate(sorted(reads)):
            read = pysam.AlignedSegment()
            read.query_name = f"r{i}"
            read.query_sequence = "A" * 50
            read.flag = flag
            read.reference_id = tid
            read.reference_start = pos
            read.mapping_quality = mapq
            read.cigarstring = "50M"
            read.query_qualities = pysam.qualitystring_to_array("I" * 50)
            out.write(read)
    pysam.index(path)

    def test_no_zero_length_pieces_at_bin_boundaries(self):
        """
        Verify no zero length pieces at bin boundaries.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as tmp:
            _write(os.path.join(tmp, "chroms.txt"), "chr1\t5000000\n")
            # gaps whose cumulative length hits the bin size exactly
            rows = "".join(f"chr1\t{i * 60000}\t{i * 60000 + 50000}\tComplement\n" for i in range(60))
            _write(os.path.join(tmp, "offtarget_unprocessed.bed"), rows)
            out = offtarget.create_pseudowindows(tmp, 100_000, os.path.join(tmp, "chroms.txt"))
            lengths = [int(l.split("\t")[2]) - int(l.split("\t")[1]) for l in open(out)]
        self.assertTrue(lengths)
        self.assertTrue(all(length > 0 for length in lengths))



class BinCountTests(unittest.TestCase):
    def test_count_bins_groups_pieces_and_filters_reads(self):
        """
        Verify count bins groups pieces and filters reads.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as tmp:
            pieces = os.path.join(tmp, "pieces.bed")
            _write(pieces,
                   "chr1\t0\t1000\tpwindow_1;piece_1\t40.0\t100\n"
                   "chr1\t3000\t4000\tpwindow_1;piece_2\t60.0\t100\n"
                   "chr1\t5000\t7000\tpwindow_2;piece_1\t50.0\t100\n"
                   "chrM\t0\t100\tpwindow_3;piece_1\t50.0\t100\n")
            bam = os.path.join(tmp, "s.bam")
            _bam(bam, [(0, 10, 60, 0), (0, 3500, 60, 0), (0, 2000, 60, 0),   # 2000: on-target gap
                       (0, 3600, 5, 0), (0, 3700, 60, 1024),                  # low MAPQ, duplicate
                       (0, 5100, 60, 0), (0, 6900, 60, 0)])
            bins = offtarget.count_bins([("S", bam)], pieces)
        self.assertEqual(list(bins["exon"]), ["pwindow_1", "pwindow_2"])  # chrM dropped
        self.assertEqual(list(bins["S"]), [2, 2])
        self.assertEqual(list(bins["bases"]), [2000, 2000])
        self.assertAlmostEqual(bins.loc[0, "gc"], 50.0)
        self.assertEqual((bins.loc[0, "start"], bins.loc[0, "end"]), (0, 4000))

    def test_bin_count_cache_requires_marker_and_samples(self):
        """
        Verify bin count cache requires marker and samples.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as tmp:
            pieces = os.path.join(tmp, "p.bed")
            counts = os.path.join(tmp, "c.bed")
            _write(pieces, "x\n")
            pd.DataFrame({"chr": ["chr1"], "start": [0], "end": [10], "exon": ["pwindow_1"], "gc": [40.0],
                          "map": [100], "bases": [10], "S1": [5], "S2": [6]}).to_csv(counts, sep="\t", index=False)
            self.assertFalse(offtarget.bin_counts_current(counts, pieces, ["S1", "S2"]))
            _write(f"{counts}.q{offtarget.OFFTARGET_MIN_MAPQ}", "x")
            self.assertTrue(offtarget.bin_counts_current(counts, pieces, ["S1", "S2"]))
            self.assertFalse(offtarget.bin_counts_current(counts, pieces, ["S1", "S3"]))


class AggregationTests(unittest.TestCase):
    def _bins(self, n1=10, n2=3, reads=100):
        """
        Build or evaluate the bins fixture for the regression case.

        :param n1: Number of reference samples in the first cohort group. Defaults to ``10``.
        :type n1: int
        :param n2: Number of reference samples in the second cohort group. Defaults to ``3``.
        :type n2: int
        :param reads: Read sequences or synthetic alignment records used by the fixture.
            Defaults to ``100``.
        :type reads: str or sequence

        :returns: Constructed or evaluate the bins fixture for the regression case.
        :rtype: pandas.DataFrame
        """
        rows = [("chr1", i * 1000, i * 1000 + 900, f"pwindow_{i}", 40.0 + i, 100, 900, reads, 2 * reads)
                for i in range(n1)]
        rows += [("chr2", i * 1000, i * 1000 + 900, f"pwindow_{n1 + i}", 50.0, 100, 900, reads, 2 * reads)
                 for i in range(n2)]
        return pd.DataFrame(rows, columns=["chr", "start", "end", "exon", "gc", "map", "bases", "A", "B"])

    def test_window_size_follows_weakest_samples_depth(self):
        """
        Verify window size follows weakest samples depth.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        windows, info = offtarget.aggregate_bins(self._bins(), ["A", "B"], ["A", "B"], bin_size=1000,
                                                 reads_per_window=300, min_window_bp=1000, max_window_bp=50_000)
        # q25 of per-sample medians (100, 200) = 125 reads/bin -> ceil(300/125) = 3 bins
        self.assertEqual(info["bins_per_window"], 3)
        self.assertEqual(list(windows.groupby("chr").size()), [3, 1])  # chr1: 3+3+4 (remainder 1 < 1.5 joins)
        self.assertEqual(int(windows["A"].sum()), 13 * 100)          # no reads lost
        self.assertTrue(windows["exon"].str.startswith("pwindow_").all())
        self.assertEqual(int(windows.loc[2, "A"]), 400)
        self.assertAlmostEqual(windows.loc[0, "gc"], 41.0)           # weighted mean of 40, 41, 42

    def test_window_size_is_clamped(self):
        """
        Verify window size is clamped.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        _, info = offtarget.aggregate_bins(self._bins(reads=1), ["A", "B"], ["A", "B"], bin_size=1000,
                                           reads_per_window=10_000, min_window_bp=1000, max_window_bp=5000)
        self.assertEqual(info["bins_per_window"], 5)


class PanelOfftargetTests(unittest.TestCase):
    def _panel(self, tmp):
        """
        Build or evaluate the panel fixture for the regression case.

        :param tmp: Temporary directory provided by the test fixture.
        :type tmp: object

        :returns: Constructed or evaluate the panel fixture for the regression case.
        :rtype: str
        """
        from modules import reference_panel as rp

        targets = pd.DataFrame({"chr": ["chr1"], "start": [100], "end": [200], "exon": ["T1"], "gc": [50.0],
                                "map": [100.0], "filter": ["PASS"], "raw:P1": [10.0], "raw:P2": [12.0],
                                "norm:P1": [1.0], "norm:P2": [1.1]})
        bins = pd.DataFrame({"chr": ["chr1", "chr1"], "start": [0, 5000], "end": [4000, 7000],
                             "exon": ["pwindow_1", "pwindow_2"], "gc": [50.0, 50.0], "map": [100, 100],
                             "filter": [rp.FILTER_OFFTARGET_BIN] * 2, "raw:P1": [30.0, 40.0], "raw:P2": [31.0, 41.0]})
        meta = {"samples": [{"name": "P1", "included": True}, {"name": "P2", "included": True}],
                "offtarget": {"bin_size": 1000, "min_mapq": offtarget.OFFTARGET_MIN_MAPQ,
                              "padding": offtarget.OFFTARGET_PADDING, "pieces_md5": "abc", "n_bins": 2}}
        path = os.path.join(tmp, "p.parquet")
        rp.write_reference_panel(pd.concat([targets, bins], ignore_index=True), meta, path)
        return path

    def test_panel_bins_load_and_check_compatibility(self):
        """
        Verify panel bins load and check compatibility.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        from modules import reference_panel as rp

        with tempfile.TemporaryDirectory() as tmp:
            path = self._panel(tmp)
            bins = rp.load_panel_offtarget_bins(path, ["P2", "case"], "abc", 1000)
            self.assertEqual(list(bins.columns), ["chr", "start", "end", "exon", "panel:P1"])  # P2 is in the run
            self.assertEqual(list(bins["panel:P1"]), [30.0, 40.0])
            with self.assertRaises(ValueError):
                rp.load_panel_offtarget_bins(path, ["case"], "other-md5", 1000)
            with self.assertRaises(ValueError):
                rp.load_panel_offtarget_bins(path, ["case"], "abc", 2000)
            table, _ = rp.read_reference_panel(path)
            targets, bin_rows = rp.split_panel_table(table)
            self.assertEqual((len(targets), len(bin_rows)), (1, 2))

    def test_extract_offtarget_merges_panel_counts(self):
        """
        Verify extract offtarget merges panel counts.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as tmp:
            pieces = os.path.join(tmp, "pieces.bed")
            _write(pieces, "x\n")
            counts = os.path.join(tmp, offtarget.BIN_COUNTS_NAME)
            bins = pd.DataFrame({"chr": ["chr1"] * 4, "start": [0, 1000, 2000, 3000], "end": [900, 1900, 2900, 3900],
                                 "exon": [f"pwindow_{i}" for i in range(1, 5)], "gc": [50.0] * 4, "map": [100] * 4,
                                 "bases": [900] * 4, "case": [300, 310, 290, 305]})
            bins.to_csv(counts, sep="\t", index=False)
            _write(f"{counts}.q{offtarget.OFFTARGET_MIN_MAPQ}", "x")
            panel = bins[["chr", "start", "end", "exon"]].copy()
            panel["panel:P1"] = [600, 610, 590, 605]
            sample = SimpleNamespace(name="case", bam="unused.bam")
            analysis = {"output_dir": tmp, "offtarget_gc_map": pieces, "offtarget_bin_size": 1000}
            offtarget.extract_offtarget([sample], None, None, analysis, panel_bins=panel)
            windows = pd.read_csv(analysis["offtarget_raw_counts"], sep="\t")
        self.assertEqual(analysis["offtarget_panel_samples"], ["panel:P1"])
        self.assertIn("panel:P1", windows.columns)
        self.assertEqual(int(windows["case"].sum()), 1205)
        self.assertEqual(int(windows["panel:P1"].sum()), 2405)


class PieceGcTests(unittest.TestCase):
    def test_single_call_gc_and_reuse(self):
        """
        Verify single call gc and reuse.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        import pysam

        with tempfile.TemporaryDirectory() as tmp:
            fasta = os.path.join(tmp, "g.fa")
            _write(fasta, ">chr1\n" + "GC" * 50 + "AT" * 50 + "\n")
            pysam.faidx(fasta)
            pieces = os.path.join(tmp, "p.bed")
            _write(pieces, "chr1\t0\t100\tpwindow_1;piece_1\nchr1\t50\t150\tpwindow_1;piece_2\n")
            out = os.path.join(tmp, "p.gc.map.bed")
            offtarget.annotate_pieces_gc(pieces, fasta, out)
            rows = [line.rstrip("\n").split("\t") for line in open(out)]
            first = os.stat(out).st_mtime_ns
            offtarget.annotate_pieces_gc(pieces, fasta, out)
            self.assertEqual(os.stat(out).st_mtime_ns, first)  # reused
        self.assertEqual([r[4] for r in rows], ["100.0", "50.0"])
        self.assertEqual({r[5] for r in rows}, {"100"})

if __name__ == "__main__":
    unittest.main()
