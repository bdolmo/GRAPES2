"""Sequence-based regression cases for replacement alleles and phased DEL-INV.

Each expected complex event is constructed as an alternate haplotype. Reads are
written to a real indexed BAM, then passed through the native caller unchanged.
"""

import csv
import json
import random
import re
import unittest
from pathlib import Path

from test_breakpoint import BINARY, BreakpointFixture, junction_id, rc


@unittest.skipUnless(BINARY.is_file(), "Build grapes_sv2 before running breakpoint tests")
class ComplexBreakpointTest(BreakpointFixture, unittest.TestCase):
    def test_overlap_assembler_preserves_delins_and_writes_read_layout(self):
        """Keep the DELINS sequence and publish its original read placements.

        :returns: None.
        :rtype: None
        """
        inserted = self.delins(mode="CLIP")
        self.write_bam()
        prefix, calls = self.run_caller("--assembler", "overlap",
                                        "--assembly_max_mismatches", "1",
                                        "--assembly_max_mismatch_rate", "0.01",
                                        "--assembly_min_base_support", "2",
                                        "--assembly_branch_fraction", "0.4")
        passing = []
        for record in calls:
            if list(record.filter) == ["PASS"]:
                passing.append(record)
        self.assertEqual(len(passing), 1)
        self.assertEqual(passing[0].alts, ("<DEL:INS>",))
        self.assertEqual(passing[0].info["SVINSSEQ"], inserted)
        metrics_path = Path(f"{prefix}.metrics.json")
        metrics = json.loads(metrics_path.read_text())
        self.assertEqual(metrics["assembly_max_mismatches"], 1)
        self.assertEqual(metrics["assembly_max_mismatch_rate"], 0.01)
        self.assertEqual(metrics["assembly_min_base_support"], 2)
        self.assertEqual(metrics["assembly_branch_fraction"], 0.4)
        layout_path = Path(f"{prefix}.assembly_layout.tsv")
        consensus_path = Path(f"{prefix}.assembly_consensus.tsv")
        with (
            open(layout_path) as layout_handle,
            open(consensus_path) as consensus_handle,
        ):
            placements = list(csv.DictReader(layout_handle, delimiter="\t"))
            votes = list(csv.DictReader(consensus_handle, delimiter="\t"))
        self.assertGreaterEqual(len(placements), 4)
        self.assertGreater(len(votes), 0)
        for placement in placements:
            self.assertGreater(int(placement["end"]), int(placement["start"]))
            self.assertEqual(placement["mismatches"], "0")
        for row in votes:
            self.assertGreater(int(row["coverage"]), 0)

    def test_overlap_assembler_phases_del_inv_with_singleton_bridge_reads(self):
        """Retain molecular phasing when junction groups connect through sparse reads.

        :returns: None.
        :rtype: None
        """
        coordinates, sequence = self.inversion_haplotype()
        self.add_inversion_reads(coordinates, sequence, "ASSEMBLY")
        self.write_bam()
        prefix, calls = self.run_caller("--assembler", "overlap")
        self.assert_complex_inversion(calls, coordinates, method="ASSEMBLY")

    def delins(self, deleted=400, inserted=40, mode="SA"):
        """
        Replace a reference interval with novel sequence and encode its evidence.

        :param deleted: Number of reference bases replaced by the synthetic junction. Defaults
            to ``400``.
        :type deleted: int
        :param inserted: Novel sequence inserted at the breakpoint junction. Defaults to ``40``.
        :type inserted: str
        :param mode: Benchmark or event-placement mode. Defaults to ``'SA'``.
        :type mode: str

        :returns: Replace a reference interval with novel sequence and encode its evidence.
        :rtype: str
        """
        r = self.seqs["chr1"]
        a, b = 500, 500 + deleted
        rng = random.Random(31)
        bases = list("".join(rng.choices("ACGT", k=inserted)))
        bases[0] = next(x for x in "ACGT" if x != r[a])
        bases[-1] = next(x for x in "TGCA" if x != r[b-1])
        novel = "".join(bases)
        seq = r[a-60:a] + novel + r[b:b+60]
        for i in range(4):
            if mode == "SA":
                self.read(f"replacement{i}", a-60, f"60M{inserted+60}S", seq,
                          sa=f"chr1,{b+1},+,{inserted+60}S60M,60,0;")
            elif mode == "CLIP":
                self.read(f"replacement{i}", a-60, f"60M{inserted+60}S", seq)
            else:
                operations = f"{deleted}D{inserted}I" if mode == "DI" else f"{inserted}I{deleted}D"
                self.read(f"replacement{i}", a-60, f"60M{operations}60M", seq)
        return novel

    def inversion_haplotype(self, left_deleted=150, right_deleted=200, core=350):
        """
        Construct reference[:a] + RC(reference[c:d]) + reference[e:].

        Four boundary bases are chosen to eliminate incidental microhomology,
        making the expected breakpoint coordinates unique for these topology tests.

        :param left_deleted: Number of deleted bases before the inverted segment. Defaults to
            ``150``.
        :type left_deleted: int
        :param right_deleted: Number of deleted bases after the inverted segment. Defaults to
            ``200``.
        :type right_deleted: int
        :param core: Length of the inverted reference segment in bases. Defaults to ``350``.
        :type core: int

        :returns: Construct reference[:a] + RC(reference[c:d]) + reference[e:].
        :rtype: tuple[tuple[int, object, object, object], object]
        """
        a = 500
        c, d = a + left_deleted, a + left_deleted + core
        e = d + right_deleted
        r = list(self.seqs["chr1"])
        for pos, base in ((a-1, "A"), (d, "A"), (a, "C"), (d-1, "C"),
                          (c, "A"), (e-1, "A"), (c-1, "C"), (e, "C")):
            r[pos] = base
        self.seqs["chr1"] = r = "".join(r)
        self.write_reference()
        seq = r[a-60:a] + rc(r[c:d]) + r[e:e+60]
        return (a, c, d, e), seq

    def add_inversion_reads(self, cuts, seq, mode="READ"):
        """
        Supply either whole-event reads or separate junctions and tiling assembly reads.

        :param cuts: Zero-based breakpoint coordinates used to construct or check the synthetic
            event.
        :type cuts: sequence[int]
        :param seq: Nucleotide sequence of the synthetic read or contig.
        :type seq: str or sequence
        :param mode: Benchmark or event-placement mode. Defaults to ``'READ'``.
        :type mode: str

        :returns: None.
        :rtype: None
        """
        a, c, d, e = cuts
        core = d-c
        if mode == "READ":
            for i in range(4):
                self.read(f"both{i}", a-60, f"60M{core+60}S", seq,
                          sa=f"chr1,{c+1},-,60S{core}M60S,60,0;"
                             f"chr1,{e+1},+,{core+60}S60M,60,0;")
            return
        for i in range(4):
            self.read(f"left{i}", a-60, "60M60S", seq[:120],
                      sa=f"chr1,{d-59},-,60M60S,60,0;")
            self.read(f"right{i}", c, "60S60M", rc(seq[-120:]), flag=16,
                      sa=f"chr1,{e+1},+,60S60M,60,0;")
        if mode == "ASSEMBLY":
            # Internal reads overlap both junction read groups by >=25 bases,
            # allowing the assembler to connect them without shared QNAMEs.
            for i, start in enumerate(range(80, 60+core-99, 40)):
                ref_start = d-(start-60)-100
                self.read(f"tile{i}", ref_start, "100M", rc(seq[start:start+100]), flag=16)

    def assert_simple_inversion(self, calls, cuts, method="READ"):
        """
        Require one INV record for both junctions, from the first breakpoint to the second.

        :param calls: Caller results or unmatched calls used to calculate benchmark metrics.
        :type calls: pandas.DataFrame or sequence[dict]
        :param cuts: Zero-based breakpoint coordinates used to construct or check the synthetic
            event.
        :type cuts: sequence[int]
        :param method: Benchmark caller or normalization method identifier. Defaults to
            ``'READ'``.
        :type method: str

        :returns: Require one INV record for both junctions, from the first breakpoint to the
            second.
        :rtype: list
        """
        a, c, d, e = cuts
        passing = [r for r in calls if list(r.filter) == ["PASS"]]
        self.assertEqual(len(passing), 1)
        record = passing[0]
        self.assertEqual(record.alts, ("<INV>",))
        self.assertEqual(record.info["SVTYPE"], "INV")
        self.assertEqual((record.pos, record.stop), (c, d))
        self.assertEqual(record.info["SVLEN"], d - c)
        self.assertNotIn("MATEID", record.info)
        # Both junctions are in candidates.tsv, as one event
        rows = [row for row in self.candidate_rows(self.last_prefix).values()
                if row["cpx_type"] == "INV"]
        self.assertEqual(len(rows), 2)
        self.assertEqual({row["event"] for row in rows}, {record.info["EVENT"]})
        self.assertEqual({row["phase_method"] for row in rows}, {method})
        return passing

    def assert_complex_inversion(self, calls, cuts, subtype="DEL_INV", method="READ"):
        """
        Require two reciprocal junctions with a common molecularly supported event.

        :param calls: Caller results or unmatched calls used to calculate benchmark metrics.
        :type calls: pandas.DataFrame or sequence[dict]
        :param cuts: Zero-based breakpoint coordinates used to construct or check the synthetic
            event.
        :type cuts: sequence[int]
        :param subtype: Expected structural-variant subtype of the synthetic event. Defaults to
            ``'DEL_INV'``.
        :type subtype: str
        :param method: Benchmark caller or normalization method identifier. Defaults to
            ``'READ'``.
        :type method: str

        :returns: Require two reciprocal junctions with a common molecularly supported event.
        :rtype: list
        """
        a, c, d, e = cuts
        if subtype == "INV":
            return self.assert_simple_inversion(calls, cuts, method)
        passing = [r for r in calls if list(r.filter) == ["PASS"]]
        # One line per junction
        self.assertEqual(len(passing), 2)
        self.assertEqual({r.info["SVTYPE"] for r in passing}, {"BND"})
        self.assertEqual({r.info["CPX_TYPE"] for r in passing}, {subtype})
        self.assertEqual(len({r.info["EVENT"] for r in passing}), 1)
        self.assertEqual(len({junction_id(r) for r in passing}), 2)
        # How the junctions were phased is in candidates.tsv
        rows = [self.candidate_of(self.last_prefix, r) for r in passing]
        self.assertEqual({row["phase_method"] for row in rows}, {method})
        self.assertEqual({row["phase_support"] for row in rows}, {"4" if method == "READ" else "0"})
        self.assertEqual({row["cpx_svlen"] for row in rows}, {str(-(c-a)-(e-d))})
        expected = []
        if a != c:
            expected.append(f"DEL_chr1:{a}-{c}")
        expected.append(f"INV_chr1:{c}-{d}")
        if d != e:
            expected.append(f"DEL_chr1:{d}-{e}")
        for record in passing:
            self.assertNotIn("MATEID", record.info)
            self.assertEqual(record.info["CPX_INTERVALS"], tuple(expected))
            self.assertEqual(record.info["SUPPORT"], 4)
        # Both endpoints of each junction are on its line (POS and POS2), with
        # side-dependent VCF anchor coordinates (minus-side cuts use cut+1).
        self.assertEqual({(r.pos, r.info["POS2"], r.info["STRANDS"]) for r in passing},
                         {(a, d, "++"), (c+1, e+1, "--")})
        return passing

    def test_delins_sa_and_both_cigar_orders_preserve_replacement_allele(self):
        """
        Verify delins sa and both cigar orders preserve replacement allele.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        for mode in ("SA", "DI", "ID", "CLIP"):
            with self.subTest(mode=mode):
                self.reads.clear()
                novel = self.delins(mode=mode)
                self.write_bam()
                prefix, calls = self.run_caller()
                passing = [r for r in calls if list(r.filter) == ["PASS"]]
                self.assertEqual(len(passing), 1)
                record = passing[0]
                self.assertEqual((record.pos, record.stop), (500, 900))
                self.assertEqual(record.info["SVTYPE"], "DEL")
                self.assertEqual(record.alts, ("<DEL:INS>",))
                self.assertEqual(record.info["SVINSSEQ"], novel)
                self.assertEqual(self.candidate_of(prefix, record)["deleted_length"], "400")
                self.assertEqual(record.info["SVINSLEN"], len(novel))
                self.assertEqual(record.info["SVLEN"], len(novel)-400)
                self.assertEqual(record.info["SUPPORT"], 4)
                self.assertEqual(Path(str(prefix)+".bed").read_text(), "")
                if mode in ("DI", "ID"):
                    self.assertEqual(len(calls), 1, "Adjacent D/I operations must form one observation")
                    metrics = json.loads(Path(str(prefix)+".metrics.json").read_text())
                    self.assertEqual(metrics["evidence_signals"], 4)

    def test_delins_zero_and_positive_net_length_are_not_simple_cnv_deletions(self):
        """
        Verify delins zero and positive net length are not simple cnv deletions.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        for deleted, inserted in ((60, 60), (20, 60)):
            with self.subTest(deleted=deleted, inserted=inserted):
                self.reads.clear()
                novel = self.delins(deleted, inserted)
                self.write_bam()
                prefix, calls = self.run_caller()
                passing = [r for r in calls if list(r.filter) == ["PASS"]]
                self.assertEqual(len(passing), 1)
                self.assertEqual(passing[0].alts, ("<DEL:INS>",))
                self.assertEqual(passing[0].info["SVINSSEQ"], novel)
                self.assertEqual(passing[0].info["SVLEN"], inserted-deleted)
                self.assertEqual(Path(str(prefix)+".bed").read_text(), "")

    def test_read_phased_del_inv_with_deletion_on_one_or_both_flanks(self):
        """
        Verify read phased del inv with deletion on one or both flanks.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        for left, right in ((150, 200), (150, 0), (0, 200), (0, 0)):
            with self.subTest(left=left, right=right):
                self.reads.clear()
                cuts, seq = self.inversion_haplotype(left, right)
                self.add_inversion_reads(cuts, seq)
                self.write_bam()
                prefix, calls = self.run_caller()
                self.assert_complex_inversion(calls, cuts, "DEL_INV" if left or right else "INV")
                self.assertEqual(Path(str(prefix)+".bed").read_text(), "")

    def test_assembly_phases_separate_del_inv_junction_read_groups(self):
        """
        Verify assembly phases separate del inv junction read groups.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        cuts, seq = self.inversion_haplotype()
        self.add_inversion_reads(cuts, seq, "ASSEMBLY")
        self.write_bam()
        _, calls = self.run_caller()
        self.assert_complex_inversion(calls, cuts, method="ASSEMBLY")

    def test_proximity_alone_does_not_link_junctions_with_long_deletions(self):
        """
        Verify proximity alone does not link junctions with long deletions.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        cuts, seq = self.inversion_haplotype()
        self.add_inversion_reads(cuts, seq, "UNPHASED")
        self.write_bam()
        _, calls = self.run_caller()
        passing = [r for r in calls if list(r.filter) == ["PASS"]]
        self.assertEqual(len(passing), 2)
        self.assertEqual({r.info["SVTYPE"] for r in passing}, {"BND"})
        self.assertEqual(len({r.info["EVENT"] for r in passing}), 2)
        self.assertFalse(any("CPX_TYPE" in r.info for r in passing))

    def test_reciprocal_junctions_are_one_inversion(self):
        # Separate reads for each junction: linked by their cuts only
        """
        Verify reciprocal junctions are one inversion.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        cuts, seq = self.inversion_haplotype(left_deleted=0, right_deleted=0)
        self.add_inversion_reads(cuts, seq, "UNPHASED")
        r = self.seqs["chr1"]
        a, c, d, e = cuts
        for cut in (c, d):
            for i in range(4):
                self.read(f"ref{cut}_{i}", cut-50, "100M", r[cut-50:cut+50])
        self.write_bam()
        _, calls = self.run_caller()
        passing = self.assert_simple_inversion(calls, cuts, method="POSITION")
        record = passing[0]
        # The reads of both junctions count, and the reference reads of each cut once
        self.assertEqual(record.info["SUPPORT"], 8)
        self.assertEqual(record.samples["sample"]["AD"], (8, 8))
        self.assertEqual(record.samples["sample"]["GT"], (0, 1))

    def test_complex_event_keeps_junction_heterozygous_genotypes(self):
        """
        Verify complex event keeps junction heterozygous genotypes.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        cuts, seq = self.inversion_haplotype()
        self.add_inversion_reads(cuts, seq)
        r = self.seqs["chr1"]
        for cut in cuts:
            for i in range(4):
                self.read(f"ref{cut}_{i}", cut-50, "100M", r[cut-50:cut+50])
        self.write_bam()
        _, calls = self.run_caller()
        passing = self.assert_complex_inversion(calls, cuts)
        for record in passing:
            self.assertEqual(record.samples["sample"]["GT"], (0, 1))
            self.assertEqual(record.samples["sample"]["AD"], (4, 4))

    def test_inserted_bases_in_complex_bnd_alts_reconstruct_both_junctions(self):
        """
        Verify inserted bases in complex bnd alts reconstruct both junctions.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        cuts, base_seq = self.inversion_haplotype(core=80)
        a, c, d, e = cuts
        r = self.seqs["chr1"]
        novel = []
        for k, (left_next, right_prev) in enumerate(((r[a], rc(r[d])), (rc(r[c-1]), r[e-1]))):
            rng = random.Random(890+k)
            s = list("".join(rng.choices("ACGT", k=20)))
            s[0] = next(x for x in "ACGT" if x != left_next)
            s[-1] = next(x for x in "TGCA" if x != right_prev)
            novel.append("".join(s))
        seq = base_seq[:60] + novel[0] + base_seq[60:140] + novel[1] + base_seq[140:]
        for i in range(4):
            self.read(f"inserted{i}", a-60, "60M180S", seq,
                      sa=f"chr1,{c+1},-,80S80M80S,60,0;chr1,{e+1},+,180S60M,60,0;")
        self.write_bam()
        _, calls = self.run_caller()
        passing = [r for r in calls if list(r.filter) == ["PASS"]]
        self.assertEqual(len(passing), 2)
        self.assertEqual({r.info["CPX_TYPE"] for r in passing}, {"DEL_INV"})
        rows = [self.candidate_of(self.last_prefix, r) for r in passing]
        self.assertEqual({row["cpx_svlen"] for row in rows}, {str(40-(c-a)-(e-d))})
        for record in passing:
            # Decode the actual VCF ALT, rather than trusting INFO/STRANDS alone.
            match = re.fullmatch(r"([^\[\]]*)([\[\]])([^\[\]]+):(\d+)\2([^\[\]]*)", record.alts[0])
            self.assertIsNotNone(match)
            prefix, bracket, chrom, partner_pos, suffix = match.groups()
            # The partner in the ALT is the one in CHR2/POS2
            partner = (record.info["CHR2"], record.info["POS2"])
            self.assertEqual((chrom, int(partner_pos)), partner)
            local_plus = bool(prefix)
            remote_plus = bracket == "]"
            cut = record.pos if local_plus else record.pos-1
            remote_cut = partner[1] if remote_plus else partner[1]-1
            if local_plus:
                self.assertTrue(prefix.startswith(record.ref))
                inserted = prefix[len(record.ref):]
                left = r[cut-30:cut]
            else:
                self.assertTrue(suffix.endswith(record.ref))
                inserted = rc(suffix[:-len(record.ref)])
                left = rc(r[cut:cut+30])
            right = rc(r[remote_cut-30:remote_cut]) if remote_plus else r[remote_cut:remote_cut+30]
            self.assertEqual(inserted, record.info["SVINSSEQ"])
            reconstructed = left + inserted + right
            self.assertTrue(reconstructed in seq or reconstructed in rc(seq), record.alts[0])

    def template_insertion(self, start, length, inverted=False, cuts=(500, 900)):
        """
        Insert a copy of reference[start:start+length] between both breakpoints.

        :param start: Start coordinate of the genomic interval.
        :type start: int
        :param length: Target lengths in bases, aligned with the depth rows.
        :type length: array-like
        :param inverted: Reference segment traversed in reverse-complement orientation. Defaults
            to ``False``.
        :type inverted: bool
        :param cuts: Zero-based breakpoint coordinates used to construct or check the synthetic
            event. Defaults to ``(500, 900)``.
        :type cuts: sequence[int]

        :returns: Insert a copy of reference[start:start+length] between both breakpoints.
        :rtype: tuple[object, object, list]
        """
        a, b = cuts
        r = self.seqs["chr1"]
        piece = r[start:start+length]
        if inverted:
            piece = rc(piece)
        seq = r[a-75:a] + piece + r[b:b+75]
        strand = "-" if inverted else "+"
        for i in range(4):
            self.read(f"template{i}", a-75, f"75M{length+75}S", seq,
                      sa=f"chr1,{start+1},{strand},75S{length}M75S,60,0;"
                         f"chr1,{b+1},+,{75+length}S75M,60,0;")
        self.write_bam()
        prefix, calls = self.run_caller()
        return piece, prefix, [c for c in calls if list(c.filter) == ["PASS"]]

    def test_template_insertions_are_one_event_with_their_origin(self):
        """
        Verify template insertions are one event with their origin.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        for start, inverted in ((250, False), (1050, False), (250, True)):
            for length in (30, 40, 60, 100):
                with self.subTest(start=start, inverted=inverted, length=length):
                    self.reads.clear()
                    piece, prefix, passing = self.template_insertion(start, length, inverted)
                    self.assertEqual(len(passing), 1)
                    call = passing[0]
                    self.assertEqual(call.info["SVTYPE"], "DEL")
                    self.assertEqual(call.info["SUPPORT"], 4)
                    # Equal bases can belong to either side, but the sequence is the same
                    r = self.seqs["chr1"]
                    expected = r[400:500] + piece + r[900:1000]
                    found = r[400:call.pos] + call.info["SVINSSEQ"] + r[call.stop:1000]
                    self.assertEqual(found, expected)
                    template = self.candidate_of(prefix, call)["template"]
                    chrom, interval, strand = template.split(":")
                    first, last = (int(x) for x in interval.split("-"))
                    self.assertEqual(strand, "-" if inverted else "+")
                    self.assertTrue(start <= first < last <= start + length)
                    self.assertGreaterEqual(last - first, length - 4)
                    # Only a small insertion (below 10%) is still a simple loss
                    in_bed = Path(str(prefix)+".bed").read_text().count("SVTYPE=DEL")
                    inserted = call.info["SVINSLEN"]
                    deleted = int(self.candidate_of(prefix, call)["deleted_length"])
                    self.assertEqual(in_bed, int(inserted < deleted / 10))

    def test_balanced_translocation_is_not_a_template_insertion(self):
        # One base of chr2 is in both junctions: it is not a template of one base
        """
        Verify balanced translocation is not a template insertion.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        r, q = self.seqs["chr1"], self.seqs["chr2"]
        a, b = 500, 900
        for shared in (0, 1, 3, 8):
            with self.subTest(shared=shared):
                self.reads.clear()
                e = b + shared
                # As in real data, reads cross the cuts at many positions, and those
                # with few bases of the other side are aligned as reference
                for left in range(5, 96, 3):
                    right = 100 - left
                    long_enough = left >= 30 and right >= 30
                    if left >= 30:
                        self.read(f"out{left}", a-left, f"{left}M{right}S",
                                  r[a-left:a] + q[b:b+right],
                                  sa=f"chr2,{b+1},+,{left}S{right}M,60,0;" if long_enough else None)
                    if right >= 30:
                        self.read(f"back{left}", a, f"{left}S{right}M",
                                  q[e-left:e] + r[a:a+right],
                                  sa=f"chr2,{e-left+1},+,{left}M{right}S,60,0;" if long_enough else None)
                    self.read(f"ref{left}", a-left, "100M", r[a-left:a+right])
                # A clipped read of the reference allele keeps the reference contig
                for i in range(3):
                    self.read(f"noise{i}", a-60, "90M30S", r[a-60:a+30] + q[2000:2030])
                self.write_bam()
                _, calls = self.run_caller()
                passing = [c for c in calls if list(c.filter) == ["PASS"]]
                # A reciprocal translocation: one line for each junction
                self.assertEqual([c.info["SVTYPE"] for c in passing], ["BND"] * 2)
                rows = [self.candidate_of(self.last_prefix, c) for c in passing]
                self.assertTrue(all(row["template"] == "." for row in rows))

    def test_deletion_with_few_inserted_bases_reaches_the_bed(self):
        """
        Verify deletion with few inserted bases reaches the bed.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        for inserted, lines in ((4, 1), (30, 1), (60, 0)):
            with self.subTest(inserted=inserted):
                self.reads.clear()
                self.delins(400, inserted)
                self.write_bam()
                prefix, calls = self.run_caller()
                passing = [c for c in calls if list(c.filter) == ["PASS"]]
                self.assertEqual([c.alts for c in passing], [("<DEL:INS>",)])
                bed = Path(str(prefix)+".bed").read_text()
                self.assertEqual(bed.count("chr1\t500\t900\t"), lines)

    def test_cluster_needs_min_support_fragments(self):
        # One or two split reads do not form a candidate with the default
        # --min-support 3
        """
        Verify cluster needs min support fragments.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        for count in (1, 2):
            with self.subTest(count=count):
                self.reads.clear()
                self.junction(count=count)
                self.write_bam()
                _, calls = self.run_caller()
                self.assertEqual(calls, [])
        # With --min-support 1, one read is enough to form it
        self.reads.clear()
        self.junction(count=1)
        self.write_bam()
        _, calls = self.run_caller("--min-support", "1")
        self.assertTrue(calls)

    def test_copy_into_one_position_is_an_insertion(self):
        """
        Verify copy into one position is an insertion.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        _, _, passing = self.template_insertion(250, 60, cuts=(500, 500))
        self.assertEqual([(c.pos, c.info["SVTYPE"], c.info["SVINSLEN"]) for c in passing],
                         [(500, "INS", 60)])

    def test_piece_kept_inside_a_deletion_is_two_deletions(self):
        """
        Verify piece kept inside a deletion is two deletions.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        for length in (40, 60):
            with self.subTest(length=length):
                self.reads.clear()
                _, _, passing = self.template_insertion(650, length)
                self.assertEqual([(c.pos, c.stop) for c in passing],
                                 [(500, 650), (650+length, 900)])
                rows = [self.candidate_of(self.last_prefix, c) for c in passing]
                self.assertTrue(all(row["template"] == "." for row in rows))

    def test_snp_next_to_a_junction_is_not_an_insertion(self):
        """
        Verify snp next to a junction is not an insertion.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        r = self.seqs["chr1"]
        for offset in (-4, -2, -1, 0, 2, 4):
            with self.subTest(offset=offset):
                self.reads.clear()
                bases = list(r[425:500] + r[900:975])
                position = 75 + offset
                bases[position] = {"A": "C", "C": "G", "G": "T", "T": "A"}[bases[position]]
                for i in range(4):
                    self.read(f"snp{i}", 425, "75M75S", "".join(bases),
                              sa="chr1,901,+,75S75M,60,0;")
                self.write_bam()
                prefix, calls = self.run_caller()
                passing = [c for c in calls if list(c.filter) == ["PASS"]]
                self.assertEqual(len(passing), 1)
                self.assertNotIn("SVINSSEQ", passing[0].info)
                self.assertEqual(passing[0].info["SVLEN"], -400)
                self.assertEqual(Path(str(prefix)+".bed").read_text().count("\n"), 1)

    def test_small_tandem_duplication_seen_as_an_insertion(self):
        # As in FLT3-ITD: the aligner writes the second copy as an insertion
        """
        Verify small tandem duplication seen as an insertion.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        r = self.seqs["chr1"]
        for size in (15, 18, 24, 30):
            with self.subTest(size=size):
                self.reads.clear()
                start, end = 500, 500 + size
                seq = r[start-60:end] + r[start:end+60]
                for i in range(6):
                    self.read(f"dup{i}", start-60, f"60M{size}I{size+60}M", seq)
                self.write_bam()
                _, calls = self.run_caller()
                passing = [c for c in calls if list(c.filter) == ["PASS"]]
                self.assertEqual(len(passing), 1)
                call = passing[0]
                self.assertEqual(call.info["SVTYPE"], "DUP")
                self.assertEqual(call.info["SVLEN"], size)
                self.assertEqual(call.info["SUPPORT"], 6)
                # Equal bases can move both cuts, but the sequence is the same
                self.assertEqual(r[400:call.stop] + r[call.pos:700], r[400:end] + r[start:700])

    def test_inserted_bases_of_a_duplication_follow_the_reference(self):
        """
        Verify inserted bases of a duplication follow the reference.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        r = self.seqs["chr1"]
        inserted = "ACGGTCCATG"
        seq = r[440:560] + inserted + r[500:620]
        for i in range(6):
            self.read(f"dup{i}", 440, "120M130S", seq,
                      sa="chr1,501,+,130S120M,60,0;")
        self.write_bam()
        _, calls = self.run_caller()
        passing = [c for c in calls if list(c.filter) == ["PASS"]]
        self.assertEqual(len(passing), 1)
        call = passing[0]
        found = r[440:call.stop] + call.info["SVINSSEQ"] + r[call.pos:620]
        self.assertEqual(found, seq)

    def add_inversion_clips(self, cuts, seq):
        """
        Add reads that see the junctions of an inversion only as soft clips (no SA).

        Each read has 60 aligned bases outside the event and 60 clipped bases
        inside it. With a short inverted piece the contig crosses both junctions.

        :param cuts: Zero-based breakpoint coordinates (a, c, d, e) of the event.
        :type cuts: sequence[int]
        :param seq: Sequence of the alternative haplotype around the event.
        :type seq: str

        :returns: None.
        :rtype: None
        """
        a, c, d, e = cuts
        left_part = seq[:120]
        right_part = seq[-120:]
        for i in range(4):
            self.read(f"left{i}", a - 60, "60M60S", left_part)
            self.read(f"right{i}", e, "60S60M", right_part)

    def chain_metrics(self, prefix):
        """
        The metrics of a run, and the remapper named in its VCF header.

        :param prefix: Output filename prefix, excluding the per-output suffix.
        :type prefix: pathlib.Path

        :returns: The metrics and the value of ##grapes_sv_remapper ("" when absent).
        :rtype: tuple[dict, str]
        """
        metrics_path = Path(f"{prefix}.metrics.json")
        vcf_path = Path(f"{prefix}.vcf")
        metrics = json.loads(metrics_path.read_text())
        remapper = ""
        with open(vcf_path) as handle:
            for line in handle:
                if line.startswith("##grapes_sv_remapper="):
                    remapper = line.strip().split("=")[1]
        return metrics, remapper

    def test_chain_remapper_resolves_short_inversions_seen_only_as_clips(self):
        """
        A contig that crosses both junctions of a short inversion has two jumps.
        The chain cuts it at each junction, so both are found and form one INV.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        for core in (40, 80):
            with self.subTest(core=core):
                self.reads.clear()
                cuts, seq = self.inversion_haplotype(0, 0, core)
                self.add_inversion_clips(cuts, seq)
                self.write_bam()
                prefix, calls = self.run_caller("--remapper", "chain")
                self.assert_simple_inversion(calls, cuts, method="ASSEMBLY")

                metrics, remapper = self.chain_metrics(prefix)
                self.assertEqual(remapper, "chain")
                self.assertEqual(metrics["remapper"], "chain")
                self.assertEqual(metrics["chain_bridges"], 2)
                self.assertEqual(metrics["chain_passing_junctions"], 2)

    def test_chain_remapper_phases_short_del_inv_seen_only_as_clips(self):
        """
        Same as a short inversion, with deleted bases on both sides of it.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        cuts, seq = self.inversion_haplotype(40, 50, 80)
        self.add_inversion_clips(cuts, seq)
        self.write_bam()
        _, calls = self.run_caller("--remapper", "chain")
        self.assert_complex_inversion(calls, cuts, method="ASSEMBLY")

    def test_default_remapper_writes_no_chain_fields(self):
        """
        Without --remapper chain, the VCF header and the metrics do not change.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        self.junction("DEL")
        self.write_bam()
        prefix, _ = self.run_caller()
        metrics, remapper = self.chain_metrics(prefix)
        self.assertEqual(remapper, "")
        self.assertNotIn("remapper", metrics)
        self.assertNotIn("chain_bridges", metrics)


if __name__ == "__main__":
    unittest.main()
