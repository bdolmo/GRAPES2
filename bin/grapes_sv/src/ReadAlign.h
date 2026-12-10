#pragma once

#include <string>

/** @file Align a whole read to a haplotype, to decide which haplotype it supports. */

namespace sv2 {

/**
 * A glocal alignment: the read is aligned from end to end (global on the read),
 * and it can start and end anywhere in the haplotype (local on the haplotype).
 * Like an aligner, it can also leave the bases at an end of the read unaligned
 * (a clip), at a fixed cost: a read that crosses another junction, or with an
 * adapter. Ends are not included.
 */
struct ReadAlignment {
    bool found = false;
    int score = 0;
    int readStart = 0;    // bases before it are clipped
    int readEnd = 0;      // bases from it are clipped
    int haplotypeStart = 0;
    int haplotypeEnd = 0;
    int mismatches = 0;   // N bases do not count
    int gapOpens = 0;     // gaps in the read or in the haplotype
    int gapBases = 0;     // bases in all the gaps
};

/**
 * Align the read to the haplotype.
 * Scores: match +2, mismatch -8, N 0, gap -12 for the first base and -1 for each
 * of the next ones (the same as the contig alignment), and CLIP_PENALTY for
 * each clipped end.
 */
constexpr int CLIP_PENALTY = 10;

/**
 * Align Glocal for the current analysis inputs.
 *
 * :param read: Read sequence or alignment evidence being evaluated.
 * :type read: const std::string&
 * :param haplotype: Sequence template against which the read is aligned.
 * :type haplotype: const std::string&
 *
 * :returns: Align Glocal for the current analysis inputs.
 * :rtype: ReadAlignment
 */
ReadAlignment alignGlocal(const std::string& read, const std::string& haplotype);

/**
 * The rules to accept the alignment of a read as support of a haplotype:
 *   - at least MIN_ALIGNED_LENGTH bases of the read are aligned;
 *   - at most MAX_MISMATCH_FRACTION of the aligned bases are mismatches (at
 *     least MIN_ALLOWED_MISMATCHES are always allowed: errors and SNPs);
 *   - at most MAX_GAP_OPENS gaps, with at most MAX_GAP_BASES bases in total;
 *   - the read covers the junction, from junctionStart - flank to junctionEnd + flank.
 * Choosing between haplotypes (a strictly better score) is done by the caller.
 */
constexpr int MIN_ALIGNED_LENGTH = 50;
constexpr double MAX_MISMATCH_FRACTION = 0.05;
constexpr int MIN_ALLOWED_MISMATCHES = 2;
constexpr int MAX_GAP_OPENS = 2;
constexpr int MAX_GAP_BASES = 10;

/**
 * Test whether Accepted Alignment holds for the supplied data.
 *
 * :param alignment: Alignment coordinates and score to inspect or refine.
 * :type alignment: const ReadAlignment&
 * :param junctionStart: First query boundary of the remapped junction.
 * :type junctionStart: int
 * :param junctionEnd: Second query boundary of the remapped junction.
 * :type junctionEnd: int
 * :param flank: Minimum aligned sequence required on each side of the junction.
 * :type flank: int
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isAcceptedAlignment(
    const ReadAlignment& alignment,
    int junctionStart,
    int junctionEnd,
    int flank);

}  // namespace sv2
