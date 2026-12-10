#pragma once

#include "Config.h"

#include <string>
#include <vector>

/** @file CIGARs: how a read is aligned. */

namespace sv2 {

/** One operation of a CIGAR, such as 60M. */
struct CigarOperation {
    int length = 0;
    char code = 'M';

    /**
     * M, D, N, = and X move along the reference.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool usesReference() const;

    /**
     * M, I, S, = and X move along the read.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool usesQuery() const;

    /**
     * M, = and X align a read base with a reference base.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isAligned() const;

    /**
     * I and D.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isIndel() const;

    /**
     * S and H.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isClip() const;
};

using Cigar = std::vector<CigarOperation>;

/**
 * Read a CIGAR from text. Throws if it is not valid.
 *
 * :param text: Input text inspected or parsed by the operation.
 * :type text: const std::string&
 *
 * :returns: Read a CIGAR from text. Throws if it is not valid.
 * :rtype: Cigar
 */
Cigar parseCigar(const std::string& text);

/**
 * Length of the soft clip at the left end, or 0. Hard clips are skipped.
 *
 * :param cigar: Parsed CIGAR operations in alignment order.
 * :type cigar: const Cigar&
 *
 * :returns: Length of the soft clip at the left end, or 0. Hard clips are skipped.
 * :rtype: int
 */
int leftSoftClip(const Cigar& cigar);

/**
 * Length of the soft clip at the right end, or 0. Hard clips are skipped.
 *
 * :param cigar: Parsed CIGAR operations in alignment order.
 * :type cigar: const Cigar&
 *
 * :returns: Length of the soft clip at the right end, or 0. Hard clips are skipped.
 * :rtype: int
 */
int rightSoftClip(const Cigar& cigar);

/**
 * Reference bases between the start of the alignment and the breakpoint of its left clip.
 * It is almost always 0, as the breakpoint is where the alignment starts. But aligners can
 * also write a gap next to the clip, or a few aligned bases and then a gap:
 *
 *     30S4D60M     the breakpoint is after the 4 deleted bases
 *     30S5M3D60M   5 bases are not enough to pay for the gap: the breakpoint is after it
 *
 * :param cigar: Parsed CIGAR operations in alignment order.
 * :type cigar: const Cigar&
 *
 * :returns: Reference bases between the start of the alignment and the breakpoint of its
 *     left clip.
 * :rtype: Pos
 */
Pos leftCutOffset(const Cigar& cigar);

/**
 * The same for the right clip: bases between its breakpoint and the alignment end.
 *
 * :param cigar: Parsed CIGAR operations in alignment order.
 * :type cigar: const Cigar&
 *
 * :returns: The same for the right clip: bases between its breakpoint and the alignment
 *     end.
 * :rtype: Pos
 */
Pos rightCutOffset(const Cigar& cigar);

/**
 * Length of all the clips at the left end, soft and hard.
 *
 * :param cigar: Parsed CIGAR operations in alignment order.
 * :type cigar: const Cigar&
 *
 * :returns: Length of all the clips at the left end, soft and hard.
 * :rtype: int
 */
int leftClip(const Cigar& cigar);

/**
 * Length of all the clips at the right end, soft and hard.
 *
 * :param cigar: Parsed CIGAR operations in alignment order.
 * :type cigar: const Cigar&
 *
 * :returns: Length of all the clips at the right end, soft and hard.
 * :rtype: int
 */
int rightClip(const Cigar& cigar);

}  // namespace sv2
