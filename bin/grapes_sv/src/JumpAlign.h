#pragma once

#include "Align.h"

#include <string>
#include <vector>

/** @file Align a contig to several reference windows, jumping between them. */

namespace sv2 {

/** A reference window, and where the contig can enter and leave it. */
struct JumpWindow {
    std::string sequence;

    // Window positions where the contig can enter, when it comes from another one
    int minEntry = 0;
    int maxEntry = 0;

    // Window positions where the contig can leave, to go to the next one
    int minExit = 0;
    int maxExit = 0;

    /**
     * Allow the contig to enter and leave at any position.
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: void
     */
    void allowAllPositions();
};

/** The best way to align a contig through all the windows. */
struct JumpAlignment {
    bool found = false;
    int score = 0;

    /** One alignment per window. Between two of them there can be inserted bases. */
    std::vector<Alignment> pieces;
};

/**
 * Align a contig to the windows, in order. Each window gets one piece.
 *
 * Costs (a match is +2):
 *     a jump to the next window        -5
 *     bases inserted at the jump      -12, for any number of bases
 *
 * As inserted bases have a cost, a single error or SNP next to the junction is
 * aligned as a mismatch (-8), and not as an insertion. The cost does not depend
 * on the length because long insertions are real events.
 *
 * The alignment is local: bases at both ends of the contig can be left out.
 *
 * :param contig: Locally assembled sequence spanning the candidate junction.
 * :type contig: const std::string&
 * :param windows: Reference windows allowed in the local alignment search.
 * :type windows: const std::vector<JumpWindow>&
 *
 * :returns: Align a contig to the windows, in order.
 * :rtype: JumpAlignment
 */
JumpAlignment alignWithJumps(
    const std::string& contig, const std::vector<JumpWindow>& windows);

/**
 * Decide exactly whether this traversal can improve an accepted alignment.
 *
 * Score-only affine alignment prunes states whose best possible completion
 * cannot exceed the incumbent. Equal scores retain the earlier alignment.
 *
 * :param contig: Query in the orientation being tested.
 * :type contig: const std::string&
 * :param windows: Ordered windows and admissible jump positions.
 * :type windows: const std::vector<JumpWindow>&
 * :param incumbentScore: Score of an already accepted bridge.
 * :type incumbentScore: int
 * :returns: True exactly when the unrestricted optimum has a higher score.
 * :rtype: bool
 */
bool jumpAlignmentCanBeat(const std::string& contig, const std::vector<JumpWindow>& windows,
                          int incumbentScore);

}  // namespace sv2
