#include "JumpAlign.h"

#include <algorithm>
#include <cstddef>

/**
 * @file How the jumps work.
 *
 * The contig goes through the windows in order. This is a contig with two
 * windows and inserted bases:
 *
 *     window 1          [=======]
 *     inserted bases             ....
 *     window 2                       [=======]
 *
 * Three kinds of scores are computed, always for "the first N contig bases":
 *
 *     start scores   score with which a piece can start in a window
 *     exits          best piece of the window that ends there
 *     jump scores    best exit, minus the jump and the insertion
 *
 * The jump scores of a window are the start scores of the next one. At the end,
 * the pieces are recovered from the last window to the first one.
 */

namespace sv2 {
namespace {

const int JUMP_COST = 5;
const int INSERTION_COST = 12;

/** Score of something that is not possible. Costs can be subtracted safely. */
const int IMPOSSIBLE = -1000000;

/** The best alignment that ends at a pair of positions. */
struct Cell {
    int score = IMPOSSIBLE;
    int queryStart = 0;
    int refStart = 0;
};

/** The best piece that ends after a number of contig bases. */
struct Exit {
    Cell cell;
    int refEnd = 0;
};

/** The state between two windows, after a number of contig bases. */
struct Jump {
    int score = IMPOSSIBLE;

    /** Contig bases used when the previous piece ended. */
    int leftAt = 0;
};

/** Reference boundaries outside which no admissible piece can pass. */
struct ReferenceRange {
    size_t first = 0;
    size_t last = 0;
};

/**
 * Bound reference columns using monotone alignment and jump constraints.
 *
 * A piece cannot visit a position before its earliest entry or beyond its
 * latest exit. These are exact bounds, including across long insertions.
 *
 * :param window: Reference sequence and allowed entry/exit positions.
 * :type window: const JumpWindow&
 * :returns: Reference boundaries, or an empty range for an impossible window.
 * :rtype: ReferenceRange
 */
ReferenceRange referenceRange(const JumpWindow& window) {
    ReferenceRange range;
    int first = std::max(0, window.minEntry);
    int last = std::min(static_cast<int>(window.sequence.size()), window.maxExit);
    if (first >= last) {
        return range;
    }
    if (window.maxEntry < first) {
        return range;
    }
    if (window.minExit > last) {
        return range;
    }
    range.first = static_cast<size_t>(first);
    range.last = static_cast<size_t>(last);
    return range;
}

/**
 * Test whether Possible holds for the supplied data.
 *
 * :param score: Alignment score to inspect.
 * :type score: int
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isPossible(int score) {
    return score > IMPOSSIBLE / 2;
}

/**
 * With Cost for the current analysis inputs.
 *
 * :param cell: Cell supplied to this operation.
 * :type cell: Cell
 * :param cost: Alignment or jump cost subtracted from the current score.
 * :type cost: int
 *
 * :returns: With Cost for the current analysis inputs.
 * :rtype: Cell
 */
Cell withCost(Cell cell, int cost) {
    cell.score -= cost;
    return cell;
}

/**
 * The highest score. In a tie, the first one.
 *
 * :param first: First Cell value compared, combined or updated by this operation.
 * :type first: const Cell&
 * :param second: Second Cell value compared, combined or updated by this operation.
 * :type second: const Cell&
 *
 * :returns: The highest score. In a tie, the first one.
 * :rtype: const Cell&
 */
const Cell& betterOf(const Cell& first, const Cell& second) {
    if (second.score > first.score) {
        return second;
    }
    return first;
}

/**
 * Can Enter for the current analysis inputs.
 *
 * :param window: Focal reference window and its genomic orientation.
 * :type window: const JumpWindow&
 * :param position: Reference or window position in the coordinate system of the operation.
 * :type position: int
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool canEnter(const JumpWindow& window, int position) {
    return position >= window.minEntry && position <= window.maxEntry;
}

/**
 * Can Leave for the current analysis inputs.
 *
 * :param window: Focal reference window and its genomic orientation.
 * :type window: const JumpWindow&
 * :param position: Reference or window position in the coordinate system of the operation.
 * :type position: int
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool canLeave(const JumpWindow& window, int position) {
    return position >= window.minExit && position <= window.maxExit;
}

/**
 * Align the contig to one window. This is the same algorithm as alignLocal, with
 * two differences: a piece starts with a given score instead of zero, and the
 * result is the best piece for each number of contig bases.
 *
 * :param contig: Locally assembled sequence spanning the candidate junction.
 * :type contig: const std::string&
 * :param window: Focal reference window and its genomic orientation.
 * :type window: const JumpWindow&
 * :param startScores: Start Scores supplied to this operation.
 * :type startScores: const std::vector<int>&
 *
 * :returns: Align the contig to one window. This is the same algorithm as alignLocal, with
 *     two differences: a piece starts with a given score instead of zero, and the result
 *     is the best piece for each number of contig bases.
 * :rtype: std::vector<Exit>
 */
std::vector<Exit> alignToWindow(
    const std::string& contig,
    const JumpWindow& window,
    const std::vector<int>& startScores) {

    const std::string& reference = window.sequence;
    std::vector<Exit> exits(contig.size() + 1);
    ReferenceRange range = referenceRange(window);

    // Only the previous row is needed to compute the current one
    std::vector<Cell> previousRow(reference.size() + 1);
    std::vector<Cell> currentRow(reference.size() + 1);
    std::vector<Cell> queryGap(reference.size() + 1);

    for (size_t i = 1; i <= contig.size(); ++i) {
        Cell refGap;
        currentRow[range.first] = Cell();

        for (size_t j = range.first + 1; j <= range.last; ++j) {
            // A gap: open a new one, or extend the open one
            queryGap[j] = betterOf(
                withCost(previousRow[j], GAP_OPEN),
                withCost(queryGap[j], GAP_EXTEND));
            refGap = betterOf(
                withCost(currentRow[j - 1], GAP_OPEN),
                withCost(refGap, GAP_EXTEND));

            // Two aligned bases: continue the piece, or start a new one
            Cell aligned = previousRow[j - 1];
            int refStart = static_cast<int>(j - 1);
            int startScore = startScores[i - 1];
            if (startScore > aligned.score && canEnter(window, refStart)) {
                aligned.score = startScore;
                aligned.queryStart = static_cast<int>(i - 1);
                aligned.refStart = refStart;
            }
            aligned.score += baseScore(contig[i - 1], reference[j - 1]);

            Cell bestGap = betterOf(queryGap[j], refGap);
            currentRow[j] = betterOf(aligned, bestGap);

            int refEnd = static_cast<int>(j);
            if (currentRow[j].score > exits[i].cell.score && canLeave(window, refEnd)) {
                exits[i].cell = currentRow[j];
                exits[i].refEnd = refEnd;
            }
        }
        previousRow.swap(currentRow);
    }
    return exits;
}

/**
 * Test an optimistic completion made entirely of matches and required jumps.
 *
 * :param score: Score after consuming the current query prefix.
 * :type score: int
 * :param remainingBases: Unconsumed query bases, including possible insertions.
 * :type remainingBases: size_t
 * :param remainingJumps: Mandatory transitions after this window.
 * :type remainingJumps: size_t
 * :param incumbent: Score that must be strictly improved.
 * :type incumbent: int
 * :returns: Whether any completion could beat the incumbent.
 * :rtype: bool
 */
bool canImprove(int score, size_t remainingBases, size_t remainingJumps, int incumbent) {
    if (!isPossible(score)) {
        return false;
    }
    int upperBound = score + ALIGN_MATCH_SCORE * static_cast<int>(remainingBases);
    upperBound -= JUMP_COST * static_cast<int>(remainingJumps);
    if (upperBound <= incumbent) {
        return false;
    }
    return true;
}

/**
 * Evaluate a window with integer rows, discarding provably losing states.
 *
 * :param contig: Query sequence.
 * :type contig: const std::string&
 * :param window: Reference and exact entry/exit bounds.
 * :type window: const JumpWindow&
 * :param starts: Scores entering this window after each query prefix.
 * :type starts: const std::vector<int>&
 * :param remainingJumps: Transitions required after this window.
 * :type remainingJumps: size_t
 * :param incumbent: Already accepted score.
 * :type incumbent: int
 * :returns: Exit scores that could still improve the incumbent.
 * :rtype: std::vector<Exit>
 */
std::vector<Exit> scoreWindow(const std::string& contig, const JumpWindow& window,
                               const std::vector<int>& starts, size_t remainingJumps,
                               int incumbent) {
    std::vector<Exit> exits(contig.size() + 1);
    ReferenceRange range = referenceRange(window);
    size_t firstStart = contig.size();
    size_t lastStart = 0;
    for (size_t position = 0; position < contig.size(); ++position) {
        if (canImprove(starts[position], contig.size() - position, remainingJumps, incumbent)) {
            firstStart = std::min(firstStart, position);
            lastStart = position;
        }
    }
    std::vector<int> previous(window.sequence.size() + 1, IMPOSSIBLE);
    std::vector<int> current(window.sequence.size() + 1, IMPOSSIBLE);
    std::vector<int> queryGap(window.sequence.size() + 1, IMPOSSIBLE);
    for (size_t queryPosition = firstStart + 1; queryPosition <= contig.size(); ++queryPosition) {
        current[range.first] = IMPOSSIBLE;
        int refGap = IMPOSSIBLE;
        bool surviving = false;
        size_t remainingBases = contig.size() - queryPosition;
        for (size_t refPosition = range.first + 1; refPosition <= range.last; ++refPosition) {
            queryGap[refPosition] = std::max(previous[refPosition] - GAP_OPEN,
                                             queryGap[refPosition] - GAP_EXTEND);
            refGap = std::max(current[refPosition - 1] - GAP_OPEN, refGap - GAP_EXTEND);
            int aligned = previous[refPosition - 1];
            if (canEnter(window, static_cast<int>(refPosition - 1))) {
                aligned = std::max(aligned, starts[queryPosition - 1]);
            }
            aligned += baseScore(contig[queryPosition - 1], window.sequence[refPosition - 1]);
            int bestGap = std::max(queryGap[refPosition], refGap);
            int best = std::max(aligned, bestGap);
            if (!canImprove(best, remainingBases, remainingJumps, incumbent)) {
                current[refPosition] = IMPOSSIBLE;
                queryGap[refPosition] = IMPOSSIBLE;
                refGap = IMPOSSIBLE;
                continue;
            }
            surviving = true;
            current[refPosition] = best;
            if (canLeave(window, static_cast<int>(refPosition))) {
                exits[queryPosition].cell.score = std::max(exits[queryPosition].cell.score, best);
            }
        }
        previous.swap(current);
        if (!surviving) {
            if (queryPosition > lastStart) {
                break;
            }
        }
    }
    return exits;
}

/**
 * Leave a window, with or without inserted bases before the next one.
 *
 * :param exits: Exits supplied to this operation.
 * :type exits: const std::vector<Exit>&
 *
 * :returns: Leave a window, with or without inserted bases before the next one.
 * :rtype: std::vector<Jump>
 */
std::vector<Jump> makeJumps(const std::vector<Exit>& exits) {
    std::vector<Jump> jumps(exits.size());
    Jump insertion;   // the best jump with at least one inserted base

    for (size_t i = 0; i < exits.size(); ++i) {
        // One more inserted base: after the previous exit, or after others
        if (i > 0) {
            int openScore = exits[i - 1].cell.score - JUMP_COST - INSERTION_COST;
            if (openScore > insertion.score) {
                insertion.score = openScore;
                insertion.leftAt = static_cast<int>(i - 1);
            }
        }

        Jump direct;      // no inserted bases
        direct.score = exits[i].cell.score - JUMP_COST;
        direct.leftAt = static_cast<int>(i);

        if (direct.score >= insertion.score) {
            jumps[i] = direct;
        } else {
            jumps[i] = insertion;
        }
    }
    return jumps;
}

/**
 * Scores Of for the current analysis inputs.
 *
 * :param jumps: Jumps supplied to this operation.
 * :type jumps: const std::vector<Jump>&
 *
 * :returns: Scores Of for the current analysis inputs.
 * :rtype: std::vector<int>
 */
std::vector<int> scoresOf(const std::vector<Jump>& jumps) {
    std::vector<int> scores;
    for (const Jump& jump : jumps) {
        scores.push_back(jump.score);
    }
    return scores;
}

/**
 * Contig bases used by the best piece of the last window, or -1.
 *
 * :param exits: Exits supplied to this operation.
 * :type exits: const std::vector<Exit>&
 *
 * :returns: Contig bases used by the best piece of the last window, or -1.
 * :rtype: int
 */
int findBestEnd(const std::vector<Exit>& exits) {
    int best = -1;
    for (size_t i = 0; i < exits.size(); ++i) {
        if (!isPossible(exits[i].cell.score)) {
            continue;
        }
        if (best < 0 || exits[i].cell.score > exits[best].cell.score) {
            best = static_cast<int>(i);
        }
    }
    return best;
}

}  // namespace

/**
 * Allow the contig to enter and leave at any position.
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void JumpWindow::allowAllPositions() {
    int length = static_cast<int>(sequence.size());
    minEntry = 0;
    maxEntry = length;
    minExit = 0;
    maxExit = length;
}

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
    const std::string& contig, const std::vector<JumpWindow>& windows) {

    JumpAlignment result;
    if (contig.empty() || windows.empty()) {
        return result;
    }

    // Forward: the scores of each window give the start scores of the next one
    std::vector<std::vector<int>> startScores(windows.size());
    std::vector<std::vector<Exit>> exits(windows.size());
    std::vector<std::vector<Jump>> jumps(windows.size());

    startScores[0].assign(contig.size() + 1, 0);   // the contig can start at any base
    for (size_t i = 0; i < windows.size(); ++i) {
        exits[i] = alignToWindow(contig, windows[i], startScores[i]);
        jumps[i] = makeJumps(exits[i]);
        if (i + 1 < windows.size()) {
            startScores[i + 1] = scoresOf(jumps[i]);
        }
    }

    size_t last = windows.size() - 1;
    int queryEnd = findBestEnd(exits[last]);
    if (queryEnd < 0) {
        return result;
    }
    result.found = true;
    result.score = exits[last][queryEnd].cell.score;
    result.pieces.resize(windows.size());

    // Backward: recover the pieces, from the last window to the first one
    for (size_t i = windows.size(); i > 0; --i) {
        size_t windowIndex = i - 1;
        const Exit& exit = exits[windowIndex][queryEnd];
        int startScore = startScores[windowIndex][exit.cell.queryStart];

        Alignment& piece = result.pieces[windowIndex];
        piece.queryStart = exit.cell.queryStart;
        piece.queryEnd = queryEnd;
        piece.refStart = exit.cell.refStart;
        piece.refEnd = exit.refEnd;
        piece.score = exit.cell.score - startScore;   // the score of this piece only

        if (windowIndex > 0) {
            queryEnd = jumps[windowIndex - 1][piece.queryStart].leftAt;
        }
    }
    return result;
}

/**
 * Reject losing orientations and traversals without coordinate reconstruction.
 *
 * :param contig: Query in the tested orientation.
 * :type contig: const std::string&
 * :param windows: Ordered reference windows.
 * :type windows: const std::vector<JumpWindow>&
 * :param incumbentScore: Score of an already accepted bridge.
 * :type incumbentScore: int
 * :returns: True exactly when an admissible alignment can score higher.
 * :rtype: bool
 */
bool jumpAlignmentCanBeat(const std::string& contig, const std::vector<JumpWindow>& windows,
                          int incumbentScore) {
    if (contig.empty()) {
        return false;
    }
    if (windows.empty()) {
        return false;
    }
    if (!canImprove(0, contig.size(), windows.size() - 1, incumbentScore)) {
        return false;
    }
    std::vector<int> starts(contig.size() + 1, 0);
    for (size_t index = 0; index < windows.size(); ++index) {
        size_t remainingJumps = windows.size() - index - 1;
        auto exits = scoreWindow(contig, windows[index], starts, remainingJumps, incumbentScore);
        if (remainingJumps == 0) {
            for (const Exit& exit : exits) {
                if (isPossible(exit.cell.score)) {
                    if (exit.cell.score > incumbentScore) {
                        return true;
                    }
                }
            }
            return false;
        }
        starts = scoresOf(makeJumps(exits));
    }
    return false;
}

}  // namespace sv2
