#include "ReadAlign.h"
#include "Align.h"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <vector>

namespace sv2 {
namespace {

const int MATCH = 2;
const int MISMATCH = -8;

// Low enough to never be chosen, high enough to subtract penalties from it
const int IMPOSSIBLE = std::numeric_limits<int>::min() / 4;

// The three states of an alignment (Gotoh): it ends with two aligned bases, with a
// read base against a gap, or with a haplotype base against a gap. START marks
// the first aligned bases after a clip at the start of the read.
enum State : uint8_t {
    ALIGNED = 0,
    READ_GAP = 1,
    HAPLOTYPE_GAP = 2,
    START = 3
};

/**
 * Score before the first aligned read base: the cost of clipping the bases before it.
 *
 * :param readBase: Read nucleotide or query index used in the alignment recurrence.
 * :type readBase: size_t
 *
 * :returns: Score before the first aligned read base: the cost of clipping the bases
 *     before it.
 * :rtype: int
 */
int startScore(size_t readBase) {
    if (readBase == 0) {
        return 0;
    }
    return -CLIP_PENALTY;
}

/**
 * Pair Score for the current analysis inputs.
 *
 * :param readBase: Read nucleotide or query index used in the alignment recurrence.
 * :type readBase: char
 * :param haplotypeBase: Haplotype nucleotide used to calculate the substitution score.
 * :type haplotypeBase: char
 *
 * :returns: Pair Score for the current analysis inputs.
 * :rtype: int
 */
int pairScore(char readBase, char haplotypeBase) {
    if (readBase == 'N' || haplotypeBase == 'N') {
        return 0;
    }
    if (readBase == haplotypeBase) {
        return MATCH;
    }
    return MISMATCH;
}

/**
 * The best of three scores, and which one it is. Ties take the first one.
 *
 * :param aligned: Aligned supplied to this operation.
 * :type aligned: int
 * :param readGap: Read Gap supplied to this operation.
 * :type readGap: int
 * :param haplotypeGap: Haplotype Gap supplied to this operation.
 * :type haplotypeGap: int
 *
 * :returns: The best of three scores, and which one it is. Ties take the first one.
 * :rtype: State
 */
State bestState(int aligned, int readGap, int haplotypeGap) {
    State best = ALIGNED;
    int score = aligned;
    if (readGap > score) {
        best = READ_GAP;
        score = readGap;
    }
    if (haplotypeGap > score) {
        best = HAPLOTYPE_GAP;
    }
    return best;
}

/** A table of (read length + 1) x (haplotype length + 1) cells. */
template <typename T>
struct Table {
    size_t columns = 0;
    std::vector<T> cells;

    /**
     * Initialize Table and retain the supplied inputs.
     *
     * :param rows: Input records in the order used by the operation.
     * :type rows: size_t
     * :param columnCount: Column Count supplied to this operation.
     * :type columnCount: size_t
     * :param value: Value to inspect, convert or format.
     * :type value: T
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: None
     */
    Table(size_t rows, size_t columnCount, T value)
        : columns(columnCount), cells(rows * columnCount, value) {}

    /**
     * Return the entry at the requested table row and column.
     *
     * :param row: Record being inspected or transformed; its schema is described above.
     * :type row: size_t
     * :param column: Zero-based column index of the alignment table.
     * :type column: size_t
     *
     * :returns: The entry at the requested table row and column.
     * :rtype: T&
     */
    T& at(size_t row, size_t column) {
        return cells[row * columns + column];
    }
};

}  // namespace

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
ReadAlignment alignGlocal(const std::string& read, const std::string& haplotype) {
    ReadAlignment result;
    size_t rows = read.size() + 1;
    size_t columns = haplotype.size() + 1;
    if (read.empty() || haplotype.empty()) {
        return result;
    }

    // Best score of each state at each cell, and the state it comes from
    /**
     * Aligned for the current analysis inputs.
     *
     * :returns: Aligned for the current analysis inputs.
     * :rtype: Table<int>
     */
    Table<int> aligned(rows, columns, IMPOSSIBLE);
    /**
     * Read Gap for the current analysis inputs.
     *
     * :returns: Read Gap for the current analysis inputs.
     * :rtype: Table<int>
     */
    Table<int> readGap(rows, columns, IMPOSSIBLE);
    /**
     * Haplotype Gap for the current analysis inputs.
     *
     * :returns: Haplotype Gap for the current analysis inputs.
     * :rtype: Table<int>
     */
    Table<int> haplotypeGap(rows, columns, IMPOSSIBLE);
    /**
     * From Aligned for the current analysis inputs.
     *
     * :returns: From Aligned for the current analysis inputs.
     * :rtype: Table<uint8_t>
     */
    Table<uint8_t> fromAligned(rows, columns, ALIGNED);
    /**
     * From Read Gap for the current analysis inputs.
     *
     * :returns: From Read Gap for the current analysis inputs.
     * :rtype: Table<uint8_t>
     */
    Table<uint8_t> fromReadGap(rows, columns, ALIGNED);
    /**
     * From Haplotype Gap for the current analysis inputs.
     *
     * :returns: From Haplotype Gap for the current analysis inputs.
     * :rtype: Table<uint8_t>
     */
    Table<uint8_t> fromHaplotypeGap(rows, columns, ALIGNED);

    // The read can start anywhere in the haplotype, for free
    for (size_t j = 0; j < columns; ++j) {
        aligned.at(0, j) = 0;
    }

    for (size_t i = 1; i < rows; ++i) {
        for (size_t j = 0; j < columns; ++j) {
            // A read base against a gap
            int openFromAligned = aligned.at(i - 1, j) - GAP_OPEN;
            int extend = readGap.at(i - 1, j) - GAP_EXTEND;
            int openFromOther = haplotypeGap.at(i - 1, j) - GAP_OPEN;
            State from = bestState(openFromAligned, extend, openFromOther);
            readGap.at(i, j) = std::max({openFromAligned, extend, openFromOther});
            fromReadGap.at(i, j) = from;

            if (j == 0) {
                continue;
            }

            // Two aligned bases, after other ones or as the first ones
            int previousAligned = aligned.at(i - 1, j - 1);
            int previousReadGap = readGap.at(i - 1, j - 1);
            int previousHaplotypeGap = haplotypeGap.at(i - 1, j - 1);
            from = bestState(previousAligned, previousReadGap, previousHaplotypeGap);
            int previous = std::max({previousAligned, previousReadGap, previousHaplotypeGap});
            if (startScore(i - 1) > previous) {
                previous = startScore(i - 1);
                from = START;
            }
            aligned.at(i, j) = previous + pairScore(read[i - 1], haplotype[j - 1]);
            fromAligned.at(i, j) = from;

            // A haplotype base against a gap
            openFromAligned = aligned.at(i, j - 1) - GAP_OPEN;
            int openFromReadGap = readGap.at(i, j - 1) - GAP_OPEN;
            extend = haplotypeGap.at(i, j - 1) - GAP_EXTEND;
            from = bestState(openFromAligned, openFromReadGap, extend);
            haplotypeGap.at(i, j) = std::max({openFromAligned, openFromReadGap, extend});
            fromHaplotypeGap.at(i, j) = from;
        }
    }

    // The read ends anywhere in the haplotype: the best cell of the last row, or
    // of an earlier row with the rest of the read clipped. Ties take the last row
    // and the first column, so results are reproducible.
    size_t last = rows - 1;
    size_t bestRow = last;
    size_t bestColumn = 0;
    State bestEnd = READ_GAP;
    int bestScore = readGap.at(last, 0);
    for (size_t j = 1; j < columns; ++j) {
        if (aligned.at(last, j) > bestScore) {
            bestScore = aligned.at(last, j);
            bestColumn = j;
            bestEnd = ALIGNED;
        }
        if (readGap.at(last, j) > bestScore) {
            bestScore = readGap.at(last, j);
            bestColumn = j;
            bestEnd = READ_GAP;
        }
    }
    for (size_t i = last - 1; i >= 1; --i) {
        for (size_t j = 1; j < columns; ++j) {
            int clipped = aligned.at(i, j) - CLIP_PENALTY;
            if (clipped > bestScore) {
                bestScore = clipped;
                bestRow = i;
                bestColumn = j;
                bestEnd = ALIGNED;
            }
        }
    }

    result.found = true;
    result.score = bestScore;
    result.readEnd = static_cast<int>(bestRow);
    result.haplotypeEnd = static_cast<int>(bestColumn);

    // Go back to the first aligned read base, counting mismatches and gaps
    size_t i = bestRow;
    size_t j = bestColumn;
    State state = bestEnd;
    State previousState = ALIGNED;
    bool isFirstStep = true;
    while (i > 0 && state != START) {
        bool opensGap = state != ALIGNED && (isFirstStep || state != previousState);
        if (opensGap) {
            result.gapOpens += 1;
        }
        previousState = state;
        isFirstStep = false;

        if (state == ALIGNED) {
            if (pairScore(read[i - 1], haplotype[j - 1]) == MISMATCH) {
                result.mismatches += 1;
            }
            state = static_cast<State>(fromAligned.at(i, j));
            i -= 1;
            j -= 1;
        } else if (state == READ_GAP) {
            result.gapBases += 1;
            state = static_cast<State>(fromReadGap.at(i, j));
            i -= 1;
        } else {
            result.gapBases += 1;
            state = static_cast<State>(fromHaplotypeGap.at(i, j));
            j -= 1;
        }
    }
    result.readStart = static_cast<int>(i);
    result.haplotypeStart = static_cast<int>(j);
    return result;
}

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
    int flank) {

    int alignedLength = alignment.readEnd - alignment.readStart;
    if (!alignment.found || alignedLength < MIN_ALIGNED_LENGTH) {
        return false;
    }

    int allowedMismatches = static_cast<int>(alignedLength * MAX_MISMATCH_FRACTION);
    allowedMismatches = std::max(MIN_ALLOWED_MISMATCHES, allowedMismatches);
    if (alignment.mismatches > allowedMismatches) {
        return false;
    }
    if (alignment.gapOpens > MAX_GAP_OPENS || alignment.gapBases > MAX_GAP_BASES) {
        return false;
    }

    bool coversLeft = alignment.haplotypeStart <= junctionStart - flank;
    bool coversRight = alignment.haplotypeEnd >= junctionEnd + flank;
    return coversLeft && coversRight;
}

}  // namespace sv2
