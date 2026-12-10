#include "Align.h"

#include <algorithm>
#include <cstddef>

namespace sv2 {
namespace {

const double MIN_SCORE_FRACTION = 0.75;

/**
 * Subtract a gap penalty. A local alignment never goes below zero.
 *
 * :param alignment: Alignment coordinates and score to inspect or refine.
 * :type alignment: Alignment
 * :param penalty: Non-negative penalty subtracted from the alignment score.
 * :type penalty: int
 *
 * :returns: Subtract a gap penalty. A local alignment never goes below zero.
 * :rtype: Alignment
 */
Alignment withPenalty(Alignment alignment, int penalty) {
    alignment.score = std::max(0, alignment.score - penalty);
    return alignment;
}

/**
 * The highest score. Ties take the first start, so results are reproducible.
 *
 * :param first: First Alignment value compared, combined or updated by this operation.
 * :type first: const Alignment&
 * :param second: Second Alignment value compared, combined or updated by this operation.
 * :type second: const Alignment&
 *
 * :returns: The highest score. Ties take the first start, so results are reproducible.
 * :rtype: const Alignment&
 */
const Alignment& betterOf(const Alignment& first, const Alignment& second) {
    if (first.score != second.score) {
        if (first.score > second.score) {
            return first;
        }
        return second;
    }
    if (first.queryStart != second.queryStart) {
        if (first.queryStart < second.queryStart) {
            return first;
        }
        return second;
    }
    if (first.refStart < second.refStart) {
        return first;
    }
    return second;
}

}  // namespace

/**
 * Query Length for the current analysis inputs.
 *
 * :returns: Query Length for the current analysis inputs.
 * :rtype: int
 */
int Alignment::queryLength() const {
    return queryEnd - queryStart;
}

/**
 * Ref Length for the current analysis inputs.
 *
 * :returns: Ref Length for the current analysis inputs.
 * :rtype: int
 */
int Alignment::refLength() const {
    return refEnd - refStart;
}

/**
 * True if the score is at least 75% of the score without errors.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool Alignment::hasGoodScore() const {
    int length = std::max(queryLength(), refLength());
    return score >= MIN_SCORE_FRACTION * ALIGN_MATCH_SCORE * length;
}

/**
 * Align a query to a reference: a local alignment (Smith-Waterman).
 *
 * :param query: Read or contig sequence to align against the reference windows.
 * :type query: const std::string&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const std::string&
 *
 * :returns: Best alignment scores and coordinates for query prefixes and suffixes.
 * :rtype: AlignmentProfile
 */
AlignmentProfile alignLocal(const std::string& query, const std::string& reference) {
    AlignmentProfile profile;

    // Only the previous row is needed to compute the current one
    std::vector<Alignment> previousRow(reference.size() + 1);
    std::vector<Alignment> currentRow(reference.size() + 1);

    // Alignments that end with a query base against a gap, for each column
    std::vector<Alignment> queryGap(reference.size() + 1);

    for (size_t i = 1; i <= query.size(); ++i) {
        // Alignment that ends with a reference base against a gap, in this row
        Alignment refGap;
        currentRow[0] = Alignment();

        for (size_t j = 1; j <= reference.size(); ++j) {
            // Open a new gap, or extend the open one
            Alignment openQueryGap = withPenalty(previousRow[j], GAP_OPEN);
            Alignment extendQueryGap = withPenalty(queryGap[j], GAP_EXTEND);
            queryGap[j] = betterOf(openQueryGap, extendQueryGap);

            Alignment openRefGap = withPenalty(currentRow[j - 1], GAP_OPEN);
            Alignment extendRefGap = withPenalty(refGap, GAP_EXTEND);
            refGap = betterOf(openRefGap, extendRefGap);

            // Align the two bases with each other
            Alignment diagonal = previousRow[j - 1];
            if (diagonal.score == 0) {
                // A new alignment starts here
                diagonal.queryStart = static_cast<int>(i - 1);
                diagonal.refStart = static_cast<int>(j - 1);
            }
            int newScore = diagonal.score + baseScore(query[i - 1], reference[j - 1]);
            diagonal.score = std::max(0, newScore);

            Alignment bestGap = betterOf(queryGap[j], refGap);
            Alignment cell = betterOf(diagonal, bestGap);
            cell.queryEnd = static_cast<int>(i);
            cell.refEnd = static_cast<int>(j);

            currentRow[j] = cell;
            profile.best = betterOf(profile.best, cell);
        }
        previousRow.swap(currentRow);
    }

    profile.atQueryEnd = previousRow;
    return profile;
}

/**
 * Evaluate affine-gap local scores using three integer rows.
 *
 * Coordinate tie-breaking cannot affect the maximum score. Callers that need
 * only a reference-comparison score avoid all coordinate copies and ties.
 *
 * :param query: Read or contig sequence.
 * :type query: const std::string&
 * :param reference: Focal reference sequence.
 * :type reference: const std::string&
 * :returns: Exact maximum local score, including zero for an empty input.
 * :rtype: int
 */
int localAlignmentScore(const std::string& query, const std::string& reference) {
    std::vector<int> previous(reference.size() + 1, 0);
    std::vector<int> current(reference.size() + 1, 0);
    std::vector<int> queryGap(reference.size() + 1, 0);
    int best = 0;
    for (size_t queryPosition = 1; queryPosition <= query.size(); ++queryPosition) {
        int refGap = 0;
        current[0] = 0;
        for (size_t refPosition = 1; refPosition <= reference.size(); ++refPosition) {
            int openQueryGap = previous[refPosition] - GAP_OPEN;
            int extendQueryGap = queryGap[refPosition] - GAP_EXTEND;
            queryGap[refPosition] = std::max(0, std::max(openQueryGap, extendQueryGap));
            int openRefGap = current[refPosition - 1] - GAP_OPEN;
            int extendRefGap = refGap - GAP_EXTEND;
            refGap = std::max(0, std::max(openRefGap, extendRefGap));
            int diagonal = previous[refPosition - 1];
            diagonal += baseScore(query[queryPosition - 1], reference[refPosition - 1]);
            int bestGap = std::max(queryGap[refPosition], refGap);
            current[refPosition] = std::max(0, std::max(diagonal, bestGap));
            best = std::max(best, current[refPosition]);
        }
        previous.swap(current);
    }
    return best;
}

}  // namespace sv2
