#pragma once

#include "Config.h"

#include <string>
#include <vector>

/** @file Local alignment of contigs and reads. */

namespace sv2 {

/** Cost of the first base of a gap, and of each of the next ones. */
constexpr int GAP_OPEN = 12;
constexpr int GAP_EXTEND = 1;
constexpr int ALIGN_MATCH_SCORE = 2;
constexpr int ALIGN_MISMATCH_SCORE = -8;

/**
 * Score of two aligned bases: +2 if they are equal, -8 if they are not.
 *
 * :param queryBase: Query nucleotide used to calculate the substitution score.
 * :type queryBase: char
 * :param refBase: Reference nucleotide used to calculate the substitution score.
 * :type refBase: char
 *
 * :returns: Score of two aligned bases: +2 if they are equal, -8 if they are not.
 * :rtype: int
 */
inline int baseScore(char queryBase, char refBase) {
    if (queryBase != refBase) {
        return ALIGN_MISMATCH_SCORE;
    }
    if (queryBase == 'N') {
        return ALIGN_MISMATCH_SCORE;
    }
    return ALIGN_MATCH_SCORE;
}

/** An alignment. The ends are not included. */
struct Alignment {
    int score = 0;
    int queryStart = 0;
    int queryEnd = 0;
    int refStart = 0;
    int refEnd = 0;

    /**
     * Query Length for the current analysis inputs.
     *
     * :returns: Query Length for the current analysis inputs.
     * :rtype: int
     */
    int queryLength() const;
    /**
     * Ref Length for the current analysis inputs.
     *
     * :returns: Ref Length for the current analysis inputs.
     * :rtype: int
     */
    int refLength() const;

    /**
     * True if the score is at least 75% of the score without errors.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool hasGoodScore() const;
};

/** The result of aligning a query. */
struct AlignmentProfile {
    /** The best alignment of all. */
    Alignment best;

    /** For each reference position, the alignment that ends there and at the
     *  last base of the query. It shows other places where the query fits. */
    std::vector<Alignment> atQueryEnd;
};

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
AlignmentProfile alignLocal(const std::string& query, const std::string& reference);

/**
 * Compute the exact local alignment score without retaining coordinates.
 *
 * :param query: Read or contig sequence.
 * :type query: const std::string&
 * :param reference: Focal reference sequence.
 * :type reference: const std::string&
 * :returns: The same maximum score as alignLocal, with lower per-cell work.
 * :rtype: int
 */
int localAlignmentScore(const std::string& query, const std::string& reference);

}  // namespace sv2
