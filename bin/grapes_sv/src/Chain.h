#pragma once

#include "Types.h"

#include <string>
#include <vector>

/**
 * @file Split a contig into the reference pieces it is made of (experimental).
 *
 * This is the interval chaining of SViCT, kept focal: the contig is compared
 * only with the reference around the breakpoints of its candidate, never with
 * the whole genome.
 *
 *  1. The k-mers of the contig are looked up in the regions, in both strands.
 *  2. Consecutive k-mers on the same diagonal become an interval: a part of
 *     the contig that matches the reference exactly, or with a few mismatches.
 *  3. The intervals are the vertices of a directed acyclic graph, ordered by
 *     their position in the contig. An edge joins two intervals that follow
 *     each other in the contig. Its weight is the bases the second interval
 *     adds, minus a penalty when the contig jumps to another place or strand.
 *  4. The heaviest path is the chain: the pieces that explain most of the
 *     contig with few jumps.
 *
 * A contig with two jumps, such as one that crosses both junctions of a short
 * inversion, gives three pieces:
 *
 *     contig     [--- left ---][<<< inverted <<<][--- right ---]
 *     pieces          +               -                +
 *     junctions               ^                 ^
 *
 * Remap gives each piece a window and aligns the whole contig through them
 * with JumpAlign, which finds the exact breakpoints, inserted bases and
 * microhomology.
 */

namespace sv2 {

/** Reference around a breakpoint, in the forward strand. */
struct ChainRegion {
    int chromId = UNKNOWN;
    Pos start = 0;
    std::string sequence;
};

/** A part of the contig that follows one region in one strand. */
struct ChainPiece {
    // Contig interval, end exclusive
    int queryStart = 0;
    int queryEnd = 0;

    // Index of the region, and whether the contig reads it reverse-complemented
    size_t region = 0;
    bool reverse = false;

    // Genome interval of the piece, end exclusive
    Pos genomeStart = 0;
    Pos genomeEnd = 0;

    int matchedBases = 0;
};

/**
 * The chain of a contig: its pieces, in the order of the contig.
 *
 * :param contig: Locally assembled sequence.
 * :type contig: const std::string&
 * :param regions: Forward-strand reference around the breakpoints.
 * :type regions: const std::vector<ChainRegion>&
 *
 * :returns: The pieces of the heaviest path. Empty when no k-mer of the contig
 *     is in the regions.
 * :rtype: std::vector<ChainPiece>
 */
std::vector<ChainPiece> chainContig(
    const std::string& contig, const std::vector<ChainRegion>& regions);

/**
 * The breakpoint where the contig leaves a piece.
 *
 * :param piece: Piece of a chain.
 * :type piece: const ChainPiece&
 * :param regions: Regions of the chain.
 * :type regions: const std::vector<ChainRegion>&
 *
 * :returns: The end of a forward piece (side +), or the start of a reverse one (side -).
 * :rtype: Breakend
 */
Breakend pieceExit(const ChainPiece& piece, const std::vector<ChainRegion>& regions);

/**
 * The breakpoint where the contig enters a piece.
 *
 * :param piece: Piece of a chain.
 * :type piece: const ChainPiece&
 * :param regions: Regions of the chain.
 * :type regions: const std::vector<ChainRegion>&
 *
 * :returns: The start of a forward piece (side -), or the end of a reverse one (side +).
 * :rtype: Breakend
 */
Breakend pieceEntry(const ChainPiece& piece, const std::vector<ChainRegion>& regions);

}  // namespace sv2
