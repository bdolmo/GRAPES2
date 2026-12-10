#include "Chain.h"
#include "Sequence.h"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <unordered_map>

namespace sv2 {
namespace {

// Seed length of SViCT. A 14-mer is unique in a few kilobases of random
// sequence, so most seeds outside repeats come from the true place.
const int KMER_LENGTH = 14;

// A k-mer seen more often in the contig is low complexity, and would join
// every copy of it with every other.
const size_t MAX_KMER_REPEATS = 4;

// After a mismatch the next seed starts KMER_LENGTH + 1 bases later on the
// same diagonal. A larger step means two mismatches closer than a k-mer, or a
// longer difference: a new interval.
const int MAX_SEED_STEP = KMER_LENGTH + 1;

// Matched bases of the shortest interval, the same as the shortest piece
// between two jumps in Remap
const int MIN_INTERVAL_BASES = 20;

// Uncertainty of SViCT (u = 8): intervals on diagonals closer than this are
// one piece with a small indel, not a jump.
const int COLINEAR_SHIFT = 8;

// Contig bases two consecutive intervals can share. Microhomology at a
// junction matches both sides, so both intervals contain it.
const int MAX_OVERLAP = 20;

// Matched bases a jump must add to be part of the chain
const int JUMP_PENALTY = 10;

// Limit on the graph: the intervals with most matched bases are kept
const size_t MAX_INTERVALS = 400;

const int NO_PREVIOUS = -1;

/** Exact or nearly exact match between the contig and one oriented region. */
struct SeedInterval {
    int queryStart = 0;
    int queryEnd = 0;
    size_t region = 0;
    bool reverse = false;
    // In the oriented region sequence, end exclusive
    int refStart = 0;
    int refEnd = 0;
    int matchedBases = 0;
};

/**
 * Positions of each k-mer of the contig. Repeated k-mers are left out.
 *
 * :param contig: Locally assembled sequence.
 * :type contig: const std::string&
 *
 * :returns: Contig positions by k-mer code.
 * :rtype: std::unordered_map<uint32_t, std::vector<int>>
 */
std::unordered_map<uint32_t, std::vector<int>> indexContig(const std::string& contig) {
    std::unordered_map<uint32_t, std::vector<int>> index;
    if (contig.size() < static_cast<size_t>(KMER_LENGTH)) {
        return index;
    }
    size_t lastStart = contig.size() - KMER_LENGTH;
    for (size_t start = 0; start <= lastStart; ++start) {
        uint32_t code = 0;
        if (!kmerCode(contig, start, KMER_LENGTH, code)) {
            continue;
        }
        index[code].push_back(static_cast<int>(start));
    }

    std::vector<uint32_t> repeated;
    for (const auto& entry : index) {
        if (entry.second.size() > MAX_KMER_REPEATS) {
            repeated.push_back(entry.first);
        }
    }
    for (uint32_t code : repeated) {
        index.erase(code);
    }
    return index;
}

/**
 * Turn the seeds of one diagonal into intervals. The seeds are contig
 * positions in increasing order; a seed close to the previous one extends
 * the interval, through a mismatch if there is one.
 *
 * :param seeds: Contig positions of the seeds of the diagonal.
 * :type seeds: const std::vector<int>&
 * :param diagonal: Reference position minus contig position.
 * :type diagonal: int
 * :param region: Index of the region.
 * :type region: size_t
 * :param reverse: The region was read reverse-complemented.
 * :type reverse: bool
 * :param intervals: Intervals found so far; new ones are added.
 * :type intervals: std::vector<SeedInterval>&
 *
 * :returns: No return value; the intervals are added to ``intervals``.
 * :rtype: void
 */
void addDiagonalIntervals(
    const std::vector<int>& seeds,
    int diagonal,
    size_t region,
    bool reverse,
    std::vector<SeedInterval>& intervals) {

    size_t first = 0;
    while (first < seeds.size()) {
        int queryStart = seeds[first];
        int coveredEnd = queryStart + KMER_LENGTH;
        int matchedBases = KMER_LENGTH;
        size_t next = first + 1;
        while (next < seeds.size()) {
            int step = seeds[next] - seeds[next - 1];
            if (step > MAX_SEED_STEP) {
                break;
            }
            int seedEnd = seeds[next] + KMER_LENGTH;
            // Bases of this seed that the previous seeds did not cover
            if (seeds[next] >= coveredEnd) {
                matchedBases += KMER_LENGTH;
            } else {
                matchedBases += seedEnd - coveredEnd;
            }
            coveredEnd = seedEnd;
            ++next;
        }

        if (matchedBases >= MIN_INTERVAL_BASES) {
            SeedInterval interval;
            interval.queryStart = queryStart;
            interval.queryEnd = coveredEnd;
            interval.region = region;
            interval.reverse = reverse;
            interval.refStart = queryStart + diagonal;
            interval.refEnd = coveredEnd + diagonal;
            interval.matchedBases = matchedBases;
            intervals.push_back(interval);
        }
        first = next;
    }
}

/**
 * Find the intervals of the contig in one region, in one strand.
 *
 * :param index: K-mer positions of the contig.
 * :type index: const std::unordered_map<uint32_t, std::vector<int>>&
 * :param sequence: Region sequence, in the strand being searched.
 * :type sequence: const std::string&
 * :param region: Index of the region.
 * :type region: size_t
 * :param reverse: ``sequence`` is the reverse complement of the region.
 * :type reverse: bool
 * :param intervals: Intervals found so far; new ones are added.
 * :type intervals: std::vector<SeedInterval>&
 *
 * :returns: No return value; the intervals are added to ``intervals``.
 * :rtype: void
 */
void findIntervals(
    const std::unordered_map<uint32_t, std::vector<int>>& index,
    const std::string& sequence,
    size_t region,
    bool reverse,
    std::vector<SeedInterval>& intervals) {

    if (sequence.size() < static_cast<size_t>(KMER_LENGTH)) {
        return;
    }
    // Scanning the region in order puts the seeds of each diagonal in
    // increasing contig order
    std::map<int, std::vector<int>> seedsByDiagonal;
    size_t lastStart = sequence.size() - KMER_LENGTH;
    for (size_t refPosition = 0; refPosition <= lastStart; ++refPosition) {
        uint32_t code = 0;
        if (!kmerCode(sequence, refPosition, KMER_LENGTH, code)) {
            continue;
        }
        auto found = index.find(code);
        if (found == index.end()) {
            continue;
        }
        for (int queryPosition : found->second) {
            int diagonal = static_cast<int>(refPosition) - queryPosition;
            seedsByDiagonal[diagonal].push_back(queryPosition);
        }
    }

    for (const auto& entry : seedsByDiagonal) {
        addDiagonalIntervals(entry.second, entry.first, region, reverse, intervals);
    }
}

/**
 * Order of the vertices of the graph: by contig start, then contig end.
 *
 * :param first: First interval.
 * :type first: const SeedInterval&
 * :param second: Second interval.
 * :type second: const SeedInterval&
 *
 * :returns: True if ``first`` comes before ``second`` in the contig.
 * :rtype: bool
 */
bool comesFirstInContig(const SeedInterval& first, const SeedInterval& second) {
    if (first.queryStart != second.queryStart) {
        return first.queryStart < second.queryStart;
    }
    if (first.queryEnd != second.queryEnd) {
        return first.queryEnd < second.queryEnd;
    }
    if (first.region != second.region) {
        return first.region < second.region;
    }
    if (first.reverse != second.reverse) {
        return second.reverse;
    }
    return first.refStart < second.refStart;
}

/**
 * Order to keep the largest intervals when there are too many.
 *
 * :param first: First interval.
 * :type first: const SeedInterval&
 * :param second: Second interval.
 * :type second: const SeedInterval&
 *
 * :returns: True if ``first`` has more matched bases (ties in contig order).
 * :rtype: bool
 */
bool hasMoreMatches(const SeedInterval& first, const SeedInterval& second) {
    if (first.matchedBases != second.matchedBases) {
        return first.matchedBases > second.matchedBases;
    }
    return comesFirstInContig(first, second);
}

/**
 * Reference position minus contig position, constant along an interval.
 *
 * :param interval: SeedInterval of the chain.
 * :type interval: const SeedInterval&
 *
 * :returns: The diagonal of the interval.
 * :rtype: int
 */
int diagonalOf(const SeedInterval& interval) {
    return interval.refStart - interval.queryStart;
}

/**
 * True if ``next`` continues ``previous`` in the same place: same region and
 * strand, forward in the reference, at most a small indel between them.
 *
 * :param previous: Earlier interval in the contig.
 * :type previous: const SeedInterval&
 * :param next: Later interval in the contig.
 * :type next: const SeedInterval&
 *
 * :returns: True when both intervals are one piece.
 * :rtype: bool
 */
bool isColinear(const SeedInterval& previous, const SeedInterval& next) {
    if (previous.region != next.region) {
        return false;
    }
    if (previous.reverse != next.reverse) {
        return false;
    }
    if (next.refStart <= previous.refStart) {
        return false;
    }
    int shift = std::abs(diagonalOf(next) - diagonalOf(previous));
    if (shift > COLINEAR_SHIFT) {
        return false;
    }
    return true;
}

/**
 * Contig bases that two consecutive intervals share.
 *
 * :param previous: Earlier interval in the contig.
 * :type previous: const SeedInterval&
 * :param next: Later interval in the contig.
 * :type next: const SeedInterval&
 *
 * :returns: Shared bases, or 0 when there is a gap between them.
 * :rtype: int
 */
int overlapOf(const SeedInterval& previous, const SeedInterval& next) {
    int overlap = previous.queryEnd - next.queryStart;
    if (overlap < 0) {
        overlap = 0;
    }
    return overlap;
}

/**
 * True if the graph has an edge from ``previous`` to ``next``: the second
 * interval starts and ends later in the contig, and they share few bases.
 *
 * :param previous: Earlier interval in the contig.
 * :type previous: const SeedInterval&
 * :param next: Later interval in the contig.
 * :type next: const SeedInterval&
 *
 * :returns: True when the edge exists.
 * :rtype: bool
 */
bool canFollow(const SeedInterval& previous, const SeedInterval& next) {
    if (next.queryStart <= previous.queryStart) {
        return false;
    }
    if (next.queryEnd <= previous.queryEnd) {
        return false;
    }
    if (overlapOf(previous, next) > MAX_OVERLAP) {
        return false;
    }
    return true;
}

/**
 * Weight of the edge from ``previous`` to ``next``: the bases ``next`` adds,
 * minus the jump penalty when it is in another place.
 *
 * :param previous: Earlier interval in the contig.
 * :type previous: const SeedInterval&
 * :param next: Later interval in the contig.
 * :type next: const SeedInterval&
 *
 * :returns: Weight of the edge.
 * :rtype: int
 */
int edgeWeight(const SeedInterval& previous, const SeedInterval& next) {
    int weight = next.matchedBases - overlapOf(previous, next);
    if (!isColinear(previous, next)) {
        weight -= JUMP_PENALTY;
    }
    return weight;
}

/**
 * The heaviest path of the graph (SViCT's longest path in a DAG). The
 * intervals are already in topological order: by contig start.
 *
 * :param intervals: Vertices of the graph, in contig order.
 * :type intervals: const std::vector<SeedInterval>&
 *
 * :returns: Indices of the intervals of the path, in contig order.
 * :rtype: std::vector<size_t>
 */
std::vector<size_t> heaviestPath(const std::vector<SeedInterval>& intervals) {
    std::vector<int> bestWeight(intervals.size(), 0);
    std::vector<int> previousVertex(intervals.size(), NO_PREVIOUS);

    for (size_t next = 0; next < intervals.size(); ++next) {
        // A path can also start at this interval
        bestWeight[next] = intervals[next].matchedBases;
        for (size_t previous = 0; previous < next; ++previous) {
            if (!canFollow(intervals[previous], intervals[next])) {
                continue;
            }
            int weight = bestWeight[previous] + edgeWeight(intervals[previous], intervals[next]);
            // Strictly heavier: ties keep the earlier path, so results are reproducible
            if (weight > bestWeight[next]) {
                bestWeight[next] = weight;
                previousVertex[next] = static_cast<int>(previous);
            }
        }
    }

    std::vector<size_t> path;
    if (intervals.empty()) {
        return path;
    }
    size_t last = 0;
    for (size_t vertex = 1; vertex < intervals.size(); ++vertex) {
        if (bestWeight[vertex] > bestWeight[last]) {
            last = vertex;
        }
    }

    int vertex = static_cast<int>(last);
    while (vertex != NO_PREVIOUS) {
        path.push_back(static_cast<size_t>(vertex));
        vertex = previousVertex[vertex];
    }
    std::reverse(path.begin(), path.end());
    return path;
}

/**
 * A piece of the chain from one interval, with genome coordinates.
 *
 * :param interval: SeedInterval of the chain.
 * :type interval: const SeedInterval&
 * :param regions: Regions of the chain.
 * :type regions: const std::vector<ChainRegion>&
 *
 * :returns: The piece of the interval.
 * :rtype: ChainPiece
 */
ChainPiece makePiece(const SeedInterval& interval, const std::vector<ChainRegion>& regions) {
    const ChainRegion& region = regions[interval.region];
    Pos regionLength = static_cast<Pos>(region.sequence.size());

    ChainPiece piece;
    piece.queryStart = interval.queryStart;
    piece.queryEnd = interval.queryEnd;
    piece.region = interval.region;
    piece.reverse = interval.reverse;
    piece.matchedBases = interval.matchedBases;
    // The reverse complement reads the region from its end
    if (interval.reverse) {
        piece.genomeStart = region.start + regionLength - interval.refEnd;
        piece.genomeEnd = region.start + regionLength - interval.refStart;
    } else {
        piece.genomeStart = region.start + interval.refStart;
        piece.genomeEnd = region.start + interval.refEnd;
    }
    return piece;
}

/**
 * Extend a piece with the next colinear interval of the chain.
 *
 * :param piece: Piece to extend.
 * :type piece: ChainPiece&
 * :param next: Next piece, in the same place.
 * :type next: const ChainPiece&
 *
 * :returns: No return value; ``piece`` is extended.
 * :rtype: void
 */
void extendPiece(ChainPiece& piece, const ChainPiece& next) {
    int overlap = piece.queryEnd - next.queryStart;
    if (overlap < 0) {
        overlap = 0;
    }
    piece.matchedBases += next.matchedBases - overlap;
    piece.queryEnd = next.queryEnd;
    piece.genomeStart = std::min(piece.genomeStart, next.genomeStart);
    piece.genomeEnd = std::max(piece.genomeEnd, next.genomeEnd);
}

}  // namespace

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
    const std::string& contig, const std::vector<ChainRegion>& regions) {

    std::unordered_map<uint32_t, std::vector<int>> index = indexContig(contig);

    std::vector<SeedInterval> intervals;
    for (size_t region = 0; region < regions.size(); ++region) {
        const std::string& forward = regions[region].sequence;
        std::string reverse = reverseComplement(forward);
        findIntervals(index, forward, region, false, intervals);
        findIntervals(index, reverse, region, true, intervals);
    }

    if (intervals.size() > MAX_INTERVALS) {
        std::sort(intervals.begin(), intervals.end(), hasMoreMatches);
        intervals.resize(MAX_INTERVALS);
    }
    std::sort(intervals.begin(), intervals.end(), comesFirstInContig);

    std::vector<size_t> path = heaviestPath(intervals);

    // Consecutive intervals in the same place are one piece
    std::vector<ChainPiece> pieces;
    for (size_t i = 0; i < path.size(); ++i) {
        const SeedInterval& interval = intervals[path[i]];
        ChainPiece piece = makePiece(interval, regions);
        if (i == 0) {
            pieces.push_back(piece);
            continue;
        }
        const SeedInterval& previous = intervals[path[i - 1]];
        if (isColinear(previous, interval)) {
            extendPiece(pieces.back(), piece);
        } else {
            pieces.push_back(piece);
        }
    }
    return pieces;
}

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
Breakend pieceExit(const ChainPiece& piece, const std::vector<ChainRegion>& regions) {
    Breakend cut;
    cut.chromId = regions[piece.region].chromId;
    if (piece.reverse) {
        cut.position = piece.genomeStart;
        cut.side = '-';
    } else {
        cut.position = piece.genomeEnd;
        cut.side = '+';
    }
    return cut;
}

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
Breakend pieceEntry(const ChainPiece& piece, const std::vector<ChainRegion>& regions) {
    Breakend cut;
    cut.chromId = regions[piece.region].chromId;
    if (piece.reverse) {
        cut.position = piece.genomeEnd;
        cut.side = '+';
    } else {
        cut.position = piece.genomeStart;
        cut.side = '-';
    }
    return cut;
}

}  // namespace sv2
