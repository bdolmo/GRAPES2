#include "AssemblyLayout.h"
#include "AssemblyCompare.h"

#include <algorithm>
#include <cstdint>
#include <unordered_map>

namespace sv2 {
namespace {

const std::string BASES = "ACGT";
using SignedVotes = std::array<int64_t, 4>;

/**
 * Borrow cached read bases in the placement orientation.
 *
 * :param node: Distinct read sequence.
 * :type node: const AssemblyNode&
 * :param placement: Accepted read placement.
 * :type placement: const NodePlacement&
 * :returns: Oriented read sequence.
 * :rtype: const std::string&
 */
const std::string& orientedSequence(const AssemblyNode& node, const NodePlacement& placement) {
    if (placement.reverse) {
        return node.reverse;
    }
    return node.sequence;
}

/**
 * Extend the counting backbone across overhangs using any covering read.
 *
 * This sequence is only a counting reference. Substitution corrections restore
 * every read's original base, including disagreements in the overhang.
 *
 * :param nodes: Cached read sequences.
 * :type nodes: const std::vector<AssemblyNode>&
 * :param placements: Accepted placements, each overlapping the current contig.
 * :type placements: const std::vector<NodePlacement>&
 * :param sequence: Current contig.
 * :type sequence: const std::string&
 * :param length: Number of voting columns.
 * :type length: size_t
 * :returns: Temporary reference covering every voting column.
 * :rtype: std::string
 */
std::string votingBackbone(const std::vector<AssemblyNode>& nodes,
                           const std::vector<NodePlacement>& placements,
                           const std::string& sequence, size_t length) {
    std::string backbone = sequence.substr(0, length);
    for (const NodePlacement& placement : placements) {
        const std::string& read = orientedSequence(nodes[placement.node], placement);
        size_t end = std::min(length, placement.start + read.size());
        if (end > backbone.size()) {
            size_t offset = backbone.size() - placement.start;
            backbone.append(read, offset, end - backbone.size());
        }
    }
    // Unsupported columns have zero coverage, so their reference base is immaterial.
    backbone.resize(length, 'A');
    return backbone;
}

/**
 * Move fragment votes from a reference base to the observed base.
 *
 * :param corrections: Signed differences from reference coverage.
 * :type corrections: SignedVotes&
 * :param reference: Temporary reference base.
 * :type reference: char
 * :param observed: Original read base.
 * :type observed: char
 * :param weight: Independent fragments represented by this sequence.
 * :type weight: int64_t
 * :returns: No return value.
 * :rtype: void
 */
void correctVote(SignedVotes& corrections, char reference, char observed, int64_t weight) {
    corrections[assemblyBaseCode(reference)] -= weight;
    corrections[assemblyBaseCode(observed)] += weight;
}

/**
 * Count substitutions alone instead of visiting every matching read base.
 *
 * Range coverage accounts for matching bases. Sixteen-byte comparisons skip
 * matching blocks and update signed corrections only at substitutions.
 *
 * :param read: Original oriented read.
 * :type read: const std::string&
 * :param backbone: Temporary counting reference.
 * :type backbone: const std::string&
 * :param placement: Read start coordinate.
 * :type placement: const NodePlacement&
 * :param first: First required voting position.
 * :type first: size_t
 * :param end: Exclusive last required voting position.
 * :type end: size_t
 * :param weight: Number of independent fragments.
 * :type weight: int64_t
 * :param corrections: Per-position signed corrections updated in place.
 * :type corrections: std::vector<SignedVotes>&
 * :returns: No return value.
 * :rtype: void
 */
void correctReadVotes(const std::string& read, const std::string& backbone,
                         const NodePlacement& placement, size_t first, size_t end,
                         int64_t weight, std::vector<SignedVotes>& corrections) {
    size_t position = first;
    for (; position + ASSEMBLY_COMPARE_WIDTH <= end; position += ASSEMBLY_COMPARE_WIDTH) {
        size_t offset = position - placement.start;
        unsigned mask = assemblyMismatchMask(backbone.data() + position, read.data() + offset);
        while (mask != 0) {
            size_t difference = static_cast<size_t>(__builtin_ctz(mask));
            size_t column = position + difference;
            correctVote(corrections[column], backbone[column], read[offset + difference], weight);
            mask &= mask - 1;
        }
    }
    for (; position < end; ++position) {
        char observed = read[position - placement.start];
        if (observed != backbone[position]) {
            correctVote(corrections[position], backbone[position], observed, weight);
        }
    }
}

/**
 * Add interval coverage and correct every differing observed base.
 *
 * :param read: Original oriented read.
 * :type read: const std::string&
 * :param backbone: Temporary counting reference.
 * :type backbone: const std::string&
 * :param placement: Accepted placement and validated overlap mismatch count.
 * :type placement: const NodePlacement&
 * :param first: First position receiving this fragment's vote.
 * :type first: size_t
 * :param end: Exclusive last position receiving this vote.
 * :type end: size_t
 * :param weight: Number of independent fragments.
 * :type weight: int64_t
 * :param referenceLength: Length already checked during recruitment.
 * :type referenceLength: size_t
 * :param coverageChanges: Difference array for fragment coverage.
 * :type coverageChanges: std::vector<int64_t>&
 * :param corrections: Signed nucleotide corrections.
 * :type corrections: std::vector<SignedVotes>&
 * :returns: No return value.
 * :rtype: void
 */
void addVoteInterval(const std::string& read, const std::string& backbone,
                     const NodePlacement& placement, size_t first, size_t end,
                     int64_t weight, size_t referenceLength,
                     std::vector<int64_t>& coverageChanges, std::vector<SignedVotes>& corrections) {
    coverageChanges[first] += weight;
    coverageChanges[end] -= weight;
    size_t correctionStart = first;
    if (placement.mismatches == 0) {
        // Recruitment already proved this overlap agrees with the current
        // contig. Only its unverified overhang needs checking.
        correctionStart = std::max(correctionStart, std::min(referenceLength, end));
    }
    correctReadVotes(read, backbone, placement, correctionStart, end, weight, corrections);
}

/**
 * Maintain the sorted union of positions where a fragment already voted.
 *
 * :param intervals: Earlier disjoint voting intervals, updated in place.
 * :type intervals: std::vector<std::pair<size_t, size_t>>&
 * :param first: New interval start.
 * :type first: size_t
 * :param end: New exclusive interval end.
 * :type end: size_t
 * :returns: No return value.
 * :rtype: void
 */
void rememberInterval(std::vector<std::pair<size_t, size_t>>& intervals, size_t first, size_t end) {
    intervals.emplace_back(first, end);
    std::sort(intervals.begin(), intervals.end());
    size_t retained = 0;
    for (size_t readIndex = 0; readIndex < intervals.size(); ++readIndex) {
        std::pair<size_t, size_t> interval = intervals[readIndex];
        if (retained > 0) {
            auto& previous = intervals[retained - 1];
            if (interval.first <= previous.second) {
                previous.second = std::max(previous.second, interval.second);
                continue;
            }
        }
        intervals[retained] = interval;
        ++retained;
    }
    intervals.resize(retained);
}

/**
 * Count only uncovered mate intervals, retaining deterministic first-read votes.
 *
 * :param node: Cached read and shared fragment memberships.
 * :type node: const AssemblyNode&
 * :param placement: Accepted oriented placement.
 * :type placement: const NodePlacement&
 * :param first: First required voting position.
 * :type first: size_t
 * :param end: Exclusive end of the voting interval.
 * :type end: size_t
 * :param backbone: Temporary counting reference.
 * :type backbone: const std::string&
 * :param referenceLength: Length checked by overlap recruitment.
 * :type referenceLength: size_t
 * :param coverageChanges: Independent-fragment coverage differences.
 * :type coverageChanges: std::vector<int64_t>&
 * :param corrections: Counts receiving the original observed bases.
 * :type corrections: std::vector<SignedVotes>&
 * :param previous: Earlier voting intervals per fragment.
 * :type previous: std::unordered_map<size_t, std::vector<std::pair<size_t, size_t>>>&
 * :returns: No return value.
 * :rtype: void
 */
void addSharedVotes(const AssemblyNode& node, const NodePlacement& placement,
                    size_t first, size_t end, const std::string& backbone,
                    size_t referenceLength, std::vector<int64_t>& coverageChanges,
                    std::vector<SignedVotes>& corrections,
                    std::unordered_map<size_t, std::vector<std::pair<size_t, size_t>>>& previous) {
    const std::string& read = orientedSequence(node, placement);
    for (size_t fragment : node.sharedFragments) {
        auto& intervals = previous[fragment];
        size_t position = first;
        for (const auto& interval : intervals) {
            if (interval.second <= position) {
                continue;
            }
            if (interval.first >= end) {
                break;
            }
            if (interval.first > position) {
                addVoteInterval(read, backbone, placement, position, interval.first, 1,
                                referenceLength, coverageChanges, corrections);
            }
            position = std::max(position, interval.second);
            if (position >= end) {
                break;
            }
        }
        if (position < end) {
            addVoteInterval(read, backbone, placement, position, end, 1,
                            referenceLength, coverageChanges, corrections);
        }
        rememberInterval(intervals, first, end);
    }
}

}  // namespace

/**
 * Count fragments by interval coverage and sparse substitutions.
 *
 * Shared-fragment reads contribute only previously uncovered intervals.
 * Signed corrections are combined with coverage before publishing unsigned
 * counts. The counting reference never changes any observed vote.
 *
 * :param nodes: Cached read sequences and fragment memberships.
 * :type nodes: const std::vector<AssemblyNode>&
 * :param placements: Accepted placements in deterministic node order.
 * :type placements: const std::vector<NodePlacement>&
 * :param length: Number of output voting columns.
 * :type length: size_t
 * :param sequence: Current contig used as a counting backbone.
 * :type sequence: const std::string&
 * :param first: First required column; earlier columns remain zero.
 * :type first: size_t
 * :returns: Exact independent-fragment A, C, G, T counts.
 * :rtype: std::vector<std::array<size_t, 4>>
 */
std::vector<std::array<size_t, 4>> makeAssemblyVotes(
    const std::vector<AssemblyNode>& nodes,
    const std::vector<NodePlacement>& placements,
    size_t length, const std::string& sequence, size_t first) {
    std::vector<std::array<size_t, 4>> votes(length, {0, 0, 0, 0});
    std::vector<SignedVotes> corrections(length, {0, 0, 0, 0});
    std::vector<int64_t> coverageChanges(length + 1, 0);
    std::string backbone = votingBackbone(nodes, placements, sequence, length);
    std::unordered_map<size_t, std::vector<std::pair<size_t, size_t>>> previous;
    for (const NodePlacement& placement : placements) {
        const AssemblyNode& node = nodes[placement.node];
        const std::string& read = orientedSequence(node, placement);
        size_t start = std::max(first, placement.start);
        size_t end = std::min(length, placement.start + read.size());
        if (start >= end) {
            continue;
        }
        if (node.privateFragments > 0) {
            int64_t weight = static_cast<int64_t>(node.privateFragments);
            addVoteInterval(read, backbone, placement, start, end, weight,
                            sequence.size(), coverageChanges, corrections);
        }
        if (!node.sharedFragments.empty()) {
            addSharedVotes(node, placement, start, end, backbone, sequence.size(),
                           coverageChanges, corrections, previous);
        }
    }
    int64_t coverage = 0;
    for (size_t position = first; position < length; ++position) {
        coverage += coverageChanges[position];
        corrections[position][assemblyBaseCode(backbone[position])] += coverage;
        for (size_t base = 0; base < BASES.size(); ++base) {
            votes[position][base] = static_cast<size_t>(corrections[position][base]);
        }
    }
    return votes;
}

}  // namespace sv2
