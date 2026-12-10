#include "AssemblyCompare.h"
#include "AssemblyLayout.h"
#include "Sequence.h"

#include <algorithm>
#include <iostream>
#include <random>
#include <set>
#include <string>
#include <vector>

/**
 * Check every sixteen-byte mismatch pattern against its expected mask.
 *
 * :returns: True if SIMD and scalar byte positions agree for every pattern.
 * :rtype: bool
 */
bool checkMasks() {
    std::string reference(sv2::ASSEMBLY_COMPARE_WIDTH, 'A');
    for (unsigned expected = 0; expected <= sv2::ASSEMBLY_COMPARE_MASK; ++expected) {
        std::string observed = reference;
        for (size_t position = 0; position < sv2::ASSEMBLY_COMPARE_WIDTH; ++position) {
            if ((expected & (1U << position)) != 0) {
                observed[position] = 'T';
            }
        }
        unsigned actual = sv2::assemblyMismatchMask(reference.data(), observed.data());
        if (actual != expected) {
            return false;
        }
    }
    return true;
}

/**
 * Compare optimized counts with direct votes from each original fragment.
 *
 * :param nodes: Deduplicated reads with original fragment identities.
 * :type nodes: const std::vector<sv2::AssemblyNode>&
 * :param placements: Accepted oriented placements.
 * :type placements: const std::vector<sv2::NodePlacement>&
 * :param sequence: Current contig before extension.
 * :type sequence: const std::string&
 * :param length: Number of output voting positions.
 * :type length: size_t
 * :param first: First position needed by polishing.
 * :type first: size_t
 * :returns: True if every nucleotide count equals the direct count.
 * :rtype: bool
 */
bool checkVotes(const std::vector<sv2::AssemblyNode>& nodes,
                const std::vector<sv2::NodePlacement>& placements,
                const std::string& sequence, size_t length, size_t first) {
    auto actual = sv2::makeAssemblyVotes(nodes, placements, length, sequence, first);
    std::vector<std::array<size_t, 4>> expected(length, {0, 0, 0, 0});
    std::set<std::pair<size_t, size_t>> voted;
    const std::string bases = "ACGT";
    for (const sv2::NodePlacement& placement : placements) {
        const sv2::AssemblyNode& node = nodes[placement.node];
        const std::string* read = &node.sequence;
        if (placement.reverse) {
            read = &node.reverse;
        }
        size_t end = std::min(length, placement.start + read->size());
        for (size_t fragment : node.fragments) {
            for (size_t position = std::max(first, placement.start); position < end; ++position) {
                if (voted.emplace(fragment, position).second) {
                    char base = (*read)[position - placement.start];
                    ++expected[position][bases.find(base)];
                }
            }
        }
    }
    if (actual != expected) {
        std::cerr << "Vote mismatch: length=" << length << " first=" << first << '\n';
        return false;
    }
    return true;
}

/**
 * Exercise exact and noisy reads, both strands, shared fragments and overhangs.
 *
 * :returns: Zero if all interval counts and byte masks are exact.
 * :rtype: int
 */
int main() {
    if (!checkMasks()) {
        return 1;
    }
    std::mt19937 random(731);
    const std::string bases = "ACGT";
    std::string haplotype;
    for (size_t position = 0; position < 600; ++position) {
        haplotype.push_back(bases[random() % bases.size()]);
    }
    std::vector<sv2::Read> reads;
    for (size_t index = 0; index < 600; ++index) {
        size_t start = random() % 200;
        size_t length = 25 + random() % 232;
        sv2::Read read;
        read.sequence = haplotype.substr(start, length);
        if (index % 3 == 0) {
            size_t position = random() % length;
            read.sequence[position] = bases[random() % bases.size()];
        }
        if (index % 2 == 0) {
            read.sequence = sv2::reverseComplement(read.sequence);
        }
        read.key = std::to_string(index);
        read.fragment = std::to_string(index);
        if (index % 4 == 0) {
            read.fragment = std::to_string(index % 17);
        }
        read.isEvidence = true;
        reads.push_back(read);
        if (index % 5 == 0) {
            // PCR copies must retain one vote, even after node collapsing.
            reads.push_back(read);
        }
    }
    sv2::Config config;
    auto nodes = sv2::makeAssemblyNodes(reads, config);
    sv2::AssemblyIndex index(nodes, config);
    const std::vector<size_t> referenceLengths = {85, 200, 400};
    const std::vector<size_t> voteLengths = {0, 100, 200, 311, 450};
    const std::vector<size_t> firstPositions = {0, 1, 16, 85, 200, 400};
    for (size_t referenceLength : referenceLengths) {
        std::string reference = haplotype.substr(0, referenceLength);
        auto placements = index.find(reference, false, false);
        for (size_t length : voteLengths) {
            for (size_t first : firstPositions) {
                if (!checkVotes(nodes, placements, reference, length, std::min(first, length))) {
                    return 1;
                }
            }
        }
    }
    return 0;
}
