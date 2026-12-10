#include "AssemblyLayout.h"
#include "AssemblyCompare.h"
#include "Sequence.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <unordered_map>

namespace sv2 {
namespace {

constexpr size_t MAX_SEED_LENGTH = 13;
constexpr size_t MIN_SEED_LENGTH = 3;
constexpr size_t MIN_SEED_HIT_LIMIT = 256;
constexpr size_t REPEAT_BUCKET_DIVISOR = 4;
const std::string BASES = "ACGT";

/**
 * Encode DNA without allocating a seed substring.
 *
 * :param sequence: Uppercase DNA.
 * :type sequence: const std::string&
 * :param start: First seed base.
 * :type start: size_t
 * :param length: Seed length, at most 13 bases.
 * :type length: size_t
 * :returns: Two-bit seed code.
 * :rtype: uint32_t
 */
uint32_t seedCode(const std::string& sequence, size_t start, size_t length) {
    uint32_t code = 0;
    for (size_t position = start; position < start + length; ++position) {
        code <<= 2;
        code |= assemblyBaseCode(sequence[position]);
    }
    return code;
}

/**
 * Order seeds by evidence, molecule count, length and sequence.
 *
 * :param left: First node.
 * :type left: const AssemblyNode&
 * :param right: Second node.
 * :type right: const AssemblyNode&
 * :returns: Whether left precedes right.
 * :rtype: bool
 */
bool nodeBefore(const AssemblyNode& left, const AssemblyNode& right) {
    if (left.evidence != right.evidence) {
        return left.evidence;
    }
    if (left.fragments.size() != right.fragments.size()) {
        return left.fragments.size() > right.fragments.size();
    }
    if (left.sequence.size() != right.sequence.size()) {
        return left.sequence.size() > right.sequence.size();
    }
    return left.sequence < right.sequence;
}

/**
 * Recognize repeated seed hits for the same oriented placement.
 *
 * :param left: First placement.
 * :type left: const NodePlacement&
 * :param right: Second placement.
 * :type right: const NodePlacement&
 * :returns: True when both coordinates and orientations agree.
 * :rtype: bool
 */
bool samePlacementCoordinates(const NodePlacement& left, const NodePlacement& right) {
    if (left.start != right.start) {
        return false;
    }
    if (left.reverse != right.reverse) {
        return false;
    }
    return true;
}

/**
 * Check whether a fragment has already voted at a contig position.
 *
 * :param position: Contig coordinate.
 * :type position: size_t
 * :param previous: Earlier intervals for this fragment.
 * :type previous: const std::vector<std::pair<size_t, size_t>>&
 * :returns: True if any previous read covers this position.
 * :rtype: bool
 */
bool alreadyVoted(size_t position, const std::vector<std::pair<size_t, size_t>>& previous) {
    for (const auto& interval : previous) {
        if (position < interval.first) {
            continue;
        }
        if (position < interval.second) {
            return true;
        }
    }
    return false;
}

}  // namespace

/**
 * Collapse identical reads while keeping every original fragment and read identity.
 *
 * :param reads: Recruited reads.
 * :type reads: const std::vector<Read>&
 * :param config: Eligibility thresholds.
 * :type config: const Config&
 * :returns: Evidence-first nodes with private and shared fragment memberships.
 * :rtype: std::vector<AssemblyNode>
 */
std::vector<AssemblyNode> makeAssemblyNodes(const std::vector<Read>& reads, const Config& config) {
    std::vector<AssemblyNode> nodes;
    std::unordered_map<std::string, size_t> bySequence;
    std::unordered_map<std::string, size_t> byFragment;
    bySequence.reserve(reads.size());
    byFragment.reserve(reads.size());
    for (size_t readIndex = 0; readIndex < reads.size(); ++readIndex) {
        const Read& read = reads[readIndex];
        if (!canAssemble(read, config)) {
            continue;
        }
        if (read.sequence.find_first_not_of("ACGT") != std::string::npos) {
            continue;
        }
        std::string sequence = strandNeutral(read.sequence);
        auto entry = bySequence.emplace(sequence, nodes.size());
        if (entry.second) {
            AssemblyNode node;
            node.sequence = sequence;
            node.reverse = reverseComplement(sequence);
            nodes.push_back(std::move(node));
        }
        auto fragment = byFragment.emplace(read.fragment, byFragment.size());
        AssemblyNode& node = nodes[entry.first->second];
        node.reads.push_back(readIndex);
        node.fragments.push_back(fragment.first->second);
        if (read.isEvidence) {
            node.evidence = true;
        }
    }
    std::vector<size_t> fragmentNodes(byFragment.size(), 0);
    for (AssemblyNode& node : nodes) {
        std::sort(node.fragments.begin(), node.fragments.end());
        node.fragments.erase(std::unique(node.fragments.begin(), node.fragments.end()), node.fragments.end());
        for (size_t fragment : node.fragments) {
            ++fragmentNodes[fragment];
        }
    }
    for (AssemblyNode& node : nodes) {
        for (size_t fragment : node.fragments) {
            if (fragmentNodes[fragment] == 1) {
                ++node.privateFragments;
            } else {
                node.sharedFragments.push_back(fragment);
            }
        }
    }
    std::sort(nodes.begin(), nodes.end(), nodeBefore);
    return nodes;
}

/**
 * Select informative seeds under both mismatch bounds and index both strands.
 *
 * :param nodes: Read nodes borrowed for the index lifetime.
 * :type nodes: const std::vector<AssemblyNode>&
 * :param config: Overlap and mismatch limits.
 * :type config: const Config&
 * :returns: Initialized overlap index.
 * :rtype: AssemblyIndex
 */
AssemblyIndex::AssemblyIndex(const std::vector<AssemblyNode>& nodes, const Config& config)
    : nodes(nodes), config(config) {
    size_t pieces = static_cast<size_t>(config.assemblyMaxMismatches) + 1;
    seedLength = std::min(static_cast<size_t>(config.minOverlap), MAX_SEED_LENGTH);
    // At 3% mismatches, a 25-base overlap must be exact and a 34-base overlap
    // allows one error. Two disjoint 13-mers still guarantee an intact seed.
    // Using minOverlap/(maxMismatches+1) would create needlessly short seeds.
    if (config.assemblyMaxMismatchRate > 0) {
        for (size_t mismatches = 1; mismatches < pieces; ++mismatches) {
            size_t shortest = static_cast<size_t>(std::ceil(mismatches / config.assemblyMaxMismatchRate));
            shortest = std::max(shortest, static_cast<size_t>(config.minOverlap));
            seedLength = std::min(seedLength, shortest / (mismatches + 1));
        }
    }
    seedLength = std::max(seedLength, MIN_SEED_LENGTH);
    maxSeedHits = std::max(MIN_SEED_HIT_LIMIT, nodes.size() / REPEAT_BUCKET_DIVISOR);
    seeds.reserve(nodes.size() * pieces * 2);
    for (size_t node = 0; node < nodes.size(); ++node) {
        longestRead = std::max(longestRead, nodes[node].sequence.size());
        addSeeds(node, false);
        addSeeds(node, true);
    }
}

/**
 * Index disjoint prefix seeds in one cached read orientation.
 *
 * :param node: Read-node index.
 * :type node: size_t
 * :param reverse: Use the reverse complement.
 * :type reverse: bool
 * :returns: No return value.
 * :rtype: void
 */
void AssemblyIndex::addSeeds(size_t node, bool reverse) {
    NodePlacement placement;
    placement.node = node;
    placement.reverse = reverse;
    const std::string& sequence = sequenceFor(placement);
    size_t possibleErrors = static_cast<size_t>(sequence.size() * config.assemblyMaxMismatchRate);
    possibleErrors = std::min(possibleErrors, static_cast<size_t>(config.assemblyMaxMismatches));
    size_t prefixLength = std::min(sequence.size(), seedLength * (possibleErrors + 1));
    for (size_t offset = 0; offset + seedLength <= prefixLength; offset += seedLength) {
        AssemblySeed seed;
        seed.node = node;
        seed.offset = offset;
        seed.reverse = reverse;
        seeds[seedCode(sequence, offset, seedLength)].push_back(seed);
    }
}

/**
 * Borrow a cached read orientation without allocating another sequence.
 *
 * :param placement: Node and orientation.
 * :type placement: const NodePlacement&
 * :returns: Cached sequence.
 * :rtype: const std::string&
 */
const std::string& AssemblyIndex::sequenceFor(const NodePlacement& placement) const {
    if (placement.reverse) {
        return nodes[placement.node].reverse;
    }
    return nodes[placement.node].sequence;
}

/**
 * Verify an entire overlap and stop immediately when either bound is exceeded.
 *
 * :param sequence: Current contig.
 * :type sequence: const std::string&
 * :param placement: Candidate read orientation, start and overlap length.
 * :type placement: const NodePlacement&
 * :returns: Substitution count, or -1 for a rejected overlap.
 * :rtype: int
 */
int AssemblyIndex::countMismatches(const std::string& sequence, const NodePlacement& placement) const {
    int rateLimit = static_cast<int>(std::floor(placement.overlap * config.assemblyMaxMismatchRate));
    int limit = std::min(config.assemblyMaxMismatches, rateLimit);
    int mismatches = 0;
    const std::string& read = sequenceFor(placement);
    size_t position = 0;
    // Most accepted overlaps agree in every block. Compare sixteen bases at
    // once, counting differing bytes rather than differing bits within a base.
    for (; position + ASSEMBLY_COMPARE_WIDTH <= placement.overlap; position += ASSEMBLY_COMPARE_WIDTH) {
        unsigned mask = assemblyMismatchMask(sequence.data() + placement.start + position,
                                             read.data() + position);
        if (mask == 0) {
            continue;
        }
        mismatches += __builtin_popcount(mask);
        if (mismatches > limit) {
            return -1;
        }
    }
    for (; position < placement.overlap; ++position) {
        if (sequence[placement.start + position] != read[position]) {
            ++mismatches;
            if (mismatches > limit) {
                return -1;
            }
        }
    }
    return mismatches;
}

/**
 * Find overlaps through prefix seeds and retain unique best placements.
 *
 * :param sequence: Current contig in the queried orientation.
 * :type sequence: const std::string&
 * :param tailOnly: Limit retrieval to the terminal polishing and extension windows.
 * :type tailOnly: bool
 * :param fullOnly: Exclude reads extending beyond the contig.
 * :type fullOnly: bool
 * :returns: Verified placements in deterministic node order.
 * :rtype: std::vector<NodePlacement>
 */
std::vector<NodePlacement> AssemblyIndex::find(
    const std::string& sequence, bool tailOnly, bool fullOnly) const {
    std::vector<NodePlacement> best(nodes.size());
    std::vector<uint8_t> state(nodes.size(), 0);
    std::vector<size_t> lastStarts(nodes.size() * 2, std::numeric_limits<size_t>::max());
    size_t first = 0;
    if (tailOnly) {
        if (sequence.size() > 2 * longestRead) {
            // Polishing the terminal read-length window also needs reads that
            // start one read length before it. Otherwise votes are strand-biased.
            first = sequence.size() - 2 * longestRead;
        }
    }
    size_t minimumOverlap = static_cast<size_t>(config.minOverlap);
    uint32_t code = 0;
    uint32_t codeMask = (1U << (2 * seedLength)) - 1;
    for (size_t position = first; position + seedLength <= sequence.size(); ++position) {
        if (position == first) {
            code = seedCode(sequence, position, seedLength);
        } else {
            // Reuse the preceding k-mer instead of encoding all k bases again.
            code = ((code << 2) | seedCode(sequence, position + seedLength - 1, 1)) & codeMask;
        }
        auto bucket = seeds.find(code);
        if (bucket == seeds.end()) {
            continue;
        }
        if (bucket->second.size() > maxSeedHits) {
            // Repeat seeds must not turn local assembly into all-vs-all alignment.
            continue;
        }
        for (const AssemblySeed& seed : bucket->second) {
            if (position < seed.offset) {
                continue;
            }
            NodePlacement placement;
            placement.node = seed.node;
            placement.start = position - seed.offset;
            placement.reverse = seed.reverse;
            size_t length = nodes[seed.node].sequence.size();
            if (fullOnly) {
                if (placement.start + length > sequence.size()) {
                    continue;
                }
            }
            placement.overlap = std::min(length, sequence.size() - placement.start);
            if (placement.overlap < minimumOverlap) {
                continue;
            }
            size_t orientation = seed.node * 2;
            if (seed.reverse) {
                ++orientation;
            }
            if (lastStarts[orientation] == placement.start) {
                continue;
            }
            lastStarts[orientation] = placement.start;
            if (state[seed.node] > 0) {
                // A shorter overlap cannot displace an accepted longer one,
                // regardless of the substitution count.
                if (placement.overlap < best[seed.node].overlap) {
                    continue;
                }
            }
            placement.mismatches = countMismatches(sequence, placement);
            if (placement.mismatches < 0) {
                continue;
            }
            NodePlacement& previous = best[seed.node];
            if (state[seed.node] > 0) {
                if (placement.overlap < previous.overlap) {
                    continue;
                }
                if (placement.overlap == previous.overlap) {
                    if (placement.mismatches > previous.mismatches) {
                        continue;
                    }
                    if (placement.mismatches == previous.mismatches) {
                        if (samePlacementCoordinates(placement, previous)) {
                            continue;
                        }
                        if (placement.start == previous.start) {
                            // A palindromic read has two strand labels for the
                            // same bases, not two different repeat placements.
                            if (nodes[seed.node].sequence == nodes[seed.node].reverse) {
                                continue;
                            }
                        }
                        state[seed.node] = 2;
                        continue;
                    }
                }
            }
            previous = placement;
            state[seed.node] = 1;
        }
    }
    std::vector<NodePlacement> placements;
    placements.reserve(nodes.size());
    for (size_t node = 0; node < nodes.size(); ++node) {
        if (state[node] == 1) {
            placements.push_back(best[node]);
        }
    }
    return placements;
}

/**
 * Combine original read placements without double-counting reads or fragment votes.
 *
 * :param source: Equivalent contig in either orientation.
 * :type source: const Contig&
 * :param target: Contig receiving placements and recomputed base votes.
 * :type target: Contig&
 * :returns: No return value.
 * :rtype: void
 * :raises std::invalid_argument: Contig sequences are not equal on either strand.
 */
void mergeAssemblyLayouts(const Contig& source, Contig& target) {
    if (source.layout.empty()) {
        return;
    }
    bool reflected = false;
    if (source.sequence != target.sequence) {
        if (reverseComplement(source.sequence) != target.sequence) {
            throw std::invalid_argument("Cannot merge layouts of different contig sequences");
        }
        reflected = true;
    }
    std::set<std::string> seen;
    for (const ReadPlacement& placement : target.layout) {
        seen.insert(placement.readKey);
    }
    for (const ReadPlacement& original : source.layout) {
        if (!seen.insert(original.readKey).second) {
            continue;
        }
        ReadPlacement placement = original;
        if (reflected) {
            placement.start = target.sequence.size() - placement.start - placement.length;
            placement.reverse = !placement.reverse;
            for (auto& substitution : placement.substitutions) {
                substitution.first = placement.length - substitution.first - 1;
                std::string base(1, substitution.second);
                substitution.second = reverseComplement(base)[0];
            }
            std::reverse(placement.substitutions.begin(), placement.substitutions.end());
        }
        target.layout.push_back(std::move(placement));
    }
    target.baseVotes.assign(target.sequence.size(), {0, 0, 0, 0});
    std::unordered_map<std::string, std::vector<std::pair<size_t, size_t>>> previous;
    for (const ReadPlacement& placement : target.layout) {
        auto& intervals = previous[placement.fragment];
        size_t substitution = 0;
        for (size_t offset = 0; offset < placement.length; ++offset) {
            size_t position = placement.start + offset;
            char base = target.sequence[position];
            if (substitution < placement.substitutions.size()) {
                if (placement.substitutions[substitution].first == offset) {
                    base = placement.substitutions[substitution].second;
                    ++substitution;
                }
            }
            if (alreadyVoted(position, intervals)) {
                continue;
            }
            size_t code = BASES.find(base);
            if (code < BASES.size()) {
                ++target.baseVotes[position][code];
            }
        }
        intervals.emplace_back(placement.start, placement.start + placement.length);
    }
}

}  // namespace sv2
