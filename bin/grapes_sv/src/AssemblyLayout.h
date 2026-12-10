#pragma once

#include "Assembly.h"

#include <array>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace sv2 {

/** Identical sequences share an index entry, but retain their read identities. */
struct AssemblyNode {
    std::string sequence;
    std::string reverse;
    std::vector<size_t> reads;
    std::vector<size_t> fragments;
    std::vector<size_t> sharedFragments;
    size_t privateFragments = 0;
    bool evidence = false;
    bool used = false;
};

/** A candidate ungapped placement of one distinct sequence. */
struct NodePlacement {
    size_t node = 0;
    size_t start = 0;
    size_t overlap = 0;
    int mismatches = 0;
    bool reverse = false;
};

/** One occurrence of a seed within an oriented read prefix. */
struct AssemblySeed {
    size_t node;
    size_t offset;
    bool reverse;
};

/** Compact prefix seeds locate candidate overlaps; full comparison decides acceptance. */
class AssemblyIndex {
public:
    /**
     * Index both orientations without copying sequences into hash buckets.
     *
     * :param nodes: Distinct read sequences, retained for the index lifetime.
     * :type nodes: const std::vector<AssemblyNode>&
     * :param config: Overlap and mismatch limits.
     * :type config: const Config&
     * :returns: Initialized index.
     * :rtype: AssemblyIndex
     */
    AssemblyIndex(const std::vector<AssemblyNode>& nodes, const Config& config);

    /**
     * Find one unambiguous placement per distinct read sequence.
     *
     * :param sequence: Current contig in the queried orientation.
     * :type sequence: const std::string&
     * :param tailOnly: Query two terminal read lengths to support unbiased tail polishing.
     * :type tailOnly: bool
     * :param fullOnly: Require the full read to fit inside the contig.
     * :type fullOnly: bool
     * :returns: Verified placements; equally good repeat placements are excluded.
     * :rtype: std::vector<NodePlacement>
     */
    std::vector<NodePlacement> find(const std::string& sequence, bool tailOnly, bool fullOnly) const;

    /**
     * Retrieve a cached oriented sequence.
     *
     * :param placement: Node and orientation to retrieve.
     * :type placement: const NodePlacement&
     * :returns: Borrowed read sequence.
     * :rtype: const std::string&
     */
    const std::string& sequenceFor(const NodePlacement& placement) const;

    /**
     * Count substitutions with early termination at the stricter mismatch limit.
     *
     * :param sequence: Contig being checked.
     * :type sequence: const std::string&
     * :param placement: Start, orientation and overlap length.
     * :type placement: const NodePlacement&
     * :returns: Substitution count, or -1 if a limit is exceeded.
     * :rtype: int
     */
    int countMismatches(const std::string& sequence, const NodePlacement& placement) const;

    size_t longestRead = 0;

private:
    /**
     * Add disjoint prefix seeds so substitutions need not hit the first seed.
     *
     * :param node: Node index.
     * :type node: size_t
     * :param reverse: Index its reverse orientation.
     * :type reverse: bool
     * :returns: None.
     * :rtype: void
     */
    void addSeeds(size_t node, bool reverse);

    const std::vector<AssemblyNode>& nodes;
    const Config& config;
    size_t seedLength = 0;
    size_t maxSeedHits = 0;
    std::unordered_map<uint32_t, std::vector<AssemblySeed>> seeds;
};

/**
 * Deduplicate sequences and separate private from shared fragment identities.
 *
 * :param reads: Original recruited reads.
 * :type reads: const std::vector<Read>&
 * :param config: Read eligibility limits.
 * :type config: const Config&
 * :returns: Evidence-first, deterministic seed order.
 * :rtype: std::vector<AssemblyNode>
 */
std::vector<AssemblyNode> makeAssemblyNodes(const std::vector<Read>& reads, const Config& config);

/**
 * Vote once per fragment per position over accepted read placements.
 *
 * Overlapping mates use the first deterministic placement at shared positions;
 * PCR copies sharing a fragment ID never increase the vote count.
 *
 * :param nodes: Deduplicated sequences and fragment memberships.
 * :type nodes: const std::vector<AssemblyNode>&
 * :param placements: Accepted oriented placements.
 * :type placements: const std::vector<NodePlacement>&
 * :param length: Number of positions to accumulate.
 * :type length: size_t
 * :param sequence: Current contig used as a temporary counting backbone.
 * :type sequence: const std::string&
 * :param first: First position needed by the caller; earlier columns stay zero.
 * :type first: size_t
 * :returns: A, C, G, T fragment counts at each position.
 * :rtype: std::vector<std::array<size_t, 4>>
 */
std::vector<std::array<size_t, 4>> makeAssemblyVotes(
    const std::vector<AssemblyNode>& nodes,
    const std::vector<NodePlacement>& placements,
    size_t length,
    const std::string& sequence,
    size_t first = 0);

/**
 * Merge layouts of identical contigs, reflecting opposite strands and recounting votes.
 *
 * :param source: Contig whose original read identities will be added.
 * :type source: const Contig&
 * :param target: Equivalent contig retaining its own orientation.
 * :type target: Contig&
 * :returns: No return value.
 * :rtype: void
 * :raises std::invalid_argument: Nonempty layouts belong to different contig sequences.
 */
void mergeAssemblyLayouts(const Contig& source, Contig& target);

}  // namespace sv2
