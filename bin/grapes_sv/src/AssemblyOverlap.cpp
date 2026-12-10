#include "AssemblyLayout.h"
#include "Sequence.h"

#include <algorithm>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

/** @file Seed-indexed, substitution-tolerant overlap assembly with fragment consensus. */

namespace sv2 {
namespace {

const std::string BASES = "ACGT";
constexpr size_t EXTENSION_CACHE_BYTES = 1024 * 1024;

/** A pure extension result, reusable while the read index and thresholds stay fixed. */
struct CachedExtension {
    std::string sequence;
    std::string stop;
    size_t available = 0;
    bool changed = false;
};

/**
 * Check whether any full read placement supports a position.
 *
 * :param votes: A, C, G, T fragment counts.
 * :type votes: const std::array<size_t, 4>&
 * :returns: True if at least one fragment voted.
 * :rtype: bool
 */
bool hasVotes(const std::array<size_t, 4>& votes) {
    for (size_t count : votes) {
        if (count > 0) {
            return true;
        }
    }
    return false;
}

struct ConsensusBase {
    char base = 'N';
    size_t support = 0;
    size_t secondSupport = 0;
    size_t total = 0;
    bool ambiguous = false;
};

/**
 * Choose the best-supported base and detect a supported competing branch.
 *
 * :param votes: Independent-fragment A, C, G, T counts.
 * :type votes: const std::array<size_t, 4>&
 * :param config: Minimum support and competing-allele fraction.
 * :type config: const Config&
 * :returns: Winning base, support and branch status; ties are branches.
 * :rtype: ConsensusBase
 */
ConsensusBase chooseBase(const std::array<size_t, 4>& votes, const Config& config) {
    ConsensusBase choice;
    for (size_t base = 0; base < votes.size(); ++base) {
        size_t count = votes[base];
        choice.total += count;
        if (count > choice.support) {
            choice.secondSupport = choice.support;
            choice.support = count;
            choice.base = BASES[base];
        } else if (count > choice.secondSupport) {
            choice.secondSupport = count;
        }
    }
    if (choice.secondSupport == 0) {
        return choice;
    }
    if (choice.support * 2 <= choice.total) {
        choice.ambiguous = true;
        return choice;
    }
    if (choice.secondSupport == choice.support) {
        choice.ambiguous = true;
        return choice;
    }
    if (choice.secondSupport >= static_cast<size_t>(config.assemblyMinBaseSupport)) {
        double fraction = static_cast<double>(choice.secondSupport) / choice.total;
        if (fraction >= config.assemblyBranchFraction) {
            choice.ambiguous = true;
        }
    }
    return choice;
}

/**
 * Correct substitutions only where fragment votes agree without a supported branch.
 *
 * :param sequence: Contig updated in place.
 * :type sequence: std::string&
 * :param votes: Counts over the contig and potential extension.
 * :type votes: const std::vector<std::array<size_t, 4>>&
 * :param config: Consensus thresholds.
 * :type config: const Config&
 * :param first: First position with a complete voting window.
 * :type first: size_t
 * :returns: True if at least one base changed.
 * :rtype: bool
 */
bool polish(std::string& sequence, const std::vector<std::array<size_t, 4>>& votes,
            const Config& config, size_t first = 0) {
    bool changed = false;
    for (size_t position = first; position < sequence.size(); ++position) {
        ConsensusBase choice = chooseBase(votes[position], config);
        if (choice.ambiguous) {
            continue;
        }
        if (choice.support < static_cast<size_t>(config.assemblyMinBaseSupport)) {
            continue;
        }
        if (choice.base != sequence[position]) {
            sequence[position] = choice.base;
            changed = true;
        }
    }
    return changed;
}

class OverlapAssembler {
public:
    /**
     * Build the shared read index once per candidate.
     *
     * :param reads: Recruited reads retained through assembly.
     * :type reads: const std::vector<Read>&
     * :param config: Assembly limits.
     * :type config: const Config&
     * :returns: Initialized assembler.
     * :rtype: OverlapAssembler
     */
    OverlapAssembler(const std::vector<Read>& reads, const Config& config)
        : reads(reads), config(config), nodes(makeAssemblyNodes(reads, config)), index(nodes, config) {
        for (const Read& read : reads) {
            if (read.isEvidence) {
                evidenceFragments.insert(read.fragment);
            }
        }
    }

    /**
     * Extend evidence-first seeds and retain distinct contigs with full read layouts.
     *
     * As with fermi-lite, only contigs holding a read with SV evidence are
     * kept. A read without evidence can still seed one: at a branch, the
     * alternative allele may be reached only from the reads past the breakpoint.
     *
     * :returns: At most maxContigs contigs in deterministic seed order.
     * :rtype: std::vector<Contig>
     */
    std::vector<Contig> assemble() {
        std::vector<Contig> contigs;
        std::set<std::string> seen;
        size_t attempts = 0;
        for (size_t seed = 0; seed < nodes.size(); ++seed) {
            if (attempts >= static_cast<size_t>(config.maxContigs)) {
                break;
            }
            if (nodes[seed].used) {
                continue;
            }
            nodes[seed].used = true;
            ++attempts;
            std::string seedSequence = nodes[seed].sequence;
            if (!contigs.empty()) {
                if (coveredAfterPolishing(seedSequence, contigs)) {
                    continue;
                }
            }
            Contig contig = assembleFrom(seedSequence);
            if (contig.sequence.size() < static_cast<size_t>(2 * config.minAnchor)) {
                continue;
            }
            // A contig without evidence is reference sequence near the
            // breakpoint: it cannot support the SV and only costs remapping.
            if (!hasEvidence(contig)) {
                continue;
            }
            std::string canonical = strandNeutral(contig.sequence);
            if (seen.insert(canonical).second) {
                contigs.push_back(std::move(contig));
            }
        }
        return contigs;
    }

private:
    /**
     * True if a fragment of the contig holds evidence of the SV.
     *
     * :param contig: Assembled contig with its fragment identities.
     * :type contig: const Contig&
     * :returns: True when at least one contig fragment is an evidence fragment.
     * :rtype: bool
     */
    bool hasEvidence(const Contig& contig) const {
        for (const std::string& fragment : contig.fragments) {
            if (evidenceFragments.count(fragment) > 0) {
                return true;
            }
        }
        return false;
    }

    /**
     * Extend both ends and avoid recounting an already finalized identical sequence.
     *
     * :param seed: Starting sequence after any local consensus correction.
     * :type seed: const std::string&
     * :returns: Final consensus and layout, or an empty contig for a duplicate.
     * :rtype: Contig
     */
    Contig assembleFrom(const std::string& seed) {
        std::string sequence = seed;
        std::string leftStop;
        std::string rightStop;
        // The round cap bounds polishing if conflicting noisy reads oscillate.
        for (int round = 0; round < config.maxContigLength; ++round) {
            bool rightChanged = extend(sequence, rightStop);
            sequence = reverseComplement(sequence);
            bool leftChanged = extend(sequence, leftStop);
            sequence = reverseComplement(sequence);
            if (!rightChanged) {
                if (!leftChanged) {
                    break;
                }
            }
        }
        if (!finalizedSequences.insert(sequence).second) {
            // Final recruitment is deterministic and already marked these
            // nodes used. Repeating it cannot add support or change the output.
            Contig duplicate;
            return duplicate;
        }
        Contig contig = makeContig(sequence);
        contig.leftStop = leftStop;
        contig.rightStop = rightStop;
        return contig;
    }

    /**
     * Avoid rebuilding a known contig from a correctable noisy seed.
     *
     * This only suppresses redundant seeds. Reads exceeding the placement
     * mismatch limits still do not enter the reported layout or support.
     *
     * :param sequence: Seed, locally polished in both orientations.
     * :type sequence: std::string&
     * :param contigs: Previously assembled consensus sequences.
     * :type contigs: const std::vector<Contig>&
     * :returns: True if the corrected seed lies in a known contig.
     * :rtype: bool
     */
    bool coveredAfterPolishing(std::string& sequence, const std::vector<Contig>& contigs) const {
        for (int orientation = 0; orientation < 2; ++orientation) {
            auto placements = index.find(sequence, true, false);
            auto votes = makeAssemblyVotes(nodes, placements, sequence.size(), sequence);
            polish(sequence, votes, config);
            sequence = reverseComplement(sequence);
        }
        std::string reverse = reverseComplement(sequence);
        for (const Contig& contig : contigs) {
            if (contig.sequence.find(sequence) != std::string::npos) {
                return true;
            }
            if (contig.sequence.find(reverse) != std::string::npos) {
                return true;
            }
        }
        return false;
    }

    /**
     * Vote across compatible overlaps and append supported, unbranched bases.
     *
     * Only the last three read lengths can affect a terminal query: two for
     * seed retrieval and one for prefix-seed offsets. Cache that suffix so
     * independent seeds reaching the same end reuse its exact extension.
     *
     * :param sequence: Working contig, updated in place.
     * :type sequence: std::string&
     * :param stop: Reason extension stopped at this end.
     * :type stop: std::string&
     * :returns: True if extension or consensus correction changed the sequence.
     * :rtype: bool
     */
    bool extend(std::string& sequence, std::string& stop) {
        size_t first = 0;
        size_t window = 3 * index.longestRead;
        if (sequence.size() > window) {
            first = sequence.size() - window;
        }
        size_t available = 0;
        size_t limit = static_cast<size_t>(config.maxContigLength);
        if (sequence.size() < limit) {
            // Distinguish reaching the length limit from stopping before it.
            available = std::min(limit - sequence.size(), index.longestRead + 1);
        }
        std::string input = sequence.substr(first);
        auto cached = extensions.find(input);
        if (cached != extensions.end()) {
            if (cached->second.available == available) {
                sequence.replace(first, std::string::npos, cached->second.sequence);
                stop = cached->second.stop;
                return cached->second.changed;
            }
        }
        bool changed = extendUncached(sequence, stop);
        if (cached == extensions.end()) {
            size_t bytes = input.size() + sequence.size() - first + stop.size();
            if (bytes <= EXTENSION_CACHE_BYTES - extensionCacheBytes) {
                CachedExtension result;
                result.sequence = sequence.substr(first);
                result.stop = stop;
                result.available = available;
                result.changed = changed;
                extensions.emplace(std::move(input), std::move(result));
                extensionCacheBytes += bytes;
            }
        }
        return changed;
    }

    /**
     * Compute one extension without memoization.
     *
     * :param sequence: Working contig, updated by consensus and extension.
     * :type sequence: std::string&
     * :param stop: Extension stopping reason.
     * :type stop: std::string&
     * :returns: True if a base changed or the sequence grew.
     * :rtype: bool
     */
    bool extendUncached(std::string& sequence, std::string& stop) const {
        size_t limit = static_cast<size_t>(config.maxContigLength);
        auto placements = index.find(sequence, true, false);
        size_t voteLength = std::min(limit, sequence.size() + index.longestRead);
        size_t firstPolish = 0;
        if (sequence.size() > index.longestRead) {
            firstPolish = sequence.size() - index.longestRead;
        }
        auto votes = makeAssemblyVotes(nodes, placements, voteLength, sequence, firstPolish);
        bool changed = polish(sequence, votes, config, firstPolish);
        size_t initialLength = sequence.size();
        stop = "NO_COMPATIBLE_OVERLAP";
        for (size_t position = sequence.size(); position < voteLength; ++position) {
            ConsensusBase choice = chooseBase(votes[position], config);
            if (choice.ambiguous) {
                stop = "BRANCH";
                break;
            }
            if (choice.support < static_cast<size_t>(config.assemblyMinBaseSupport)) {
                if (choice.support > 0) {
                    stop = "LOW_SUPPORT";
                }
                break;
            }
            sequence.push_back(choice.base);
        }
        if (sequence.size() >= limit) {
            stop = "LENGTH_LIMIT";
        }
        if (sequence.size() > initialLength) {
            changed = true;
        }
        return changed;
    }

    /**
     * Revalidate full-length placements against the final consensus before assigning support.
     *
     * :param sequence: Extended sequence before final polishing.
     * :type sequence: const std::string&
     * :returns: Contig with read identities, orientations and base votes.
     * :rtype: Contig
     */
    Contig makeContig(const std::string& sequence) {
        Contig contig;
        contig.sequence = sequence;
        auto placements = index.find(contig.sequence, false, true);
        auto votes = makeAssemblyVotes(nodes, placements, contig.sequence.size(), contig.sequence);
        bool changed = polish(contig.sequence, votes, config);
        if (changed) {
            // A consensus change can invalidate a previously tolerated read.
            placements = index.find(contig.sequence, false, true);
            votes = makeAssemblyVotes(nodes, placements, contig.sequence.size(), contig.sequence);
        }
        contig.baseVotes = std::move(votes);
        // A branch can stop before an extending read fits completely. Do not
        // emit terminal sequence with no full-length placement supporting it.
        size_t firstCovered = 0;
        size_t lastCovered = contig.sequence.size();
        while (firstCovered < lastCovered) {
            if (hasVotes(contig.baseVotes[firstCovered])) {
                break;
            }
            ++firstCovered;
        }
        while (lastCovered > firstCovered) {
            if (hasVotes(contig.baseVotes[lastCovered - 1])) {
                break;
            }
            --lastCovered;
        }
        if (firstCovered > 0 || lastCovered < contig.sequence.size()) {
            contig.sequence = contig.sequence.substr(firstCovered, lastCovered - firstCovered);
            contig.baseVotes = std::vector<std::array<size_t, 4>>(
                contig.baseVotes.begin() + firstCovered, contig.baseVotes.begin() + lastCovered);
            for (NodePlacement& placement : placements) {
                placement.start -= firstCovered;
            }
        }
        for (const NodePlacement& placement : placements) {
            AssemblyNode& node = nodes[placement.node];
            node.used = true;
            std::vector<std::pair<size_t, char>> substitutions;
            if (placement.mismatches > 0) {
                const std::string& oriented = index.sequenceFor(placement);
                for (size_t offset = 0; offset < oriented.size(); ++offset) {
                    if (oriented[offset] != contig.sequence[placement.start + offset]) {
                        substitutions.emplace_back(offset, oriented[offset]);
                    }
                }
            }
            for (size_t readIndex : node.reads) {
                const Read& read = reads[readIndex];
                ReadPlacement layout;
                layout.readKey = read.key;
                layout.fragment = read.fragment;
                layout.start = placement.start;
                layout.length = read.sequence.size();
                layout.mismatches = placement.mismatches;
                layout.substitutions = substitutions;
                layout.reverse = placement.reverse;
                if (read.sequence != node.sequence) {
                    layout.reverse = !layout.reverse;
                }
                contig.layout.push_back(std::move(layout));
                contig.fragments.insert(read.fragment);
            }
        }
        return contig;
    }

    std::unordered_map<std::string, CachedExtension> extensions;
    std::unordered_set<std::string> finalizedSequences;
    std::set<std::string> evidenceFragments;
    size_t extensionCacheBytes = 0;
    const std::vector<Read>& reads;
    const Config& config;
    std::vector<AssemblyNode> nodes;
    AssemblyIndex index;
};

}  // namespace

/**
 * Assemble substitution-tolerant overlaps with fragment-aware base consensus.
 *
 * :param reads: Recruited sequences and fragment identities.
 * :type reads: const std::vector<Read>&
 * :param config: Seed, mismatch, branch and resource limits.
 * :type config: const Config&
 * :returns: Contigs with verified ungapped layouts and independent-fragment votes.
 * :rtype: std::vector<Contig>
 */
std::vector<Contig> assembleWithOverlaps(const std::vector<Read>& reads, const Config& config) {
    OverlapAssembler assembler(reads, config);
    std::vector<Contig> contigs = assembler.assemble();
    return contigs;
}

}  // namespace sv2
