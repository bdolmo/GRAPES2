#include "SharedReads.h"
#include "Genotype.h"

#include <algorithm>
#include <cstddef>
#include <map>
#include <set>
#include <string>

namespace sv2 {
namespace {

const double MAX_SHARED_FRACTION = 0.5;

/**
 * Fragments that show both breakpoints. A soft clip only shows one.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: Fragments that show both breakpoints. A soft clip only shows one.
 * :rtype: size_t
 */
size_t countLinks(const Candidate& candidate) {
    std::set<std::string> links;
    links.insert(candidate.splitFragments.begin(), candidate.splitFragments.end());
    links.insert(candidate.pairFragments.begin(), candidate.pairFragments.end());
    links.insert(candidate.indelFragments.begin(), candidate.indelFragments.end());
    return links.size();
}

/** Orders the indices of the candidates, with the best one first. */
class BestFirst {
public:
    /**
     * Initialize Best First and retain the supplied inputs.
     *
     * :param candidates: Candidate junctions being discovered, refined, linked or written.
     * :type candidates: const std::vector<Candidate>&
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: None
     */
    explicit BestFirst(const std::vector<Candidate>& candidates) : candidates_(candidates) {}

    /**
     * Apply the comparison or ownership operation declared by this operator.
     *
     * :param leftIndex: Index of the first observation or candidate being compared.
     * :type leftIndex: size_t
     * :param rightIndex: Index of the second observation or candidate being compared.
     * :type rightIndex: size_t
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool operator()(size_t leftIndex, size_t rightIndex) const {
        const Candidate& left = candidates_[leftIndex];
        const Candidate& right = candidates_[rightIndex];

        size_t leftLinks = countLinks(left);
        size_t rightLinks = countLinks(right);
        if (leftLinks != rightLinks) {
            return leftLinks > rightLinks;
        }
        if (left.altFragments.size() != right.altFragments.size()) {
            return left.altFragments.size() > right.altFragments.size();
        }
        // An event in one chromosome is more likely
        bool leftIsLocal = left.first.chromId == left.second.chromId;
        bool rightIsLocal = right.first.chromId == right.second.chromId;
        if (leftIsLocal != rightIsLocal) {
            return leftIsLocal;
        }
        return leftIndex < rightIndex;
    }

private:
    const std::vector<Candidate>& candidates_;
};

/**
 * True if a breakpoint of one candidate is also a breakpoint of the other one.
 *
 * :param one: One Candidate value compared, combined or updated by this operation.
 * :type one: const Candidate&
 * :param other: Other Candidate value compared, combined or updated by this operation.
 * :type other: const Candidate&
 * :param maxDistance: Largest permitted genomic distance between matched breakpoints.
 * :type maxDistance: Pos
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool haveCommonCut(const Candidate& one, const Candidate& other, Pos maxDistance) {
    for (const Breakend& cut : one.knownBreakends()) {
        for (const Breakend& otherCut : other.knownBreakends()) {
            if (areNear(cut, otherCut, maxDistance)) {
                return true;
            }
        }
    }
    return false;
}

/**
 * True if most fragments of the smaller candidate are also in the other one.
 *
 * :param one: One Candidate value compared, combined or updated by this operation.
 * :type one: const Candidate&
 * :param other: Other Candidate value compared, combined or updated by this operation.
 * :type other: const Candidate&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool haveSameReads(const Candidate& one, const Candidate& other) {
    size_t shared = 0;
    for (const std::string& fragment : one.altFragments) {
        if (other.altFragments.count(fragment) > 0) {
            ++shared;
        }
    }
    size_t smaller = std::min(one.altFragments.size(), other.altFragments.size());
    return shared > smaller * MAX_SHARED_FRACTION;
}

/** The reads taken by the calls so far. */
struct TakenReads {
    std::map<std::string, std::string> events;  // the event of the call that took each one
    std::set<std::string> splits;               // those that were split reads of that call
};

/**
 * True if the read can no longer count for this candidate: a call of another
 * event took it, and it does not show both junctions. A split read of two calls
 * crosses both junctions itself, so it supports both, as do the reads that
 * cross several junctions of one event.
 *
 * :param fragment: Read-group and query-name key shared by both mates and supplementary
 *     records.
 * :type fragment: const std::string&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param event: Event identifier or event hypothesis being evaluated.
 * :type event: const std::string&
 * :param taken: Fragment-to-event ownership already assigned to higher-ranked candidates.
 * :type taken: const TakenReads&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isTakenFrom(
    const std::string& fragment, const Candidate& candidate,
    const std::string& event, const TakenReads& taken) {

    auto owner = taken.events.find(fragment);
    if (owner == taken.events.end() || owner->second == event) {
        return false;
    }
    bool splitInBoth = candidate.splitFragments.count(fragment) > 0
                    && taken.splits.count(fragment) > 0;
    return !splitInBoth;
}

/**
 * The event of a candidate, to tell which reads it can share: its EVENT if it
 * is linked to other candidates, or only itself.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param index: Search index or HTSlib alignment index used to locate matching
 *     observations.
 * :type index: size_t
 *
 * :returns: The event of a candidate, to tell which reads it can share: its EVENT if it is
 *     linked to other candidates, or only itself.
 * :rtype: std::string
 */
std::string eventOf(const Candidate& candidate, size_t index) {
    if (!candidate.event.empty()) {
        return candidate.event;
    }
    return "candidate " + std::to_string(index);
}

/**
 * Remove the reads that the candidate can no longer count from all its counts.
 * Returns how many supporting reads were removed.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param event: Event identifier or event hypothesis being evaluated.
 * :type event: const std::string&
 * :param taken: Fragment-to-event ownership already assigned to higher-ranked candidates.
 * :type taken: const TakenReads&
 *
 * :returns: Remove the reads that the candidate can no longer count from all its counts.
 *     Returns how many supporting reads were removed.
 * :rtype: size_t
 */
size_t removeTakenReads(Candidate& candidate, const std::string& event, const TakenReads& taken) {
    std::set<std::string> lost;
    for (const std::string& fragment : candidate.altFragments) {
        if (isTakenFrom(fragment, candidate, event, taken)) {
            lost.insert(fragment);
        }
    }
    for (const std::string& fragment : candidate.realignedFragments) {
        if (isTakenFrom(fragment, candidate, event, taken)) {
            lost.insert(fragment);
        }
    }
    std::set<std::string>* counts[] = {
        &candidate.altFragments, &candidate.splitFragments, &candidate.clipFragments,
        &candidate.leftClipFragments, &candidate.rightClipFragments,
        &candidate.pairFragments, &candidate.indelFragments,
        &candidate.realignedFragments};
    for (std::set<std::string>* count : counts) {
        for (const std::string& fragment : lost) {
            count->erase(fragment);
        }
    }
    return lost.size();
}

}  // namespace

/**
 * Keep one candidate for the same reads.
 *
 * If a breakpoint is in a repeat, the clipped part of the reads aligns to many places,
 * and each of them can become a candidate. They have one breakpoint in common, and the
 * same reads, so at most one is true. The one with most links (split reads, pairs
 * and indels) is kept. The others get the SharedReads filter.
 *
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: std::vector<Candidate>&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void filterSharedReads(std::vector<Candidate>& candidates, const Config& config) {
    std::vector<size_t> order;
    for (size_t i = 0; i < candidates.size(); ++i) {
        if (candidates[i].passes()) {
            order.push_back(i);
        }
    }
    std::sort(order.begin(), order.end(), BestFirst(candidates));

    std::vector<size_t> kept;
    for (size_t index : order) {
        Candidate& candidate = candidates[index];
        for (size_t keptIndex : kept) {
            Candidate& better = candidates[keptIndex];
            bool isSame = haveCommonCut(candidate, better, config.clusterWindow)
                       && haveSameReads(candidate, better);
            if (isSame) {
                candidate.filters.insert("SharedReads");
                // Only a tie leaves doubt about the one that is kept
                if (countLinks(candidate) == countLinks(better)) {
                    ++better.equalAlternatives;
                }
                break;
            }
        }
        if (candidate.passes()) {
            kept.push_back(index);
        }
    }
}

/**
 * Count each read in one call only.
 *
 * A read can be given to several candidates: a clip fits every junction at its
 * breakpoint, and the pairs of one junction can look like another one nearby. The
 * passing candidates take their reads best first (most links, then most
 * reads); a read already taken by a call of another event does not count for
 * the others. Two calls keep a read they share if it is a split read of both
 * (it crosses both junctions itself), or if they are one event (EVENT). A candidate left
 * with fewer than --min-support reads gets the LowSupport filter, and the
 * genotype of the others is computed again with the reads they keep.
 *
 * Run it after the events are linked: two variants on the same reads are phased
 * by those shared reads.
 *
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: std::vector<Candidate>&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void useEachReadOnce(std::vector<Candidate>& candidates, const Config& config) {
    std::vector<size_t> order;
    for (size_t i = 0; i < candidates.size(); ++i) {
        if (candidates[i].passes()) {
            order.push_back(i);
        }
    }
    std::sort(order.begin(), order.end(), BestFirst(candidates));

    TakenReads taken;
    for (size_t index : order) {
        Candidate& candidate = candidates[index];
        std::string event = eventOf(candidate, index);
        size_t removed = removeTakenReads(candidate, event, taken);
        if (removed > 0) {
            if (candidate.altFragments.size() < static_cast<size_t>(config.minSupport)) {
                candidate.filters.insert("LowSupport");
            } else {
                // The genotype filters are set again from the reads that are left
                candidate.filters.erase("HomRef");
                candidate.filters.erase("LowQual");
                setGenotype(candidate, config);
            }
        }
        for (const std::string& fragment : candidate.altFragments) {
            taken.events.emplace(fragment, event);
        }
        for (const std::string& fragment : candidate.realignedFragments) {
            taken.events.emplace(fragment, event);
        }
        taken.splits.insert(candidate.splitFragments.begin(), candidate.splitFragments.end());
    }
}

}  // namespace sv2
