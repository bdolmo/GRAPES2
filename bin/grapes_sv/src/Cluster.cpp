#include "Cluster.h"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <set>
#include <string>
#include <tuple>

namespace sv2 {
namespace {

const Pos TOO_FAR = INT64_MAX;

// The soft clips of one junction are at the same position, give or take a few
// bases of microhomology or misalignment. Clips spread over the cluster
// window are not one junction.
const Pos CLIP_POSITION_MARGIN = 5;

// Clips with bases worse than this are mostly low-quality read ends, not
// junctions (on an exome, two thirds of the clips of the clusters that only
// assembled the reference, against 3% of those of passing calls).
const double MIN_PEAK_CLIP_QUALITY = 20;

/**
 * Upper median. The vector is a copy, so it can be sorted.
 *
 * :param values: Values used by the calculation, in their original order.
 * :type values: std::vector<Pos>
 *
 * :returns: Upper median. The vector is a copy, so it can be sorted.
 * :rtype: Pos
 */
Pos medianOf(std::vector<Pos> values) {
    std::sort(values.begin(), values.end());
    return values[values.size() / 2];
}

/**
 * Smallest Of for the current analysis inputs.
 *
 * :param values: Values used by the calculation, in their original order.
 * :type values: const std::vector<Pos>&
 *
 * :returns: Smallest Of for the current analysis inputs.
 * :rtype: Pos
 */
Pos smallestOf(const std::vector<Pos>& values) {
    return *std::min_element(values.begin(), values.end());
}

/**
 * Largest Of for the current analysis inputs.
 *
 * :param values: Values used by the calculation, in their original order.
 * :type values: const std::vector<Pos>&
 *
 * :returns: Largest Of for the current analysis inputs.
 * :rtype: Pos
 */
Pos largestOf(const std::vector<Pos>& values) {
    return *std::max_element(values.begin(), values.end());
}

/**
 * Order of use: precise links (0), then pairs (1), then unlinked clips (2).
 *
 * :param evidence: Evidence observation being classified or attached to a candidate.
 * :type evidence: const Evidence&
 *
 * :returns: Order of use: precise links (0), then pairs (1), then unlinked clips (2).
 * :rtype: int
 */
int evidencePriority(const Evidence& evidence) {
    if (!evidence.hasPartner()) {
        return 2;
    }
    if (evidence.kind == EvidenceKind::Pair) {
        return 1;
    }
    return 0;
}

/** Compares two indices of Scan::evidence by the evidence they refer to. */
class EvidenceOrder {
public:
    /**
     * Initialize Evidence Order and retain the supplied inputs.
     *
     * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
     * :type scan: const Scan&
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: None
     */
    explicit EvidenceOrder(const Scan& scan) : scan_(scan) {}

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
        const Evidence& left = scan_.evidence[leftIndex];
        const Evidence& right = scan_.evidence[rightIndex];

        int leftPriority = evidencePriority(left);
        int rightPriority = evidencePriority(right);
        if (leftPriority != rightPriority) {
            return leftPriority < rightPriority;
        }
        if (left.first.sortKey() != right.first.sortKey()) {
            return left.first.sortKey() < right.first.sortKey();
        }
        if (left.second.sortKey() != right.second.sortKey()) {
            return left.second.sortKey() < right.second.sortKey();
        }
        return left.fragment < right.fragment;
    }

private:
    const Scan& scan_;
};

/** Finds the candidates with a cut near a position, without checking them all. */
class CandidateIndex {
public:
    /**
     * Initialize Candidate Index and retain the supplied inputs.
     *
     * :param binWidth: Bin Width supplied to this operation.
     * :type binWidth: Pos
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: None
     */
    explicit CandidateIndex(Pos binWidth) : binWidth_(binWidth) {}

    /**
     * Add for the current analysis inputs.
     *
     * :param breakend: Oriented breakpoint, represented with a zero-based interbase
     *     coordinate.
     * :type breakend: const Breakend&
     * :param candidateIndex: Index of the candidate in the candidate vector.
     * :type candidateIndex: size_t
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: void
     */
    void add(const Breakend& breakend, size_t candidateIndex) {
        bins_[makeKey(breakend, 0)].push_back(candidateIndex);
    }

    /**
     * Candidates in the bin of the breakpoint and in the bins next to it.
     *
     * :param breakend: Oriented breakpoint, represented with a zero-based interbase
     *     coordinate.
     * :type breakend: const Breakend&
     *
     * :returns: Candidates in the bin of the breakpoint and in the bins next to it.
     * :rtype: std::vector<size_t>
     */
    std::vector<size_t> findNear(const Breakend& breakend) const {
        std::vector<size_t> found;
        for (int offset = -1; offset <= 1; ++offset) {
            auto bin = bins_.find(makeKey(breakend, offset));
            if (bin == bins_.end()) {
                continue;
            }
            found.insert(found.end(), bin->second.begin(), bin->second.end());
        }
        return found;
    }

private:
    using Key = std::tuple<int, char, Pos>;

    /**
     * Make Key for the current analysis inputs.
     *
     * :param breakend: Oriented breakpoint, represented with a zero-based interbase
     *     coordinate.
     * :type breakend: const Breakend&
     * :param offset: Offset supplied to this operation.
     * :type offset: int
     *
     * :returns: Make Key for the current analysis inputs.
     * :rtype: Key
     */
    Key makeKey(const Breakend& breakend, int offset) const {
        Pos bin = breakend.position / binWidth_ + offset;
        return Key(breakend.chromId, breakend.side, bin);
    }

    Pos binWidth_;
    std::map<Key, std::vector<size_t>> bins_;
};

/**
 * Distance between linked evidence and a candidate. Both breakpoints must be near.
 *
 * :param evidence: Evidence observation being classified or attached to a candidate.
 * :type evidence: const Evidence&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param maxDistance: Largest permitted genomic distance between matched breakpoints.
 * :type maxDistance: Pos
 *
 * :returns: Distance between linked evidence and a candidate. Both breakpoints must be
 *     near.
 * :rtype: Pos
 */
Pos linkedDistance(const Evidence& evidence, const Candidate& candidate, Pos maxDistance) {
    if (candidate.isOrphan) {
        return TOO_FAR;
    }
    // A pair next to the cuts of a split read or an indel must fit them
    bool pairNearCuts = evidence.kind == EvidenceKind::Pair && !candidate.seedIsPair;
    if (pairNearCuts) {
        if (!evidence.pairFitsJunction(candidate.seedFirst, candidate.seedSecond, maxDistance)) {
            return TOO_FAR;
        }
    }
    if (!areNear(evidence.first, candidate.seedFirst, maxDistance)) {
        return TOO_FAR;
    }
    if (!areNear(evidence.second, candidate.seedSecond, maxDistance)) {
        return TOO_FAR;
    }
    Pos firstDistance = std::llabs(evidence.first.position - candidate.seedFirst.position);
    Pos secondDistance = std::llabs(evidence.second.position - candidate.seedSecond.position);
    return firstDistance + secondDistance;
}

/**
 * Distance between an unlinked clip and the nearest breakpoint of a candidate.
 *
 * :param evidence: Evidence observation being classified or attached to a candidate.
 * :type evidence: const Evidence&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param maxDistance: Largest permitted genomic distance between matched breakpoints.
 * :type maxDistance: Pos
 *
 * :returns: Distance between an unlinked clip and the nearest breakpoint of a candidate.
 * :rtype: Pos
 */
Pos clipDistance(const Evidence& evidence, const Candidate& candidate, Pos maxDistance) {
    Pos distance = TOO_FAR;
    if (areNear(evidence.first, candidate.seedFirst, maxDistance)) {
        distance = std::llabs(evidence.first.position - candidate.seedFirst.position);
    }
    if (!candidate.isOrphan && areNear(evidence.first, candidate.seedSecond, maxDistance)) {
        Pos other = std::llabs(evidence.first.position - candidate.seedSecond.position);
        distance = std::min(distance, other);
    }
    return distance;
}

/**
 * Make Candidate for the current analysis inputs.
 *
 * :param evidence: Evidence observation being classified or attached to a candidate.
 * :type evidence: const Evidence&
 *
 * :returns: Make Candidate for the current analysis inputs.
 * :rtype: Candidate
 */
Candidate makeCandidate(const Evidence& evidence) {
    Candidate candidate;
    candidate.first = evidence.first;
    candidate.second = evidence.second;
    candidate.seedFirst = evidence.first;
    candidate.seedSecond = evidence.second;
    candidate.isOrphan = !evidence.hasPartner();
    candidate.seedIsPair = evidence.kind == EvidenceKind::Pair;
    return candidate;
}

/**
 * Add one observation to the candidates that it supports, or to a new one.
 *
 * :param evidenceIndex: Index of the observation in the scan evidence vector.
 * :type evidenceIndex: size_t
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param index: Search index or HTSlib alignment index used to locate matching
 *     observations.
 * :type index: CandidateIndex&
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: std::vector<Candidate>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void assignEvidence(
    size_t evidenceIndex,
    const Scan& scan,
    const Config& config,
    CandidateIndex& index,
    std::vector<Candidate>& candidates) {

    const Evidence& evidence = scan.evidence[evidenceIndex];
    Pos maxDistance = config.clusterWindow;
    if (evidence.kind == EvidenceKind::Pair) {
        maxDistance = scan.maxFragment;
    }

    bool found = false;
    size_t nearest = 0;
    Pos nearestDistance = TOO_FAR;
    std::set<size_t> linkedCandidates;  // linked candidates near an unlinked clip

    for (size_t candidateIndex : index.findNear(evidence.first)) {
        const Candidate& candidate = candidates[candidateIndex];
        Pos distance = TOO_FAR;
        if (evidence.hasPartner()) {
            distance = linkedDistance(evidence, candidate, maxDistance);
        } else {
            distance = clipDistance(evidence, candidate, config.clusterWindow);
            if (distance != TOO_FAR && !candidate.isOrphan) {
                linkedCandidates.insert(candidateIndex);
            }
        }
        if (distance < nearestDistance) {
            found = true;
            nearest = candidateIndex;
            nearestDistance = distance;
        }
    }

    // A clip cannot tell apart two junctions that share one cut. Give it to all
    // of them: the junction sequence will show which one it supports, and then
    // the read supports only one call (see useEachReadOnce).
    if (!linkedCandidates.empty()) {
        for (size_t candidateIndex : linkedCandidates) {
            candidates[candidateIndex].evidence.push_back(evidenceIndex);
        }
        return;
    }

    if (!found) {
        nearest = candidates.size();
        candidates.push_back(makeCandidate(evidence));
        index.add(evidence.first, nearest);
        if (evidence.hasPartner()) {
            index.add(evidence.second, nearest);
        }
    }
    candidates[nearest].evidence.push_back(evidenceIndex);
}

/**
 * Set the breakpoints of a candidate, and their uncertainty, from its evidence.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void setPositions(Candidate& candidate, const Scan& scan) {
    std::vector<Pos> firstPrecise;
    std::vector<Pos> secondPrecise;
    std::vector<Pos> firstLinked;
    std::vector<Pos> secondLinked;

    for (size_t evidenceIndex : candidate.evidence) {
        const Evidence& evidence = scan.evidence[evidenceIndex];
        if (!evidence.hasPartner()) {
            if (candidate.isOrphan) {
                firstPrecise.push_back(evidence.first.position);
            }
            continue;
        }
        firstLinked.push_back(evidence.first.position);
        secondLinked.push_back(evidence.second.position);
        if (evidence.kind != EvidenceKind::Pair) {
            firstPrecise.push_back(evidence.first.position);
            secondPrecise.push_back(evidence.second.position);
        }
    }

    // Pairs only give approximate positions: use them if there is nothing better
    std::vector<Pos> firstPositions = firstPrecise;
    if (firstPositions.empty()) {
        firstPositions = firstLinked;
    }
    std::vector<Pos> secondPositions = secondPrecise;
    if (secondPositions.empty()) {
        secondPositions = secondLinked;
    }

    candidate.first.position = medianOf(firstPositions);
    candidate.firstLow = smallestOf(firstPositions) - candidate.first.position;
    candidate.firstHigh = largestOf(firstPositions) - candidate.first.position;
    if (!secondPositions.empty()) {
        candidate.second.position = medianOf(secondPositions);
        candidate.secondLow = smallestOf(secondPositions) - candidate.second.position;
        candidate.secondHigh = largestOf(secondPositions) - candidate.second.position;
    }

    // The end of a read of a pair can be up to a fragment away from the cut.
    // This is also true when there are only precise links, so their range is
    // wide too, unless remapping finds the exact cuts.
    bool allLinksUsed = firstPositions == firstLinked && !candidate.isOrphan;
    if (allLinksUsed) {
        candidate.firstLow -= scan.maxFragment;
        candidate.firstHigh += scan.maxFragment;
        candidate.secondLow -= scan.maxFragment;
        candidate.secondHigh += scan.maxFragment;
    }
}

/**
 * The different fragments that make a cluster: those that link both breakpoints (split
 * reads, pairs, indels), or the clips of a cluster of unlinked clips. Clips near
 * a linked cluster are given to it, but they may belong to another junction,
 * so they do not count here. The weak pairs of a deletion do not count either:
 * they show where to look, but are not enough alone.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: The different fragments that make a cluster: those that link both breakpoints
 *     (split reads, pairs, indels), or the clips of a cluster of unlinked clips.
 * :rtype: int
 */
int countClusterFragments(const Candidate& candidate, const Scan& scan) {
    std::set<std::string> fragments;
    for (size_t evidenceIndex : candidate.evidence) {
        const Evidence& evidence = scan.evidence[evidenceIndex];
        if (evidence.isWeakDeletionPair()) {
            continue;
        }
        if (!candidate.isOrphan && !evidence.hasPartner()) {
            continue;
        }
        fragments.insert(evidence.fragment);
    }
    return static_cast<int>(fragments.size());
}

/**
 * True if all the evidence of the cluster are soft clips.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: True when the cluster has only soft clips; otherwise false.
 * :rtype: bool
 */
bool hasOnlyClips(const Candidate& candidate, const Scan& scan) {
    for (size_t evidenceIndex : candidate.evidence) {
        const Evidence& evidence = scan.evidence[evidenceIndex];
        if (evidence.kind == EvidenceKind::ClipLeft) {
            continue;
        }
        if (evidence.kind == EvidenceKind::ClipRight) {
            continue;
        }
        return false;
    }
    return true;
}

/**
 * True if a clip is good enough to show where a junction is.
 *
 * :param evidence: One soft clip of the cluster.
 * :type evidence: const Evidence&
 *
 * :returns: True when it is a soft clip whose clipped bases have a mean
 *     quality of at least MIN_PEAK_CLIP_QUALITY; otherwise false.
 * :rtype: bool
 */
bool isPeakClip(const Evidence& evidence) {
    bool isClip = false;
    if (evidence.kind == EvidenceKind::ClipLeft) {
        isClip = true;
    }
    if (evidence.kind == EvidenceKind::ClipRight) {
        isClip = true;
    }
    if (!isClip) {
        return false;
    }
    if (evidence.clipQuality < MIN_PEAK_CLIP_QUALITY) {
        return false;
    }
    return true;
}

/**
 * True if two clips point to the same junction: same side of the same
 * chromosome, at most CLIP_POSITION_MARGIN bases apart.
 *
 * :param left: One soft clip.
 * :type left: const Evidence&
 * :param right: Another soft clip.
 * :type right: const Evidence&
 *
 * :returns: True when both clips are at the same junction; otherwise false.
 * :rtype: bool
 */
bool clipsAtSamePosition(const Evidence& left, const Evidence& right) {
    if (left.kind != right.kind) {
        return false;
    }
    if (left.first.chromId != right.first.chromId) {
        return false;
    }
    Pos distance = std::llabs(left.first.position - right.first.position);
    if (distance > CLIP_POSITION_MARGIN) {
        return false;
    }
    return true;
}

}  // namespace

/**
 * The most fragments with a good clip at one position of a candidate (other
 * evidence is not counted). As with split reads, the clips of a junction
 * point to one position, while clips of low-quality read ends are spread
 * over the cluster window.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: The largest number of different fragments whose good clips are
 *     within CLIP_POSITION_MARGIN bases of one of them.
 * :rtype: int
 */
int countClipPeak(const Candidate& candidate, const Scan& scan) {
    std::vector<const Evidence*> goodClips;
    for (size_t evidenceIndex : candidate.evidence) {
        const Evidence& evidence = scan.evidence[evidenceIndex];
        if (isPeakClip(evidence)) {
            goodClips.push_back(&evidence);
        }
    }

    size_t largest = 0;
    for (const Evidence* center : goodClips) {
        std::set<std::string> fragments;
        for (const Evidence* other : goodClips) {
            if (clipsAtSamePosition(*center, *other)) {
                fragments.insert(other->fragment);
            }
        }
        largest = std::max(largest, fragments.size());
    }
    return static_cast<int>(largest);
}

namespace {

/**
 * True if a cluster has enough fragments to be a candidate (--min-support).
 * A cluster of clips alone needs them clipped at one position, with good
 * bases (countClipPeak).
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the cluster is a candidate; otherwise false.
 * :rtype: bool
 */
bool isUsableCluster(const Candidate& candidate, const Scan& scan, const Config& config) {
    if (countClusterFragments(candidate, scan) < config.minSupport) {
        return false;
    }
    if (!hasOnlyClips(candidate, scan)) {
        return true;
    }
    if (countClipPeak(candidate, scan) < config.minSupport) {
        return false;
    }
    return true;
}

/**
 * Comes Before for the current analysis inputs.
 *
 * :param left: Left Candidate value compared, combined or updated by this operation.
 * :type left: const Candidate&
 * :param right: Right Candidate value compared, combined or updated by this operation.
 * :type right: const Candidate&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool comesBefore(const Candidate& left, const Candidate& right) {
    if (left.first.sortKey() != right.first.sortKey()) {
        return left.first.sortKey() < right.first.sortKey();
    }
    return left.second.sortKey() < right.second.sortKey();
}

/**
 * Cluster the observations in this order.
 *
 * :param order: Evidence indices in the order used to seed and extend clusters.
 * :type order: std::vector<size_t>
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: Candidate junctions with the annotations produced by this stage.
 * :rtype: std::vector<Candidate>
 */
std::vector<Candidate> clusterInOrder(
    std::vector<size_t> order, const Scan& scan, const Config& config) {

    std::stable_sort(order.begin(), order.end(), EvidenceOrder(scan));
    Pos binWidth = std::max<Pos>(config.clusterWindow, scan.maxFragment);
    /**
     * Index for the current analysis inputs.
     *
     * :returns: Index for the current analysis inputs.
     * :rtype: CandidateIndex
     */
    CandidateIndex index(binWidth);
    std::vector<Candidate> candidates;
    for (size_t evidenceIndex : order) {
        assignEvidence(evidenceIndex, scan, config, index, candidates);
    }
    return candidates;
}

/**
 * The unlinked clips of a candidate.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: The unlinked clips of a candidate.
 * :rtype: std::vector<size_t>
 */
std::vector<size_t> unlinkedClips(const Candidate& candidate, const Scan& scan) {
    std::vector<size_t> clips;
    for (size_t evidenceIndex : candidate.evidence) {
        if (!scan.evidence[evidenceIndex].hasPartner()) {
            clips.push_back(evidenceIndex);
        }
    }
    return clips;
}

}  // namespace

/**
 * Group observations with the same breakpoints and sides.
 *
 * Each group keeps the breakpoints of its first observation (its seed), and others must
 * be near that seed. So a chain of nearby observations cannot join two events.
 * Groups that only have weak pairs of a deletion are left out.
 *
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: Candidate junctions with the annotations produced by this stage.
 * :rtype: std::vector<Candidate>
 */
std::vector<Candidate> clusterEvidence(const Scan& scan, const Config& config) {
    std::vector<size_t> order;
    for (size_t i = 0; i < scan.evidence.size(); ++i) {
        order.push_back(i);
    }
    std::vector<Candidate> candidates = clusterInOrder(order, scan, config);

    // A cluster needs as many fragments as a call (--min-support): smaller ones
    // are noise, and are not processed nor written. A cluster of clips alone
    // needs them at one position (isUsableCluster). The clips given to a linked
    // cluster that is too small can still show a junction without it, as for a
    // junction without split reads: they are clustered again, alone.
    std::vector<Candidate> usable;
    std::vector<size_t> freedClips;
    for (const Candidate& candidate : candidates) {
        if (isUsableCluster(candidate, scan, config)) {
            usable.push_back(candidate);
        } else if (!candidate.isOrphan) {
            std::vector<size_t> clips = unlinkedClips(candidate, scan);
            freedClips.insert(freedClips.end(), clips.begin(), clips.end());
        }
    }
    for (const Candidate& candidate : clusterInOrder(freedClips, scan, config)) {
        if (isUsableCluster(candidate, scan, config)) {
            usable.push_back(candidate);
        }
    }

    for (Candidate& candidate : usable) {
        setPositions(candidate, scan);
    }
    std::sort(usable.begin(), usable.end(), comesBefore);
    return usable;
}

}  // namespace sv2
