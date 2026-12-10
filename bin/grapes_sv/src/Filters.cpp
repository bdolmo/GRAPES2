#include "Filters.h"
#include "Intervals.h"
#include "Sequence.h"

#include <algorithm>

namespace sv2 {
namespace {

const int ANNOTATION_FLANK = 50;   // bases at each side of the junction

/**
 * Longest Run for the current analysis inputs.
 *
 * :param sequence: Nucleotide sequence in the orientation described by the operation.
 * :type sequence: const std::string&
 *
 * :returns: Longest Run for the current analysis inputs.
 * :rtype: int
 */
int longestRun(const std::string& sequence) {
    int longest = 0;
    int current = 0;
    char previous = 0;
    for (char base : sequence) {
        if (base == previous) {
            ++current;
        } else {
            current = 1;
        }
        longest = std::max(longest, current);
        previous = base;
    }
    return longest;
}

/**
 * Gc Fraction for the current analysis inputs.
 *
 * :param sequence: Nucleotide sequence in the orientation described by the operation.
 * :type sequence: const std::string&
 *
 * :returns: Gc Fraction for the current analysis inputs.
 * :rtype: double
 */
double gcFraction(const std::string& sequence) {
    if (sequence.empty()) {
        return 0;
    }
    int count = 0;
    for (char base : sequence) {
        if (base == 'G' || base == 'C') {
            ++count;
        }
    }
    return static_cast<double>(count) / sequence.size();
}

/**
 * Add Size Filter for the current analysis inputs.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addSizeFilter(Candidate& candidate, const Config& config) {
    if (!candidate.hasPartner() || candidate.first.chromId != candidate.second.chromId) {
        return;
    }
    // A replacement can have a small net change and still replace a large
    // interval, so the size is that of the larger allele.
    Pos insertedLength = static_cast<Pos>(candidate.inserted.size());
    Pos distance = candidate.second.position - candidate.first.position;
    Pos size = std::max(insertedLength, distance);

    if (size < config.minSize || size > config.maxSize) {
        candidate.filters.insert("Size");
    }
}

/**
 * Remapping can move a breakpoint into an excluded interval.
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
void addBlacklistFilter(Candidate& candidate, const Scan& scan) {
    for (const Breakend& cut : candidate.knownBreakends()) {
        if (isInside(cut, scan.excluded)) {
            candidate.filters.insert("Blacklist");
        }
    }
}

/**
 * True for a deletion or duplication that lies inside a tandem repeat: the
 * homology at the junction is at least as long as the event, so the junction
 * can slide along the whole repeat (e.g. 16 T removed from a run of 29 T).
 * This is a change in the length of a repeat; reads that end inside it fit the
 * shorter or longer allele almost by chance.
 *
 * :param candidate: Candidate junction with its type, cuts and homology.
 * :type candidate: const Candidate&
 *
 * :returns: True when the event is a repeat-length change.
 * :rtype: bool
 */
bool isRepeatLengthChange(const Candidate& candidate) {
    bool isDeletion = candidate.type == "DEL";
    bool isDuplication = candidate.type == "DUP";
    if (!isDeletion && !isDuplication) {
        return false;
    }
    Pos eventLength = candidate.second.position - candidate.first.position;
    if (eventLength <= 0) {
        return false;
    }
    Pos homologyLength = static_cast<Pos>(candidate.homology.size());
    if (homologyLength < eventLength) {
        return false;
    }
    return true;
}

}  // namespace

/**
 * Describe the sequence at both sides of the junction. Adds LowComplexity.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void annotateJunction(Candidate& candidate, const Config& config) {
    if (!candidate.isPrecise) {
        return;
    }
    int leftLength = std::min(ANNOTATION_FLANK, candidate.junctionLeft);
    int leftStart = candidate.junctionLeft - leftLength;
    std::string left = candidate.sequence.substr(leftStart, leftLength);
    std::string right = candidate.sequence.substr(candidate.junctionRight, ANNOTATION_FLANK);
    std::string both = left + right;

    // The lower entropy shows a problem that is only at one side
    candidate.entropy = std::min(shannonEntropy(left), shannonEntropy(right));
    candidate.gcFraction = gcFraction(both);
    candidate.homopolymer = longestRun(both);

    if (candidate.entropy < config.minEntropy) {
        candidate.filters.insert("LowComplexity");
    }
    if (isRepeatLengthChange(candidate)) {
        candidate.filters.insert("LowComplexity");
    }
}

/**
 * Filters about the support: LowSupport, Unresolved and AssemblyFailed.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addSupportFilters(Candidate& candidate, const Config& config) {
    if (candidate.altFragments.size() < static_cast<size_t>(config.minSupport)) {
        candidate.filters.insert("LowSupport");
    }
    if (!candidate.isPrecise && candidate.pairFragments.empty()) {
        if (candidate.isOrphan) {
            candidate.filters.insert("Unresolved");
        } else {
            candidate.filters.insert("AssemblyFailed");
        }
    }
}

/**
 * Filters about the position: Size and Blacklist.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addPositionFilters(Candidate& candidate, const Scan& scan, const Config& config) {
    addSizeFilter(candidate, config);
    addBlacklistFilter(candidate, scan);
}

/**
 * Mark the candidates with a breakpoint in a masked region (--mask), such as the GIAB
 * difficult regions: repeats and segmental duplications. It is a warning, not
 * a filter: real variants happen there too. Run it on the final candidates.
 *
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: std::vector<Candidate>&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void markMaskedRegions(std::vector<Candidate>& candidates, const Scan& scan) {
    for (Candidate& candidate : candidates) {
        candidate.isMasked = false;
        for (const Breakend& cut : candidate.knownBreakends()) {
            if (isInside(cut, scan.masked)) {
                candidate.isMasked = true;
            }
        }
    }
}

}  // namespace sv2
