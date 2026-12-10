#include "Events.h"
#include "Genotype.h"
#include "Phasing.h"
#include "Support.h"

#include <algorithm>
#include <map>
#include <set>
#include <string>

/**
 * @file An inversion has two junctions. In the reference, its cuts are:
 *
 *      A ......... C =========== D ......... E
 *      |  deleted  |   inverted  |  deleted  |
 *
 * One junction joins A with D (sides '+' and '+'), and the other one joins C
 * with E (sides '-' and '-'). Without deletions, A = C and D = E.
 *
 * Two junctions are linked when the same reads or the same contig show both,
 * or, as other callers do, when both pass and their cuts match: A and C, and D
 * and E, at most INVERSION_TOLERANCE bases apart. Up to that distance it is a
 * simple inversion (INV); with longer deletions at its ends, DEL_INV.
 */

namespace sv2 {
namespace {

const Pos INVERSION_TOLERANCE = 20;

/** The two junctions of an inversion. */
struct Link {
    size_t plusIndex;    // candidate with sides ++
    size_t minusIndex;   // candidate with sides --
    std::vector<std::string> intervals;
    std::string type;
    std::string method;
    int support;
    Pos length;
};

/** The cuts of both junctions. */
struct InversionCuts {
    Pos a;
    Pos c;
    Pos d;
    Pos e;

    /**
     * Are In Order for the current analysis inputs.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool areInOrder() const {
        return a <= c && c < d && d <= e;
    }

    /**
     * Test whether the current data has Deletion.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool hasDeletion() const {
        return a < c || d < e;
    }

    /**
     * Deletions at the ends of at most INVERSION_TOLERANCE bases.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isSimple() const {
        return c - a <= INVERSION_TOLERANCE && e - d <= INVERSION_TOLERANCE;
    }
};

/**
 * With microhomology, two breakpoints can be at any position of a range. If the ranges
 * overlap, use the same position for both: there is no deletion between them.
 *
 * :param first: First Pos value compared, combined or updated by this operation.
 * :type first: Pos&
 * :param firstLow: First Low supplied to this operation.
 * :type firstLow: Pos
 * :param firstHigh: First High supplied to this operation.
 * :type firstHigh: Pos
 * :param second: Second Pos value compared, combined or updated by this operation.
 * :type second: Pos&
 * :param secondLow: Second Low supplied to this operation.
 * :type secondLow: Pos
 * :param secondHigh: Second High supplied to this operation.
 * :type secondHigh: Pos
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void joinEquivalentCuts(
    Pos& first, Pos firstLow, Pos firstHigh, Pos& second, Pos secondLow, Pos secondHigh) {
    Pos low = std::max(first + firstLow, second + secondLow);
    Pos high = std::min(first + firstHigh, second + secondHigh);
    if (low <= high) {
        first = low;
        second = low;
    }
}

/**
 * Find Cuts for the current analysis inputs.
 *
 * :param plus: Inversion junction with the plus-oriented breakpoint configuration.
 * :type plus: const Candidate&
 * :param minus: Complementary inversion junction with the minus-oriented configuration.
 * :type minus: const Candidate&
 *
 * :returns: Find Cuts for the current analysis inputs.
 * :rtype: InversionCuts
 */
InversionCuts findCuts(const Candidate& plus, const Candidate& minus) {
    InversionCuts cuts;
    cuts.a = plus.first.position;
    cuts.c = minus.first.position;
    cuts.d = plus.second.position;
    cuts.e = minus.second.position;

    joinEquivalentCuts(
        cuts.a, plus.firstLow, plus.firstHigh,
        cuts.c, minus.firstLow, minus.firstHigh);
    joinEquivalentCuts(
        cuts.d, plus.secondLow, plus.secondHigh,
        cuts.e, minus.secondLow, minus.secondHigh);
    return cuts;
}

/**
 * Interval Text for the current analysis inputs.
 *
 * :param type: Type supplied to this operation.
 * :type type: const std::string&
 * :param chrom: Chromosome name, with or without the chr prefix where supported.
 * :type chrom: const std::string&
 * :param start: Included start coordinate of the interval or sequence slice.
 * :type start: Pos
 * :param end: Excluded end coordinate of the interval or sequence slice.
 * :type end: Pos
 *
 * :returns: Interval Text for the current analysis inputs.
 * :rtype: std::string
 */
std::string intervalText(const std::string& type, const std::string& chrom, Pos start, Pos end) {
    return type + "_" + chrom + ":" + std::to_string(start) + "-" + std::to_string(end);
}

/**
 * Describe Intervals for the current analysis inputs.
 *
 * :param cuts: Ordered breakpoint coordinates delimiting the inversion and its flanking
 *     deletions.
 * :type cuts: const InversionCuts&
 * :param chrom: Chromosome name, with or without the chr prefix where supported.
 * :type chrom: const std::string&
 *
 * :returns: Describe Intervals for the current analysis inputs.
 * :rtype: std::vector<std::string>
 */
std::vector<std::string> describeIntervals(const InversionCuts& cuts, const std::string& chrom) {
    std::vector<std::string> intervals;
    if (cuts.a < cuts.c) {
        intervals.push_back(intervalText("DEL", chrom, cuts.a, cuts.c));
    }
    intervals.push_back(intervalText("INV", chrom, cuts.c, cuts.d));
    if (cuts.d < cuts.e) {
        intervals.push_back(intervalText("DEL", chrom, cuts.d, cuts.e));
    }
    return intervals;
}

/**
 * Link two junctions. Return false if they are not the same event.
 *
 * :param plusIndex: Plus Index supplied to this operation.
 * :type plusIndex: size_t
 * :param minusIndex: Minus Index supplied to this operation.
 * :type minusIndex: size_t
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: const std::vector<Candidate>&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param link: Phased event linkage and interval annotations to populate or apply.
 * :type link: Link&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool makeLink(
    size_t plusIndex,
    size_t minusIndex,
    const std::vector<Candidate>& candidates,
    const Scan& scan,
    const Config& config,
    Link& link) {

    const Candidate& plus = candidates[plusIndex];
    const Candidate& minus = candidates[minusIndex];

    InversionCuts cuts = findCuts(plus, minus);
    if (!cuts.areInOrder()) {
        return false;
    }
    int sharedFragments = countSharedFragments(plus, minus);
    std::string method = findPhaseMethod(plus, minus, config);
    if (method.empty() && cuts.isSimple()) {
        // Reciprocal cuts, without reads or a contig across both junctions
        method = "POSITION";
    }
    if (method.empty()) {
        return false;
    }

    link.plusIndex = plusIndex;
    link.minusIndex = minusIndex;
    link.intervals = describeIntervals(cuts, scan.chroms[plus.first.chromId]);
    link.method = method;
    link.support = sharedFragments;
    if (cuts.isSimple()) {
        link.type = "INV";
    } else {
        link.type = "DEL_INV";
    }

    // The inverted part does not change the length
    Pos inserted = static_cast<Pos>(plus.inserted.size() + minus.inserted.size());
    Pos deleted = (cuts.c - cuts.a) + (cuts.e - cuts.d);
    link.length = inserted - deleted;
    return true;
}

/**
 * Set Event for the current analysis inputs.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param link: Phased event linkage and interval annotations to populate or apply.
 * :type link: const Link&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void setEvent(Candidate& candidate, const Link& link) {
    size_t firstIndex = std::min(link.plusIndex, link.minusIndex);
    candidate.event = "GRAPES_EVENT" + std::to_string(firstIndex + 1);
    candidate.complexType = link.type;
    candidate.complexIntervals = link.intervals;
    candidate.phaseMethod = link.method;
    candidate.phaseSupport = link.support;
    candidate.complexLength = link.length;
}

/**
 * Test whether Inversion Junction holds for the supplied data.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isInversionJunction(const Candidate& candidate) {
    if (!candidate.isPrecise || !candidate.passes()) {
        return false;
    }
    return candidate.type == "INV" && candidate.first.chromId == candidate.second.chromId;
}

/**
 * The union of two sets of fragments.
 *
 * :param one: One std::set<std::string> value compared, combined or updated by this
 *     operation.
 * :type one: const std::set<std::string>&
 * :param other: Other std::set<std::string> value compared, combined or updated by this
 *     operation.
 * :type other: const std::set<std::string>&
 *
 * :returns: The union of two sets of fragments.
 * :rtype: std::set<std::string>
 */
std::set<std::string> unionOf(const std::set<std::string>& one, const std::set<std::string>& other) {
    std::set<std::string> all = one;
    all.insert(other.begin(), other.end());
    return all;
}

/**
 * Widen a breakpoint range so that it also covers another breakpoint and its range.
 *
 * :param position: Reference or window position in the coordinate system of the operation.
 * :type position: Pos
 * :param low: Lower bound of the breakpoint confidence interval.
 * :type low: Pos&
 * :param high: Upper bound of the breakpoint confidence interval.
 * :type high: Pos&
 * :param other: Other Pos value compared, combined or updated by this operation.
 * :type other: Pos
 * :param otherLow: Other Low supplied to this operation.
 * :type otherLow: Pos
 * :param otherHigh: Other High supplied to this operation.
 * :type otherHigh: Pos
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void coverCut(Pos position, Pos& low, Pos& high, Pos other, Pos otherLow, Pos otherHigh) {
    low = std::min(low, other + otherLow - position);
    high = std::max(high, other + otherHigh - position);
}

}  // namespace

/**
 * One candidate for a simple inversion (CPX_TYPE INV): the ++ junction, with
 * the fragments of both junctions, the reference fragments at both breakpoints, and a
 * genotype of all of them. Both junctions cross both breakpoints, so the variant and
 * the reference are counted on the same reads; a heterozygous inversion has
 * half of them, also with a breakpoint outside the targets.
 *
 * :param reader: Indexed alignment reader; region iteration may advance its current state.
 * :type reader: BamReader&
 * :param plus: Inversion junction with the plus-oriented breakpoint configuration.
 * :type plus: const Candidate&
 * :param minus: Complementary inversion junction with the minus-oriented configuration.
 * :type minus: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: One candidate for a simple inversion (CPX_TYPE INV): the ++ junction, with the
 *     fragments of both junctions, the reference fragments at both breakpoints, and a
 *     genotype of all of them.
 * :rtype: Candidate
 */
Candidate joinInversion(
    BamReader& reader,
    const Candidate& plus,
    const Candidate& minus,
    const Scan& scan,
    const Config& config) {

    Candidate inversion = plus;
    joinSupport(minus, inversion, scan);

    // The variant reads come from both junctions, at both cuts, so the
    // reference reads are counted at both cuts too. Both junctions have the
    // same cuts: the union counts each fragment once.
    inversion.refFragments = unionOf(referenceAtEachCut(reader, plus, scan, config),
                                     referenceAtEachCut(reader, minus, scan, config));
    for (const std::string& fragment : inversion.altFragments) {
        inversion.refFragments.erase(fragment);
    }
    for (const std::string& fragment : inversion.realignedFragments) {
        inversion.refFragments.erase(fragment);
    }

    // The position is that of the ++ junction; the ranges cover both junctions
    coverCut(plus.first.position, inversion.firstLow, inversion.firstHigh,
             minus.first.position, minus.firstLow, minus.firstHigh);
    coverCut(plus.second.position, inversion.secondLow, inversion.secondHigh,
             minus.second.position, minus.secondLow, minus.secondHigh);

    inversion.hasUncapturedCut = false;
    inversion.isMasked = plus.isMasked || minus.isMasked;
    inversion.equalAlternatives = std::max(plus.equalAlternatives, minus.equalAlternatives);

    inversion.filters.erase("HomRef");
    inversion.filters.erase("LowQual");
    setGenotype(inversion, config);
    return inversion;
}

/**
 * Link the two junctions of an inversion, with or without deletions at its ends.
 *
 * They are linked if the same fragments, or the same contig, show both, or if
 * both pass and their breakpoints match within 20 bases. If a junction has several
 * possible partners, all of them stay separate.
 *
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: std::vector<Candidate>&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void linkEvents(std::vector<Candidate>& candidates, const Scan& scan, const Config& config) {
    // Junctions of each chromosome, by their sides
    std::map<int, std::vector<size_t>> plusByChrom;
    std::map<int, std::vector<size_t>> minusByChrom;
    for (size_t i = 0; i < candidates.size(); ++i) {
        if (!isInversionJunction(candidates[i])) {
            continue;
        }
        int chromId = candidates[i].first.chromId;
        if (candidates[i].first.side == '+') {
            plusByChrom[chromId].push_back(i);
        } else {
            minusByChrom[chromId].push_back(i);
        }
    }

    // All the possible links, and how many each candidate has
    std::vector<Link> links;
    std::vector<int> linkCount(candidates.size(), 0);
    for (const auto& entry : plusByChrom) {
        for (size_t plusIndex : entry.second) {
            for (size_t minusIndex : minusByChrom[entry.first]) {
                Link link;
                if (makeLink(plusIndex, minusIndex, candidates, scan, config, link)) {
                    links.push_back(link);
                    ++linkCount[plusIndex];
                    ++linkCount[minusIndex];
                }
            }
        }
    }

    // Use only the links without alternatives
    for (const Link& link : links) {
        if (linkCount[link.plusIndex] != 1 || linkCount[link.minusIndex] != 1) {
            continue;
        }
        setEvent(candidates[link.plusIndex], link);
        setEvent(candidates[link.minusIndex], link);
    }
}

}  // namespace sv2
