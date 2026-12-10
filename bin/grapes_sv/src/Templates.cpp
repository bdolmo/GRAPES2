#include "Templates.h"
#include "Align.h"
#include "Filters.h"
#include "Genotype.h"
#include "Sequence.h"
#include "Support.h"

#include <algorithm>
#include <string>

/**
 * @file A template insertion is a copy of a piece of the reference, T, between
 * the two sides of another event, A and B:
 *
 *     reference    ---A|-----(deleted)-----|B-------[== T ==]----
 *     variant      ---A[== T ==]B-------[== T ==]----
 *
 * The reads have two junctions, A-T and T-B. Alone, they look like a duplication
 * and a deletion that do not exist. Together they are one event from A to B,
 * with T as inserted bases.
 *
 * Two junctions can have more than one explanation, so there must be a contig
 * that goes through A, T and B.
 *
 * If T is inside the deleted part, it is not a copy: the only T is still there.
 * Then the event is two deletions, or an inversion with deletions (Events).
 */

namespace sv2 {
namespace {

// The two junctions of a balanced translocation also look like a template, of
// only a few bases. Any contig of the reference would seem to go through it.
const Pos MIN_TEMPLATE_LENGTH = 15;
const Pos MAX_TEMPLATE_LENGTH = 1000;
const int CONTIG_FLANK = 20;             // bases of A and B that must be in the contig
const double MIN_CONTIG_COVERAGE = 0.9;  // part of A-T-B that must align to the contig

/** One junction, read from the outer side to the template or the other way. */
struct TemplateSide {
    Breakend outer;         // A or B
    Breakend inner;         // the end of T
    std::string inserted;   // extra bases, read from outer to inner
    std::string outerFlank; // junction sequence before them, read towards the junction
};

/** Two candidates that can be one template insertion. */
struct TemplateEvent {
    size_t startIndex;   // candidate that enters T at its start (A-T)
    size_t endIndex;     // candidate that leaves T at its end (T-B)
    bool startUsesFirst; // the start of T is the first cut of its candidate
    bool endUsesFirst;   // the end of T is the first cut of its candidate
};

/**
 * Read a candidate from its outer breakpoint to its inner one.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param innerIsFirst: Whether the first candidate breakpoint is the template-facing side.
 * :type innerIsFirst: bool
 *
 * :returns: Read a candidate from its outer breakpoint to its inner one.
 * :rtype: TemplateSide
 */
TemplateSide makeSide(const Candidate& candidate, bool innerIsFirst) {
    TemplateSide side;
    if (innerIsFirst) {
        // The candidate is written from T to the outer cut: turn it around
        std::string turned = reverseComplement(candidate.sequence);
        size_t flankLength = candidate.sequence.size() - candidate.junctionRight;
        side.outer = candidate.second;
        side.inner = candidate.first;
        side.inserted = reverseComplement(candidate.inserted);
        side.outerFlank = turned.substr(0, flankLength);
    } else {
        side.outer = candidate.first;
        side.inner = candidate.second;
        side.inserted = candidate.inserted;
        side.outerFlank = candidate.sequence.substr(0, candidate.junctionLeft);
    }
    return side;
}

// ---------------------------------------------------------------------------
// Build the merged junction
// ---------------------------------------------------------------------------

/**
 * Move a breakpoint over the inserted bases that are equal to the reference after it.
 * They belong to the reference, and not to the insertion. The inserted bases are
 * read from the breakpoint.
 *
 * :param cut: Breakpoint side, including chromosome, interbase coordinate and orientation.
 * :type cut: Breakend&
 * :param inserted: Novel junction sequence in traversal order.
 * :type inserted: std::string&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void absorbReferenceBases(
    Breakend& cut, std::string& inserted, const Scan& scan, const Reference& reference) {

    const std::string& chrom = scan.chroms[cut.chromId];
    while (!inserted.empty()) {
        std::string base;
        if (cut.side == '+') {
            base = reference.fetch(chrom, cut.position, cut.position + 1);
        } else if (cut.position > 0) {
            base = reverseComplement(reference.fetch(chrom, cut.position - 1, cut.position));
        }
        if (base.empty() || base[0] != inserted[0]) {
            return;
        }

        if (cut.side == '+') {
            ++cut.position;
        } else {
            --cut.position;
        }
        inserted.erase(0, 1);
    }
}

/**
 * Bases of T that were moved to the reference, without the extra bases before T.
 *
 * :param movedBases: Reference bases absorbed while normalizing the template junction.
 * :type movedBases: size_t
 * :param extraBases: Additional unaligned bases retained in the proposed junction.
 * :type extraBases: size_t
 *
 * :returns: Bases of T that were moved to the reference, without the extra bases before T.
 * :rtype: Pos
 */
Pos movedFromTemplate(size_t movedBases, size_t extraBases) {
    if (movedBases <= extraBases) {
        return 0;
    }
    return static_cast<Pos>(movedBases - extraBases);
}

/**
 * Set the breakpoints, the inserted bases and the sequence of the merged candidate.
 *
 * :param merged: Merged Candidate value compared, combined or updated by this operation.
 * :type merged: Candidate&
 * :param startSide: Start Side supplied to this operation.
 * :type startSide: const TemplateSide&
 * :param endSide: End Side supplied to this operation.
 * :type endSide: const TemplateSide&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void setJunction(
    Candidate& merged,
    const TemplateSide& startSide,
    const TemplateSide& endSide,
    const Scan& scan,
    const Reference& reference) {

    const std::string& chrom = scan.chroms[startSide.inner.chromId];
    Pos start = startSide.inner.position;
    Pos end = endSide.inner.position;

    // Read from A to B: the end side was read from B to T, so turn it around
    merged.first = startSide.outer;
    merged.second = endSide.outer;
    merged.inserted = startSide.inserted
                    + reference.fetch(chrom, start, end)
                    + reverseComplement(endSide.inserted);
    merged.sequence = startSide.outerFlank
                    + merged.inserted
                    + reverseComplement(endSide.outerFlank);
    merged.junctionLeft = static_cast<int>(startSide.outerFlank.size());

    // Cuts must be in order. If they are not, read everything from B to A.
    bool isTurned = merged.second < merged.first;
    if (isTurned) {
        std::swap(merged.first, merged.second);
        merged.inserted = reverseComplement(merged.inserted);
        merged.sequence = reverseComplement(merged.sequence);
        merged.junctionLeft = static_cast<int>(endSide.outerFlank.size());
    }

    // Inserted bases that are equal to the reference move the cuts
    size_t length = merged.inserted.size();
    absorbReferenceBases(merged.first, merged.inserted, scan, reference);
    size_t movedAtFirst = length - merged.inserted.size();

    length = merged.inserted.size();
    std::string fromSecond = reverseComplement(merged.inserted);
    absorbReferenceBases(merged.second, fromSecond, scan, reference);
    merged.inserted = reverseComplement(fromSecond);
    size_t movedAtSecond = length - merged.inserted.size();

    merged.junctionLeft += static_cast<int>(movedAtFirst);
    merged.junctionRight = merged.junctionLeft + static_cast<int>(merged.inserted.size());

    // The template is shorter without those bases
    std::string strand = "+";
    size_t movedAtStart = movedAtFirst;
    size_t movedAtEnd = movedAtSecond;
    if (isTurned) {
        strand = "-";
        movedAtStart = movedAtSecond;
        movedAtEnd = movedAtFirst;
    }
    start += movedFromTemplate(movedAtStart, startSide.inserted.size());
    end -= movedFromTemplate(movedAtEnd, endSide.inserted.size());

    merged.templateOrigin = chrom + ":" + std::to_string(start) + "-"
                          + std::to_string(end) + ":" + strand;
    merged.type = junctionType(merged.first, merged.second, merged.inserted.size());
    merged.homology.clear();
    merged.firstLow = 0;
    merged.firstHigh = 0;
    merged.secondLow = 0;
    merged.secondHigh = 0;
}

// ---------------------------------------------------------------------------
// Find the events
// ---------------------------------------------------------------------------

/**
 * Can Be Part for the current analysis inputs.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool canBePart(const Candidate& candidate) {
    if (!candidate.isPrecise || !candidate.hasPartner()) {
        return false;
    }
    return candidate.passes();
}

/**
 * True if the two breakpoints are the start and the end of a short piece, T.
 *
 * :param start: Start oriented breakpoint of the reference piece.
 * :type start: const Breakend&
 * :param end: End oriented breakpoint of the reference piece.
 * :type end: const Breakend&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool arePieceEnds(const Breakend& start, const Breakend& end) {
    if (start.chromId != end.chromId) {
        return false;
    }
    if (start.side != '-' || end.side != '+') {
        return false;
    }
    Pos length = end.position - start.position;
    return length >= MIN_TEMPLATE_LENGTH && length <= MAX_TEMPLATE_LENGTH;
}

/**
 * True if the piece is inside a deletion from one outer breakpoint to the other.
 *
 * :param startSide: Start Side supplied to this operation.
 * :type startSide: const TemplateSide&
 * :param endSide: End Side supplied to this operation.
 * :type endSide: const TemplateSide&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isInsideDeletion(const TemplateSide& startSide, const TemplateSide& endSide) {
    Breakend lower = startSide.outer;
    Breakend upper = endSide.outer;
    if (upper < lower) {
        std::swap(lower, upper);
    }
    bool isDeletion = lower.chromId == upper.chromId
                   && lower.side == '+'
                   && upper.side == '-';
    if (!isDeletion || startSide.inner.chromId != lower.chromId) {
        return false;
    }
    return lower.position <= startSide.inner.position
        && endSide.inner.position <= upper.position;
}

/**
 * Inner Cut for the current analysis inputs.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param innerIsFirst: Whether the first candidate breakpoint is the template-facing side.
 * :type innerIsFirst: bool
 *
 * :returns: Inner Cut for the current analysis inputs.
 * :rtype: Breakend
 */
Breakend innerCut(const Candidate& candidate, bool innerIsFirst) {
    if (innerIsFirst) {
        return candidate.first;
    }
    return candidate.second;
}

/**
 * True if a sequence aligns almost complete to a contig, in either strand.
 *
 * :param sequence: Nucleotide sequence in the orientation described by the operation.
 * :type sequence: const std::string&
 * :param contig: Locally assembled sequence spanning the candidate junction.
 * :type contig: const std::string&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isInContig(const std::string& sequence, const std::string& contig) {
    std::vector<std::string> bothStrands;
    bothStrands.push_back(sequence);
    bothStrands.push_back(reverseComplement(sequence));

    double minLength = sequence.size() * MIN_CONTIG_COVERAGE;
    for (const std::string& query : bothStrands) {
        Alignment alignment = alignLocal(query, contig).best;
        if (alignment.queryLength() >= minLength && alignment.hasGoodScore()) {
            return true;
        }
    }
    return false;
}

/**
 * True if a contig of the candidate goes through A, T and B.
 *
 * :param merged: Merged Candidate value compared, combined or updated by this operation.
 * :type merged: const Candidate&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool hasCompleteContig(const Candidate& merged, const Candidate& candidate) {
    int start = std::max(0, merged.junctionLeft - CONTIG_FLANK);
    int end = merged.junctionRight + CONTIG_FLANK;
    std::string wanted = merged.sequence.substr(start, end - start);

    for (const Contig& contig : candidate.contigs) {
        if (isInContig(wanted, contig.sequence)) {
            return true;
        }
    }
    return false;
}

/**
 * Test whether Template Event holds for the supplied data.
 *
 * :param event: Event identifier or event hypothesis being evaluated.
 * :type event: const TemplateEvent&
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: const std::vector<Candidate>&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isTemplateEvent(
    const TemplateEvent& event,
    const std::vector<Candidate>& candidates,
    const Scan& scan,
    const Reference& reference) {

    const Candidate& startCandidate = candidates[event.startIndex];
    const Candidate& endCandidate = candidates[event.endIndex];
    Breakend start = innerCut(startCandidate, event.startUsesFirst);
    Breakend end = innerCut(endCandidate, event.endUsesFirst);
    if (!arePieceEnds(start, end)) {
        return false;
    }

    TemplateSide startSide = makeSide(startCandidate, event.startUsesFirst);
    TemplateSide endSide = makeSide(endCandidate, event.endUsesFirst);
    if (isInsideDeletion(startSide, endSide)) {
        return false;
    }

    Candidate merged;
    setJunction(merged, startSide, endSide, scan, reference);
    return hasCompleteContig(merged, startCandidate) || hasCompleteContig(merged, endCandidate);
}

/**
 * Try the four ways to choose one breakpoint of each candidate as an end of T.
 *
 * :param startIndex: Start Index supplied to this operation.
 * :type startIndex: size_t
 * :param endIndex: End Index supplied to this operation.
 * :type endIndex: size_t
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: const std::vector<Candidate>&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 * :param events: Simulated structural variants and their truth annotations.
 * :type events: std::vector<TemplateEvent>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addEvents(
    size_t startIndex,
    size_t endIndex,
    const std::vector<Candidate>& candidates,
    const Scan& scan,
    const Reference& reference,
    std::vector<TemplateEvent>& events) {

    const bool options[2] = {true, false};
    for (bool startUsesFirst : options) {
        for (bool endUsesFirst : options) {
            TemplateEvent event;
            event.startIndex = startIndex;
            event.endIndex = endIndex;
            event.startUsesFirst = startUsesFirst;
            event.endUsesFirst = endUsesFirst;
            if (isTemplateEvent(event, candidates, scan, reference)) {
                events.push_back(event);
            }
        }
    }
}

/**
 * Find Events for the current analysis inputs.
 *
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: const std::vector<Candidate>&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: Find Events for the current analysis inputs.
 * :rtype: std::vector<TemplateEvent>
 */
std::vector<TemplateEvent> findEvents(
    const std::vector<Candidate>& candidates, const Scan& scan, const Reference& reference) {

    std::vector<size_t> possible;
    for (size_t i = 0; i < candidates.size(); ++i) {
        if (canBePart(candidates[i])) {
            possible.push_back(i);
        }
    }

    std::vector<TemplateEvent> events;
    for (size_t startIndex : possible) {
        for (size_t endIndex : possible) {
            if (startIndex != endIndex) {
                addEvents(startIndex, endIndex, candidates, scan, reference, events);
            }
        }
    }
    return events;
}

// ---------------------------------------------------------------------------
// Merge the candidates of an event
// ---------------------------------------------------------------------------

/**
 * Merge Event for the current analysis inputs.
 *
 * :param event: Event identifier or event hypothesis being evaluated.
 * :type event: const TemplateEvent&
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: const std::vector<Candidate>&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: Merge Event for the current analysis inputs.
 * :rtype: Candidate
 */
Candidate mergeEvent(
    const TemplateEvent& event,
    const std::vector<Candidate>& candidates,
    const Scan& scan,
    const Config& config,
    const Reference& reference) {

    const Candidate& startCandidate = candidates[event.startIndex];
    const Candidate& endCandidate = candidates[event.endIndex];

    Candidate merged = startCandidate;
    joinSupport(endCandidate, merged, scan);
    setJunction(
        merged,
        makeSide(startCandidate, event.startUsesFirst),
        makeSide(endCandidate, event.endUsesFirst),
        scan,
        reference);

    merged.filters.clear();
    addSupportFilters(merged, config);
    annotateJunction(merged, config);
    addPositionFilters(merged, scan, config);
    setGenotype(merged, config);
    return merged;
}

}  // namespace

/**
 * Find the events in which a short piece of the reference is copied into a
 * junction, and replace their two candidates with one.
 *
 * A contig must contain both junctions. If one of them could be joined with
 * several others, all of them stay separate.
 *
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: std::vector<Candidate>&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void mergeTemplateInsertions(
    std::vector<Candidate>& candidates,
    const Scan& scan,
    const Config& config,
    const Reference& reference) {

    std::vector<TemplateEvent> events = findEvents(candidates, scan, reference);
    std::vector<int> eventCount(candidates.size(), 0);
    for (const TemplateEvent& event : events) {
        ++eventCount[event.startIndex];
        ++eventCount[event.endIndex];
    }

    std::vector<Candidate> mergedCandidates;
    std::vector<bool> isMerged(candidates.size(), false);
    for (const TemplateEvent& event : events) {
        bool isUnique = eventCount[event.startIndex] == 1 && eventCount[event.endIndex] == 1;
        if (!isUnique) {
            continue;
        }
        mergedCandidates.push_back(mergeEvent(event, candidates, scan, config, reference));
        isMerged[event.startIndex] = true;
        isMerged[event.endIndex] = true;
    }

    std::vector<Candidate> result;
    for (size_t i = 0; i < candidates.size(); ++i) {
        if (!isMerged[i]) {
            result.push_back(candidates[i]);
        }
    }
    result.insert(result.end(), mergedCandidates.begin(), mergedCandidates.end());
    candidates = result;
}

}  // namespace sv2
