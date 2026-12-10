#include "Support.h"
#include "AssemblyLayout.h"
#include "BamRecord.h"
#include "Cluster.h"
#include "Haplotypes.h"
#include "Reference.h"
#include "Sequence.h"

#include <algorithm>

namespace sv2 {
namespace {

const int MIN_FLANK = 16;           // bases at each side of a junction or a cut
const Pos REFERENCE_PADDING = 100;  // where to look for reference reads

// A cut with less than this part of the depth of the other one is not captured
const double MIN_RELATIVE_DEPTH = 0.25;

/**
 * True if a pair can come from the junction of the candidate. With exact breakpoints,
 * the reads must lie on the right side of them, within one fragment in total.
 * Without them, the breakpoints are only the middle of the reads of other pairs, so
 * each read can be up to a fragment away from its breakpoint.
 *
 * :param evidence: Evidence observation being classified or attached to a candidate.
 * :type evidence: const Evidence&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool fitsCandidate(const Evidence& evidence, const Candidate& candidate, const Scan& scan) {
    if (candidate.isPrecise) {
        return evidence.pairFitsJunction(candidate.first, candidate.second, scan.maxFragment);
    }
    if (!areNear(evidence.first, candidate.first, scan.maxFragment)) {
        return false;
    }
    return areNear(evidence.second, candidate.second, scan.maxFragment);
}

/**
 * True if the mate of a pair is well mapped: seen in the BAM with a good
 * mapping quality, or with a good MQ tag. A poor mate seen in the BAM is worth
 * more than a good MQ tag.
 *
 * :param evidence: Evidence observation being classified or attached to a candidate.
 * :type evidence: const Evidence&
 * :param recruited: Locally recruited reads, mate metadata and unique fragment identities.
 * :type recruited: const RecruitedReads&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool hasGoodMate(const Evidence& evidence, const RecruitedReads& recruited, const Config& config) {
    if (recruited.poorMates.count(evidence.fragment) > 0) {
        return false;
    }
    if (evidence.mateMapq >= config.minMapq) {
        return true;
    }
    return recruited.bothMatesAreGood(evidence.fragment);
}

/**
 * Accepts Pair for the current analysis inputs.
 *
 * :param evidence: Evidence observation being classified or attached to a candidate.
 * :type evidence: const Evidence&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param recruited: Locally recruited reads, mate metadata and unique fragment identities.
 * :type recruited: const RecruitedReads&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool acceptsPair(
    const Evidence& evidence,
    const Candidate& candidate,
    const RecruitedReads& recruited,
    const Scan& scan,
    const Config& config) {

    if (!evidence.hasPartner()) {
        return false;
    }
    if (!fitsCandidate(evidence, candidate, scan)) {
        return false;
    }
    return hasGoodMate(evidence, recruited, config);
}

/**
 * A split read or a read with an indel: both its positions must be near the
 * breakpoints, and with a resolved junction the whole read must fit the variant better
 * than the reference.
 *
 * :param evidence: Evidence observation being classified or attached to a candidate.
 * :type evidence: const Evidence&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param haplotypes: Reference and alternative junction haplotypes used to score read
 *     support.
 * :type haplotypes: const JunctionHaplotypes&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool acceptsLink(
    const Evidence& evidence,
    const Candidate& candidate,
    const JunctionHaplotypes& haplotypes,
    const Config& config) {

    if (!evidence.hasPartner()) {
        return false;
    }
    if (!areNear(evidence.first, candidate.first, config.clusterWindow)) {
        return false;
    }
    if (!areNear(evidence.second, candidate.second, config.clusterWindow)) {
        return false;
    }
    if (!haplotypes.found) {
        return true;
    }
    return supportsVariant(evidence.sequence, haplotypes);
}

/**
 * An insertion in the alignment of a read can be a copy of a tandem duplication.
 * The read must be near the duplication and cross its junction.
 *
 * :param evidence: Evidence observation being classified or attached to a candidate.
 * :type evidence: const Evidence&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param haplotypes: Reference and alternative junction haplotypes used to score read
 *     support.
 * :type haplotypes: const JunctionHaplotypes&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool acceptsDuplicatedCopy(
    const Evidence& evidence,
    const Candidate& candidate,
    const JunctionHaplotypes& haplotypes,
    const Config& config) {

    if (!candidate.isPrecise || candidate.type != "DUP" || !evidence.isInsertion()) {
        return false;
    }
    if (evidence.first.chromId != candidate.first.chromId) {
        return false;
    }
    Pos start = candidate.first.position - config.clusterWindow;
    Pos end = candidate.second.position + config.clusterWindow;
    bool isNear = evidence.first.position >= start && evidence.first.position <= end;
    return isNear && supportsVariant(evidence.sequence, haplotypes);
}

/**
 * A soft-clipped read near a breakpoint: the whole read must fit the variant better.
 *
 * :param evidence: Evidence observation being classified or attached to a candidate.
 * :type evidence: const Evidence&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param haplotypes: Reference and alternative junction haplotypes used to score read
 *     support.
 * :type haplotypes: const JunctionHaplotypes&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool acceptsClip(
    const Evidence& evidence,
    const Candidate& candidate,
    const JunctionHaplotypes& haplotypes,
    const Config& config) {

    if (!candidate.isPrecise) {
        return false;
    }
    bool nearFirst = areNear(evidence.first, candidate.first, config.clusterWindow);
    bool nearSecond = areNear(evidence.first, candidate.second, config.clusterWindow);
    if (!nearFirst && !nearSecond) {
        return false;
    }
    return supportsVariant(evidence.sequence, haplotypes);
}

/**
 * Accepts Evidence for the current analysis inputs.
 *
 * :param evidence: Evidence observation being classified or attached to a candidate.
 * :type evidence: const Evidence&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param haplotypes: Reference and alternative junction haplotypes used to score read
 *     support.
 * :type haplotypes: const JunctionHaplotypes&
 * :param recruited: Locally recruited reads, mate metadata and unique fragment identities.
 * :type recruited: const RecruitedReads&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool acceptsEvidence(
    const Evidence& evidence,
    const Candidate& candidate,
    const JunctionHaplotypes& haplotypes,
    const RecruitedReads& recruited,
    const Scan& scan,
    const Config& config) {

    if (evidence.kind == EvidenceKind::Pair) {
        return acceptsPair(evidence, candidate, recruited, scan, config);
    }
    if (evidence.isClip()) {
        return acceptsClip(evidence, candidate, haplotypes, config);
    }
    if (acceptsDuplicatedCopy(evidence, candidate, haplotypes, config)) {
        return true;
    }
    return acceptsLink(evidence, candidate, haplotypes, config);
}

/**
 * Add Support for the current analysis inputs.
 *
 * :param evidence: Evidence observation being classified or attached to a candidate.
 * :type evidence: const Evidence&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addSupport(const Evidence& evidence, Candidate& candidate) {
    const std::string& fragment = evidence.fragment;
    if (!evidence.isWeakDeletionPair()) {
        candidate.altFragments.insert(fragment);
    }

    switch (evidence.kind) {
        case EvidenceKind::Pair:
            candidate.pairFragments.insert(fragment);
            break;
        case EvidenceKind::Split:
            candidate.splitFragments.insert(fragment);
            break;
        case EvidenceKind::Indel:
            candidate.indelFragments.insert(fragment);
            break;
        case EvidenceKind::ClipLeft:
            candidate.clipFragments.insert(fragment);
            candidate.leftClipFragments.insert(fragment);
            break;
        case EvidenceKind::ClipRight:
            candidate.clipFragments.insert(fragment);
            candidate.rightClipFragments.insert(fragment);
            break;
    }
}

/**
 * True if the bases at both sides of the breakpoint are aligned without a gap.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 * :param cut: Breakpoint side, including chromosome, interbase coordinate and orientation.
 * :type cut: Pos
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool crossesCut(const BamRecord& record, Pos cut) {
    Pos position = record.position();
    for (const CigarOperation& operation : record.cigar()) {
        Pos end = position;
        if (operation.usesReference()) {
            end = position + operation.length;
        }
        bool hasFlanks = position <= cut - MIN_FLANK && end >= cut + MIN_FLANK;
        if (operation.isAligned() && hasFlanks) {
            return true;
        }
        position = end;
    }
    return false;
}

/**
 * True if the read, with its soft clips, covers the breakpoint with MIN_FLANK bases at
 * each side: only those reads can cross it, in either haplotype.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 * :param cut: Breakpoint side, including chromosome, interbase coordinate and orientation.
 * :type cut: Pos
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool spansWithClips(const BamRecord& record, Pos cut) {
    Cigar cigar = record.cigar();
    Pos start = record.position() - leftSoftClip(cigar);
    Pos end = record.end() + rightSoftClip(cigar);
    return start <= cut - MIN_FLANK && end >= cut + MIN_FLANK;
}

/**
 * Can Count As Reference for the current analysis inputs.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool canCountAsReference(const BamRecord& record, const Config& config) {
    if (record.isUnmapped() || record.isSecondary() || record.isSupplementary()) {
        return false;
    }
    if (record.isDuplicate() || record.isQcFailed()) {
        return false;
    }
    return record.mapQuality() >= config.minMapq;
}

/**
 * True if a normal pair spans the breakpoint without a read crossing it: the forward
 * read ends before the breakpoint, its reverse mate starts after it, and the fragment
 * is not longer than a normal one. Seen from the forward read only, so that each
 * fragment is tested once.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 * :param cut: Breakpoint side, including chromosome, interbase coordinate and orientation.
 * :type cut: Pos
 * :param maxFragment: Largest accepted fragment span used in pair-support rules.
 * :type maxFragment: Pos
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool spansCut(const BamRecord& record, Pos cut, Pos maxFragment) {
    if (!record.isPaired() || record.isMateUnmapped()) {
        return false;
    }
    if (record.mateChromId() != record.chromId()) {
        return false;
    }
    if (record.isReverseStrand() || !record.isMateReverseStrand()) {
        return false;
    }
    if (record.end() > cut || record.matePosition() < cut) {
        return false;
    }
    Pos span = record.insertSize();
    if (span <= 0) {
        span = record.matePosition() + record.sequenceLength() - record.position();
    }
    return span <= maxFragment;
}

/**
 * True if discordant pairs count in the support of the candidate. Then the pairs
 * that span a breakpoint without the variant must count as reference too, or the
 * altered fraction would be too high: a pair with the variant and a pair without
 * it are the same kind of evidence, one fragment each.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool countsPairs(const Candidate& candidate) {
    for (const std::string& fragment : candidate.pairFragments) {
        if (candidate.altFragments.count(fragment) > 0) {
            return true;
        }
    }
    return false;
}

/** The fragments around a cut that were not evidence of the variant. */
struct CutReads {
    std::set<std::string> nearby;      // with a read near the cut
    std::set<std::string> reference;   // with a read crossing the cut, or a pair spanning it
    std::set<std::string> variant;     // with a read that fits the variant better
};

/**
 * With a resolved junction, a read that crosses the breakpoint is aligned to the
 * variant and to the reference, and it counts for the one it fits better
 * (fitReadAtCut). Otherwise, it counts as reference if its alignment in the BAM
 * crosses the breakpoint.
 *
 * :param reader: Indexed alignment reader; region iteration may advance its current state.
 * :type reader: BamReader&
 * :param cut: Breakpoint side, including chromosome, interbase coordinate and orientation.
 * :type cut: const Breakend&
 * :param cutIndex: Index of the breakpoint whose reference or alternate support is
 *     evaluated.
 * :type cutIndex: size_t
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param haplotypes: Reference and alternative junction haplotypes used to score read
 *     support.
 * :type haplotypes: const JunctionHaplotypes&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: With a resolved junction, a read that crosses the breakpoint is aligned to the
 *     variant and to the reference, and it counts for the one it fits better
 *     (fitReadAtCut). Otherwise, it counts as reference if its alignment in the BAM
 *     crosses the breakpoint.
 * :rtype: CutReads
 */
CutReads readCut(
    BamReader& reader,
    const Breakend& cut,
    size_t cutIndex,
    const Candidate& candidate,
    const JunctionHaplotypes& haplotypes,
    const Scan& scan,
    const Config& config) {

    // Pairs that span the cut start up to a fragment before it
    bool withPairs = countsPairs(candidate);
    Pos before = REFERENCE_PADDING;
    if (withPairs) {
        before = std::max<Pos>(REFERENCE_PADDING, scan.maxFragment);
    }
    Pos start = std::max<Pos>(0, cut.position - before);
    Pos end = std::min<Pos>(scan.chromLengths[cut.chromId], cut.position + REFERENCE_PADDING);
    reader.SetRegion(scan.chroms[cut.chromId], start, end);

    CutReads reads;
    BamRecord record;
    while (reader.GetNextRawRecord(record.raw())) {
        if (!canCountAsReference(record, config)) {
            continue;
        }
        std::string fragment = record.fragment();
        bool isAlt = candidate.altFragments.count(fragment) > 0
                  || candidate.pairFragments.count(fragment) > 0
                  || candidate.realignedFragments.count(fragment) > 0;
        if (isAlt) {
            continue;
        }
        // The depth near the cut, as before the region was widened for pairs
        bool isNear = record.end() > cut.position - REFERENCE_PADDING;
        if (isNear) {
            reads.nearby.insert(fragment);
        }
        if (haplotypes.found && spansWithClips(record, cut.position)) {
            ReadFit fit = fitReadAtCut(record.sequence(), haplotypes, cutIndex);
            if (fit == ReadFit::Variant) {
                reads.variant.insert(fragment);
                continue;
            }
            if (fit == ReadFit::Reference) {
                reads.reference.insert(fragment);
                continue;
            }
        } else if (!haplotypes.found && crossesCut(record, cut.position)) {
            reads.reference.insert(fragment);
            continue;
        }
        if (withPairs && spansCut(record, cut.position, scan.maxFragment)) {
            reads.reference.insert(fragment);
        }
    }

    // A fragment with a read of the variant does not support the reference
    for (const std::string& fragment : reads.variant) {
        reads.reference.erase(fragment);
    }
    return reads;
}

/**
 * Add All for the current analysis inputs.
 *
 * :param source: Coverage source used for inference, such as on-target or off-target
 *     counts.
 * :type source: const std::set<std::string>&
 * :param target: Target std::set<std::string> value compared, combined or updated by this
 *     operation.
 * :type target: std::set<std::string>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addAll(const std::set<std::string>& source, std::set<std::string>& target) {
    target.insert(source.begin(), source.end());
}

/**
 * Merge Evidence for the current analysis inputs.
 *
 * :param source: Coverage source used for inference, such as on-target or off-target
 *     counts.
 * :type source: const Candidate&
 * :param target: Target Candidate value compared, combined or updated by this operation.
 * :type target: Candidate&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void mergeEvidence(const Candidate& source, Candidate& target) {
    std::set<size_t> all;
    all.insert(target.evidence.begin(), target.evidence.end());
    all.insert(source.evidence.begin(), source.evidence.end());
    target.evidence.assign(all.begin(), all.end());

    target.acceptedEvidence.insert(
        source.acceptedEvidence.begin(), source.acceptedEvidence.end());
}

/**
 * Merge Fragments for the current analysis inputs.
 *
 * :param source: Coverage source used for inference, such as on-target or off-target
 *     counts.
 * :type source: const Candidate&
 * :param target: Target Candidate value compared, combined or updated by this operation.
 * :type target: Candidate&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void mergeFragments(const Candidate& source, Candidate& target) {
    addAll(source.altFragments, target.altFragments);
    addAll(source.splitFragments, target.splitFragments);
    addAll(source.clipFragments, target.clipFragments);
    addAll(source.leftClipFragments, target.leftClipFragments);
    addAll(source.rightClipFragments, target.rightClipFragments);
    addAll(source.pairFragments, target.pairFragments);
    addAll(source.indelFragments, target.indelFragments);
    addAll(source.realignedFragments, target.realignedFragments);
    // A realigned read of one candidate can be evidence of the other
    for (const std::string& fragment : target.altFragments) {
        target.realignedFragments.erase(fragment);
    }

    if (source.refFragments.size() < target.refFragments.size()) {
        target.refFragments = source.refFragments;
    }
    // A fragment with the variant cannot support the reference
    for (const std::string& fragment : target.altFragments) {
        target.refFragments.erase(fragment);
    }
    for (const std::string& fragment : target.realignedFragments) {
        target.refFragments.erase(fragment);
    }
}

/**
 * Find a contig with this sequence in either strand.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param sequence: Nucleotide sequence in the orientation described by the operation.
 * :type sequence: const std::string&
 *
 * :returns: Find a contig with this sequence in either strand.
 * :rtype: Contig*
 */
Contig* findContig(Candidate& candidate, const std::string& sequence) {
    std::string wanted = strandNeutral(sequence);
    for (Contig& contig : candidate.contigs) {
        if (strandNeutral(contig.sequence) == wanted) {
            return &contig;
        }
    }
    return nullptr;
}

/**
 * Merge Contigs for the current analysis inputs.
 *
 * :param source: Coverage source used for inference, such as on-target or off-target
 *     counts.
 * :type source: const Candidate&
 * :param target: Target Candidate value compared, combined or updated by this operation.
 * :type target: Candidate&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void mergeContigs(const Candidate& source, Candidate& target) {
    for (const Contig& contig : source.contigs) {
        Contig* existing = findContig(target, contig.sequence);
        if (existing == nullptr) {
            target.contigs.push_back(contig);
        } else {
            addAll(contig.fragments, existing->fragments);
            mergeAssemblyLayouts(contig, *existing);
        }
    }
    target.assemblyReads = std::max(target.assemblyReads, source.assemblyReads);
    if (source.downsampled) {
        target.downsampled = true;
    }
    setAssembledFragments(target);
}

}  // namespace

/**
 * Add the evidence, the fragments and the contigs of a candidate to another one.
 * The fragments that both have count once.
 *
 * :param source: Coverage source used for inference, such as on-target or off-target
 *     counts.
 * :type source: const Candidate&
 * :param target: Target Candidate value compared, combined or updated by this operation.
 * :type target: Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void joinSupport(const Candidate& source, Candidate& target, const Scan& scan) {
    mergeEvidence(source, target);
    mergeFragments(source, target);
    mergeContigs(source, target);
    setMeanQualities(target, scan);
}

/**
 * Count the fragments of the evidence that fit the final junction.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param recruited: Locally recruited reads, mate metadata and unique fragment identities.
 * :type recruited: const RecruitedReads&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void countAltSupport(
    Candidate& candidate,
    const RecruitedReads& recruited,
    const Scan& scan,
    const Config& config) {

    Reference reference(config.reference);
    JunctionHaplotypes haplotypes = buildHaplotypes(candidate, scan, reference);

    for (size_t evidenceIndex : candidate.evidence) {
        const Evidence& evidence = scan.evidence[evidenceIndex];
        if (acceptsEvidence(evidence, candidate, haplotypes, recruited, scan, config)) {
            candidate.acceptedEvidence.insert(evidenceIndex);
            addSupport(evidence, candidate);
        }
    }
    setMeanQualities(candidate, scan);
}

/**
 * Set the mean qualities, using each supporting fragment once.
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
void setMeanQualities(Candidate& candidate, const Scan& scan) {
    std::set<std::string> measured;
    double totalMapq = 0;
    double totalBaseQuality = 0;

    // The first accepted evidence of each fragment
    for (size_t evidenceIndex : candidate.evidence) {
        if (candidate.acceptedEvidence.count(evidenceIndex) == 0) {
            continue;
        }
        const Evidence& evidence = scan.evidence[evidenceIndex];
        bool isNew = measured.insert(evidence.fragment).second;
        if (isNew) {
            totalMapq += evidence.mapq;
            totalBaseQuality += evidence.baseQuality;
        }
    }
    if (measured.empty()) {
        return;
    }
    candidate.meanMapq = totalMapq / measured.size();
    candidate.meanBaseQuality = totalBaseQuality / measured.size();
}

/**
 * Set the number of different fragments in the contigs.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void setAssembledFragments(Candidate& candidate) {
    std::set<std::string> fragments;
    for (const Contig& contig : candidate.contigs) {
        fragments.insert(contig.fragments.begin(), contig.fragments.end());
    }
    candidate.assemblyFragments = static_cast<int>(fragments.size());
}

/**
 * The reference fragments at all the breakpoints of a candidate, not only at the one
 * with fewer. For a line that joins several junctions with the same breakpoints, such
 * as the two junctions of an inversion.
 *
 * :param reader: Indexed alignment reader; region iteration may advance its current state.
 * :type reader: BamReader&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: The reference fragments at all the breakpoints of a candidate, not only at the
 *     one with fewer. For a line that joins several junctions with the same breakpoints,
 *     such as the two junctions of an inversion.
 * :rtype: std::set<std::string>
 */
std::set<std::string> referenceAtEachCut(
    BamReader& reader,
    const Candidate& candidate,
    const Scan& scan,
    const Config& config) {

    Reference reference(config.reference);
    JunctionHaplotypes haplotypes = buildHaplotypes(candidate, scan, reference);

    std::set<std::string> fragments;
    std::vector<Breakend> knownCuts = candidate.knownBreakends();
    for (size_t i = 0; i < knownCuts.size(); ++i) {
        CutReads reads = readCut(reader, knownCuts[i], i, candidate, haplotypes, scan, config);
        fragments.insert(reads.reference.begin(), reads.reference.end());
    }
    return fragments;
}

/**
 * Count the fragments that cross the breakpoints without the variant. The fragments of
 * the variant must be known: they are left out, also from the depth that shows
 * whether a breakpoint was captured. Count again after merging candidates.
 *
 * :param reader: Indexed alignment reader; region iteration may advance its current state.
 * :type reader: BamReader&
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
void countRefSupport(
    BamReader& reader,
    Candidate& candidate,
    const Scan& scan,
    const Config& config) {

    candidate.refFragments.clear();
    candidate.realignedFragments.clear();
    candidate.hasUncapturedCut = false;

    Reference reference(config.reference);
    JunctionHaplotypes haplotypes = buildHaplotypes(candidate, scan, reference);

    std::vector<CutReads> cuts;
    size_t deepest = 0;
    std::vector<Breakend> knownCuts = candidate.knownBreakends();
    for (size_t i = 0; i < knownCuts.size(); ++i) {
        cuts.push_back(readCut(reader, knownCuts[i], i, candidate, haplotypes, scan, config));
        deepest = std::max(deepest, cuts.back().nearby.size());
    }

    // Reads that the aligner did not split or clip, but that fit the variant
    // better than the reference: a small variant aligned through with
    // mismatches. They count for the genotype only, not as support.
    for (const CutReads& cut : cuts) {
        for (const std::string& fragment : cut.variant) {
            if (candidate.altFragments.count(fragment) == 0) {
                candidate.realignedFragments.insert(fragment);
            }
        }
    }

    // Use the cut with fewer reference fragments: adding both would count some
    // twice. But not a cut outside the targets, where there are no reads to count.
    bool found = false;
    for (const CutReads& cut : cuts) {
        if (cut.nearby.size() < deepest * MIN_RELATIVE_DEPTH) {
            candidate.hasUncapturedCut = true;
            continue;
        }
        if (!found || cut.reference.size() < candidate.refFragments.size()) {
            candidate.refFragments = cut.reference;
        }
        found = true;
    }
}

/**
 * True if some evidence of the candidate could count as support: a split read,
 * a read with an indel, a pair with a well mapped mate, or clips at one
 * position (countClipPeak, as for a cluster of clips alone). A candidate made
 * of pairs whose mates map poorly (often into a repeat, in a BAM without MQ
 * tags, where the scan cannot see the mate's quality; the mates are often off
 * the targets, where the scan does not read) and scattered clips cannot have
 * support, so it is not worth assembling. On an exome these were more than
 * half of the candidates left, and all failed to assemble.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param recruited: Locally recruited reads, mate metadata and unique fragment identities.
 * :type recruited: const RecruitedReads&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool hasUsableEvidence(
    const Candidate& candidate,
    const RecruitedReads& recruited,
    const Scan& scan,
    const Config& config) {

    for (size_t evidenceIndex : candidate.evidence) {
        const Evidence& evidence = scan.evidence[evidenceIndex];
        if (evidence.kind == EvidenceKind::Split) {
            return true;
        }
        if (evidence.kind == EvidenceKind::Indel) {
            return true;
        }
        if (evidence.kind != EvidenceKind::Pair) {
            continue;
        }
        if (hasGoodMate(evidence, recruited, config)) {
            return true;
        }
    }
    if (countClipPeak(candidate, scan) >= config.minSupport) {
        return true;
    }
    return false;
}

}  // namespace sv2
