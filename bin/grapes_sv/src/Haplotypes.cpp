#include "Haplotypes.h"
#include "ReadAlign.h"
#include "Sequence.h"

#include <algorithm>

namespace sv2 {
namespace {

const int MIN_FLANK = 16;   // bases of a read at each side of the junction

/**
 * The piece kept by the first breakend, read towards the junction.
 *
 * :param cut: Breakpoint side, including chromosome, interbase coordinate and orientation.
 * :type cut: const Breakend&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: The piece kept by the first breakend, read towards the junction.
 * :rtype: std::string
 */
std::string pieceBefore(const Breakend& cut, const Scan& scan, const Reference& reference) {
    const std::string& chrom = scan.chroms[cut.chromId];
    if (cut.side == '+') {
        return reference.fetch(chrom, cut.position - HAPLOTYPE_FLANK, cut.position);
    }
    std::string right = reference.fetch(chrom, cut.position, cut.position + HAPLOTYPE_FLANK);
    return reverseComplement(right);
}

/**
 * The piece kept by the second breakend, read away from the junction.
 *
 * :param cut: Breakpoint side, including chromosome, interbase coordinate and orientation.
 * :type cut: const Breakend&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: The piece kept by the second breakend, read away from the junction.
 * :rtype: std::string
 */
std::string pieceAfter(const Breakend& cut, const Scan& scan, const Reference& reference) {
    const std::string& chrom = scan.chroms[cut.chromId];
    if (cut.side == '-') {
        return reference.fetch(chrom, cut.position, cut.position + HAPLOTYPE_FLANK);
    }
    std::string left = reference.fetch(chrom, cut.position - HAPLOTYPE_FLANK, cut.position);
    return reverseComplement(left);
}

/**
 * The reference around a breakpoint, with the breakpoint as its junction.
 *
 * :param cut: Breakpoint side, including chromosome, interbase coordinate and orientation.
 * :type cut: const Breakend&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: The reference around a breakpoint, with the breakpoint as its junction.
 * :rtype: Haplotype
 */
Haplotype referenceAt(const Breakend& cut, const Scan& scan, const Reference& reference) {
    const std::string& chrom = scan.chroms[cut.chromId];
    Pos start = std::max<Pos>(0, cut.position - HAPLOTYPE_FLANK);
    Haplotype haplotype;
    haplotype.sequence = reference.fetch(chrom, start, cut.position + HAPLOTYPE_FLANK);
    haplotype.junctionStart = static_cast<int>(cut.position - start);
    haplotype.junctionEnd = haplotype.junctionStart;
    return haplotype;
}

/**
 * True if the read has no errors in the haplotype and crosses its junction.
 *
 * :param read: Read sequence or alignment evidence being evaluated.
 * :type read: const std::string&
 * :param haplotype: Sequence template against which the read is aligned.
 * :type haplotype: const Haplotype&
 * :param flank: Minimum aligned sequence required on each side of the junction.
 * :type flank: int
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isExactAcross(const std::string& read, const Haplotype& haplotype, int flank) {
    size_t found = haplotype.sequence.find(read);
    while (found != std::string::npos) {
        int start = static_cast<int>(found);
        int end = start + static_cast<int>(read.size());
        if (start <= haplotype.junctionStart - flank && end >= haplotype.junctionEnd + flank) {
            return true;
        }
        found = haplotype.sequence.find(read, found + 1);
    }
    return false;
}

/**
 * True if the read, in either strand, is in the sequence without errors.
 *
 * :param read: Read sequence or alignment evidence being evaluated.
 * :type read: const std::string&
 * :param sequence: Nucleotide sequence in the orientation described by the operation.
 * :type sequence: const std::string&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isExactAnywhere(const std::string& read, const std::string& sequence) {
    if (sequence.find(read) != std::string::npos) {
        return true;
    }
    return sequence.find(reverseComplement(read)) != std::string::npos;
}

/**
 * The better alignment of the read and of its reverse complement.
 *
 * :param read: Read sequence or alignment evidence being evaluated.
 * :type read: const std::string&
 * :param haplotype: Sequence template against which the read is aligned.
 * :type haplotype: const std::string&
 *
 * :returns: The better alignment of the read and of its reverse complement.
 * :rtype: ReadAlignment
 */
ReadAlignment alignBothStrands(const std::string& read, const std::string& haplotype) {
    ReadAlignment forward = alignGlocal(read, haplotype);
    ReadAlignment reverse = alignGlocal(reverseComplement(read), haplotype);
    if (reverse.found && (!forward.found || reverse.score > forward.score)) {
        return reverse;
    }
    return forward;
}

/**
 * The best score of the read against the reference of any breakpoint.
 *
 * :param read: Read sequence or alignment evidence being evaluated.
 * :type read: const std::string&
 * :param haplotypes: Reference and alternative junction haplotypes used to score read
 *     support.
 * :type haplotypes: const JunctionHaplotypes&
 *
 * :returns: The best score of the read against the reference of any breakpoint.
 * :rtype: int
 */
int bestReferenceScore(const std::string& read, const JunctionHaplotypes& haplotypes) {
    int best = 0;
    bool found = false;
    for (const Haplotype& reference : haplotypes.references) {
        ReadAlignment alignment = alignBothStrands(read, reference.sequence);
        if (alignment.found && (!found || alignment.score > best)) {
            best = alignment.score;
            found = true;
        }
    }
    return best;
}

/**
 * Test whether Accepted holds for the supplied data.
 *
 * :param alignment: Alignment coordinates and score to inspect or refine.
 * :type alignment: const ReadAlignment&
 * :param haplotype: Sequence template against which the read is aligned.
 * :type haplotype: const Haplotype&
 * :param flank: Minimum aligned sequence required on each side of the junction.
 * :type flank: int
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isAccepted(const ReadAlignment& alignment, const Haplotype& haplotype, int flank) {
    return isAcceptedAlignment(
        alignment, haplotype.junctionStart, haplotype.junctionEnd, flank);
}

}  // namespace

/**
 * The haplotypes of a candidate. Not found without a resolved junction.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: The haplotypes of a candidate. Not found without a resolved junction.
 * :rtype: JunctionHaplotypes
 */
JunctionHaplotypes buildHaplotypes(
    const Candidate& candidate, const Scan& scan, const Reference& reference) {

    JunctionHaplotypes haplotypes;
    if (!candidate.isPrecise || !candidate.first.isKnown() || !candidate.second.isKnown()) {
        return haplotypes;
    }

    // The candidate sequence goes from the first breakend to the second one, and
    // the inserted bases are in its orientation
    std::string before = pieceBefore(candidate.first, scan, reference);
    std::string after = pieceAfter(candidate.second, scan, reference);

    // In an inversion (both breakends keep the same side) the piece that turns
    // around reaches the other cut, where the other junction of the inversion
    // is: the sequence beyond it is not in the variant, so the piece stops there
    bool sameChrom = candidate.first.chromId == candidate.second.chromId;
    bool isInversion = sameChrom && candidate.first.side == candidate.second.side;
    if (isInversion) {
        int between = static_cast<int>(candidate.second.position - candidate.first.position);
        between = std::max(0, between);
        if (candidate.first.side == '-' && static_cast<int>(before.size()) > between) {
            // The piece is the reverse complement of the reference after the first
            // cut: keep the bases up to the second cut, at its end
            before = before.substr(before.size() - between);
        }
        if (candidate.second.side == '+' && static_cast<int>(after.size()) > between) {
            // The piece is the reverse complement of the reference before the
            // second cut: keep the bases down to the first cut, at its start
            after = after.substr(0, between);
        }
    }
    haplotypes.variant.sequence = before + candidate.inserted + after;
    haplotypes.variant.junctionStart = static_cast<int>(before.size());
    haplotypes.variant.junctionEnd = static_cast<int>(before.size() + candidate.inserted.size());

    haplotypes.references.push_back(referenceAt(candidate.first, scan, reference));
    haplotypes.references.push_back(referenceAt(candidate.second, scan, reference));

    haplotypes.flank = MIN_FLANK + static_cast<int>(candidate.homology.size());
    haplotypes.found = true;
    return haplotypes;
}

/**
 * True if the read supports the variant: its alignment to the variant follows
 * the rules of isAcceptedAlignment (ReadAlign.h), and it scores better than its
 * best alignment to any of the references. Both strands are tried.
 *
 * :param read: Read sequence or alignment evidence being evaluated.
 * :type read: const std::string&
 * :param haplotypes: Reference and alternative junction haplotypes used to score read
 *     support.
 * :type haplotypes: const JunctionHaplotypes&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool supportsVariant(const std::string& read, const JunctionHaplotypes& haplotypes) {
    if (!haplotypes.found || static_cast<int>(read.size()) < MIN_ALIGNED_LENGTH) {
        return false;
    }
    const Haplotype& variant = haplotypes.variant;
    int flank = haplotypes.flank;

    // Quick answer for reads without errors: a perfect alignment to the variant
    // that no reference has
    std::string reverse = reverseComplement(read);
    bool isExact = isExactAcross(read, variant, flank) || isExactAcross(reverse, variant, flank);
    if (isExact) {
        bool inReference = false;
        for (const Haplotype& reference : haplotypes.references) {
            if (isExactAnywhere(read, reference.sequence)) {
                inReference = true;
            }
        }
        if (!inReference) {
            return true;
        }
    }

    ReadAlignment alignment = alignBothStrands(read, variant.sequence);
    if (!isAccepted(alignment, variant, flank)) {
        return false;
    }
    return alignment.score > bestReferenceScore(read, haplotypes);
}

/**
 * Compare a read near one breakpoint with the variant and the reference at that breakpoint.
 * It supports the one it aligns to better, if that alignment follows the rules
 * of isAcceptedAlignment. A tie counts as reference: no read can tell them
 * apart, as around a tandem duplication longer than the read.
 * read: in the orientation of the reference (as stored in the BAM).
 *
 * :param read: Read sequence or alignment evidence being evaluated.
 * :type read: const std::string&
 * :param haplotypes: Reference and alternative junction haplotypes used to score read
 *     support.
 * :type haplotypes: const JunctionHaplotypes&
 * :param cutIndex: Index of the breakpoint whose reference or alternate support is
 *     evaluated.
 * :type cutIndex: size_t
 *
 * :returns: Compare a read near one breakpoint with the variant and the reference at that
 *     breakpoint.
 * :rtype: ReadFit
 */
ReadFit fitReadAtCut(
    const std::string& read, const JunctionHaplotypes& haplotypes, size_t cutIndex) {

    if (!haplotypes.found || static_cast<int>(read.size()) < MIN_ALIGNED_LENGTH) {
        return ReadFit::Neither;
    }
    const Haplotype& variant = haplotypes.variant;
    const Haplotype& reference = haplotypes.references[cutIndex];
    int flank = haplotypes.flank;

    // Quick answer for reads without errors: a perfect alignment to the
    // reference that the variant does not have
    if (isExactAcross(read, reference, flank) && !isExactAnywhere(read, variant.sequence)) {
        return ReadFit::Reference;
    }

    ReadAlignment toReference = alignGlocal(read, reference.sequence);
    ReadAlignment toVariant = alignBothStrands(read, variant.sequence);

    bool fitsVariant = isAccepted(toVariant, variant, flank);
    if (fitsVariant && toVariant.score > bestReferenceScore(read, haplotypes)) {
        return ReadFit::Variant;
    }
    // A read that fits both equally well counts as reference, as when it is
    // counted from its alignment in the BAM. It happens when no read can tell
    // them apart: around a tandem duplication longer than a read, both cuts are
    // also in the variant.
    bool fitsReference = isAccepted(toReference, reference, flank);
    if (fitsReference && toReference.score >= toVariant.score) {
        return ReadFit::Reference;
    }
    return ReadFit::Neither;
}

}  // namespace sv2
