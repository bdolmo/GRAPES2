#pragma once

#include "Reference.h"
#include "Types.h"

#include <string>
#include <vector>

/** @file The variant and reference haplotypes of a junction, and the reads that fit them. */

namespace sv2 {

/** A sequence with a junction (or a cut) between junctionStart and junctionEnd. */
struct Haplotype {
    std::string sequence;
    int junctionStart = 0;
    int junctionEnd = 0;
};

/**
 * The haplotypes of a resolved junction:
 *   variant     the reference pieces kept by both breakends, joined at the
 *               junction with the inserted bases between them (in an
 *               inversion, a piece stops at the other cut);
 *   references  the reference around each cut, one per cut.
 * Each piece has HAPLOTYPE_FLANK bases, longer than a read, so that a read that
 * crosses the junction is aligned whole.
 */
struct JunctionHaplotypes {
    bool found = false;
    Haplotype variant;
    std::vector<Haplotype> references;

    // Bases a read must have at each side of the junction: more with a
    // microhomology, as the junction can be anywhere in it
    int flank = 0;
};

constexpr int HAPLOTYPE_FLANK = 300;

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
    const Candidate& candidate, const Scan& scan, const Reference& reference);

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
bool supportsVariant(const std::string& read, const JunctionHaplotypes& haplotypes);

/** Which haplotype a read near a cut supports. */
enum class ReadFit {
    Variant,
    Reference,
    Neither
};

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
    const std::string& read, const JunctionHaplotypes& haplotypes, size_t cutIndex);

}  // namespace sv2
