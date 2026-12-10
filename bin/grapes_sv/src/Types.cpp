#include "Types.h"

#include <algorithm>
#include <cstdlib>
#include <utility>

namespace sv2 {

/**
 * The name used for an assembler in options and outputs.
 *
 * :param assembler: Assembler supplied to this operation.
 * :type assembler: Assembler
 *
 * :returns: The name used for an assembler in options and outputs.
 * :rtype: std::string
 */
std::string assemblerName(Assembler assembler) {
    if (assembler == Assembler::Fermi) {
        return "fermi";
    }
    return "overlap";
}

/**
 * The name used for a remapper in options and outputs.
 *
 * :param remapper: Remapper supplied to this operation.
 * :type remapper: Remapper
 *
 * :returns: ``jump`` or ``chain``.
 * :rtype: std::string
 */
std::string remapperName(Remapper remapper) {
    if (remapper == Remapper::Chain) {
        return "chain";
    }
    return "jump";
}

/**
 * False for the missing partner of an unlinked soft clip.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool Breakend::isKnown() const {
    return chromId >= 0;
}

/**
 * The values that define the order of breakends.
 *
 * :returns: The values that define the order of breakends.
 * :rtype: std::tuple<int, Pos, char>
 */
std::tuple<int, Pos, char> Breakend::sortKey() const {
    return std::make_tuple(chromId, position, side);
}

/**
 * Order by chromosome, then position, then side.
 *
 * :param other: Other Breakend value compared, combined or updated by this operation.
 * :type other: const Breakend&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool Breakend::operator<(const Breakend& other) const {
    return sortKey() < other.sortKey();
}

/**
 * True if both breakpoints keep the same side, at most maxDistance bases apart.
 *
 * :param first: First Breakend value compared, combined or updated by this operation.
 * :type first: const Breakend&
 * :param second: Second Breakend value compared, combined or updated by this operation.
 * :type second: const Breakend&
 * :param maxDistance: Largest permitted genomic distance between matched breakpoints.
 * :type maxDistance: Pos
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool areNear(const Breakend& first, const Breakend& second, Pos maxDistance) {
    if (first.chromId != second.chromId) {
        return false;
    }
    if (first.side != second.side) {
        return false;
    }
    return std::llabs(first.position - second.position) <= maxDistance;
}

// Bases that the read of a pair can reach past its cut
const Pos PAIR_TOLERANCE = 10;

/**
 * Distance from the end of a read of a pair to a known breakpoint, or -1 if the read
 * lies on the wrong side of it. A '+' read ends before its breakpoint, and a '-' read
 * starts after it. A few bases past the breakpoint are tolerated: aligners can extend
 * a read through short homology or mismatches.
 *
 * :param readEnd: Read End supplied to this operation.
 * :type readEnd: const Breakend&
 * :param cut: Breakpoint side, including chromosome, interbase coordinate and orientation.
 * :type cut: const Breakend&
 *
 * :returns: Distance from the end of a read of a pair to a known breakpoint, or -1 if the
 *     read lies on the wrong side of it. A '+' read ends before its breakpoint, and a '-'
 *     read starts after it. A few bases past the breakpoint are tolerated: aligners can
 *     extend a read through short homology or mismatches.
 * :rtype: Pos
 */
Pos pairReadDistance(const Breakend& readEnd, const Breakend& cut) {
    if (readEnd.chromId != cut.chromId || readEnd.side != cut.side) {
        return -1;
    }
    Pos distance = 0;
    if (readEnd.side == '+') {
        distance = cut.position - readEnd.position;
    } else {
        distance = readEnd.position - cut.position;
    }
    if (distance < -PAIR_TOLERANCE) {
        return -1;
    }
    return std::max<Pos>(0, distance);
}

/**
 * The name of an evidence kind in the output tables.
 *
 * :param kind: Kind supplied to this operation.
 * :type kind: EvidenceKind
 *
 * :returns: The name of an evidence kind in the output tables.
 * :rtype: std::string
 */
std::string evidenceName(EvidenceKind kind) {
    switch (kind) {
        case EvidenceKind::ClipLeft:
            return "SOFTCLIP_LEFT";
        case EvidenceKind::ClipRight:
            return "SOFTCLIP_RIGHT";
        case EvidenceKind::Split:
            return "SPLIT";
        case EvidenceKind::Pair:
            return "PAIR";
        case EvidenceKind::Indel:
            return "CIGAR_INDEL";
    }
    return "UNKNOWN";
}

/**
 * Put the breakends in order. An unknown breakend stays second.
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void Evidence::sortBreakends() {
    if (second.isKnown() && second < first) {
        std::swap(first, second);
        std::swap(previous, next);   // now the read goes the other way
    }
}

/**
 * Test whether the current data has Partner.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool Evidence::hasPartner() const {
    return second.isKnown();
}

/**
 * S and H.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool Evidence::isClip() const {
    return kind == EvidenceKind::ClipLeft || kind == EvidenceKind::ClipRight;
}

/**
 * True for a pair of a deletion that could be a normal long fragment. In
 * targeted sequencing the depth is high, so there are many of them. They are
 * not evidence: split reads, soft clips, indels and longer pairs are.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool Evidence::isWeakDeletionPair() const {
    if (kind != EvidenceKind::Pair || first.chromId != second.chromId) {
        return false;
    }
    bool isDeletion = first.side == '+' && second.side == '-';
    return isDeletion && !isVeryLongPair;
}

/**
 * Bases inserted between the breakpoints, as seen in the read. 0 if unknown.
 *
 * :returns: Bases inserted between the breakpoints, as seen in the read. 0 if unknown.
 * :rtype: int
 */
int Evidence::insertedLength() const {
    if (queryLeft == UNKNOWN || queryRight == UNKNOWN) {
        return 0;
    }
    return std::max(0, queryRight - queryLeft);
}

/**
 * True for an insertion in the CIGAR, without deleted bases.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool Evidence::isInsertion() const {
    return kind == EvidenceKind::Indel && first.position == second.position;
}

/**
 * True if a pair fits a junction with known breakpoints: each read lies on the side
 * of its breakpoint that its strand implies, and the two reads are at most one
 * fragment away from the breakpoints in total. The breakends must be in the same
 * order as the junction's.
 *
 * :param cutFirst: First oriented breakpoint of the junction.
 * :type cutFirst: const Breakend&
 * :param cutSecond: Second oriented breakpoint of the junction.
 * :type cutSecond: const Breakend&
 * :param maxFragment: Largest accepted fragment span used in pair-support rules.
 * :type maxFragment: Pos
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool Evidence::pairFitsJunction(
    const Breakend& cutFirst, const Breakend& cutSecond, Pos maxFragment) const {

    Pos firstDistance = pairReadDistance(first, cutFirst);
    if (firstDistance < 0) {
        return false;
    }
    Pos secondDistance = pairReadDistance(second, cutSecond);
    if (secondDistance < 0) {
        return false;
    }
    return firstDistance + secondDistance <= maxFragment;
}

/**
 * Passes for the current analysis inputs.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool Candidate::passes() const {
    return filters.empty();
}

/**
 * Test whether the current data has Partner.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool Candidate::hasPartner() const {
    return second.isKnown();
}

/**
 * Fraction of the fragments at the junction that support the variant.
 *
 * :returns: Fraction of the fragments at the junction that support the variant.
 * :rtype: double
 */
double Candidate::alleleFraction() const {
    size_t alt = genotypeAltCount();
    size_t total = alt + refFragments.size();
    if (total == 0) {
        return 0;
    }
    return static_cast<double>(alt) / total;
}

/**
 * Fragments with the variant for the genotype: the support plus the realigned
 * reads (which are never in the support).
 *
 * :returns: The number of fragments with the variant.
 * :rtype: size_t
 */
size_t Candidate::genotypeAltCount() const {
    size_t count = altFragments.size() + realignedFragments.size();
    return count;
}

/**
 * The support split by kind of evidence. A fragment can be, for example, a
 * split read whose mate is a discordant pair: it counts once, in its strongest
 * kind (split read, indel, soft clip, pair), so the counts add up to the support.
 *
 * :returns: Counts of split, indel, clip and pair fragments.
 * :rtype: SupportCounts
 */
SupportCounts Candidate::exclusiveSupport() const {
    SupportCounts counts;
    for (const std::string& fragment : altFragments) {
        if (splitFragments.count(fragment) > 0) {
            counts.split += 1;
        } else if (indelFragments.count(fragment) > 0) {
            counts.indel += 1;
        } else if (clipFragments.count(fragment) > 0) {
            counts.clip += 1;
        } else {
            counts.pair += 1;
        }
    }
    return counts;
}

/**
 * One breakend for an unlinked clip, two otherwise.
 *
 * :returns: One breakend for an unlinked clip, two otherwise.
 * :rtype: std::vector<Breakend>
 */
std::vector<Breakend> Candidate::knownBreakends() const {
    std::vector<Breakend> breakends;
    breakends.push_back(first);
    if (hasPartner()) {
        breakends.push_back(second);
    }
    return breakends;
}

/**
 * The type of a junction (DEL, DUP, INV, INS or BND) from its sorted breakends.
 * A junction between chromosomes, or without a known partner, is a BND.
 *
 * :param first: First Breakend value compared, combined or updated by this operation.
 * :type first: const Breakend&
 * :param second: Second Breakend value compared, combined or updated by this operation.
 * :type second: const Breakend&
 * :param insertedLength: Length of the novel junction sequence in bases.
 * :type insertedLength: size_t
 *
 * :returns: The type of a junction (DEL, DUP, INV, INS or BND) from its sorted breakends.
 *     A junction between chromosomes, or without a known partner, is a BND.
 * :rtype: std::string
 */
std::string junctionType(const Breakend& first, const Breakend& second, size_t insertedLength) {
    if (!second.isKnown()) {
        return "BND";
    }
    if (first.chromId != second.chromId) {
        return "BND";
    }
    if (first.side == second.side) {
        return "INV";
    }
    if (first.side == '-' && second.side == '+') {
        return "DUP";
    }
    if (first.position == second.position && insertedLength > 0) {
        return "INS";
    }
    return "DEL";
}

}  // namespace sv2
