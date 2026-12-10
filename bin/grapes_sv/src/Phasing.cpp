#include "Phasing.h"
#include "Sequence.h"

namespace sv2 {
namespace {

/**
 * True if both candidates have the same contig, and it has both junctions.
 *
 * :param one: One Candidate value compared, combined or updated by this operation.
 * :type one: const Candidate&
 * :param other: Other Candidate value compared, combined or updated by this operation.
 * :type other: const Candidate&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool shareContig(const Candidate& one, const Candidate& other) {
    std::set<std::string> otherContigs;
    for (const Contig& contig : other.contigs) {
        otherContigs.insert(strandNeutral(contig.sequence));
    }

    for (const Contig& contig : one.contigs) {
        bool isShared = otherContigs.count(strandNeutral(contig.sequence)) > 0;
        if (isShared
            && containsEitherStrand(contig.sequence, one.sequence)
            && containsEitherStrand(contig.sequence, other.sequence)) {
            return true;
        }
    }
    return false;
}

}  // namespace

/**
 * Number of fragments with a split alignment at both junctions.
 *
 * :param one: One Candidate value compared, combined or updated by this operation.
 * :type one: const Candidate&
 * :param other: Other Candidate value compared, combined or updated by this operation.
 * :type other: const Candidate&
 *
 * :returns: Number of fragments with a split alignment at both junctions.
 * :rtype: int
 */
int countSharedFragments(const Candidate& one, const Candidate& other) {
    int count = 0;
    for (const std::string& fragment : one.splitFragments) {
        if (other.splitFragments.count(fragment) > 0) {
            ++count;
        }
    }
    return count;
}

/**
 * How both junctions are known to be in the same molecule: READ (enough shared
 * fragments), ASSEMBLY (the same contig), or an empty text if it is not known.
 *
 * :param one: One Candidate value compared, combined or updated by this operation.
 * :type one: const Candidate&
 * :param other: Other Candidate value compared, combined or updated by this operation.
 * :type other: const Candidate&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: How both junctions are known to be in the same molecule: READ (enough shared
 *     fragments), ASSEMBLY (the same contig), or an empty text if it is not known.
 * :rtype: std::string
 */
std::string findPhaseMethod(const Candidate& one, const Candidate& other, const Config& config) {
    if (countSharedFragments(one, other) >= config.minSupport) {
        return "READ";
    }
    if (shareContig(one, other)) {
        return "ASSEMBLY";
    }
    return "";
}

}  // namespace sv2
