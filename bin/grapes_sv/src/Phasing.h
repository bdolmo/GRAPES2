#pragma once

#include "Types.h"

#include <string>

/** @file Find if two junctions are in the same DNA molecule. */

namespace sv2 {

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
int countSharedFragments(const Candidate& one, const Candidate& other);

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
std::string findPhaseMethod(const Candidate& one, const Candidate& other, const Config& config);

}  // namespace sv2
