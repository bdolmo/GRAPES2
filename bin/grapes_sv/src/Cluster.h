#pragma once

#include "Types.h"

#include <vector>

/** @file Group the evidence into candidates. */

namespace sv2 {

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
std::vector<Candidate> clusterEvidence(const Scan& scan, const Config& config);

/**
 * The most fragments with a good clip at one position of a candidate (other
 * evidence is not counted): soft clips on the same side within 5 bases of each
 * other, whose clipped bases have a mean quality of 20 or more. As with split
 * reads, the clips of a junction point to one position.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: The largest number of different fragments clipped at one position.
 * :rtype: int
 */
int countClipPeak(const Candidate& candidate, const Scan& scan);

}  // namespace sv2
