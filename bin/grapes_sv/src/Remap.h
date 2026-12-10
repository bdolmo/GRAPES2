#pragma once

#include "Reference.h"
#include "Types.h"

#include <string>

/** @file Find the junction of a candidate by aligning its contigs. */

namespace sv2 {

/**
 * Align the contigs to the reference around both breakpoints, and look for one that
 * joins them. If there is one, set the exact breakpoints, the inserted bases and the
 * microhomology. If not, the candidate keeps its original breakpoints.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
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
void remapCandidate(
    Candidate& candidate,
    const Scan& scan,
    const Config& config,
    const Reference& reference);

}  // namespace sv2
