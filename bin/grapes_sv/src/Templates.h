#pragma once

#include "Reference.h"
#include "Types.h"

#include <vector>

/** @file Join the two junctions of a template insertion. */

namespace sv2 {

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
    const Reference& reference);

}  // namespace sv2
