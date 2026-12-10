#pragma once

#include "BamReader.h"
#include "Types.h"

/** @file All the steps for one candidate. */

namespace sv2 {

/**
 * Assemble, remap, count the support, filter and genotype one candidate.
 * The reader belongs to the calling thread, so several candidates can run at
 * the same time, each with its own reader.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param reader: Alignment reader of the calling thread; each query sets its own region.
 * :type reader: BamReader&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void processCandidate(
    Candidate& candidate, BamReader& reader, const Scan& scan, const Config& config);

}  // namespace sv2
