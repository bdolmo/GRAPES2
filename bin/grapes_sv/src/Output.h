#pragma once

#include "Types.h"

#include <cstddef>
#include <vector>

/** @file Write all the results. */

namespace sv2 {

/**
 * Write all the output files. Their names start with the output prefix.
 * poorMateCandidates: candidates dropped before assembly, for the metrics.
 *
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: const std::vector<Candidate>&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param poorMateCandidates: Number of candidates removed for inadequate mate evidence.
 * :type poorMateCandidates: size_t
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeOutputs(
    const std::vector<Candidate>& candidates,
    const Scan& scan,
    const Config& config,
    size_t poorMateCandidates);

}  // namespace sv2
