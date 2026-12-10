#pragma once

#include "Types.h"

#include <vector>

/** @file Merge the candidates that are the same junction. */

namespace sv2 {

/**
 * Merge candidates with the same breakpoints, type and inserted bases. Their fragments
 * are joined (not added), and the genotype is computed again.
 *
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: std::vector<Candidate>&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void collapseCandidates(
    std::vector<Candidate>& candidates, const Scan& scan, const Config& config);

}  // namespace sv2
