#pragma once

#include "Types.h"

/** @file Annotations and filters of a candidate. */

namespace sv2 {

/**
 * Describe the sequence at both sides of the junction. Adds LowComplexity.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void annotateJunction(Candidate& candidate, const Config& config);

/**
 * Filters about the support: LowSupport, Unresolved and AssemblyFailed.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addSupportFilters(Candidate& candidate, const Config& config);

/**
 * Filters about the position: Size and Blacklist.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addPositionFilters(Candidate& candidate, const Scan& scan, const Config& config);

/**
 * Mark the candidates with a breakpoint in a masked region (--mask), such as the GIAB
 * difficult regions: repeats and segmental duplications. It is a warning, not
 * a filter: real variants happen there too. Run it on the final candidates.
 *
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: std::vector<Candidate>&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void markMaskedRegions(std::vector<Candidate>& candidates, const Scan& scan);

}  // namespace sv2
