#pragma once

#include "Types.h"

#include <vector>

/** @file Find the candidates that use the same reads. */

namespace sv2 {

/**
 * Keep one candidate for the same reads.
 *
 * If a breakpoint is in a repeat, the clipped part of the reads aligns to many places,
 * and each of them can become a candidate. They have one breakpoint in common, and the
 * same reads, so at most one is true. The one with most links (split reads, pairs
 * and indels) is kept. The others get the SharedReads filter.
 *
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: std::vector<Candidate>&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void filterSharedReads(std::vector<Candidate>& candidates, const Config& config);

/**
 * Count each read in one call only.
 *
 * A read can be given to several candidates: a clip fits every junction at its
 * breakpoint, and the pairs of one junction can look like another one nearby. The
 * passing candidates take their reads best first (most links, then most
 * reads); a read already taken by a call of another event does not count for
 * the others. Two calls keep a read they share if it is a split read of both
 * (it crosses both junctions itself), or if they are one event (EVENT). A candidate left
 * with fewer than --min-support reads gets the LowSupport filter, and the
 * genotype of the others is computed again with the reads they keep.
 *
 * Run it after the events are linked: two variants on the same reads are phased
 * by those shared reads.
 *
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: std::vector<Candidate>&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void useEachReadOnce(std::vector<Candidate>& candidates, const Config& config);

}  // namespace sv2
