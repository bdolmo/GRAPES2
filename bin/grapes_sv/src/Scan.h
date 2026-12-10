#pragma once

#include "Types.h"

/** @file Read the BAM and collect the SV evidence. */

namespace sv2 {

/**
 * Check the inputs, estimate the fragment size and collect the evidence of the
 * target regions (or of the whole genome, without a BED).
 *
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: Check the inputs, estimate the fragment size and collect the evidence of the
 *     target regions (or of the whole genome, without a BED).
 * :rtype: Scan
 */
Scan scanAlignments(const Config& config);

}  // namespace sv2
