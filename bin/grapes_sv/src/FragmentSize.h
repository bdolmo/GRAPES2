#pragma once

#include "BamReader.h"
#include "Types.h"

/** @file Fragment sizes of the library. */

namespace sv2 {

/**
 * Estimate the median fragment size, its spread, and the size from which a pair
 * is discordant. Fills the fragment fields of the scan.
 *
 * :param reader: Indexed alignment reader; region iteration may advance its current state.
 * :type reader: BamReader&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: Scan&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void estimateFragmentSize(BamReader& reader, const Config& config, Scan& scan);

}  // namespace sv2
