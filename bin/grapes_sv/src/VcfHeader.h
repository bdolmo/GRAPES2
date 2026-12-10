#pragma once

#include "Types.h"

#include <ostream>

/** @file Header of the VCF. */

namespace sv2 {

/**
 * Write Vcf Header for the current analysis inputs.
 *
 * :param vcf: Destination stream for VCF header or record text.
 * :type vcf: std::ostream&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeVcfHeader(std::ostream& vcf, const Scan& scan, const Config& config);

}  // namespace sv2
