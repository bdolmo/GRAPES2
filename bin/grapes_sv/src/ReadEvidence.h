#pragma once

#include "BamRecord.h"
#include "Types.h"

#include <htslib/sam.h>

#include <vector>

/** @file SV evidence from one BAM record. */

namespace sv2 {

/**
 * Return the evidence of one record: soft clips, indels, split alignments and
 * a discordant pair. Invalid SA tags are counted in scan.malformedSplits.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 * :param header: Borrowed HTSlib alignment header used to resolve contig identifiers.
 * :type header: sam_hdr_t*
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: Scan&
 *
 * :returns: The evidence of one record: soft clips, indels, split alignments and a
 *     discordant pair. Invalid SA tags are counted in scan.malformedSplits.
 * :rtype: std::vector<Evidence>
 */
std::vector<Evidence> evidenceFromRecord(
    const BamRecord& record,
    sam_hdr_t* header,
    const Config& config,
    Scan& scan);

}  // namespace sv2
