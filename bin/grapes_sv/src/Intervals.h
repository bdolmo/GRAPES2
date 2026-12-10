#pragma once

#include "Types.h"

#include <htslib/sam.h>

#include <string>
#include <vector>

/** @file Target and excluded intervals. */

namespace sv2 {

/**
 * Read a BED file, plain or gzipped. Return its intervals sorted, padded and merged.
 * An empty path gives no intervals. If unknownChromIsError is false, intervals
 * on chromosomes that the BAM does not have are skipped.
 *
 * :param path: Reference traversal or filesystem path, as indicated by its type.
 * :type path: const std::string&
 * :param header: Borrowed HTSlib alignment header used to resolve contig identifiers.
 * :type header: sam_hdr_t*
 * :param padding: Number of bases added around each input BED interval.
 * :type padding: Pos
 * :param unknownChromIsError: Reject BED contigs absent from the alignment header when
 *     true.
 * :type unknownChromIsError: bool
 *
 * :returns: Read a BED file, plain or gzipped. Return its intervals sorted, padded and
 *     merged. An empty path gives no intervals. If unknownChromIsError is false, intervals
 *     on chromosomes that the BAM does not have are skipped.
 * :rtype: std::vector<Interval>
 */
std::vector<Interval> loadIntervals(
    const std::string& path,
    sam_hdr_t* header,
    Pos padding,
    bool unknownChromIsError);

/**
 * True if the breakpoint is inside one of the sorted, merged intervals.
 *
 * :param breakend: Oriented breakpoint, represented with a zero-based interbase
 *     coordinate.
 * :type breakend: const Breakend&
 * :param intervals: Intervals indexed by chromosome or kept in genomic order.
 * :type intervals: const std::vector<Interval>&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isInside(const Breakend& breakend, const std::vector<Interval>& intervals);

}  // namespace sv2
