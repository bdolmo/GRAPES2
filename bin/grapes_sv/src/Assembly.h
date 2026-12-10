#pragma once

#include "Types.h"

#include <vector>

/** @file Build contigs from the reads of a candidate. */

namespace sv2 {

/**
 * Build contigs with the assembler selected in the settings.
 *
 * :param reads: Recruited reads and their fragment identifiers used for local assembly or
 *     support.
 * :type reads: const std::vector<Read>&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: Assembled contigs with their contributing fragment identities.
 * :rtype: std::vector<Contig>
 */
std::vector<Contig> assembleReads(const std::vector<Read>& reads, const Config& config);

/**
 * fermi-lite: a string graph of the overlaps between reads.
 *
 * :param reads: Recruited reads and their fragment identifiers used for local assembly or
 *     support.
 * :type reads: const std::vector<Read>&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: Assembled contigs with their contributing fragment identities.
 * :rtype: std::vector<Contig>
 */
std::vector<Contig> assembleWithFermi(const std::vector<Read>& reads, const Config& config);

/**
 * Assemble substitution-tolerant overlaps with fragment-aware consensus and read layouts.
 *
 * :param reads: Recruited reads and their fragment identifiers used for local assembly or
 *     support.
 * :type reads: const std::vector<Read>&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: Assembled contigs with their contributing fragment identities.
 * :rtype: std::vector<Contig>
 */
std::vector<Contig> assembleWithOverlaps(const std::vector<Read>& reads, const Config& config);

/**
 * True if the length of the read is valid and all its bases are known.
 *
 * :param read: Read sequence or alignment evidence being evaluated.
 * :type read: const Read&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool canAssemble(const Read& read, const Config& config);

}  // namespace sv2
