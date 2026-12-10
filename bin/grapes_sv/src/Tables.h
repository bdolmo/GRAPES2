#pragma once

#include "Types.h"

#include <ostream>
#include <string>
#include <vector>

/** @file The outputs that are not the VCF: tables, contigs, BED and metrics. */

namespace sv2 {

/**
 * The evidence of each candidate, read by read.
 *
 * :param file: Destination output stream owned by the caller.
 * :type file: std::ostream&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeEvidenceHeader(std::ostream& file);
/**
 * Write Evidence for the current analysis inputs.
 *
 * :param file: Destination output stream owned by the caller.
 * :type file: std::ostream&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param id: Identifier assigned to the emitted event or junction.
 * :type id: const std::string&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeEvidence(
    std::ostream& file, const Candidate& candidate, const std::string& id, const Scan& scan);

/**
 * One line for each candidate.
 *
 * :param file: Destination output stream owned by the caller.
 * :type file: std::ostream&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeCandidateHeader(std::ostream& file);
/**
 * Write Candidate for the current analysis inputs.
 *
 * :param file: Destination output stream owned by the caller.
 * :type file: std::ostream&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param id: Identifier assigned to the emitted event or junction.
 * :type id: const std::string&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeCandidate(
    std::ostream& file, const Candidate& candidate, const std::string& id, const Scan& scan);

/**
 * The contigs, in FASTA format.
 *
 * :param file: Destination output stream owned by the caller.
 * :type file: std::ostream&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param id: Identifier assigned to the emitted event or junction.
 * :type id: const std::string&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeContigs(std::ostream& file, const Candidate& candidate, const std::string& id);

/**
 * Write verified read placements and fragment-level base votes for overlap contigs.
 *
 * :param layoutFile: Destination for zero-based, half-open read placements.
 * :type layoutFile: std::ostream&
 * :param consensusFile: Destination for base votes and extension stopping reasons.
 * :type consensusFile: std::ostream&
 * :param candidate: Candidate with assembled contigs.
 * :type candidate: const Candidate&
 * :param id: Candidate identifier used in the contig FASTA.
 * :type id: const std::string&
 * :returns: No return value.
 * :rtype: void
 */
void writeAssemblyLayout(std::ostream& layoutFile, std::ostream& consensusFile,
                         const Candidate& candidate, const std::string& id);

/**
 * The calls that GRAPES2 joins with the CNVs. It skips the other ones.
 *
 * :param file: Destination output stream owned by the caller.
 * :type file: std::ostream&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeBed(std::ostream& file, const Candidate& candidate, const Scan& scan);

/**
 * Counts and settings of the run, in JSON format.
 *
 * :param file: Destination output stream owned by the caller.
 * :type file: std::ostream&
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: const std::vector<Candidate>&
 * :param ids: Stable candidate identifiers aligned with the candidate vector.
 * :type ids: const std::vector<std::string>&
 * :param vcfRecords: Number of VCF records written by the run.
 * :type vcfRecords: size_t
 * :param poorMateCandidates: Number of candidates removed for inadequate mate evidence.
 * :type poorMateCandidates: size_t
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeMetrics(
    std::ostream& file,
    const std::vector<Candidate>& candidates,
    const std::vector<std::string>& ids,
    size_t vcfRecords,
    size_t poorMateCandidates,
    const Scan& scan,
    const Config& config);

}  // namespace sv2
