#pragma once

#include "Reference.h"
#include "Types.h"

#include <string>
#include <vector>

/** @file Lines of the VCF. */

namespace sv2 {

/** A line of the VCF, with its position to sort it. */
struct VcfRecord {
    int chromId;
    Pos position;
    std::string line;
};

/**
 * The VCF line of a candidate (one line for every type, as in Delly for BND).
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param id: Identifier assigned to the emitted event or junction.
 * :type id: const std::string&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: The VCF line of a candidate (one line for every type, as in Delly for BND).
 * :rtype: std::vector<VcfRecord>
 */
std::vector<VcfRecord> makeVcfRecords(
    const Candidate& candidate,
    const std::string& id,
    const Scan& scan,
    const Reference& reference);

/**
 * One line for a simple inversion, from the candidate made by joinInversion
 * (Events.h): SVTYPE INV, from the first breakpoint to the second one.
 *
 * :param inversion: Inversion Candidate value compared, combined or updated by this
 *     operation.
 * :type inversion: const Candidate&
 * :param id: Identifier assigned to the emitted event or junction.
 * :type id: const std::string&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: One line for a simple inversion, from the candidate made by joinInversion
 *     (Events.h): SVTYPE INV, from the first breakpoint to the second one.
 * :rtype: VcfRecord
 */
VcfRecord makeInversionRecord(
    const Candidate& inversion,
    const std::string& id,
    const Scan& scan,
    const Reference& reference);

/**
 * Sort the lines by position. Lines at the same position keep their order.
 *
 * :param records: Input records in the order used by the operation.
 * :type records: std::vector<VcfRecord>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void sortVcfRecords(std::vector<VcfRecord>& records);

/**
 * True for a deletion whose bases are replaced by others.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isReplacement(const Candidate& candidate);

/**
 * True for a replacement with few inserted bases: less than 10% of the deleted ones.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isMostlyDeletion(const Candidate& candidate);

}  // namespace sv2
