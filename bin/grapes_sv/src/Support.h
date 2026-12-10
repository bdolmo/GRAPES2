#pragma once

#include "BamReader.h"
#include "Recruit.h"
#include "Types.h"

/** @file Count the fragments that support the variant or the reference. */

namespace sv2 {

/**
 * Count the fragments of the evidence that fit the final junction.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param recruited: Locally recruited reads, mate metadata and unique fragment identities.
 * :type recruited: const RecruitedReads&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void countAltSupport(
    Candidate& candidate,
    const RecruitedReads& recruited,
    const Scan& scan,
    const Config& config);

/**
 * Count the fragments that cross the breakpoints without the variant. The fragments of
 * the variant must be known: they are left out, also from the depth that shows
 * whether a breakpoint was captured. Count again after merging candidates.
 *
 * :param reader: Indexed alignment reader; region iteration may advance its current state.
 * :type reader: BamReader&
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
void countRefSupport(
    BamReader& reader,
    Candidate& candidate,
    const Scan& scan,
    const Config& config);

/**
 * The reference fragments at all the breakpoints of a candidate, not only at the one
 * with fewer. For a line that joins several junctions with the same breakpoints, such
 * as the two junctions of an inversion.
 *
 * :param reader: Indexed alignment reader; region iteration may advance its current state.
 * :type reader: BamReader&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: The reference fragments at all the breakpoints of a candidate, not only at the
 *     one with fewer. For a line that joins several junctions with the same breakpoints,
 *     such as the two junctions of an inversion.
 * :rtype: std::set<std::string>
 */
std::set<std::string> referenceAtEachCut(
    BamReader& reader,
    const Candidate& candidate,
    const Scan& scan,
    const Config& config);

/**
 * Add the evidence, the fragments and the contigs of a candidate to another one.
 * The fragments that both have count once.
 *
 * :param source: Coverage source used for inference, such as on-target or off-target
 *     counts.
 * :type source: const Candidate&
 * :param target: Target Candidate value compared, combined or updated by this operation.
 * :type target: Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void joinSupport(const Candidate& source, Candidate& target, const Scan& scan);

/**
 * Set the mean qualities, using each supporting fragment once.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void setMeanQualities(Candidate& candidate, const Scan& scan);

/**
 * True if some evidence of the candidate could count as support: a read at the
 * junction (clipped, split or with an indel), or a pair with a well mapped mate.
 * A candidate made only of pairs whose mates map poorly (often into a repeat,
 * in a BAM without MQ tags, where the scan cannot see the mate's quality)
 * cannot have support, so it is not worth assembling.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param recruited: Locally recruited reads, mate metadata and unique fragment identities.
 * :type recruited: const RecruitedReads&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool hasUsableEvidence(
    const Candidate& candidate,
    const RecruitedReads& recruited,
    const Scan& scan,
    const Config& config);

/**
 * Set the number of different fragments in the contigs.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void setAssembledFragments(Candidate& candidate);

}  // namespace sv2
