#include "Call.h"
#include "Assembly.h"
#include "BamReader.h"
#include "Filters.h"
#include "Genotype.h"
#include "Recruit.h"
#include "Reference.h"
#include "Remap.h"
#include "Support.h"

#include <algorithm>

namespace sv2 {
namespace {

/**
 * Assemble And Remap for the current analysis inputs.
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
void assembleAndRemap(
    Candidate& candidate,
    const RecruitedReads& recruited,
    const Scan& scan,
    const Config& config) {

    candidate.assemblyReads = static_cast<int>(recruited.reads.size());
    candidate.contigs = assembleReads(recruited.reads, config);
    setAssembledFragments(candidate);

    Reference reference(config.reference);
    remapCandidate(candidate, scan, config, reference);
}

/**
 * True if the candidate already has a filter before its reference reads are
 * counted. Every filter set by then (LocalReference, AmbiguousAlignment,
 * AssemblyFailed, Unresolved, LowSupport) keeps it out of the VCF, and
 * counting the reference cannot remove it.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: True when the candidate is already rejected; otherwise false.
 * :rtype: bool
 */
bool isAlreadyRejected(const Candidate& candidate) {
    if (candidate.filters.empty()) {
        return false;
    }
    return true;
}

}  // namespace

/**
 * Assemble, remap, count the support, filter and genotype one candidate.
 * The reader belongs to the calling thread, so several candidates can run at
 * the same time, each with its own reader.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param reader: Alignment reader of the calling thread; each query sets its own region.
 * :type reader: BamReader&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void processCandidate(
    Candidate& candidate, BamReader& reader, const Scan& scan, const Config& config) {
    candidate.type = junctionType(candidate.first, candidate.second, 0);

    RecruitedReads recruited = recruitReads(reader, candidate, scan, config);
    if (!hasUsableEvidence(candidate, recruited, scan, config)) {
        // Only pairs with poorly mapped mates, and clips that do not point to
        // one position: no read can support it. It is not assembled, and it
        // is dropped after this stage (Main).
        candidate.hasOnlyPoorMates = true;
        return;
    }
    assembleAndRemap(candidate, recruited, scan, config);

    countAltSupport(candidate, recruited, scan, config);
    // The support filters use only the reads of the variant, which counting
    // the reference does not change (the reads it realigns to the variant
    // count for the genotype only)
    addSupportFilters(candidate, config);

    // Counting the reference reads queries the BAM again at each breakpoint.
    // Most candidates are rejected by now (on an exome, 9 in 10), and they are
    // not genotyped. When duplicate candidates are merged later, the
    // reference reads of the merged one are counted again (Collapse).
    if (isAlreadyRejected(candidate)) {
        annotateJunction(candidate, config);
        addPositionFilters(candidate, scan, config);
        return;
    }
    countRefSupport(reader, candidate, scan, config);
    annotateJunction(candidate, config);

    addPositionFilters(candidate, scan, config);
    setGenotype(candidate, config);
}

}  // namespace sv2
