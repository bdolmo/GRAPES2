#pragma once

#include "BamReader.h"
#include "Types.h"

#include <map>
#include <set>
#include <string>
#include <vector>

/** @file Collect the reads that will be assembled. */

namespace sv2 {

/** The reads around a candidate, and what is known about their mates. */
struct RecruitedReads {
    std::vector<Read> reads;

    /** Fragments with a mate that is unmapped, duplicated or poorly mapped. */
    std::set<std::string> poorMates;

    /** Fragments whose first mate (or second mate) was seen well mapped. */
    std::set<std::string> goodFirstMates;
    std::set<std::string> goodSecondMates;

    /**
     * Both Mates Are Good for the current analysis inputs.
     *
     * :param fragment: Read-group and query-name key shared by both mates and supplementary
     *     records.
     * :type fragment: const std::string&
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool bothMatesAreGood(const std::string& fragment) const;
};

/**
 * Take the reads of the evidence and the reads near both breakpoints. If there are too
 * many, the evidence goes first, and the rest are chosen in a repeatable way.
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
 * :returns: Take the reads of the evidence and the reads near both breakpoints. If there
 *     are too many, the evidence goes first, and the rest are chosen in a repeatable way.
 * :rtype: RecruitedReads
 */
RecruitedReads recruitReads(
    BamReader& reader,
    Candidate& candidate,
    const Scan& scan,
    const Config& config);

/**
 * Fragments of all the evidence of a candidate.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: Fragments of all the evidence of a candidate.
 * :rtype: std::set<std::string>
 */
std::set<std::string> evidenceFragments(const Candidate& candidate, const Scan& scan);

}  // namespace sv2
