#pragma once

#include "BamReader.h"
#include "Types.h"

#include <vector>

/** @file Link the two junctions of an inversion. */

namespace sv2 {

/**
 * Link the two junctions of an inversion, with or without deletions at its ends.
 *
 * They are linked if the same fragments, or the same contig, show both, or if
 * both pass and their breakpoints match within 20 bases. If a junction has several
 * possible partners, all of them stay separate.
 *
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: std::vector<Candidate>&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void linkEvents(std::vector<Candidate>& candidates, const Scan& scan, const Config& config);

/**
 * One candidate for a simple inversion (CPX_TYPE INV): the ++ junction, with
 * the fragments of both junctions, the reference fragments at both breakpoints, and a
 * genotype of all of them. Both junctions cross both breakpoints, so the variant and
 * the reference are counted on the same reads; a heterozygous inversion has
 * half of them, also with a breakpoint outside the targets.
 *
 * :param reader: Indexed alignment reader; region iteration may advance its current state.
 * :type reader: BamReader&
 * :param plus: Inversion junction with the plus-oriented breakpoint configuration.
 * :type plus: const Candidate&
 * :param minus: Complementary inversion junction with the minus-oriented configuration.
 * :type minus: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: One candidate for a simple inversion (CPX_TYPE INV): the ++ junction, with the
 *     fragments of both junctions, the reference fragments at both breakpoints, and a
 *     genotype of all of them.
 * :rtype: Candidate
 */
Candidate joinInversion(
    BamReader& reader,
    const Candidate& plus,
    const Candidate& minus,
    const Scan& scan,
    const Config& config);

}  // namespace sv2
