#pragma once

#include "Types.h"

/** @file Genotype of a junction. */

namespace sv2 {

/**
 * Set the genotype, its quality and its likelihoods from the number of
 * fragments with and without the variant.
 *
 * The genotypes are those of a germline sample: 0, 1 or 2 copies of the variant.
 * With --min-vaf, a variant in a small part of the cells is also accepted.
 *
 * Adds HomRef if the sample does not seem to have the variant, and LowQual if it
 * is not clear. It does not matter if 0/1 and 1/1 cannot be told apart: in
 * targeted sequencing there can be no reference reads at a breakpoint.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void setGenotype(Candidate& candidate, const Config& config);

}  // namespace sv2
