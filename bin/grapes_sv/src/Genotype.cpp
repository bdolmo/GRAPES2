#include "Genotype.h"

#include <algorithm>
#include <cmath>

namespace sv2 {
namespace {

const int GENOTYPES = 3;
const char* const GENOTYPE_NAMES[GENOTYPES] = {"0/0", "0/1", "1/1"};

/** Expected fraction of fragments with the variant, for each genotype. */
const double ALT_FRACTIONS[GENOTYPES] = {0.01, 0.5, 0.99};

/**
 * The same, if a cut is outside the targets. Only a part of each fragment with the
 * variant can be captured, so there are fewer of them than of the reference.
 */
const double ONE_SIDE_ALT_FRACTIONS[GENOTYPES] = {0.01, 0.25, 0.99};

const int MAX_PHRED = 999;
const int MAX_GENOTYPE_QUALITY = 99;
const int MIN_QUALITY = 10;

/** Fraction of fragments that look like the variant because of errors. */
const double ERROR_FRACTION = 0.01;

/**
 * Test whether the current data has Enough Data.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool hasEnoughData(const Candidate& candidate, const Config& config) {
    int alt = static_cast<int>(candidate.altFragments.size());
    int ref = static_cast<int>(candidate.refFragments.size());
    if (alt < config.minSupport) {
        return false;
    }
    // Pairs do not show the exact cut, so they also need reference fragments
    return candidate.isPrecise || ref >= config.minSupport;
}

/**
 * Log of the probability of these fragments, with a fraction of the variant.
 *
 * :param alt: Alt supporting-fragment count used in the genotype likelihood.
 * :type alt: int
 * :param ref: Ref supporting-fragment count used in the genotype likelihood.
 * :type ref: int
 * :param altFraction: Alt Fraction supplied to this operation.
 * :type altFraction: double
 *
 * :returns: Log of the probability of these fragments, with a fraction of the variant.
 * :rtype: double
 */
double logLikelihood(int alt, int ref, double altFraction) {
    return alt * std::log(altFraction) + ref * std::log(1 - altFraction);
}

/**
 * A difference of logs, in the Phred scale.
 *
 * :param logDifference: Log Difference supplied to this operation.
 * :type logDifference: double
 *
 * :returns: A difference of logs, in the Phred scale.
 * :rtype: int
 */
int toPhred(double logDifference) {
    double phred = 10 / std::log(10.0) * logDifference;
    int rounded = static_cast<int>(std::lround(phred));
    return std::min(MAX_PHRED, rounded);
}

/**
 * True for a variant that is rare in the sample, but frequent enough.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isAcceptedByVaf(const Candidate& candidate, const Config& config) {
    if (config.minVaf <= 0) {
        return false;
    }
    double fraction = candidate.alleleFraction();
    return fraction >= config.minVaf && fraction > ERROR_FRACTION;
}

/**
 * How much better the observed fraction is than errors, in the Phred scale.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: How much better the observed fraction is than errors, in the Phred scale.
 * :rtype: int
 */
int qualityOverErrors(const Candidate& candidate) {
    int alt = static_cast<int>(candidate.genotypeAltCount());
    int ref = static_cast<int>(candidate.refFragments.size());
    double fraction = std::min(candidate.alleleFraction(), 1 - ERROR_FRACTION);
    double observed = logLikelihood(alt, ref, fraction);
    double errors = logLikelihood(alt, ref, ERROR_FRACTION);
    return toPhred(observed - errors);
}

/**
 * A variant in a small part of the cells: the germline genotypes do not fit.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void setLowFractionGenotype(Candidate& candidate) {
    candidate.genotype = "0/1";
    candidate.genotypeQuality = 0;
    candidate.quality = qualityOverErrors(candidate);
}

}  // namespace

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
void setGenotype(Candidate& candidate, const Config& config) {
    if (!hasEnoughData(candidate, config)) {
        return;
    }
    int alt = static_cast<int>(candidate.genotypeAltCount());
    int ref = static_cast<int>(candidate.refFragments.size());

    const double* altFractions = ALT_FRACTIONS;
    if (candidate.hasUncapturedCut) {
        altFractions = ONE_SIDE_ALT_FRACTIONS;
    }
    double logLikelihoods[GENOTYPES];
    for (int i = 0; i < GENOTYPES; ++i) {
        logLikelihoods[i] = logLikelihood(alt, ref, altFractions[i]);
    }

    int best = 0;
    for (int i = 1; i < GENOTYPES; ++i) {
        if (logLikelihoods[i] > logLikelihoods[best]) {
            best = i;
        }
    }

    // How much worse each genotype is than the best one
    int phred[GENOTYPES];
    for (int i = 0; i < GENOTYPES; ++i) {
        phred[i] = toPhred(logLikelihoods[best] - logLikelihoods[i]);
    }

    int secondBest = MAX_PHRED;
    for (int i = 0; i < GENOTYPES; ++i) {
        if (i != best) {
            secondBest = std::min(secondBest, phred[i]);
        }
    }

    candidate.genotype = GENOTYPE_NAMES[best];
    candidate.genotypeQuality = std::min(MAX_GENOTYPE_QUALITY, secondBest);
    candidate.quality = phred[0];   // how much worse 0/0 is
    candidate.likelihoods = std::to_string(phred[0]) + ","
                          + std::to_string(phred[1]) + ","
                          + std::to_string(phred[2]);

    bool isHomRef = best == 0;
    if (isHomRef && isAcceptedByVaf(candidate, config)) {
        setLowFractionGenotype(candidate);
        isHomRef = false;
    }

    if (isHomRef) {
        candidate.filters.insert("HomRef");
    } else if (candidate.quality < MIN_QUALITY) {
        candidate.filters.insert("LowQual");
    }
}

}  // namespace sv2
