#include "Collapse.h"
#include "Genotype.h"
#include "Support.h"

#include <algorithm>
#include <map>
#include <string>
#include <tuple>

namespace sv2 {
namespace {

/** Candidates with the same key are the same junction. */
using JunctionKey = std::tuple<int, Pos, char, int, Pos, char, std::string, std::string, bool>;

/**
 * Make Key for the current analysis inputs.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: Make Key for the current analysis inputs.
 * :rtype: JunctionKey
 */
JunctionKey makeKey(const Candidate& candidate) {
    return JunctionKey(
        candidate.first.chromId,
        candidate.first.position,
        candidate.first.side,
        candidate.second.chromId,
        candidate.second.position,
        candidate.second.side,
        candidate.type,
        candidate.inserted,
        candidate.isPrecise);
}

/**
 * The support has changed, so compute again what depends on it.
 *
 * :param source: Coverage source used for inference, such as on-target or off-target
 *     counts.
 * :type source: const Candidate&
 * :param target: Target Candidate value compared, combined or updated by this operation.
 * :type target: Candidate&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void mergeFilters(const Candidate& source, Candidate& target, const Config& config) {
    target.filters.insert(source.filters.begin(), source.filters.end());
    target.filters.erase("LowSupport");
    target.filters.erase("LowQual");
    target.filters.erase("HomRef");
    if (target.altFragments.size() < static_cast<size_t>(config.minSupport)) {
        target.filters.insert("LowSupport");
    }
    setGenotype(target, config);
}

/**
 * Add a candidate to another one of the same junction. Each counted the reference
 * without the fragments of the other, which then looked like reference depth, so
 * the reference is counted again with all of them.
 *
 * :param source: Coverage source used for inference, such as on-target or off-target
 *     counts.
 * :type source: const Candidate&
 * :param target: Target Candidate value compared, combined or updated by this operation.
 * :type target: Candidate&
 * :param reader: Indexed alignment reader; region iteration may advance its current state.
 * :type reader: BamReader&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void mergeCandidate(
    const Candidate& source,
    Candidate& target,
    BamReader& reader,
    const Scan& scan,
    const Config& config) {

    joinSupport(source, target, scan);
    countRefSupport(reader, target, scan, config);
    mergeFilters(source, target, config);
}

/**
 * Comes Before for the current analysis inputs.
 *
 * :param left: Left Candidate value compared, combined or updated by this operation.
 * :type left: const Candidate&
 * :param right: Right Candidate value compared, combined or updated by this operation.
 * :type right: const Candidate&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool comesBefore(const Candidate& left, const Candidate& right) {
    if (left.first.sortKey() != right.first.sortKey()) {
        return left.first.sortKey() < right.first.sortKey();
    }
    if (left.second.sortKey() != right.second.sortKey()) {
        return left.second.sortKey() < right.second.sortKey();
    }
    return left.type < right.type;
}

}  // namespace

/**
 * Merge candidates with the same breakpoints, type and inserted bases. Their fragments
 * are joined (not added), and the genotype is computed again.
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
void collapseCandidates(
    std::vector<Candidate>& candidates, const Scan& scan, const Config& config) {
    std::vector<Candidate> merged;
    std::map<JunctionKey, size_t> indexByKey;
    BamReader reader(config.bam, config.reference);

    for (const Candidate& candidate : candidates) {
        JunctionKey key = makeKey(candidate);
        auto existing = indexByKey.find(key);
        if (existing == indexByKey.end()) {
            indexByKey[key] = merged.size();
            merged.push_back(candidate);
        } else {
            mergeCandidate(candidate, merged[existing->second], reader, scan, config);
        }
    }

    std::sort(merged.begin(), merged.end(), comesBefore);
    candidates = merged;
}

}  // namespace sv2
