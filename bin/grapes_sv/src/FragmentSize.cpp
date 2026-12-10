#include "FragmentSize.h"
#include "BamRecord.h"

#include <algorithm>
#include <cstdlib>
#include <vector>

namespace sv2 {
namespace {

const size_t MAX_RECORDS = 100000;       // records to look at
const size_t MIN_FRAGMENTS = 30;         // fewer are not enough for an estimate
const Pos DEFAULT_MAX_FRAGMENT = 1000;   // used without an estimate
const Pos LARGEST_FRAGMENT = 100000;     // larger ones are not real fragments
const Pos MIN_MARGIN = 20;               // for libraries with very equal sizes
const double MAD_TO_SD = 1.4826;
const double SDS_ABOVE_MEDIAN = 6;

/**
 * Upper median, or 0 without values. The vector is a copy, so it can be sorted.
 *
 * :param values: Values used by the calculation, in their original order.
 * :type values: std::vector<Pos>
 *
 * :returns: Upper median, or 0 without values. The vector is a copy, so it can be sorted.
 * :rtype: Pos
 */
Pos medianOf(std::vector<Pos> values) {
    if (values.empty()) {
        return 0;
    }
    std::sort(values.begin(), values.end());
    return values[values.size() / 2];
}

/**
 * True for the first mate of a properly mapped pair.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isUsable(const BamRecord& record, const Config& config) {
    if (!record.isProperlyPaired() || !record.isFirstMate()) {
        return false;
    }
    if (record.isDuplicate() || record.isQcFailed()) {
        return false;
    }
    if (record.isSecondary() || record.isSupplementary()) {
        return false;
    }
    if (record.mapQuality() < config.minMapq) {
        return false;
    }
    return record.chromId() == record.mateChromId();
}

/**
 * Read Fragment Sizes for the current analysis inputs.
 *
 * :param reader: Indexed alignment reader; region iteration may advance its current state.
 * :type reader: BamReader&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: Read Fragment Sizes for the current analysis inputs.
 * :rtype: std::vector<Pos>
 */
std::vector<Pos> readFragmentSizes(BamReader& reader, const Config& config, const Scan& scan) {
    std::vector<Pos> sizes;
    BamRecord record;
    size_t inspected = 0;

    for (const Interval& region : scan.regions) {
        reader.SetRegion(scan.chroms[region.chromId], region.start, region.end);
        while (inspected < MAX_RECORDS && reader.GetNextRawRecord(record.raw())) {
            ++inspected;
            // The size is negative when the first mate is on the reverse strand
            Pos size = std::llabs(record.insertSize());
            bool validSize = size > 0 && size < LARGEST_FRAGMENT;
            if (validSize && isUsable(record, config)) {
                sizes.push_back(size);
            }
        }
        if (inspected >= MAX_RECORDS) {
            break;
        }
    }
    return sizes;
}

}  // namespace

/**
 * Estimate the median fragment size, its spread, and the size from which a pair
 * is discordant. Fills the fragment fields of the scan.
 *
 * :param reader: Indexed alignment reader; region iteration may advance its current state.
 * :type reader: BamReader&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: Scan&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void estimateFragmentSize(BamReader& reader, const Config& config, Scan& scan) {
    std::vector<Pos> sizes = readFragmentSizes(reader, config, scan);
    scan.fragmentMedian = medianOf(sizes);

    // The MAD (median absolute deviation) is not affected by a few SV pairs
    std::vector<Pos> deviations;
    for (Pos size : sizes) {
        deviations.push_back(std::llabs(size - scan.fragmentMedian));
    }
    scan.fragmentMad = medianOf(deviations);

    if (config.maxFragment > 0) {
        scan.maxFragment = config.maxFragment;
        return;
    }
    if (sizes.size() < MIN_FRAGMENTS) {
        scan.maxFragment = DEFAULT_MAX_FRAGMENT;
        return;
    }
    Pos margin = static_cast<Pos>(SDS_ABOVE_MEDIAN * MAD_TO_SD * scan.fragmentMad);
    margin = std::max(margin, MIN_MARGIN);
    scan.maxFragment = scan.fragmentMedian + margin;
}

}  // namespace sv2
