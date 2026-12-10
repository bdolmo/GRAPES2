#include "Scan.h"
#include "BamReader.h"
#include "BamRecord.h"
#include "FragmentSize.h"
#include "Intervals.h"
#include "ReadEvidence.h"
#include "Reference.h"

#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>

namespace sv2 {
namespace {


/** Identifies an observation, to keep it once: fragment, both cuts and kind. */
using EvidenceKey = std::tuple<std::string, int, Pos, char, int, Pos, char, int>;

/**
 * Make Key for the current analysis inputs.
 *
 * :param evidence: Evidence observation being classified or attached to a candidate.
 * :type evidence: const Evidence&
 *
 * :returns: Make Key for the current analysis inputs.
 * :rtype: EvidenceKey
 */
EvidenceKey makeKey(const Evidence& evidence) {
    return EvidenceKey(
        evidence.fragment,
        evidence.first.chromId,
        evidence.first.position,
        evidence.first.side,
        evidence.second.chromId,
        evidence.second.position,
        evidence.second.side,
        static_cast<int>(evidence.kind));
}

/**
 * Read Chromosomes for the current analysis inputs.
 *
 * :param header: Borrowed HTSlib alignment header used to resolve contig identifiers.
 * :type header: sam_hdr_t*
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: Scan&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void readChromosomes(sam_hdr_t* header, Scan& scan) {
    int count = sam_hdr_nref(header);
    for (int i = 0; i < count; ++i) {
        scan.chroms.push_back(sam_hdr_tid2name(header, i));
        scan.chromLengths.push_back(sam_hdr_tid2len(header, i));
    }
}

/**
 * Check Reference for the current analysis inputs.
 *
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 * :raises std::runtime_error: If input validation, reference access or resource allocation
 *     fails as described above.
 */
void checkReference(const Config& config, const Scan& scan) {
    Reference reference(config.reference);
    for (size_t i = 0; i < scan.chroms.size(); ++i) {
        Pos length = reference.chromLength(scan.chroms[i]);
        if (length != scan.chromLengths[i]) {
            throw std::runtime_error(
                "BAM/reference chromosome length mismatch: " + scan.chroms[i]);
        }
    }
}

/**
 * Load a BED that may be empty or absent, such as the blacklist or the mask.
 * Its intervals on other chromosomes are skipped, so a BED of another genome
 * version or naming (1 instead of chr1) would be skipped silently: warn then.
 *
 * :param path: Reference traversal or filesystem path, as indicated by its type.
 * :type path: const std::string&
 * :param name: Identifier used for the sample, field or output.
 * :type name: const std::string&
 * :param header: Borrowed HTSlib alignment header used to resolve contig identifiers.
 * :type header: sam_hdr_t*
 *
 * :returns: Load a BED that may be empty or absent, such as the blacklist or the mask. Its
 *     intervals on other chromosomes are skipped, so a BED of another genome version or
 *     naming (1 instead of chr1) would be skipped silently: warn then.
 * :rtype: std::vector<Interval>
 */
std::vector<Interval> loadOptionalIntervals(
    const std::string& path, const std::string& name, sam_hdr_t* header) {

    std::vector<Interval> intervals = loadIntervals(path, header, 0, false);
    if (path.empty()) {
        return intervals;
    }
    std::cerr << "GRAPES-SV2: " << intervals.size() << " " << name << " intervals\n";
    if (intervals.empty()) {
        std::cerr << "GRAPES-SV2: warning: no " << name << " interval is on a chromosome "
                  << "of the BAM. Check the genome version and the chromosome names: "
                  << path << "\n";
    }
    return intervals;
}

/**
 * Load Regions for the current analysis inputs.
 *
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param header: Borrowed HTSlib alignment header used to resolve contig identifiers.
 * :type header: sam_hdr_t*
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: Scan&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 * :raises std::runtime_error: If input validation, reference access or resource allocation
 *     fails as described above.
 */
void loadRegions(const Config& config, sam_hdr_t* header, Scan& scan) {
    scan.regions = loadIntervals(config.bed, header, config.assemblyWindow, true);

    if (config.bed.empty()) {
        for (size_t i = 0; i < scan.chroms.size(); ++i) {
            Interval wholeChrom;
            wholeChrom.chromId = static_cast<int>(i);
            wholeChrom.start = 0;
            wholeChrom.end = scan.chromLengths[i];
            scan.regions.push_back(wholeChrom);
        }
    } else if (scan.regions.empty()) {
        throw std::runtime_error("Target BED has no intervals");
    }

    scan.excluded = loadOptionalIntervals(config.blacklist, "blacklist", header);
    scan.masked = loadOptionalIntervals(config.mask, "mask", header);
}

/**
 * True if the record was already read with the previous region.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 * :param regionIndex: Index of the currently scanned genomic interval.
 * :type regionIndex: size_t
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool belongsToPreviousRegion(const BamRecord& record, size_t regionIndex, const Scan& scan) {
    if (regionIndex == 0) {
        return false;
    }
    const Interval& previous = scan.regions[regionIndex - 1];
    const Interval& current = scan.regions[regionIndex];
    if (previous.chromId != current.chromId) {
        return false;
    }
    return record.position() < previous.end;
}

/**
 * Test whether Usable Record holds for the supplied data.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isUsableRecord(const BamRecord& record, const Config& config) {
    if (record.isUnmapped() || record.isSecondary()) {
        return false;
    }
    if (record.isDuplicate() || record.isQcFailed()) {
        return false;
    }
    if (record.mapQuality() < config.minMapq) {
        return false;
    }
    return record.hasCigar();
}

/**
 * Test whether Inside Chromosome holds for the supplied data.
 *
 * :param breakend: Oriented breakpoint, represented with a zero-based interbase
 *     coordinate.
 * :type breakend: const Breakend&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isInsideChromosome(const Breakend& breakend, const Scan& scan) {
    if (breakend.position < 0) {
        return false;
    }
    return breakend.position <= scan.chromLengths[breakend.chromId];
}

/**
 * True if the breakpoint can be used: inside its chromosome and not excluded.
 *
 * :param breakend: Oriented breakpoint, represented with a zero-based interbase
 *     coordinate.
 * :type breakend: const Breakend&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isValidCut(const Breakend& breakend, const Scan& scan) {
    return isInsideChromosome(breakend, scan) && !isInside(breakend, scan.excluded);
}

/**
 * Add an observation to the scan, unless it is not valid or it is repeated.
 *
 * :param evidence: Evidence observation being classified or attached to a candidate.
 * :type evidence: Evidence
 * :param seen: Seen supplied to this operation.
 * :type seen: std::set<EvidenceKey>&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: Scan&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addEvidence(Evidence evidence, std::set<EvidenceKey>& seen, Scan& scan) {
    evidence.sortBreakends();
    if (!isValidCut(evidence.first, scan)) {
        return;
    }
    if (evidence.hasPartner() && !isValidCut(evidence.second, scan)) {
        return;
    }
    bool isNew = seen.insert(makeKey(evidence)).second;
    if (isNew) {
        scan.evidence.push_back(evidence);
    }
}

/**
 * Collect Evidence for the current analysis inputs.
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
void collectEvidence(BamReader& reader, const Config& config, Scan& scan) {
    std::set<EvidenceKey> seen;
    BamRecord record;

    for (size_t i = 0; i < scan.regions.size(); ++i) {
        const Interval& region = scan.regions[i];
        reader.SetRegion(scan.chroms[region.chromId], region.start, region.end);

        while (reader.GetNextRawRecord(record.raw())) {
            // A long alignment can overlap two regions. Read it only once.
            if (belongsToPreviousRegion(record, i, scan)) {
                continue;
            }
            ++scan.records;
            if (!isUsableRecord(record, config)) {
                ++scan.filteredRecords;
                continue;
            }
            std::vector<Evidence> found = evidenceFromRecord(
                record, reader.Header(), config, scan);
            for (const Evidence& evidence : found) {
                addEvidence(evidence, seen, scan);
            }
        }
    }
}

}  // namespace

/**
 * Check the inputs, estimate the fragment size and collect the evidence of the
 * target regions (or of the whole genome, without a BED).
 *
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: Check the inputs, estimate the fragment size and collect the evidence of the
 *     target regions (or of the whole genome, without a BED).
 * :rtype: Scan
 */
Scan scanAlignments(const Config& config) {
    Scan scan;
    BamReader reader(config.bam, config.reference);

    readChromosomes(reader.Header(), scan);
    checkReference(config, scan);
    loadRegions(config, reader.Header(), scan);
    estimateFragmentSize(reader, config, scan);
    collectEvidence(reader, config, scan);
    return scan;
}

}  // namespace sv2
