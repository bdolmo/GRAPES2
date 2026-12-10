#include "Recruit.h"
#include "BamRecord.h"

#include <algorithm>
#include <cstdint>
#include <utility>

namespace sv2 {
namespace {

/** Reads to keep in memory, as a multiple of the reads to assemble. */
const size_t READS_IN_MEMORY_FACTOR = 10;

/**
 * The identity of a read: its fragment and its sequence, which tells the mates
 * apart. Supplementary records are not recruited, so a read has one sequence.
 *
 * :param fragment: Read-group and query-name key shared by both mates and supplementary
 *     records.
 * :type fragment: const std::string&
 * :param sequence: Nucleotide sequence in the orientation described by the operation.
 * :type sequence: const std::string&
 *
 * :returns: The identity of a read: its fragment and its sequence, which tells the mates
 *     apart. Supplementary records are not recruited, so a read has one sequence.
 * :rtype: std::string
 */
std::string makeReadKey(const std::string& fragment, const std::string& sequence) {
    return fragment + "\x1e" + sequence;
}

/**
 * A number made from a text (FNV-1a). It is always the same for the same text,
 * so the same reads are chosen in every run.
 *
 * :param text: Input text inspected or parsed by the operation.
 * :type text: const std::string&
 *
 * :returns: A number made from a text (FNV-1a). It is always the same for the same text,
 *     so the same reads are chosen in every run.
 * :rtype: uint64_t
 */
uint64_t stableHash(const std::string& text) {
    uint64_t hash = 14695981039346656037ULL;
    for (unsigned char character : text) {
        hash ^= character;
        hash *= 1099511628211ULL;
    }
    return hash;
}

/** Where a read goes in the repeatable order of keepBestReads. */
struct ReadOrder {
    bool isEvidence = false;
    uint64_t hash = 0;
    size_t index = 0;
};

/**
 * The repeatable order of the reads: evidence first, then by the hash of the
 * key, then by the key. The hash is computed once per read, not at every
 * comparison: the keys hold the whole read sequence.
 */
class ReadOrderComparator {
public:
    /**
     * Compare reads of this vector.
     *
     * :param reads: The reads that the orders point to.
     * :type reads: const std::vector<Read>&
     *
     * :returns: No return value.
     * :rtype: None
     */
    explicit ReadOrderComparator(const std::vector<Read>& reads) : reads_(reads) {}

    /**
     * True if ``left`` comes before ``right``.
     *
     * :param left: Order of the first read.
     * :type left: const ReadOrder&
     * :param right: Order of the second read.
     * :type right: const ReadOrder&
     *
     * :returns: True when the first read comes before the second one.
     * :rtype: bool
     */
    bool operator()(const ReadOrder& left, const ReadOrder& right) const {
        if (left.isEvidence != right.isEvidence) {
            return left.isEvidence;
        }
        if (left.hash != right.hash) {
            return left.hash < right.hash;
        }
        return reads_[left.index].key < reads_[right.index].key;
    }

private:
    const std::vector<Read>& reads_;
};

/**
 * Note if the mate in this record is well mapped.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param recruited: Locally recruited reads, mate metadata and unique fragment identities.
 * :type recruited: RecruitedReads&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void noteMate(const BamRecord& record, const Config& config, RecruitedReads& recruited) {
    if (!record.isPaired()) {
        return;
    }
    if (record.isSecondary() || record.isSupplementary()) {
        return;
    }

    std::string fragment = record.fragment();
    bool isPoor = record.isUnmapped()
               || record.isDuplicate()
               || record.isQcFailed()
               || record.mapQuality() < config.minMapq;
    if (isPoor) {
        recruited.poorMates.insert(fragment);
    } else if (record.isFirstMate()) {
        recruited.goodFirstMates.insert(fragment);
    } else if (record.isSecondMate()) {
        recruited.goodSecondMates.insert(fragment);
    }
}

/**
 * Unmapped reads next to a mapped mate are useful, whatever their quality.
 * A supplementary record is a part of a read whose primary record holds all of
 * it (it is often hard-clipped): the read is taken from the primary one.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool canRecruit(const BamRecord& record, const Config& config) {
    if (record.isDuplicate() || record.isQcFailed() || record.isSecondary()) {
        return false;
    }
    if (record.isSupplementary()) {
        return false;
    }
    if (!record.isUnmapped() && record.mapQuality() < config.minMapq) {
        return false;
    }
    return record.sequenceLength() > 0;
}

/**
 * True if a read without evidence is close enough to the breakpoint to help
 * the assembly: an aligned read within one read length of it, or an unmapped read.
 *
 * Aligned reads within one read length can cross the junction or extend its
 * flanks. Ordinary linked candidates use this bound to limit reference-only
 * reads. Inversion-like candidates retain the full window because internal
 * reads can bridge two junctions. An unmapped read is placed at the position of its mate, up
 * to a fragment away, and may hold inserted sequence, so the whole assembly
 * window is kept for it.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 * :param breakpoint: Breakpoint position on the record's chromosome.
 * :type breakpoint: Pos
 *
 * :returns: True when the read should be recruited; otherwise false.
 * :rtype: bool
 */
bool isNearBreakpoint(const BamRecord& record, Pos breakpoint) {
    if (record.isUnmapped()) {
        return true;
    }
    Pos readLength = record.sequenceLength();
    Pos nearStart = breakpoint - readLength;
    Pos nearEnd = breakpoint + readLength;
    if (record.end() <= nearStart) {
        return false;
    }
    if (record.position() >= nearEnd) {
        return false;
    }
    return true;
}

/**
 * Keep the best reads, and true if some were left out. The order does not depend
 * on the positions, so the reads that stay are from both sides of the breakpoint.
 *
 * :param reads: Recruited reads and their fragment identifiers used for local assembly or
 *     support.
 * :type reads: std::vector<Read>&
 * :param maxReads: Max Reads supplied to this operation.
 * :type maxReads: size_t
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool keepBestReads(std::vector<Read>& reads, size_t maxReads) {
    std::vector<ReadOrder> orders;
    orders.reserve(reads.size());
    for (size_t i = 0; i < reads.size(); ++i) {
        ReadOrder order;
        order.isEvidence = reads[i].isEvidence;
        order.hash = stableHash(reads[i].key);
        order.index = i;
        orders.push_back(order);
    }
    ReadOrderComparator comesBefore(reads);
    std::sort(orders.begin(), orders.end(), comesBefore);

    std::vector<Read> sorted;
    sorted.reserve(reads.size());
    for (const ReadOrder& order : orders) {
        sorted.push_back(std::move(reads[order.index]));
    }
    reads = std::move(sorted);

    if (reads.size() <= maxReads) {
        return false;
    }
    reads.resize(maxReads);
    return true;
}

/** Adds each read once. */
class ReadCollector {
public:
    /**
     * Initialize Read Collector and retain the supplied inputs.
     *
     * :param reads: Recruited reads and their fragment identifiers used for local assembly or
     *     support.
     * :type reads: std::vector<Read>&
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: None
     */
    explicit ReadCollector(std::vector<Read>& reads) : reads_(reads) {}

    /**
     * Add for the current analysis inputs.
     *
     * :param fragment: Read-group and query-name key shared by both mates and supplementary
     *     records.
     * :type fragment: const std::string&
     * :param sequence: Nucleotide sequence in the orientation described by the operation.
     * :type sequence: const std::string&
     * :param isEvidence: Is Evidence supplied to this operation.
     * :type isEvidence: bool
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: void
     */
    void add(const std::string& fragment, const std::string& sequence, bool isEvidence) {
        Read read;
        read.key = makeReadKey(fragment, sequence);
        read.fragment = fragment;
        read.sequence = sequence;
        read.isEvidence = isEvidence;

        bool isNew = keys_.insert(read.key).second;
        if (isNew) {
            reads_.push_back(read);
        }
    }

private:
    std::vector<Read>& reads_;
    std::set<std::string> keys_;
};

}  // namespace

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
bool RecruitedReads::bothMatesAreGood(const std::string& fragment) const {
    return goodFirstMates.count(fragment) > 0 && goodSecondMates.count(fragment) > 0;
}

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
std::set<std::string> evidenceFragments(const Candidate& candidate, const Scan& scan) {
    std::set<std::string> fragments;
    for (size_t evidenceIndex : candidate.evidence) {
        fragments.insert(scan.evidence[evidenceIndex].fragment);
    }
    return fragments;
}

/**
 * Take the reads of the evidence and the reads near both breakpoints. If there are too
 * many, the evidence goes first, and the rest are chosen in a repeatable way.
 *
 * The whole assembly window is read, so the mates of the evidence are always
 * seen. Ordinary linked candidates recruit reads within one read length and
 * unmapped reads. Inversion-like candidates retain interior reads across the
 * full window so separate junction read groups can assemble one haplotype.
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
    const Config& config) {

    RecruitedReads recruited;
    ReadCollector collector(recruited.reads);
    std::set<std::string> fragments = evidenceFragments(candidate, scan);
    size_t maxReads = static_cast<size_t>(config.maxReads);

    // The evidence first: its reads can be far from the cuts
    for (size_t evidenceIndex : candidate.evidence) {
        const Evidence& evidence = scan.evidence[evidenceIndex];
        collector.add(evidence.fragment, evidence.sequence, true);
    }

    // Without a known partner, the other side of the junction can be anywhere
    // in the window (a small deletion seen from its clips on one side only):
    // the whole window is recruited so the assembly can reach it.
    bool narrowRecruitment = candidate.hasPartner();
    if (narrowRecruitment) {
        if (candidate.first.side == candidate.second.side) {
            // Same-side breakends can delimit an inverted segment. Interior
            // reads are needed to phase its two junctions through assembly.
            narrowRecruitment = false;
        }
    }

    BamRecord record;
    for (const Breakend& cut : candidate.knownBreakends()) {
        Pos start = std::max<Pos>(0, cut.position - config.assemblyWindow);
        Pos end = std::min<Pos>(
            scan.chromLengths[cut.chromId], cut.position + config.assemblyWindow);
        reader.SetRegion(scan.chroms[cut.chromId], start, end);

        // Read all of them, even if the depth is very high: a mate that is not seen
        // would be a pair without support
        while (reader.GetNextRawRecord(record.raw())) {
            std::string fragment = record.fragment();
            bool isEvidence = fragments.count(fragment) > 0;
            if (isEvidence) {
                noteMate(record, config, recruited);
            }
            if (!canRecruit(record, config)) {
                continue;
            }
            if (!isEvidence) {
                if (narrowRecruitment) {
                    if (!isNearBreakpoint(record, cut.position)) {
                        continue;
                    }
                }
            }
            collector.add(fragment, record.sequence(), isEvidence);
            if (recruited.reads.size() >= maxReads * READS_IN_MEMORY_FACTOR) {
                candidate.downsampled = true;
                keepBestReads(recruited.reads, maxReads);
            }
        }
    }

    if (keepBestReads(recruited.reads, maxReads)) {
        candidate.downsampled = true;
    }
    return recruited;
}

}  // namespace sv2
