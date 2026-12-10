#include "ReadEvidence.h"
#include "BamRecord.h"

#include <algorithm>
#include <cstdlib>
#include <exception>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>

namespace sv2 {
namespace {

// A pair this many times longer than the limit is not a normal fragment. The
// normal fragments above the limit are only a little longer.
const int VERY_LONG_PAIR = 2;

// Two alignments of a read can share up to this many bases (microhomology)
const int MAX_SPLIT_OVERLAP = 50;
const size_t SA_FIELDS = 6;

/**
 * The values that all the evidence of a record shares.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 *
 * :returns: The values that all the evidence of a record shares.
 * :rtype: Evidence
 */
Evidence commonEvidence(const BamRecord& record) {
    Evidence evidence;
    evidence.readName = record.name();
    evidence.readGroup = record.readGroup();
    evidence.fragment = record.fragment();
    evidence.sequence = record.sequence();
    evidence.mapq = record.mapQuality();
    evidence.flag = record.flag();
    evidence.baseQuality = record.meanBaseQuality(0, record.sequenceLength());
    return evidence;
}

// ---------------------------------------------------------------------------
// Soft clips
// ---------------------------------------------------------------------------

/**
 * True if the clip is long enough and its bases are good enough.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 * :param clipStart: Clip Start supplied to this operation.
 * :type clipStart: int
 * :param clipLength: Clip Length supplied to this operation.
 * :type clipLength: int
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isGoodClip(const BamRecord& record, int clipStart, int clipLength, const Config& config) {
    if (clipLength < config.minClip || clipLength > record.sequenceLength()) {
        return false;
    }
    double quality = record.meanBaseQuality(clipStart, clipStart + clipLength);
    return quality >= config.minBaseQuality;
}

/**
 * Add Clips for the current analysis inputs.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 * :param cigar: Parsed CIGAR operations in alignment order.
 * :type cigar: const Cigar&
 * :param common: Common supplied to this operation.
 * :type common: const Evidence&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param found: Number of successful or selected observations.
 * :type found: std::vector<Evidence>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addClips(
    const BamRecord& record,
    const Cigar& cigar,
    const Evidence& common,
    const Config& config,
    std::vector<Evidence>& found) {

    int leftLength = leftSoftClip(cigar);
    if (isGoodClip(record, 0, leftLength, config)) {
        Evidence evidence = common;
        evidence.kind = EvidenceKind::ClipLeft;
        evidence.clipLength = leftLength;
        evidence.clipQuality = record.meanBaseQuality(0, leftLength);
        evidence.first.chromId = record.chromId();
        evidence.first.position = record.position() + leftCutOffset(cigar);
        evidence.first.side = '-';
        found.push_back(evidence);
    }

    int rightLength = rightSoftClip(cigar);
    int rightStart = record.sequenceLength() - rightLength;
    if (isGoodClip(record, rightStart, rightLength, config)) {
        Evidence evidence = common;
        evidence.kind = EvidenceKind::ClipRight;
        evidence.clipLength = rightLength;
        evidence.clipQuality = record.meanBaseQuality(rightStart, rightStart + rightLength);
        evidence.first.chromId = record.chromId();
        evidence.first.position = record.end() - rightCutOffset(cigar);
        evidence.first.side = '+';
        found.push_back(evidence);
    }
}

// ---------------------------------------------------------------------------
// Insertions and deletions in the CIGAR
// ---------------------------------------------------------------------------

/**
 * Add Indels for the current analysis inputs.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 * :param cigar: Parsed CIGAR operations in alignment order.
 * :type cigar: const Cigar&
 * :param common: Common supplied to this operation.
 * :type common: const Evidence&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param found: Number of successful or selected observations.
 * :type found: std::vector<Evidence>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addIndels(
    const BamRecord& record,
    const Cigar& cigar,
    const Evidence& common,
    const Config& config,
    std::vector<Evidence>& found) {

    Pos referencePosition = record.position();
    int queryPosition = 0;

    size_t i = 0;
    while (i < cigar.size()) {
        if (!cigar[i].isIndel()) {
            if (cigar[i].usesReference()) {
                referencePosition += cigar[i].length;
            }
            if (cigar[i].usesQuery()) {
                queryPosition += cigar[i].length;
            }
            ++i;
            continue;
        }

        // A deletion next to an insertion is one replacement, in either order
        Pos deleted = 0;
        Pos inserted = 0;
        while (i < cigar.size() && cigar[i].isIndel()) {
            if (cigar[i].code == 'D') {
                deleted += cigar[i].length;
            } else {
                inserted += cigar[i].length;
            }
            ++i;
        }

        Pos size = std::max(deleted, inserted);
        if (size >= config.minSize && size <= config.maxSize) {
            Evidence evidence = common;
            evidence.kind = EvidenceKind::Indel;
            evidence.first.chromId = record.chromId();
            evidence.first.position = referencePosition;
            evidence.first.side = '+';
            evidence.second.chromId = record.chromId();
            evidence.second.position = referencePosition + deleted;
            evidence.second.side = '-';
            evidence.queryLeft = queryPosition;
            evidence.queryRight = queryPosition + static_cast<int>(inserted);
            found.push_back(evidence);
        }
        referencePosition += deleted;
        queryPosition += static_cast<int>(inserted);
    }
}

// ---------------------------------------------------------------------------
// Split alignments (SA tag)
// ---------------------------------------------------------------------------

/**
 * One alignment of a read. The query positions count from the start of the read
 * as it was sequenced, including hard clips, so that the alignments of one read
 * can be compared. The ends are not included.
 */
struct Segment {
    int chromId = UNKNOWN;
    Pos start = 0;
    Pos end = 0;
    int queryStart = 0;
    int queryEnd = 0;
    int readLength = 0;
    bool reverse = false;

    /**
     * Query Length for the current analysis inputs.
     *
     * :returns: Query Length for the current analysis inputs.
     * :rtype: int
     */
    int queryLength() const {
        return queryEnd - queryStart;
    }

    /**
     * The breakpoint where the read leaves this alignment.
     *
     * :returns: The breakpoint where the read leaves this alignment.
     * :rtype: Breakend
     */
    Breakend exitCut() const {
        Breakend cut;
        cut.chromId = chromId;
        if (reverse) {
            cut.position = start;
            cut.side = '-';
        } else {
            cut.position = end;
            cut.side = '+';
        }
        return cut;
    }

    /**
     * The breakpoint where the read enters this alignment.
     *
     * :returns: The breakpoint where the read enters this alignment.
     * :rtype: Breakend
     */
    Breakend entryCut() const {
        Breakend cut;
        cut.chromId = chromId;
        if (reverse) {
            cut.position = end;
            cut.side = '+';
        } else {
            cut.position = start;
            cut.side = '-';
        }
        return cut;
    }
};

/**
 * Make Segment for the current analysis inputs.
 *
 * :param chromId: Reference-contig index in alignment-header order.
 * :type chromId: int
 * :param start: Included start coordinate of the interval or sequence slice.
 * :type start: Pos
 * :param reverse: Use the reverse-complement orientation of the reference window.
 * :type reverse: bool
 * :param cigar: Parsed CIGAR operations in alignment order.
 * :type cigar: const Cigar&
 *
 * :returns: Make Segment for the current analysis inputs.
 * :rtype: Segment
 */
Segment makeSegment(
    int chromId,
    Pos start,
    bool reverse,
    const Cigar& cigar) {

    Segment segment;
    segment.chromId = chromId;
    segment.start = start;
    segment.end = start;
    segment.reverse = reverse;

    for (const CigarOperation& operation : cigar) {
        if (operation.usesReference()) {
            segment.end += operation.length;
        }
        if (operation.usesQuery() || operation.code == 'H') {
            segment.readLength += operation.length;
        }
    }

    if (reverse) {
        segment.queryStart = rightClip(cigar);
        segment.queryEnd = segment.readLength - leftClip(cigar);
    } else {
        segment.queryStart = leftClip(cigar);
        segment.queryEnd = segment.readLength - rightClip(cigar);
    }
    return segment;
}

/**
 * Comes Before for the current analysis inputs.
 *
 * :param first: First Segment value compared, combined or updated by this operation.
 * :type first: const Segment&
 * :param second: Second Segment value compared, combined or updated by this operation.
 * :type second: const Segment&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool comesBefore(const Segment& first, const Segment& second) {
    return std::tie(first.queryStart, first.queryEnd, first.chromId, first.start)
         < std::tie(second.queryStart, second.queryEnd, second.chromId, second.start);
}

/**
 * Split Text for the current analysis inputs.
 *
 * :param text: Input text inspected or parsed by the operation.
 * :type text: const std::string&
 * :param separator: Text inserted between consecutive output items.
 * :type separator: char
 *
 * :returns: Split Text for the current analysis inputs.
 * :rtype: std::vector<std::string>
 */
std::vector<std::string> splitText(const std::string& text, char separator) {
    std::vector<std::string> parts;
    /**
     * Stream for the current analysis inputs.
     *
     * :returns: Stream for the current analysis inputs.
     * :rtype: std::istringstream
     */
    std::istringstream stream(text);
    std::string part;
    while (std::getline(stream, part, separator)) {
        parts.push_back(part);
    }
    return parts;
}

/**
 * Read one alignment of an SA tag: chrom,pos,strand,CIGAR,mapq,NM.
 * Return false if it should be ignored. Throws if it is not valid.
 *
 * :param text: Input text inspected or parsed by the operation.
 * :type text: const std::string&
 * :param readLength: Read Length supplied to this operation.
 * :type readLength: int
 * :param header: Borrowed HTSlib alignment header used to resolve contig identifiers.
 * :type header: sam_hdr_t*
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param segment: Segment supplied to this operation.
 * :type segment: Segment&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 * :raises std::runtime_error: If input validation, reference access or resource allocation
 *     fails as described above.
 */
bool parseSplitAlignment(
    const std::string& text,
    int readLength,
    sam_hdr_t* header,
    const Config& config,
    const Scan& scan,
    Segment& segment) {

    std::vector<std::string> fields = splitText(text, ',');
    if (fields.size() != SA_FIELDS) {
        throw std::runtime_error("Invalid SA");
    }
    const std::string& strand = fields[2];
    if (strand != "+" && strand != "-") {
        throw std::runtime_error("Invalid SA");
    }

    int chromId = sam_hdr_name2tid(header, fields[0].c_str());
    if (chromId < 0) {
        return false;
    }
    int mapq = std::stoi(fields[4]);
    if (mapq < config.minMapq) {
        return false;
    }

    Pos start = std::stoll(fields[1]) - 1;
    if (start < 0) {
        throw std::runtime_error("Invalid SA position");
    }

    segment = makeSegment(chromId, start, strand == "-", parseCigar(fields[3]));
    if (segment.readLength != readLength) {
        throw std::runtime_error("Invalid SA bounds");
    }
    if (segment.end > scan.chromLengths[chromId]) {
        throw std::runtime_error("Invalid SA bounds");
    }
    return true;
}

/**
 * True if two consecutive alignments of a read describe a usable junction.
 *
 * :param left: Left Segment value compared, combined or updated by this operation.
 * :type left: const Segment&
 * :param right: Right Segment value compared, combined or updated by this operation.
 * :type right: const Segment&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isGoodSplit(const Segment& left, const Segment& right, const Config& config) {
    if (left.queryLength() < config.minClip || right.queryLength() < config.minClip) {
        return false;
    }
    if (left.queryEnd - right.queryStart > MAX_SPLIT_OVERLAP) {
        return false;
    }
    return right.queryStart - left.queryEnd <= config.maxContigLength;
}

/**
 * True if the junction is large enough, or changes chromosome or strand.
 *
 * :param evidence: Evidence observation being classified or attached to a candidate.
 * :type evidence: const Evidence&
 * :param insertedLength: Length of the novel junction sequence in bases.
 * :type insertedLength: int
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isLargeJunction(const Evidence& evidence, int insertedLength, const Config& config) {
    if (evidence.first.chromId != evidence.second.chromId) {
        return true;
    }
    if (evidence.first.side == evidence.second.side) {
        return true;
    }
    if (std::llabs(evidence.first.position - evidence.second.position) >= config.minSize) {
        return true;
    }
    return insertedLength >= config.minSize;
}

/**
 * Find the junction in the stored sequence. The alignments use the sequenced
 * strand and include hard clips, but the stored sequence does not.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 * :param hardClipLeft: Hard Clip Left supplied to this operation.
 * :type hardClipLeft: int
 * :param readLength: Read Length supplied to this operation.
 * :type readLength: int
 * :param left: Left Segment value compared, combined or updated by this operation.
 * :type left: const Segment&
 * :param right: Right Segment value compared, combined or updated by this operation.
 * :type right: const Segment&
 * :param evidence: Evidence observation being classified or attached to a candidate.
 * :type evidence: Evidence&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void setQueryPosition(
    const BamRecord& record,
    int hardClipLeft,
    int readLength,
    const Segment& left,
    const Segment& right,
    Evidence& evidence) {

    if (record.isReverseStrand()) {
        evidence.queryLeft = readLength - right.queryStart - hardClipLeft;
        evidence.queryRight = readLength - left.queryEnd - hardClipLeft;
    } else {
        evidence.queryLeft = left.queryEnd - hardClipLeft;
        evidence.queryRight = right.queryStart - hardClipLeft;
    }

    int lowest = std::min(evidence.queryLeft, evidence.queryRight);
    int highest = std::max(evidence.queryLeft, evidence.queryRight);
    if (lowest < 0 || highest > record.sequenceLength()) {
        evidence.queryLeft = UNKNOWN;
        evidence.queryRight = UNKNOWN;
    }
}

/**
 * Bases that are equal at both breakpoints (microhomology) are aligned in both segments.
 * Take them from the lower breakpoint, so that they count once. It is always the lower
 * breakpoint, so that reads of both strands give the same position.
 *
 * :param left: Left Segment value compared, combined or updated by this operation.
 * :type left: const Segment&
 * :param right: Right Segment value compared, combined or updated by this operation.
 * :type right: const Segment&
 * :param evidence: Evidence observation being classified or attached to a candidate.
 * :type evidence: Evidence&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void removeOverlap(const Segment& left, const Segment& right, Evidence& evidence) {
    int overlap = left.queryEnd - right.queryStart;
    int shorter = std::min(left.queryLength(), right.queryLength());
    if (overlap <= 0 || overlap >= shorter) {
        return;
    }

    Breakend* lower = &evidence.first;
    if (evidence.second < evidence.first) {
        lower = &evidence.second;
    }
    if (lower->side == '+') {
        lower->position -= overlap;
    } else {
        lower->position += overlap;
    }
}

/**
 * Add Splits for the current analysis inputs.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 * :param header: Borrowed HTSlib alignment header used to resolve contig identifiers.
 * :type header: sam_hdr_t*
 * :param cigar: Parsed CIGAR operations in alignment order.
 * :type cigar: const Cigar&
 * :param common: Common supplied to this operation.
 * :type common: const Evidence&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: Scan&
 * :param found: Number of successful or selected observations.
 * :type found: std::vector<Evidence>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addSplits(
    const BamRecord& record,
    sam_hdr_t* header,
    const Cigar& cigar,
    const Evidence& common,
    const Config& config,
    Scan& scan,
    std::vector<Evidence>& found) {

    Segment primary = makeSegment(
        record.chromId(), record.position(), record.isReverseStrand(), cigar);
    std::vector<Segment> segments;
    segments.push_back(primary);

    std::vector<std::string> alignments = splitText(record.textTag("SA"), ';');
    for (const std::string& alignment : alignments) {
        if (alignment.empty()) {
            continue;
        }
        try {
            Segment segment;
            bool usable = parseSplitAlignment(
                alignment, primary.readLength, header, config, scan, segment);
            if (usable) {
                segments.push_back(segment);
            }
        } catch (const std::exception&) {
            ++scan.malformedSplits;
        }
    }

    int hardClipLeft = 0;
    if (cigar.front().code == 'H') {
        hardClipLeft = cigar.front().length;
    }

    // Each pair of consecutive alignments along the read is a junction
    std::sort(segments.begin(), segments.end(), comesBefore);
    for (size_t i = 1; i < segments.size(); ++i) {
        const Segment& left = segments[i - 1];
        const Segment& right = segments[i];
        if (!isGoodSplit(left, right, config)) {
            continue;
        }

        Evidence evidence = common;
        evidence.kind = EvidenceKind::Split;
        evidence.first = left.exitCut();
        evidence.second = right.entryCut();
        removeOverlap(left, right, evidence);
        setQueryPosition(record, hardClipLeft, primary.readLength, left, right, evidence);
        if (i >= 2) {
            evidence.previous = segments[i - 2].exitCut();
        }
        if (i + 1 < segments.size()) {
            evidence.next = segments[i + 1].entryCut();
        }

        int insertedLength = right.queryStart - left.queryEnd;
        if (isLargeJunction(evidence, insertedLength, config)) {
            found.push_back(evidence);
        }
    }
}

// ---------------------------------------------------------------------------
// Discordant pairs
// ---------------------------------------------------------------------------

/**
 * Length of the mate on the reference. Without an MC tag, it uses this read's.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 *
 * :returns: Length of the mate on the reference. Without an MC tag, it uses this read's.
 * :rtype: Pos
 */
Pos mateReferenceLength(const BamRecord& record) {
    std::string mateCigar = record.textTag("MC");
    if (!mateCigar.empty()) {
        try {
            Segment mate = makeSegment(
                record.mateChromId(), record.matePosition(), false, parseCigar(mateCigar));
            return mate.end - mate.start;
        } catch (const std::exception&) {
            // An invalid tag: use the length of this read
        }
    }
    return record.sequenceLength();
}

/**
 * True if the mates overlap, in opposite strands. It happens in fragments that
 * are shorter than the reads: the mates can go past each other, and look like a
 * tandem duplication.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isShortFragment(const BamRecord& record) {
    if (record.chromId() != record.mateChromId()) {
        return false;
    }
    if (record.isReverseStrand() == record.isMateReverseStrand()) {
        return false;
    }
    Pos mateEnd = record.matePosition() + mateReferenceLength(record);
    return record.position() < mateEnd && record.matePosition() < record.end();
}

/**
 * True if the mates point to each other, on the same chromosome.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool hasNormalOrientation(const BamRecord& record) {
    bool mateReverse = record.isMateReverseStrand();
    if (record.chromId() != record.mateChromId()) {
        return false;
    }
    if (record.isReverseStrand() == mateReverse) {
        return false;
    }
    if (record.isReverseStrand()) {
        return record.position() >= record.matePosition();
    }
    return record.position() <= record.matePosition();
}

/**
 * Distance covered by the pair. Without a TLEN, it uses the mapped positions.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 *
 * :returns: Distance covered by the pair. Without a TLEN, it uses the mapped positions.
 * :rtype: Pos
 */
Pos pairSpan(const BamRecord& record) {
    if (record.insertSize() != 0) {
        return std::llabs(record.insertSize());
    }
    Pos end = std::max<Pos>(record.end(), record.matePosition() + record.sequenceLength());
    Pos start = std::min(record.position(), record.matePosition());
    return end - start;
}

/**
 * Add Pair for the current analysis inputs.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 * :param common: Common supplied to this operation.
 * :type common: const Evidence&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param found: Number of successful or selected observations.
 * :type found: std::vector<Evidence>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addPair(
    const BamRecord& record,
    const Evidence& common,
    const Config& config,
    const Scan& scan,
    std::vector<Evidence>& found) {

    if (!record.isPaired() || record.isMateUnmapped()) {
        return;
    }
    if (record.mateChromId() < 0 || record.matePosition() < 0) {
        return;
    }

    Evidence evidence = common;
    evidence.kind = EvidenceKind::Pair;
    evidence.isVeryLongPair = pairSpan(record) >= VERY_LONG_PAIR * scan.maxFragment;

    if (record.hasTag("MQ")) {
        evidence.mateMapq = record.integerTag("MQ");
        if (evidence.mateMapq < config.minMapq) {
            return;
        }
    }

    if (isShortFragment(record)) {
        return;
    }
    if (hasNormalOrientation(record) && pairSpan(record) <= scan.maxFragment) {
        return;
    }

    evidence.first.chromId = record.chromId();
    if (record.isReverseStrand()) {
        evidence.first.position = record.position();
        evidence.first.side = '-';
    } else {
        evidence.first.position = record.end();
        evidence.first.side = '+';
    }

    evidence.second.chromId = record.mateChromId();
    if (record.isMateReverseStrand()) {
        evidence.second.position = record.matePosition();
        evidence.second.side = '-';
    } else {
        evidence.second.position = record.matePosition() + mateReferenceLength(record);
        evidence.second.side = '+';
    }
    found.push_back(evidence);
}

}  // namespace

/**
 * Return the evidence of one record: soft clips, indels, split alignments and
 * a discordant pair. Invalid SA tags are counted in scan.malformedSplits.
 *
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: const BamRecord&
 * :param header: Borrowed HTSlib alignment header used to resolve contig identifiers.
 * :type header: sam_hdr_t*
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: Scan&
 *
 * :returns: The evidence of one record: soft clips, indels, split alignments and a
 *     discordant pair. Invalid SA tags are counted in scan.malformedSplits.
 * :rtype: std::vector<Evidence>
 */
std::vector<Evidence> evidenceFromRecord(
    const BamRecord& record,
    sam_hdr_t* header,
    const Config& config,
    Scan& scan) {

    std::vector<Evidence> found;
    // A supplementary record is a part of a read, often hard-clipped. The primary
    // record holds the whole read, and its SA tag shows the split: use the read
    // once, from there.
    if (record.isSupplementary()) {
        return found;
    }
    Evidence common = commonEvidence(record);
    Cigar cigar = record.cigar();

    addClips(record, cigar, common, config, found);
    addIndels(record, cigar, common, config, found);

    addSplits(record, header, cigar, common, config, scan, found);
    addPair(record, common, config, scan, found);
    return found;
}

}  // namespace sv2
