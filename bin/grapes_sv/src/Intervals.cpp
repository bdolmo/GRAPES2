#include "Intervals.h"

#include <algorithm>
#include <sstream>
#include <stdexcept>
#include <tuple>

#include <htslib/hts.h>
#include <htslib/kstring.h>

namespace sv2 {
namespace {

/**
 * Starts With for the current analysis inputs.
 *
 * :param text: Input text inspected or parsed by the operation.
 * :type text: const std::string&
 * :param prefix: Output filename prefix, excluding the per-output suffix.
 * :type prefix: const std::string&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool startsWith(const std::string& text, const std::string& prefix) {
    return text.compare(0, prefix.size(), prefix) == 0;
}

/**
 * Test whether Header Line holds for the supplied data.
 *
 * :param line: One input line, including VCF or table header syntax when present.
 * :type line: const std::string&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isHeaderLine(const std::string& line) {
    if (line.empty() || line[0] == '#') {
        return true;
    }
    return startsWith(line, "track") || startsWith(line, "browser");
}

/**
 * Comes Before for the current analysis inputs.
 *
 * :param first: First Interval value compared, combined or updated by this operation.
 * :type first: const Interval&
 * :param second: Second Interval value compared, combined or updated by this operation.
 * :type second: const Interval&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool comesBefore(const Interval& first, const Interval& second) {
    return std::tie(first.chromId, first.start, first.end)
         < std::tie(second.chromId, second.start, second.end);
}

/**
 * Join overlapping or touching intervals. The input must be sorted.
 *
 * :param sorted: Sorted supplied to this operation.
 * :type sorted: const std::vector<Interval>&
 *
 * :returns: Join overlapping or touching intervals. The input must be sorted.
 * :rtype: std::vector<Interval>
 */
std::vector<Interval> mergeIntervals(const std::vector<Interval>& sorted) {
    std::vector<Interval> merged;
    for (const Interval& interval : sorted) {
        bool joinsPrevious = false;
        if (!merged.empty()) {
            const Interval& previous = merged.back();
            joinsPrevious = previous.chromId == interval.chromId
                         && interval.start <= previous.end;
        }
        if (joinsPrevious) {
            merged.back().end = std::max(merged.back().end, interval.end);
        } else {
            merged.push_back(interval);
        }
    }
    return merged;
}

// KS_SEP_LINE of htslib/kseq.h: hts_getline splits the text at line ends
const int LINE_SEPARATOR = 2;

/** Reads a text file line by line, plain or compressed with gzip or bgzip. */
class LineReader {
public:
    /**
     * Initialize Line Reader and retain the supplied inputs.
     *
     * :param path: Reference traversal or filesystem path, as indicated by its type.
     * :type path: const std::string&
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: None
     * :raises std::runtime_error: If input validation, reference access or resource allocation
     *     fails as described above.
     */
    explicit LineReader(const std::string& path) {
        file_ = hts_open(path.c_str(), "r");
        if (file_ == nullptr) {
            throw std::runtime_error("Cannot open BED: " + path);
        }
    }

    /**
     * Release the resources owned by this instance.
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: None
     */
    ~LineReader() {
        free(line_.s);
        hts_close(file_);
    }

    /**
     * Initialize Line Reader and retain the supplied inputs.
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: None
     */
    LineReader(const LineReader&) = delete;
    /**
     * Apply the comparison or ownership operation declared by this operator.
     *
     * :returns: Apply the comparison or ownership operation declared by this operator.
     * :rtype: LineReader&
     */
    LineReader& operator=(const LineReader&) = delete;

    /**
     * The next line, without its end. False at the end of the file.
     *
     * :param line: One input line, including VCF or table header syntax when present.
     * :type line: std::string&
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool next(std::string& line) {
        if (hts_getline(file_, LINE_SEPARATOR, &line_) < 0) {
            return false;
        }
        line.assign(line_.s, line_.l);
        return true;
    }

private:
    htsFile* file_ = nullptr;
    kstring_t line_ = KS_INITIALIZE;
};

}  // namespace

/**
 * Read a BED file, plain or gzipped. Return its intervals sorted, padded and merged.
 * An empty path gives no intervals. If unknownChromIsError is false, intervals
 * on chromosomes that the BAM does not have are skipped.
 *
 * :param path: Reference traversal or filesystem path, as indicated by its type.
 * :type path: const std::string&
 * :param header: Borrowed HTSlib alignment header used to resolve contig identifiers.
 * :type header: sam_hdr_t*
 * :param padding: Number of bases added around each input BED interval.
 * :type padding: Pos
 * :param unknownChromIsError: Reject BED contigs absent from the alignment header when
 *     true.
 * :type unknownChromIsError: bool
 *
 * :returns: Read a BED file, plain or gzipped. Return its intervals sorted, padded and
 *     merged. An empty path gives no intervals. If unknownChromIsError is false, intervals
 *     on chromosomes that the BAM does not have are skipped.
 * :rtype: std::vector<Interval>
 * :raises std::runtime_error: If input validation, reference access or resource allocation
 *     fails as described above.
 */
std::vector<Interval> loadIntervals(
    const std::string& path,
    sam_hdr_t* header,
    Pos padding,
    bool unknownChromIsError) {

    std::vector<Interval> intervals;
    if (path.empty()) {
        return intervals;
    }

    /**
     * File for the current analysis inputs.
     *
     * :returns: File for the current analysis inputs.
     * :rtype: LineReader
     */
    LineReader file(path);
    std::string line;
    int lineNumber = 0;
    while (file.next(line)) {
        ++lineNumber;
        if (isHeaderLine(line)) {
            continue;
        }

        /**
         * Fields for the current analysis inputs.
         *
         * :returns: Fields for the current analysis inputs.
         * :rtype: std::istringstream
         */
        std::istringstream fields(line);
        std::string chrom;
        Pos start = 0;
        Pos end = 0;
        fields >> chrom >> start >> end;
        if (!fields || start < 0 || end <= start) {
            throw std::runtime_error(
                "Invalid BED interval at " + path + ":" + std::to_string(lineNumber));
        }

        int chromId = sam_hdr_name2tid(header, chrom.c_str());
        if (chromId < 0) {
            if (unknownChromIsError) {
                throw std::runtime_error("BED chromosome absent from BAM: " + chrom);
            }
            continue;
        }

        Pos chromLength = sam_hdr_tid2len(header, chromId);
        if (start >= chromLength) {
            throw std::runtime_error("BED interval outside BAM chromosome: " + chrom);
        }

        Interval interval;
        interval.chromId = chromId;
        interval.start = std::max<Pos>(0, start - padding);
        interval.end = std::min(chromLength, end + padding);
        intervals.push_back(interval);
    }

    std::sort(intervals.begin(), intervals.end(), comesBefore);
    return mergeIntervals(intervals);
}

/**
 * True if the breakpoint is inside one of the sorted, merged intervals.
 *
 * :param breakend: Oriented breakpoint, represented with a zero-based interbase
 *     coordinate.
 * :type breakend: const Breakend&
 * :param intervals: Intervals indexed by chromosome or kept in genomic order.
 * :type intervals: const std::vector<Interval>&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isInside(const Breakend& breakend, const std::vector<Interval>& intervals) {
    // Binary search of the last interval that starts at or before the cut
    size_t low = 0;
    size_t high = intervals.size();
    while (low < high) {
        size_t middle = (low + high) / 2;
        const Interval& interval = intervals[middle];
        bool startsAfterCut = std::tie(breakend.chromId, breakend.position)
                            < std::tie(interval.chromId, interval.start);
        if (startsAfterCut) {
            high = middle;
        } else {
            low = middle + 1;
        }
    }
    if (low == 0) {
        return false;
    }

    const Interval& interval = intervals[low - 1];
    if (interval.chromId != breakend.chromId) {
        return false;
    }
    return breakend.position >= interval.start && breakend.position < interval.end;
}

}  // namespace sv2
