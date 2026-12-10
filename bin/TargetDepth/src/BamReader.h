#ifndef TARGETDEPTH_BAM_READER_H
#define TARGETDEPTH_BAM_READER_H

#include <memory>
#include <stdexcept>
#include <string>
#include <htslib/sam.h>

// Adapted from BAMulator's BamReader/GetNextRawRecord interface. Own the
// HTSlib handles while letting the caller reuse a single undecoded record.
class BamReader {
public:
    /**
     * Open an indexed BAM/CRAM and retain its header, reference and iterator handles.
     *
     * :param filename: Alignment filename opened by this reader.
     * :type filename: const std::string&
     * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
     *     header.
     * :type reference: const std::string&
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: None
     * :raises std::runtime_error: If input validation, reference access or resource allocation
     *     fails as described above.
     */
    BamReader(const std::string& filename, const std::string& reference)
        : filename_(filename), in_(sam_open(filename.c_str(), "r"), hts_close),
          header_(nullptr, sam_hdr_destroy), index_(nullptr, hts_idx_destroy),
          iterator_(nullptr, hts_itr_destroy) {
        if (!in_) {
            throw std::runtime_error("Cannot open alignment file: " + filename_);
        }
        if (hts_set_fai_filename(in_.get(), reference.c_str()) != 0) {
            throw std::runtime_error("Cannot set reference FASTA: " + reference);
        }
        header_.reset(sam_hdr_read(in_.get()));
        if (!header_) {
            throw std::runtime_error("Cannot read alignment header: " + filename_);
        }
        index_.reset(sam_index_load(in_.get(), filename_.c_str()));
        if (!index_) {
            throw std::runtime_error("Cannot load alignment index: " + filename_);
        }
    }

    // Keeps up to cache_bytes of decompressed BGZF blocks. Consecutive region
    // queries often read the same blocks; with the cache they are not
    // decompressed again. The reads returned do not change.
    /**
     * Set the decompressed BGZF block cache size for overlapping interval queries.
     *
     * :param cache_bytes: Maximum decompressed BGZF cache size in bytes.
     * :type cache_bytes: int
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: void
     */
    void EnableBlockCache(int cache_bytes) {
        hts_set_cache_size(in_.get(), cache_bytes);
    }

    /**
     * Select a zero-based, half-open genomic interval for indexed iteration.
     *
     * :param chrom: Chromosome name, with or without the chr prefix where supported.
     * :type chrom: const std::string&
     * :param start: Included start coordinate of the interval or sequence slice.
     * :type start: hts_pos_t
     * :param end: Excluded end coordinate of the interval or sequence slice.
     * :type end: hts_pos_t
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: void
     * :raises std::runtime_error: If input validation, reference access or resource allocation
     *     fails as described above.
     */
    void SetRegion(const std::string& chrom, hts_pos_t start, hts_pos_t end) {
        const int tid = sam_hdr_name2tid(header_.get(), chrom.c_str());
        if (tid < 0) {
            throw std::runtime_error("Target chromosome absent from alignment header: " + chrom);
        }
        // Numeric bounds are zero-based and half-open. Preserve the query
        // coordinates used by TargetDepth's original SeqLib reader.
        iterator_.reset(sam_itr_queryi(index_.get(), tid, start, end));
        if (!iterator_) {
            throw std::runtime_error("Cannot query target: " + chrom + ":" +
                                     std::to_string(start) + "-" + std::to_string(end));
        }
    }

    /**
     * Read the next alignment into the caller-owned BAM record buffer.
     *
     * :param record: Alignment record to inspect; ownership remains with the caller.
     * :type record: bam1_t*
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     * :raises std::runtime_error: If input validation, reference access or resource allocation
     *     fails as described above.
     */
    bool GetNextRawRecord(bam1_t* record) {
        if (!record) {
            throw std::runtime_error("Null BAM record buffer");
        }
        const int status = iterator_
            ? sam_itr_next(in_.get(), iterator_.get(), record)
            : sam_read1(in_.get(), header_.get(), record);
        if (status < -1) {
            throw std::runtime_error("Error reading alignment records: " + filename_);
        }
        return status >= 0;
    }

    // Borrowed header; lifetime is tied to this reader. Shared by TargetDepth
    // and the breakpoint caller so both use the same HTSlib ownership rules.
    /**
     * Return the borrowed alignment header; its lifetime is tied to this reader.
     *
     * :returns: The borrowed alignment header; its lifetime is tied to this reader.
     * :rtype: sam_hdr_t*
     */
    sam_hdr_t* Header() const { return header_.get(); }

private:
    std::string filename_;
    std::unique_ptr<htsFile, decltype(&hts_close)> in_;
    std::unique_ptr<sam_hdr_t, decltype(&sam_hdr_destroy)> header_;
    std::unique_ptr<hts_idx_t, decltype(&hts_idx_destroy)> index_;
    std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> iterator_;
};

#endif
