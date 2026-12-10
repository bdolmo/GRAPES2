#include "BamRecord.h"

#include <new>

namespace sv2 {
namespace {

const int MISSING_QUALITY = 255;

/** Separates the read group from the name. It cannot appear in any of them. */
const std::string FRAGMENT_SEPARATOR = "\x1f";

}  // namespace

/**
 * An empty record. Throws if there is no memory.
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: None
 * :raises std::bad_alloc: If input validation, reference access or resource allocation
 *     fails as described above.
 */
BamRecord::BamRecord() : record_(bam_init1(), bam_destroy1) {
    if (!record_) {
        throw std::bad_alloc();
    }
}

/**
 * The HTSlib record, to read the next alignment into it.
 *
 * :returns: The HTSlib record, to read the next alignment into it.
 * :rtype: bam1_t*
 */
bam1_t* BamRecord::raw() {
    return record_.get();
}

// ---------------------------------------------------------------------------
// Alignment
// ---------------------------------------------------------------------------

/**
 * Return the zero-based contig index of the current alignment.
 *
 * :returns: The zero-based contig index of the current alignment.
 * :rtype: int
 */
int BamRecord::chromId() const {
    return record_->core.tid;
}

/**
 * Return the zero-based alignment start on the reference.
 *
 * :returns: The zero-based alignment start on the reference.
 * :rtype: Pos
 */
Pos BamRecord::position() const {
    return record_->core.pos;
}

/**
 * Return the first reference coordinate after the alignment.
 *
 * :returns: The first reference coordinate after the alignment.
 * :rtype: Pos
 */
Pos BamRecord::end() const {
    return bam_endpos(record_.get());
}

/**
 * Return the SAM mapping quality of the current record.
 *
 * :returns: The SAM mapping quality of the current record.
 * :rtype: int
 */
int BamRecord::mapQuality() const {
    return record_->core.qual;
}

/**
 * Return the SAM flag bits of the current record.
 *
 * :returns: The SAM flag bits of the current record.
 * :rtype: int
 */
int BamRecord::flag() const {
    return record_->core.flag;
}

/**
 * Test whether the alignment contains CIGAR operations.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool BamRecord::hasCigar() const {
    return record_->core.n_cigar > 0;
}

/**
 * Decode the current record CIGAR into alignment operations.
 *
 * :returns: Decode the current record CIGAR into alignment operations.
 * :rtype: Cigar
 */
Cigar BamRecord::cigar() const {
    Cigar cigar;
    const uint32_t* encoded = bam_get_cigar(record_.get());
    for (uint32_t i = 0; i < record_->core.n_cigar; ++i) {
        CigarOperation operation;
        operation.length = bam_cigar_oplen(encoded[i]);
        operation.code = bam_cigar_opchr(encoded[i]);
        cigar.push_back(operation);
    }
    return cigar;
}

// ---------------------------------------------------------------------------
// Mate
// ---------------------------------------------------------------------------

/**
 * Return the mate reference-contig index.
 *
 * :returns: The mate reference-contig index.
 * :rtype: int
 */
int BamRecord::mateChromId() const {
    return record_->core.mtid;
}

/**
 * Return the zero-based mate alignment start.
 *
 * :returns: The zero-based mate alignment start.
 * :rtype: Pos
 */
Pos BamRecord::matePosition() const {
    return record_->core.mpos;
}

/**
 * Return the signed SAM template length.
 *
 * :returns: The signed SAM template length.
 * :rtype: Pos
 */
Pos BamRecord::insertSize() const {
    return record_->core.isize;
}

// ---------------------------------------------------------------------------
// Flags
// ---------------------------------------------------------------------------

/**
 * Test whether the current alignment has the requested SAM flag bits.
 *
 * :param flag: SAM flag bits to test in the current record.
 * :type flag: int
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool BamRecord::hasFlag(int flag) const {
    return (record_->core.flag & flag) != 0;
}

/**
 * Test whether Paired holds for the supplied data.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool BamRecord::isPaired() const {
    return hasFlag(BAM_FPAIRED);
}

/**
 * Test whether Properly Paired holds for the supplied data.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool BamRecord::isProperlyPaired() const {
    return hasFlag(BAM_FPROPER_PAIR);
}

/**
 * Test whether First Mate holds for the supplied data.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool BamRecord::isFirstMate() const {
    return hasFlag(BAM_FREAD1);
}

/**
 * Test whether Second Mate holds for the supplied data.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool BamRecord::isSecondMate() const {
    return hasFlag(BAM_FREAD2);
}

/**
 * Test whether Unmapped holds for the supplied data.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool BamRecord::isUnmapped() const {
    return hasFlag(BAM_FUNMAP);
}

/**
 * Test whether Mate Unmapped holds for the supplied data.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool BamRecord::isMateUnmapped() const {
    return hasFlag(BAM_FMUNMAP);
}

/**
 * Test whether Reverse Strand holds for the supplied data.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool BamRecord::isReverseStrand() const {
    return hasFlag(BAM_FREVERSE);
}

/**
 * Test whether Mate Reverse Strand holds for the supplied data.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool BamRecord::isMateReverseStrand() const {
    return hasFlag(BAM_FMREVERSE);
}

/**
 * Test whether Secondary holds for the supplied data.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool BamRecord::isSecondary() const {
    return hasFlag(BAM_FSECONDARY);
}

/**
 * Test whether Supplementary holds for the supplied data.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool BamRecord::isSupplementary() const {
    return hasFlag(BAM_FSUPPLEMENTARY);
}

/**
 * Test whether Duplicate holds for the supplied data.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool BamRecord::isDuplicate() const {
    return hasFlag(BAM_FDUP);
}

/**
 * Test whether Qc Failed holds for the supplied data.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool BamRecord::isQcFailed() const {
    return hasFlag(BAM_FQCFAIL);
}

// ---------------------------------------------------------------------------
// Read
// ---------------------------------------------------------------------------

/**
 * Return the BAM query name of the current alignment.
 *
 * :returns: The BAM query name of the current alignment.
 * :rtype: std::string
 */
std::string BamRecord::name() const {
    return bam_get_qname(record_.get());
}

/**
 * Decode the read sequence in the orientation stored in the BAM.
 *
 * :returns: Decode the read sequence in the orientation stored in the BAM.
 * :rtype: std::string
 */
std::string BamRecord::sequence() const {
    const uint8_t* encoded = bam_get_seq(record_.get());
    int length = sequenceLength();
    std::string bases(length, 'N');
    for (int i = 0; i < length; ++i) {
        bases[i] = seq_nt16_str[bam_seqi(encoded, i)];
    }
    return bases;
}

/**
 * Return the number of query bases stored in the alignment.
 *
 * :returns: The number of query bases stored in the alignment.
 * :rtype: int
 */
int BamRecord::sequenceLength() const {
    return record_->core.l_qseq;
}

/**
 * Mean quality of the bases from start to end (end is not included).
 *
 * :param start: Included start coordinate of the interval or sequence slice.
 * :type start: int
 * :param end: Excluded end coordinate of the interval or sequence slice.
 * :type end: int
 *
 * :returns: Mean quality of the bases from start to end (end is not included).
 * :rtype: double
 */
double BamRecord::meanBaseQuality(int start, int end) const {
    if (end <= start) {
        return 0;
    }
    const uint8_t* qualities = bam_get_qual(record_.get());
    double total = 0;
    for (int i = start; i < end; ++i) {
        if (qualities[i] != MISSING_QUALITY) {
            total += qualities[i];
        }
    }
    return total / (end - start);
}

// ---------------------------------------------------------------------------
// Tags
// ---------------------------------------------------------------------------

/**
 * Test whether the current alignment carries the requested auxiliary tag.
 *
 * :param tag: Two-character BAM auxiliary-tag name.
 * :type tag: const std::string&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool BamRecord::hasTag(const std::string& tag) const {
    return bam_aux_get(record_.get(), tag.c_str()) != nullptr;
}

/**
 * Read a text auxiliary tag, returning an empty string when absent.
 *
 * :param tag: Two-character BAM auxiliary-tag name.
 * :type tag: const std::string&
 *
 * :returns: Read a text auxiliary tag, returning an empty string when absent.
 * :rtype: std::string
 */
std::string BamRecord::textTag(const std::string& tag) const {
    const uint8_t* value = bam_aux_get(record_.get(), tag.c_str());
    if (value == nullptr) {
        return "";
    }
    const char* text = bam_aux2Z(value);
    if (text == nullptr) {
        return "";
    }
    return text;
}

/**
 * Read an integer auxiliary tag, returning zero when absent.
 *
 * :param tag: Two-character BAM auxiliary-tag name.
 * :type tag: const std::string&
 *
 * :returns: Read an integer auxiliary tag, returning zero when absent.
 * :rtype: int
 */
int BamRecord::integerTag(const std::string& tag) const {
    const uint8_t* value = bam_aux_get(record_.get(), tag.c_str());
    if (value == nullptr) {
        return 0;
    }
    return static_cast<int>(bam_aux2i(value));
}

/**
 * Return the RG auxiliary tag identifying the alignment read group.
 *
 * :returns: The RG auxiliary tag identifying the alignment read group.
 * :rtype: std::string
 */
std::string BamRecord::readGroup() const {
    return textTag("RG");
}

/**
 * Read group + name. Mates and supplementary records share it.
 *
 * :returns: Read group + name. Mates and supplementary records share it.
 * :rtype: std::string
 */
std::string BamRecord::fragment() const {
    return readGroup() + FRAGMENT_SEPARATOR + name();
}

}  // namespace sv2
