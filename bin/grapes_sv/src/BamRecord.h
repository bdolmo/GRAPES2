#pragma once

#include "Cigar.h"
#include "Config.h"

#include <htslib/sam.h>

#include <memory>
#include <string>

/** @file One BAM record. */

namespace sv2 {

/**
 * A BAM record, reused for each alignment that is read. Values are decoded only
 * when they are asked for, because most records are skipped.
 */
class BamRecord {
public:
    /**
     * An empty record. Throws if there is no memory.
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: None
     */
    BamRecord();

    /**
     * The HTSlib record, to read the next alignment into it.
     *
     * :returns: The HTSlib record, to read the next alignment into it.
     * :rtype: bam1_t*
     */
    bam1_t* raw();

    // Alignment
    /**
     * Return the zero-based contig index of the current alignment.
     *
     * :returns: The zero-based contig index of the current alignment.
     * :rtype: int
     */
    int chromId() const;
    /**
     * Return the zero-based alignment start on the reference.
     *
     * :returns: The zero-based alignment start on the reference.
     * :rtype: Pos
     */
    Pos position() const;      // zero-based
    /**
     * Return the first reference coordinate after the alignment.
     *
     * :returns: The first reference coordinate after the alignment.
     * :rtype: Pos
     */
    Pos end() const;           // end on the reference, not included
    /**
     * Return the SAM mapping quality of the current record.
     *
     * :returns: The SAM mapping quality of the current record.
     * :rtype: int
     */
    int mapQuality() const;
    /**
     * Return the SAM flag bits of the current record.
     *
     * :returns: The SAM flag bits of the current record.
     * :rtype: int
     */
    int flag() const;
    /**
     * Test whether the alignment contains CIGAR operations.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool hasCigar() const;
    /**
     * Decode the current record CIGAR into alignment operations.
     *
     * :returns: Decode the current record CIGAR into alignment operations.
     * :rtype: Cigar
     */
    Cigar cigar() const;

    // Mate
    /**
     * Return the mate reference-contig index.
     *
     * :returns: The mate reference-contig index.
     * :rtype: int
     */
    int mateChromId() const;
    /**
     * Return the zero-based mate alignment start.
     *
     * :returns: The zero-based mate alignment start.
     * :rtype: Pos
     */
    Pos matePosition() const;
    /**
     * Return the signed SAM template length.
     *
     * :returns: The signed SAM template length.
     * :rtype: Pos
     */
    Pos insertSize() const;

    // Flags
    /**
     * Test whether Paired holds for the supplied data.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isPaired() const;
    /**
     * Test whether Properly Paired holds for the supplied data.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isProperlyPaired() const;
    /**
     * Test whether First Mate holds for the supplied data.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isFirstMate() const;
    /**
     * Test whether Second Mate holds for the supplied data.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isSecondMate() const;
    /**
     * Test whether Unmapped holds for the supplied data.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isUnmapped() const;
    /**
     * Test whether Mate Unmapped holds for the supplied data.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isMateUnmapped() const;
    /**
     * Test whether Reverse Strand holds for the supplied data.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isReverseStrand() const;
    /**
     * Test whether Mate Reverse Strand holds for the supplied data.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isMateReverseStrand() const;
    /**
     * Test whether Secondary holds for the supplied data.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isSecondary() const;
    /**
     * Test whether Supplementary holds for the supplied data.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isSupplementary() const;
    /**
     * Test whether Duplicate holds for the supplied data.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isDuplicate() const;
    /**
     * Test whether Qc Failed holds for the supplied data.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isQcFailed() const;

    // Read
    /**
     * Return the BAM query name of the current alignment.
     *
     * :returns: The BAM query name of the current alignment.
     * :rtype: std::string
     */
    std::string name() const;
    /**
     * Decode the read sequence in the orientation stored in the BAM.
     *
     * :returns: Decode the read sequence in the orientation stored in the BAM.
     * :rtype: std::string
     */
    std::string sequence() const;   // in the orientation stored in the BAM
    /**
     * Return the number of query bases stored in the alignment.
     *
     * :returns: The number of query bases stored in the alignment.
     * :rtype: int
     */
    int sequenceLength() const;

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
    double meanBaseQuality(int start, int end) const;

    // Tags
    /**
     * Test whether the current alignment carries the requested auxiliary tag.
     *
     * :param tag: Two-character BAM auxiliary-tag name.
     * :type tag: const std::string&
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool hasTag(const std::string& tag) const;
    /**
     * Read a text auxiliary tag, returning an empty string when absent.
     *
     * :param tag: Two-character BAM auxiliary-tag name.
     * :type tag: const std::string&
     *
     * :returns: Read a text auxiliary tag, returning an empty string when absent.
     * :rtype: std::string
     */
    std::string textTag(const std::string& tag) const;   // empty if missing
    /**
     * Read an integer auxiliary tag, returning zero when absent.
     *
     * :param tag: Two-character BAM auxiliary-tag name.
     * :type tag: const std::string&
     *
     * :returns: Read an integer auxiliary tag, returning zero when absent.
     * :rtype: int
     */
    int integerTag(const std::string& tag) const;        // 0 if missing
    /**
     * Return the RG auxiliary tag identifying the alignment read group.
     *
     * :returns: The RG auxiliary tag identifying the alignment read group.
     * :rtype: std::string
     */
    std::string readGroup() const;

    /**
     * Read group + name. Mates and supplementary records share it.
     *
     * :returns: Read group + name. Mates and supplementary records share it.
     * :rtype: std::string
     */
    std::string fragment() const;

private:
    /**
     * Test whether the current alignment has the requested SAM flag bits.
     *
     * :param flag: SAM flag bits to test in the current record.
     * :type flag: int
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool hasFlag(int flag) const;

    std::unique_ptr<bam1_t, decltype(&bam_destroy1)> record_;
};

}  // namespace sv2
