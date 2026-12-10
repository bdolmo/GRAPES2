#include "Reference.h"

#include <cctype>
#include <cstdlib>
#include <stdexcept>

namespace sv2 {

/**
 * Open the FASTA. Throws if its index is missing.
 *
 * :param path: Reference traversal or filesystem path, as indicated by its type.
 * :type path: const std::string&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: None
 * :raises std::runtime_error: If input validation, reference access or resource allocation
 *     fails as described above.
 */
Reference::Reference(const std::string& path)
    : index_(fai_load3(path.c_str(), nullptr, nullptr, 0), fai_destroy) {
    if (!index_) {
        throw std::runtime_error("Cannot load indexed reference FASTA: " + path);
    }
}

/**
 * Uppercase bases of a zero-based, half-open interval.
 *
 * :param chrom: Chromosome name, with or without the chr prefix where supported.
 * :type chrom: const std::string&
 * :param start: Included start coordinate of the interval or sequence slice.
 * :type start: Pos
 * :param end: Excluded end coordinate of the interval or sequence slice.
 * :type end: Pos
 *
 * :returns: Uppercase bases of a zero-based, half-open interval.
 * :rtype: std::string
 * :raises std::runtime_error: If input validation, reference access or resource allocation
 *     fails as described above.
 */
std::string Reference::fetch(const std::string& chrom, Pos start, Pos end) const {
    if (start < 0) {
        start = 0;
    }
    if (end <= start) {
        return "";
    }

    // HTSlib includes the last position, so it is end - 1
    hts_pos_t length = 0;
    char* bases = faidx_fetch_seq64(index_.get(), chrom.c_str(), start, end - 1, &length);
    /**
     * Owner for the current analysis inputs.
     *
     * :returns: Owner for the current analysis inputs.
     * :rtype: std::unique_ptr<char, decltype(&free)>
     */
    std::unique_ptr<char, decltype(&free)> owner(bases, free);
    if (bases == nullptr || length < 0) {
        throw std::runtime_error("Cannot fetch reference: " + chrom);
    }

    /**
     * Decode the read sequence in the orientation stored in the BAM.
     *
     * :returns: Decode the read sequence in the orientation stored in the BAM.
     * :rtype: std::string
     */
    std::string sequence(bases, static_cast<size_t>(length));
    for (char& base : sequence) {
        base = static_cast<char>(std::toupper(static_cast<unsigned char>(base)));
    }
    return sequence;
}

/**
 * Length of a chromosome, or -1 if it is not in the FASTA.
 *
 * :param chrom: Chromosome name, with or without the chr prefix where supported.
 * :type chrom: const std::string&
 *
 * :returns: Length of a chromosome, or -1 if it is not in the FASTA.
 * :rtype: Pos
 */
Pos Reference::chromLength(const std::string& chrom) const {
    return faidx_seq_len64(index_.get(), chrom.c_str());
}

}  // namespace sv2
