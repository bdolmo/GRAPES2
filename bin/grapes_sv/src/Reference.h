#pragma once

#include "Config.h"

#include <htslib/faidx.h>

#include <memory>
#include <string>

/** @file Access to the reference FASTA. */

namespace sv2 {

/** An open, indexed FASTA. Each thread must use its own. */
class Reference {
public:
    /**
     * Open the FASTA. Throws if its index is missing.
     *
     * :param path: Reference traversal or filesystem path, as indicated by its type.
     * :type path: const std::string&
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: None
     */
    explicit Reference(const std::string& path);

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
     */
    std::string fetch(const std::string& chrom, Pos start, Pos end) const;

    /**
     * Length of a chromosome, or -1 if it is not in the FASTA.
     *
     * :param chrom: Chromosome name, with or without the chr prefix where supported.
     * :type chrom: const std::string&
     *
     * :returns: Length of a chromosome, or -1 if it is not in the FASTA.
     * :rtype: Pos
     */
    Pos chromLength(const std::string& chrom) const;

private:
    std::unique_ptr<faidx_t, decltype(&fai_destroy)> index_;
};

}  // namespace sv2
