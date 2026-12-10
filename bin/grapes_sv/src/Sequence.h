#pragma once

#include <cstddef>
#include <cstdint>
#include <string>

/** @file Small functions on DNA sequences. */

namespace sv2 {

/**
 * Reverse complement of uppercase DNA. Other symbols become N.
 *
 * :param sequence: Nucleotide sequence in the orientation described by the operation.
 * :type sequence: const std::string&
 *
 * :returns: Reverse complement of uppercase DNA. Other symbols become N.
 * :rtype: std::string
 */
std::string reverseComplement(const std::string& sequence);

/**
 * The same text for a sequence and for its reverse complement.
 *
 * :param sequence: Nucleotide sequence in the orientation described by the operation.
 * :type sequence: const std::string&
 *
 * :returns: The same text for a sequence and for its reverse complement.
 * :rtype: std::string
 */
std::string strandNeutral(const std::string& sequence);

/**
 * True if text contains part in either strand.
 *
 * :param text: Input text inspected or parsed by the operation.
 * :type text: const std::string&
 * :param part: Sequence fragment searched on either strand.
 * :type part: const std::string&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool containsEitherStrand(const std::string& text, const std::string& part);

/**
 * Shannon entropy in bits per base. Only A, C, G and T count.
 *
 * :param sequence: Nucleotide sequence in the orientation described by the operation.
 * :type sequence: const std::string&
 *
 * :returns: Shannon entropy in bits per base. Only A, C, G and T count.
 * :rtype: double
 */
double shannonEntropy(const std::string& sequence);

/**
 * Two bits per base of the k-mer that starts at a position.
 *
 * :param sequence: Sequence that holds the k-mer.
 * :type sequence: const std::string&
 * :param start: First base of the k-mer.
 * :type start: size_t
 * :param length: Bases of the k-mer, 16 at most.
 * :type length: int
 * :param code: Set to the code of the k-mer.
 * :type code: uint32_t&
 *
 * :returns: False if the k-mer has a base other than A, C, G or T.
 * :rtype: bool
 */
bool kmerCode(const std::string& sequence, size_t start, int length, uint32_t& code);

}  // namespace sv2
