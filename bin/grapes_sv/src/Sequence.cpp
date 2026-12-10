#include "Sequence.h"

#include <algorithm>
#include <cmath>

namespace sv2 {
namespace {

/**
 * Complement for the current analysis inputs.
 *
 * :param base: Nucleotide base or anchor allele used by the sequence operation.
 * :type base: char
 *
 * :returns: Complement for the current analysis inputs.
 * :rtype: char
 */
char complement(char base) {
    switch (base) {
        case 'A':
            return 'T';
        case 'C':
            return 'G';
        case 'G':
            return 'C';
        case 'T':
            return 'A';
        default:
            return 'N';
    }
}

}  // namespace

/**
 * Reverse complement of uppercase DNA. Other symbols become N.
 *
 * :param sequence: Nucleotide sequence in the orientation described by the operation.
 * :type sequence: const std::string&
 *
 * :returns: Reverse complement of uppercase DNA. Other symbols become N.
 * :rtype: std::string
 */
std::string reverseComplement(const std::string& sequence) {
    std::string result(sequence.rbegin(), sequence.rend());
    for (char& base : result) {
        base = complement(base);
    }
    return result;
}

/**
 * The same text for a sequence and for its reverse complement.
 *
 * :param sequence: Nucleotide sequence in the orientation described by the operation.
 * :type sequence: const std::string&
 *
 * :returns: The same text for a sequence and for its reverse complement.
 * :rtype: std::string
 */
std::string strandNeutral(const std::string& sequence) {
    return std::min(sequence, reverseComplement(sequence));
}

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
bool containsEitherStrand(const std::string& text, const std::string& part) {
    if (part.empty()) {
        return false;
    }
    if (text.find(part) != std::string::npos) {
        return true;
    }
    return text.find(reverseComplement(part)) != std::string::npos;
}

/**
 * Shannon entropy in bits per base. Only A, C, G and T count.
 *
 * :param sequence: Nucleotide sequence in the orientation described by the operation.
 * :type sequence: const std::string&
 *
 * :returns: Shannon entropy in bits per base. Only A, C, G and T count.
 * :rtype: double
 */
double shannonEntropy(const std::string& sequence) {
    const std::string alphabet = "ACGT";
    double counts[4] = {0, 0, 0, 0};
    double total = 0;

    for (char base : sequence) {
        size_t index = alphabet.find(base);
        if (index != std::string::npos) {
            counts[index] += 1;
            total += 1;
        }
    }
    if (total == 0) {
        return 0;
    }

    double entropy = 0;
    for (double count : counts) {
        if (count > 0) {
            double fraction = count / total;
            entropy -= fraction * std::log2(fraction);
        }
    }
    return entropy;
}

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
bool kmerCode(const std::string& sequence, size_t start, int length, uint32_t& code) {
    code = 0;
    size_t end = start + static_cast<size_t>(length);
    for (size_t i = start; i < end; ++i) {
        uint32_t value = 0;
        char base = sequence[i];
        if (base == 'A' || base == 'a') {
            value = 0;
        } else if (base == 'C' || base == 'c') {
            value = 1;
        } else if (base == 'G' || base == 'g') {
            value = 2;
        } else if (base == 'T' || base == 't') {
            value = 3;
        } else {
            return false;
        }
        code = (code << 2) | value;
    }
    return true;
}

}  // namespace sv2
