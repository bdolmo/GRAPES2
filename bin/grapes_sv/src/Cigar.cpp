#include "Cigar.h"

#include <algorithm>
#include <cstdint>
#include <stdexcept>

namespace sv2 {
namespace {

const int64_t MAX_CIGAR_LENGTH = 100000000;

// A gap costs about as much as this many matches give
const int MIN_ALIGNED_PIECE = 10;

/**
 * Test whether One Of holds for the supplied data.
 *
 * :param code: Code supplied to this operation.
 * :type code: char
 * :param codes: Codes supplied to this operation.
 * :type codes: const std::string&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isOneOf(char code, const std::string& codes) {
    return codes.find(code) != std::string::npos;
}

/**
 * Test whether Digit holds for the supplied data.
 *
 * :param character: Character inspected during parsing or output escaping.
 * :type character: char
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isDigit(char character) {
    return character >= '0' && character <= '9';
}

/**
 * Reversed Cigar for the current analysis inputs.
 *
 * :param cigar: Parsed CIGAR operations in alignment order.
 * :type cigar: const Cigar&
 *
 * :returns: Reversed Cigar for the current analysis inputs.
 * :rtype: Cigar
 */
Cigar reversedCigar(const Cigar& cigar) {
    return Cigar(cigar.rbegin(), cigar.rend());
}

}  // namespace

/**
 * M, D, N, = and X move along the reference.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool CigarOperation::usesReference() const {
    return isOneOf(code, "MDN=X");
}

/**
 * M, I, S, = and X move along the read.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool CigarOperation::usesQuery() const {
    return isOneOf(code, "MIS=X");
}

/**
 * M, = and X align a read base with a reference base.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool CigarOperation::isAligned() const {
    return isOneOf(code, "M=X");
}

/**
 * I and D.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool CigarOperation::isIndel() const {
    return isOneOf(code, "ID");
}

/**
 * S and H.
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool CigarOperation::isClip() const {
    return isOneOf(code, "SH");
}

/**
 * Read a CIGAR from text. Throws if it is not valid.
 *
 * :param text: Input text inspected or parsed by the operation.
 * :type text: const std::string&
 *
 * :returns: Read a CIGAR from text. Throws if it is not valid.
 * :rtype: Cigar
 * :raises std::runtime_error: If input validation, reference access or resource allocation
 *     fails as described above.
 */
Cigar parseCigar(const std::string& text) {
    Cigar cigar;
    int64_t length = 0;

    for (char character : text) {
        if (isDigit(character)) {
            length = length * 10 + (character - '0');
            if (length > MAX_CIGAR_LENGTH) {
                throw std::runtime_error("CIGAR length overflow");
            }
            continue;
        }
        if (length == 0 || !isOneOf(character, "MIDNSHP=X")) {
            throw std::runtime_error("Invalid CIGAR");
        }
        CigarOperation operation;
        operation.length = static_cast<int>(length);
        operation.code = character;
        cigar.push_back(operation);
        length = 0;
    }

    bool endsWithNumber = length != 0;
    if (endsWithNumber || cigar.empty()) {
        throw std::runtime_error("Invalid CIGAR");
    }
    return cigar;
}

/**
 * Length of the soft clip at the left end, or 0. Hard clips are skipped.
 *
 * :param cigar: Parsed CIGAR operations in alignment order.
 * :type cigar: const Cigar&
 *
 * :returns: Length of the soft clip at the left end, or 0. Hard clips are skipped.
 * :rtype: int
 */
int leftSoftClip(const Cigar& cigar) {
    for (const CigarOperation& operation : cigar) {
        if (operation.code == 'H') {
            continue;
        }
        if (operation.code == 'S') {
            return operation.length;
        }
        return 0;
    }
    return 0;
}

/**
 * Length of the soft clip at the right end, or 0. Hard clips are skipped.
 *
 * :param cigar: Parsed CIGAR operations in alignment order.
 * :type cigar: const Cigar&
 *
 * :returns: Length of the soft clip at the right end, or 0. Hard clips are skipped.
 * :rtype: int
 */
int rightSoftClip(const Cigar& cigar) {
    return leftSoftClip(reversedCigar(cigar));
}

/**
 * Reference bases between the start of the alignment and the breakpoint of its left clip.
 * It is almost always 0, as the breakpoint is where the alignment starts. But aligners can
 * also write a gap next to the clip, or a few aligned bases and then a gap:
 *
 *     30S4D60M     the breakpoint is after the 4 deleted bases
 *     30S5M3D60M   5 bases are not enough to pay for the gap: the breakpoint is after it
 *
 * :param cigar: Parsed CIGAR operations in alignment order.
 * :type cigar: const Cigar&
 *
 * :returns: Reference bases between the start of the alignment and the breakpoint of its
 *     left clip.
 * :rtype: Pos
 */
Pos leftCutOffset(const Cigar& cigar) {
    Pos offset = 0;         // from the alignment start to the cut
    Pos position = 0;       // from the alignment start to the current operation
    int alignedLength = 0;  // of the aligned piece that is being read

    for (const CigarOperation& operation : cigar) {
        if (operation.isClip()) {
            continue;
        }
        if (operation.isAligned()) {
            alignedLength += operation.length;
            position += operation.length;
            if (alignedLength >= MIN_ALIGNED_PIECE) {
                return offset;
            }
            continue;
        }
        // A gap, after a piece that is too short: the cut is after the gap
        if (operation.usesReference()) {
            position += operation.length;
        }
        offset = position;
        alignedLength = 0;
    }
    return 0;   // no piece is long enough, so trust the alignment
}

/**
 * The same for the right clip: bases between its breakpoint and the alignment end.
 *
 * :param cigar: Parsed CIGAR operations in alignment order.
 * :type cigar: const Cigar&
 *
 * :returns: The same for the right clip: bases between its breakpoint and the alignment
 *     end.
 * :rtype: Pos
 */
Pos rightCutOffset(const Cigar& cigar) {
    return leftCutOffset(reversedCigar(cigar));
}

/**
 * Length of all the clips at the left end, soft and hard.
 *
 * :param cigar: Parsed CIGAR operations in alignment order.
 * :type cigar: const Cigar&
 *
 * :returns: Length of all the clips at the left end, soft and hard.
 * :rtype: int
 */
int leftClip(const Cigar& cigar) {
    int length = 0;
    for (const CigarOperation& operation : cigar) {
        if (!operation.isClip()) {
            break;
        }
        length += operation.length;
    }
    return length;
}

/**
 * Length of all the clips at the right end, soft and hard.
 *
 * :param cigar: Parsed CIGAR operations in alignment order.
 * :type cigar: const Cigar&
 *
 * :returns: Length of all the clips at the right end, soft and hard.
 * :rtype: int
 */
int rightClip(const Cigar& cigar) {
    return leftClip(reversedCigar(cigar));
}

}  // namespace sv2
