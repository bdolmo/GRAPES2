#pragma once

#include <cstddef>
#include <cstdint>

#if defined(__SSE2__)
#include <emmintrin.h>
#endif

namespace sv2 {

constexpr size_t ASSEMBLY_COMPARE_WIDTH = 16;
constexpr unsigned ASSEMBLY_COMPARE_MASK = 0xffff;

/**
 * Encode an already validated uppercase DNA base as A=0, C=1, G=2, T=3.
 *
 * These ASCII bits provide the canonical two-bit code without a string search
 * or a branch. Read eligibility rejects other symbols before indexing.
 *
 * :param base: Uppercase A, C, G or T.
 * :type base: char
 * :returns: Canonical two-bit nucleotide code.
 * :rtype: uint8_t
 */
inline uint8_t assemblyBaseCode(char base) {
    uint8_t code = static_cast<uint8_t>(((base >> 1) ^ (base >> 2)) & 3);
    return code;
}

/**
 * Compare sixteen valid bytes and mark each unequal position with one bit.
 *
 * SSE2 is part of the x86-64 baseline. Other architectures use the scalar
 * implementation; neither path reads beyond the sixteen supplied bytes.
 *
 * :param left: First span of at least sixteen bytes.
 * :type left: const char*
 * :param right: Second span of at least sixteen bytes.
 * :type right: const char*
 * :returns: Low sixteen bits identifying substitutions.
 * :rtype: unsigned
 */
inline unsigned assemblyMismatchMask(const char* left, const char* right) {
#if defined(__SSE2__)
    __m128i leftBases = _mm_loadu_si128(reinterpret_cast<const __m128i*>(left));
    __m128i rightBases = _mm_loadu_si128(reinterpret_cast<const __m128i*>(right));
    __m128i equalBases = _mm_cmpeq_epi8(leftBases, rightBases);
    unsigned equalMask = static_cast<unsigned>(_mm_movemask_epi8(equalBases));
    unsigned mismatches = equalMask ^ ASSEMBLY_COMPARE_MASK;
#else
    unsigned mismatches = 0;
    for (size_t position = 0; position < ASSEMBLY_COMPARE_WIDTH; ++position) {
        if (left[position] != right[position]) {
            mismatches |= 1U << position;
        }
    }
#endif
    return mismatches;
}

}  // namespace sv2
