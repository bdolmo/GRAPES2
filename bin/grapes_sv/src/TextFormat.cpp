#include "TextFormat.h"

#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace sv2 {
namespace {

/**
 * Needs Encoding for the current analysis inputs.
 *
 * :param character: Character inspected during parsing or output escaping.
 * :type character: unsigned char
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool needsEncoding(unsigned char character) {
    const std::string reserved = "%;=,";
    bool isSpaceOrControl = character <= ' ';
    return isSpaceOrControl || reserved.find(static_cast<char>(character)) != std::string::npos;
}

}  // namespace

/**
 * Join texts with a separator between them.
 *
 * :param values: Values used by the calculation, in their original order.
 * :type values: const std::vector<std::string>&
 * :param separator: Text inserted between consecutive output items.
 * :type separator: const std::string&
 *
 * :returns: Join texts with a separator between them.
 * :rtype: std::string
 */
std::string joinText(const std::vector<std::string>& values, const std::string& separator) {
    std::string text;
    for (size_t i = 0; i < values.size(); ++i) {
        if (i > 0) {
            text += separator;
        }
        text += values[i];
    }
    return text;
}

/**
 * A number with four decimals.
 *
 * :param value: Value to inspect, convert or format.
 * :type value: double
 *
 * :returns: A number with four decimals.
 * :rtype: std::string
 */
std::string decimalText(double value) {
    std::ostringstream text;
    text << std::fixed << std::setprecision(4) << value;
    return text.str();
}

/**
 * A number rounded to the nearest whole number, without decimals.
 *
 * :param value: Value to round.
 * :type value: double
 *
 * :returns: The rounded number as text.
 * :rtype: std::string
 */
std::string integerText(double value) {
    long rounded = std::lround(value);
    std::string text = std::to_string(rounded);
    return text;
}

/**
 * Encode the characters that have a meaning in VCF or TSV files.
 *
 * :param value: Value to inspect, convert or format.
 * :type value: const std::string&
 *
 * :returns: Encode the characters that have a meaning in VCF or TSV files.
 * :rtype: std::string
 */
std::string encodeText(const std::string& value) {
    const char* hexadecimal = "0123456789ABCDEF";
    std::string text;
    for (unsigned char character : value) {
        if (needsEncoding(character)) {
            text += '%';
            text += hexadecimal[character / 16];
            text += hexadecimal[character % 16];
        } else {
            text += static_cast<char>(character);
        }
    }
    return text;
}

/**
 * The value, or "." if it is empty.
 *
 * :param value: Value to inspect, convert or format.
 * :type value: const std::string&
 *
 * :returns: The value, or "." if it is empty.
 * :rtype: std::string
 */
std::string textOrDot(const std::string& value) {
    if (value.empty()) {
        return ".";
    }
    return value;
}

/**
 * Create a text file. Throws if it cannot be created or written.
 *
 * :param path: Reference traversal or filesystem path, as indicated by its type.
 * :type path: const std::string&
 *
 * :returns: Create a text file. Throws if it cannot be created or written.
 * :rtype: std::ofstream
 * :raises std::runtime_error: If input validation, reference access or resource allocation
 *     fails as described above.
 */
std::ofstream createFile(const std::string& path) {
    /**
     * File for the current analysis inputs.
     *
     * :returns: File for the current analysis inputs.
     * :rtype: std::ofstream
     */
    std::ofstream file(path);
    if (!file) {
        throw std::runtime_error("Cannot create output: " + path);
    }
    // From here on, an error when writing (such as a full disk) throws
    file.exceptions(std::ios::badbit | std::ios::failbit);
    return file;
}

/**
 * PASS, or the names of the filters.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: PASS, or the names of the filters.
 * :rtype: std::string
 */
std::string filterText(const Candidate& candidate) {
    if (candidate.passes()) {
        return "PASS";
    }
    std::vector<std::string> names(candidate.filters.begin(), candidate.filters.end());
    return joinText(names, ";");
}

/**
 * The identifier of the event: its own, or that of the junction.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param id: Identifier assigned to the emitted event or junction.
 * :type id: const std::string&
 *
 * :returns: The identifier of the event: its own, or that of the junction.
 * :rtype: std::string
 */
std::string eventText(const Candidate& candidate, const std::string& id) {
    if (candidate.event.empty()) {
        return id;
    }
    return candidate.event;
}

/**
 * PRECISE or IMPRECISE.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: PRECISE or IMPRECISE.
 * :rtype: std::string
 */
std::string precisionText(const Candidate& candidate) {
    if (candidate.isPrecise) {
        return "PRECISE";
    }
    return "IMPRECISE";
}

}  // namespace sv2
