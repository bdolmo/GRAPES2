#pragma once

#include "Types.h"

#include <fstream>
#include <string>
#include <vector>

/** @file Small functions to write text files. */

namespace sv2 {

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
std::string joinText(const std::vector<std::string>& values, const std::string& separator);

/**
 * A number with four decimals.
 *
 * :param value: Value to inspect, convert or format.
 * :type value: double
 *
 * :returns: A number with four decimals.
 * :rtype: std::string
 */
std::string decimalText(double value);

/**
 * A number rounded to the nearest whole number, without decimals.
 *
 * Used for the mean mapping and base qualities (MAPQ, MBQ), which are
 * integers in the VCF.
 *
 * :param value: Value to round.
 * :type value: double
 *
 * :returns: The rounded number as text.
 * :rtype: std::string
 */
std::string integerText(double value);

/**
 * Encode the characters that have a meaning in VCF or TSV files.
 *
 * :param value: Value to inspect, convert or format.
 * :type value: const std::string&
 *
 * :returns: Encode the characters that have a meaning in VCF or TSV files.
 * :rtype: std::string
 */
std::string encodeText(const std::string& value);

/**
 * The value, or "." if it is empty.
 *
 * :param value: Value to inspect, convert or format.
 * :type value: const std::string&
 *
 * :returns: The value, or "." if it is empty.
 * :rtype: std::string
 */
std::string textOrDot(const std::string& value);

/**
 * Create a text file. Throws if it cannot be created or written.
 *
 * :param path: Reference traversal or filesystem path, as indicated by its type.
 * :type path: const std::string&
 *
 * :returns: Create a text file. Throws if it cannot be created or written.
 * :rtype: std::ofstream
 */
std::ofstream createFile(const std::string& path);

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
std::string filterText(const Candidate& candidate);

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
std::string eventText(const Candidate& candidate, const std::string& id);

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
std::string precisionText(const Candidate& candidate);

}  // namespace sv2
