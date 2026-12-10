#include "Assembly.h"

namespace sv2 {

/**
 * Build contigs with the assembler selected in the settings.
 *
 * :param reads: Recruited reads and their fragment identifiers used for local assembly or
 *     support.
 * :type reads: const std::vector<Read>&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: Assembled contigs with their contributing fragment identities.
 * :rtype: std::vector<Contig>
 */
std::vector<Contig> assembleReads(const std::vector<Read>& reads, const Config& config) {
    if (config.assembler == Assembler::Fermi) {
        return assembleWithFermi(reads, config);
    }
    return assembleWithOverlaps(reads, config);
}

/**
 * True if the length of the read is valid and all its bases are known.
 *
 * :param read: Read sequence or alignment evidence being evaluated.
 * :type read: const Read&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool canAssemble(const Read& read, const Config& config) {
    size_t length = read.sequence.size();
    if (length < static_cast<size_t>(config.minOverlap)) {
        return false;
    }
    if (length > static_cast<size_t>(config.maxContigLength)) {
        return false;
    }
    return read.sequence.find('N') == std::string::npos;
}

}  // namespace sv2
