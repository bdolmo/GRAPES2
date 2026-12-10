#include "Call.h"
#include "Cluster.h"
#include "Collapse.h"
#include "Events.h"
#include "Options.h"
#include "Output.h"
#include "Reference.h"
#include "Scan.h"
#include "SharedReads.h"
#include "Templates.h"
#include "Filters.h"

#include <omp.h>

#include <exception>
#include <filesystem>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

/** @file The main program: it runs all the stages in order. */

namespace {

// Decompressed BAM blocks kept by each thread's reader. Nearby candidates
// read the same blocks, which then are not read and decompressed again.
const int BLOCK_CACHE_BYTES = 32 * 1024 * 1024;

// Candidates are sorted by position: a thread takes this many consecutive
// ones at a time, so they are near each other and share cached blocks.
const int CANDIDATES_PER_CHUNK = 8;

/**
 * Create Output Folder for the current analysis inputs.
 *
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const sv2::Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void createOutputFolder(const sv2::Config& config) {
    std::filesystem::path folder = std::filesystem::path(config.outputPrefix).parent_path();
    if (!folder.empty()) {
        std::filesystem::create_directories(folder);
    }
}

/**
 * Process the candidates in parallel. Each one is independent of the others.
 *
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: std::vector<sv2::Candidate>&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const sv2::Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const sv2::Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 * :raises std::runtime_error: If input validation, reference access or resource allocation
 *     fails as described above.
 */
void processCandidates(
    std::vector<sv2::Candidate>& candidates, const sv2::Scan& scan, const sv2::Config& config) {

    // One reader per thread. Opening the BAM loads its index, and doing it for
    // every candidate took about an eighth of the time of this stage.
    std::vector<std::unique_ptr<BamReader>> readers;
    for (int thread = 0; thread < config.threads; ++thread) {
        std::unique_ptr<BamReader> reader = std::make_unique<BamReader>(config.bam, config.reference);
        reader->EnableBlockCache(BLOCK_CACHE_BYTES);
        readers.push_back(std::move(reader));
    }

    // An exception cannot leave a parallel loop, so keep the first message
    std::string firstError;

    #pragma omp parallel for schedule(dynamic, CANDIDATES_PER_CHUNK) num_threads(config.threads)
    for (size_t i = 0; i < candidates.size(); ++i) {
        try {
            BamReader& reader = *readers[omp_get_thread_num()];
            sv2::processCandidate(candidates[i], reader, scan, config);
        } catch (const std::exception& error) {
            #pragma omp critical
            {
                if (firstError.empty()) {
                    firstError = error.what();
                }
            }
        }
    }

    if (!firstError.empty()) {
        throw std::runtime_error(firstError);
    }
}

/**
 * Remove the candidates made only of pairs with poorly mapped mates (see
 * processCandidate). Returns how many there were.
 *
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: std::vector<sv2::Candidate>&
 *
 * :returns: Remove the candidates made only of pairs with poorly mapped mates (see
 *     processCandidate). Returns how many there were.
 * :rtype: size_t
 */
size_t dropPoorMateCandidates(std::vector<sv2::Candidate>& candidates) {
    std::vector<sv2::Candidate> kept;
    size_t dropped = 0;
    for (sv2::Candidate& candidate : candidates) {
        if (candidate.hasOnlyPoorMates) {
            ++dropped;
        } else {
            kept.push_back(std::move(candidate));
        }
    }
    candidates = std::move(kept);
    return dropped;
}

/**
 * Run for the current analysis inputs.
 *
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const sv2::Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void run(const sv2::Config& config) {
    createOutputFolder(config);

    sv2::Scan scan = sv2::scanAlignments(config);
    std::vector<sv2::Candidate> candidates = sv2::clusterEvidence(scan, config);
    std::cerr << "GRAPES-SV2: " << scan.records << " records, "
              << scan.evidence.size() << " evidence signals, "
              << candidates.size() << " candidates; max fragment "
              << scan.maxFragment << "\n";

    processCandidates(candidates, scan, config);
    size_t poorMateCandidates = dropPoorMateCandidates(candidates);
    sv2::collapseCandidates(candidates, scan, config);

    // A merged event can be equal to another candidate, so collapse them again
    sv2::Reference reference(config.reference);
    sv2::mergeTemplateInsertions(candidates, scan, config, reference);
    sv2::collapseCandidates(candidates, scan, config);

    sv2::filterSharedReads(candidates, config);
    sv2::linkEvents(candidates, scan, config);
    sv2::useEachReadOnce(candidates, config);
    sv2::markMaskedRegions(candidates, scan);
    sv2::writeOutputs(candidates, scan, config, poorMateCandidates);
}

}  // namespace

/**
 * Parse command-line settings and execute this native analysis program.
 *
 * :param argc: Number of command-line arguments, including the executable name.
 * :type argc: int
 * :param argv: Command-line argument vector, including the executable name.
 * :type argv: char**
 *
 * :returns: Parse command-line settings and execute this native analysis program.
 * :rtype: int
 */
int main(int argc, char** argv) {
    try {
        sv2::Config config;
        sv2::Action action = sv2::parseOptions(argc, argv, config);
        if (action == sv2::Action::ShowHelp) {
            sv2::printHelp();
        } else if (action == sv2::Action::ShowVersion) {
            sv2::printVersion();
        } else {
            run(config);
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "GRAPES-SV2: " << error.what() << "\n";
        return 1;
    }
}
