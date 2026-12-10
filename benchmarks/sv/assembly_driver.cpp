#include "Assembly.h"
#include "fml.h"

#include <chrono>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <new>
#include <sstream>
#include <string>
#include <sys/resource.h>
#include <vector>

/**
 * Read the benchmark TSV without BAM parsing in the measured interval.
 *
 * :param path: TSV with fragment, evidence flag and uppercase sequence.
 * :type path: const std::string&
 * :returns: Assembly inputs, including repeated sequences from different fragments.
 * :rtype: std::vector<sv2::Read>
 */
std::vector<sv2::Read> loadReads(const std::string& path) {
    std::ifstream input(path);
    std::vector<sv2::Read> reads;
    std::string line;
    while (std::getline(input, line)) {
        std::istringstream fields(line);
        sv2::Read read;
        int evidence = 0;
        fields >> read.fragment >> evidence >> read.sequence;
        if (read.sequence.empty()) {
            continue;
        }
        read.key = read.fragment + ":" + read.sequence;
        if (evidence != 0) {
            read.isEvidence = true;
        }
        reads.push_back(read);
    }
    return reads;
}

/**
 * Benchmark bundled fermi-lite's complete pipeline, including error correction.
 *
 * This reports raw unitigs without GRAPES evidence attribution or maxContigs
 * ranking. SeqLib's bundled version retains ownership of the input array and
 * sequences, unlike the upstream API comment; free surviving buffers here.
 *
 * :param reads: Common input sequences; quality strings are unavailable.
 * :type reads: const std::vector<sv2::Read>&
 * :param config: Common overlap and contig length limits.
 * :type config: const sv2::Config&
 * :returns: Raw unitigs within the common length limits, without read support metadata.
 * :rtype: std::vector<sv2::Contig>
 */
std::vector<sv2::Contig> assembleFermiCorrected(const std::vector<sv2::Read>& reads,
                                             const sv2::Config& config) {
    std::vector<fseq1_t> sequences;
    for (const sv2::Read& read : reads) {
        if (!sv2::canAssemble(read, config)) {
            continue;
        }
        if (read.sequence.size() <= static_cast<size_t>(config.minOverlap)) {
            continue;
        }
        fseq1_t sequence = {};
        sequence.l_seq = static_cast<int32_t>(read.sequence.size());
        sequence.seq = static_cast<char*>(std::malloc(read.sequence.size() + 1));
        if (sequence.seq == nullptr) {
            throw std::bad_alloc();
        }
        std::memcpy(sequence.seq, read.sequence.c_str(), read.sequence.size() + 1);
        sequences.push_back(sequence);
    }
    std::vector<sv2::Contig> contigs;
    if (sequences.empty()) {
        return contigs;
    }
    fml_opt_t options;
    fml_opt_init(&options);
    options.n_threads = 1;
    options.min_asm_ovlp = config.minOverlap;
    int count = 0;
    fml_utg_t* unitigs = fml_assemble(&options, static_cast<int>(sequences.size()), sequences.data(), &count);
    for (fseq1_t& sequence : sequences) {
        std::free(sequence.seq);
        std::free(sequence.qual);
    }
    for (int index = 0; index < count; ++index) {
        const fml_utg_t& unitig = unitigs[index];
        if (unitig.len < 2 * config.minAnchor) {
            continue;
        }
        if (unitig.len > config.maxContigLength) {
            continue;
        }
        sv2::Contig contig;
        contig.sequence.assign(unitig.seq, static_cast<size_t>(unitig.len));
        contigs.push_back(std::move(contig));
    }
    fml_utg_destroy(count, unitigs);
    return contigs;
}

/**
 * Measure assembly alone and emit contigs for independent truth evaluation.
 *
 * Each process uses one assembler thread. Peak RSS includes the loaded inputs;
 * elapsed time excludes loading and output. Repeats warm allocator caches.
 *
 * :param argc: Number of command-line arguments.
 * :type argc: int
 * :param argv: Input TSV, assembler, repeat count, output prefix and optional limits.
 * :type argv: char**
 * :returns: Zero on success, two for invalid arguments.
 * :rtype: int
 */
int main(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "input.tsv overlap|fermi|fermi_ec repeats output_prefix [mismatches]\n";
        return 2;
    }
    std::vector<sv2::Read> reads = loadReads(argv[1]);
    sv2::Config config;
    config.maxReads = static_cast<int>(reads.size());
    std::string assembler = argv[2];
    if (assembler == "overlap") {
        config.assembler = sv2::Assembler::Overlap;
    }
#ifdef ASSEMBLY_LAYOUT
    if (argc > 5) {
        config.assemblyMaxMismatches = std::stoi(argv[5]);
    }
    if (argc > 6) {
        config.assemblyMaxMismatchRate = std::stod(argv[6]);
    }
    if (argc > 7) {
        config.assemblyMinBaseSupport = std::stoi(argv[7]);
    }
    if (argc > 8) {
        config.assemblyBranchFraction = std::stod(argv[8]);
    }
    if (argc > 9) {
        config.maxContigLength = std::stoi(argv[9]);
    }
#endif
    int repeats = std::stoi(argv[3]);
    std::vector<sv2::Contig> contigs;
    auto start = std::chrono::steady_clock::now();
    for (int repeat = 0; repeat < repeats; ++repeat) {
        if (assembler == "fermi_ec") {
            contigs = assembleFermiCorrected(reads, config);
        } else {
            contigs = sv2::assembleReads(reads, config);
        }
    }
    auto finish = std::chrono::steady_clock::now();
    double milliseconds = std::chrono::duration<double, std::milli>(finish - start).count();
    struct rusage usage;
    getrusage(RUSAGE_SELF, &usage);
    std::cout << milliseconds / repeats << "\t" << usage.ru_maxrss << "\t" << contigs.size() << "\n";
    std::string prefix = argv[4];
    std::ofstream sequences(prefix + ".contigs.tsv");
#ifdef ASSEMBLY_LAYOUT
    std::ofstream layouts(prefix + ".layout.tsv");
    std::ofstream votes(prefix + ".votes.tsv");
#endif
    for (size_t index = 0; index < contigs.size(); ++index) {
        const sv2::Contig& contig = contigs[index];
        sequences << index << "\t" << contig.fragments.size() << "\t" << contig.sequence << "\n";
#ifdef ASSEMBLY_LAYOUT
        for (const sv2::ReadPlacement& placement : contig.layout) {
            layouts << index << '\t' << placement.readKey << '\t' << placement.fragment << '\t'
                    << placement.start << '\t' << placement.reverse << '\t' << placement.mismatches << '\n';
        }
        for (size_t position = 0; position < contig.baseVotes.size(); ++position) {
            votes << index << '\t' << position;
            for (size_t count : contig.baseVotes[position]) {
                votes << '\t' << count;
            }
            votes << '\t' << contig.leftStop << '\t' << contig.rightStop << '\n';
        }
#endif
    }
    return 0;
}
