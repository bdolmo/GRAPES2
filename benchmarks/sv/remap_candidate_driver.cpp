#include "Remap.h"

#include <chrono>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

/** An assembled candidate and the split-read traversal used for remapping. */
struct CandidateCase {
    std::string name;
    sv2::Candidate candidate;
    sv2::Scan scan;
};

/**
 * Read candidate coordinates, contigs and neighboring junctions.
 *
 * :param path: Frozen candidate TSV.
 * :type path: const std::string&
 * :param reference: Indexed reference used to define chromosome lengths.
 * :type reference: const sv2::Reference&
 * :param chromosomes: Chromosome names indexed by the candidate TSV.
 * :type chromosomes: const std::vector<std::string>&
 * :returns: Independent candidate workloads with one split-read observation each.
 * :rtype: std::vector<CandidateCase>
 */
std::vector<CandidateCase> loadCandidates(const std::string& path, const sv2::Reference& reference,
                                         const std::vector<std::string>& chromosomes) {
    std::ifstream input(path);
    std::vector<CandidateCase> cases;
    std::string line;
    while (std::getline(input, line)) {
        std::istringstream fields(line);
        CandidateCase item;
        sv2::Contig contig;
        sv2::Evidence evidence;
        int orphan = 0;
        fields >> item.name >> contig.sequence;
        fields >> item.candidate.first.chromId >> item.candidate.first.position >> item.candidate.first.side;
        fields >> item.candidate.second.chromId >> item.candidate.second.position >> item.candidate.second.side;
        fields >> evidence.previous.chromId >> evidence.previous.position >> evidence.previous.side;
        fields >> evidence.next.chromId >> evidence.next.position >> evidence.next.side;
        fields >> evidence.queryLeft >> evidence.queryRight >> orphan;
        if (orphan != 0) {
            item.candidate.isOrphan = true;
        }
        evidence.first = item.candidate.first;
        evidence.second = item.candidate.second;
        evidence.sequence = contig.sequence;
        item.candidate.contigs.push_back(std::move(contig));
        item.candidate.evidence.push_back(0);
        item.scan.evidence.push_back(std::move(evidence));
        item.scan.chroms = chromosomes;
        for (const std::string& chromosome : chromosomes) {
            item.scan.chromLengths.push_back(reference.chromLength(chromosome));
        }
        item.scan.maxFragment = 850;
        cases.push_back(std::move(item));
    }
    return cases;
}

/**
 * Measure focal remapping with hypothesis search and anchor uniqueness checks.
 *
 * :param argc: Number of command-line arguments.
 * :type argc: int
 * :param argv: FASTA, candidate TSV, repeats, output TSV and optional chromosome list.
 * :type argv: char**
 * :returns: Zero on success, two for missing arguments.
 * :rtype: int
 */
int main(int argc, char** argv) {
    if (argc < 5) {
        return 2;
    }
    sv2::Reference reference(argv[1]);
    std::vector<std::string> chromosomes = {"chr1", "chr2"};
    if (argc > 5) {
        chromosomes.clear();
        std::istringstream names(argv[5]);
        std::string chromosome;
        while (std::getline(names, chromosome, ',')) {
            chromosomes.push_back(chromosome);
        }
    }
    auto inputs = loadCandidates(argv[2], reference, chromosomes);
    int repeats = std::stoi(argv[3]);
    sv2::Config config;
    std::vector<CandidateCase> results;
    auto start = std::chrono::steady_clock::now();
    for (int repeat = 0; repeat < repeats; ++repeat) {
        results = inputs;
        for (CandidateCase& item : results) {
            sv2::remapCandidate(item.candidate, item.scan, config, reference);
        }
    }
    auto end = std::chrono::steady_clock::now();
    double milliseconds = std::chrono::duration<double, std::milli>(end - start).count();
    std::cout << milliseconds / repeats << '\n';
    std::ofstream output(argv[4]);
    for (const CandidateCase& item : results) {
        const auto& candidate = item.candidate;
        output << item.name << '\t' << candidate.isPrecise << '\t' << candidate.assemblyStatus;
        output << '\t' << candidate.type << '\t' << candidate.first.chromId;
        output << '\t' << candidate.first.position << '\t' << candidate.first.side;
        output << '\t' << candidate.second.chromId << '\t' << candidate.second.position;
        output << '\t' << candidate.second.side << '\t' << candidate.junctionLeft;
        output << '\t' << candidate.junctionRight << '\t' << candidate.firstLow << '\t' << candidate.firstHigh;
        output << '\t' << candidate.secondLow << '\t' << candidate.secondHigh;
        output << '\t' << candidate.inserted << '\t' << candidate.homology;
        output << '\t' << candidate.sequence << '\t' << candidate.templateOrigin;
        for (const auto& filter : candidate.filters) {
            output << '\t' << filter;
        }
        output << '\n';
    }
    return 0;
}
