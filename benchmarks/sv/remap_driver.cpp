#include "Align.h"
#include "JumpAlign.h"

#include <chrono>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

/** One frozen contig and its ordered reference windows. */
struct RemapCase {
    std::string name;
    std::string query;
    std::vector<sv2::JumpWindow> windows;
    int incumbent = 0;
};

/**
 * Read ordered windows and their admissible entry and exit coordinates.
 *
 * :param path: TSV of name, query, window count and five fields per window.
 * :type path: const std::string&
 * :returns: Alignment workloads in input order.
 * :rtype: std::vector<RemapCase>
 */
std::vector<RemapCase> loadCases(const std::string& path) {
    std::ifstream input(path);
    std::vector<RemapCase> cases;
    std::string line;
    while (std::getline(input, line)) {
        std::istringstream fields(line);
        RemapCase item;
        size_t count = 0;
        fields >> item.name >> item.query >> count;
        for (size_t index = 0; index < count; ++index) {
            sv2::JumpWindow window;
            fields >> window.sequence >> window.minEntry >> window.maxEntry;
            fields >> window.minExit >> window.maxExit;
            item.windows.push_back(std::move(window));
        }
        fields >> item.incumbent;
        cases.push_back(std::move(item));
    }
    return cases;
}

/**
 * Time exact jump alignments and emit every score and piece coordinate.
 *
 * :param argc: Number of command-line arguments.
 * :type argc: int
 * :param argv: Input TSV, repeat count, output TSV and optional local-score mode.
 * :type argv: char**
 * :returns: Zero on success, two for missing arguments.
 * :rtype: int
 */
int main(int argc, char** argv) {
    if (argc < 4) {
        return 2;
    }
    auto cases = loadCases(argv[1]);
    int repeats = std::stoi(argv[2]);
    std::string mode = "jump";
    if (argc > 4) {
        mode = argv[4];
    }
    std::vector<sv2::JumpAlignment> results;
    std::vector<int> scores;
    auto start = std::chrono::steady_clock::now();
    for (int repeat = 0; repeat < repeats; ++repeat) {
        results.clear();
        scores.clear();
        for (const RemapCase& item : cases) {
            if (mode == "local") {
                for (const sv2::JumpWindow& window : item.windows) {
#ifdef REMAP_SCORE_ONLY
                    scores.push_back(sv2::localAlignmentScore(item.query, window.sequence));
#else
                    scores.push_back(sv2::alignLocal(item.query, window.sequence).best.score);
#endif
                }
            } else if (mode == "bound") {
                int improves = 0;
#ifdef REMAP_SCORE_ONLY
                if (sv2::jumpAlignmentCanBeat(item.query, item.windows, item.incumbent)) {
                    improves = 1;
                }
#else
                auto result = sv2::alignWithJumps(item.query, item.windows);
                if (result.found) {
                    if (result.score > item.incumbent) {
                        improves = 1;
                    }
                }
#endif
                scores.push_back(improves);
            } else {
                results.push_back(sv2::alignWithJumps(item.query, item.windows));
            }
        }
    }
    auto end = std::chrono::steady_clock::now();
    double milliseconds = std::chrono::duration<double, std::milli>(end - start).count();
    std::cout << milliseconds / repeats << '\n';
    std::ofstream output(argv[3]);
    for (size_t index = 0; index < results.size(); ++index) {
        const auto& result = results[index];
        output << cases[index].name << '\t' << result.found << '\t' << result.score;
        for (const sv2::Alignment& piece : result.pieces) {
            output << '\t' << piece.score << '\t' << piece.queryStart << '\t' << piece.queryEnd;
            output << '\t' << piece.refStart << '\t' << piece.refEnd;
        }
        output << '\n';
    }
    for (int score : scores) {
        output << score << '\n';
    }
    return 0;
}
