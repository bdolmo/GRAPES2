#include "Align.h"
#include "JumpAlign.h"

#include <iostream>
#include <random>
#include <string>
#include <vector>

/**
 * Generate a deterministic sequence including ambiguous bases.
 *
 * :param random: Shared seeded generator.
 * :type random: std::mt19937&
 * :param length: Number of bases.
 * :type length: size_t
 * :returns: Uppercase A, C, G, T or N sequence.
 * :rtype: std::string
 */
std::string randomSequence(std::mt19937& random, size_t length) {
    const std::string alphabet = "ACGTN";
    std::string sequence;
    for (size_t position = 0; position < length; ++position) {
        sequence.push_back(alphabet[random() % alphabet.size()]);
    }
    return sequence;
}

/**
 * Compare score bounds with the unrestricted optimum at ties and nearby scores.
 *
 * :param query: Contig being tested.
 * :type query: const std::string&
 * :param windows: Ordered windows, including unusual or empty allowed ranges.
 * :type windows: const std::vector<sv2::JumpWindow>&
 * :returns: True if every decision and local score is exact.
 * :rtype: bool
 */
bool checkScores(const std::string& query, const std::vector<sv2::JumpWindow>& windows) {
    sv2::JumpAlignment alignment = sv2::alignWithJumps(query, windows);
    std::vector<int> thresholds = {-100, -1, 0, 20, alignment.score - 1,
                                    alignment.score, alignment.score + 1};
    for (int threshold : thresholds) {
        bool expected = false;
        if (alignment.found) {
            if (alignment.score > threshold) {
                expected = true;
            }
        }
        bool actual = sv2::jumpAlignmentCanBeat(query, windows, threshold);
        if (actual != expected) {
            std::cerr << "Jump bound mismatch: length=" << query.size();
            std::cerr << " windows=" << windows.size() << " threshold=" << threshold;
            std::cerr << " score=" << alignment.score << " found=" << alignment.found << '\n';
            return false;
        }
    }
    for (const sv2::JumpWindow& window : windows) {
        int exact = sv2::alignLocal(query, window.sequence).best.score;
        int score = sv2::localAlignmentScore(query, window.sequence);
        if (exact != score) {
            std::cerr << "Local score mismatch\n";
            return false;
        }
    }
    return true;
}

/**
 * Verify exact score-only decisions on random boundaries and long insertions.
 *
 * :returns: Zero when all decisions match full coordinate-tracking alignment.
 * :rtype: int
 */
int main() {
    std::mt19937 random(5193);
    for (size_t trial = 0; trial < 2000; ++trial) {
        std::string query = randomSequence(random, random() % 40);
        std::vector<sv2::JumpWindow> windows;
        size_t count = random() % 5;
        for (size_t index = 0; index < count; ++index) {
            sv2::JumpWindow window;
            window.sequence = randomSequence(random, random() % 50);
            window.allowAllPositions();
            if (trial % 2 == 0) {
                int span = static_cast<int>(window.sequence.size()) + 8;
                window.minEntry = static_cast<int>(random() % span) - 4;
                window.maxEntry = static_cast<int>(random() % span) - 4;
                window.minExit = static_cast<int>(random() % span) - 4;
                window.maxExit = static_cast<int>(random() % span) - 4;
            }
            windows.push_back(window);
        }
        if (!checkScores(query, windows)) {
            std::cerr << "Trial " << trial << '\n';
            return 1;
        }
    }
    sv2::JumpWindow first;
    first.sequence = randomSequence(random, 180);
    first.allowAllPositions();
    first.minExit = 100;
    first.maxExit = 100;
    sv2::JumpWindow second;
    second.sequence = randomSequence(random, 180);
    second.allowAllPositions();
    second.minEntry = 80;
    second.maxEntry = 80;
    for (size_t length : {0, 1, 40, 350}) {
        std::string query = first.sequence.substr(20, 80);
        query.append(length, 'A');
        query.append(second.sequence.substr(80, 80));
        std::vector<sv2::JumpWindow> windows = {first, second};
        if (!checkScores(query, windows)) {
            return 1;
        }
    }
    return 0;
}
