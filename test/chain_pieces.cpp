#include "Chain.h"
#include "Sequence.h"

#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <vector>

// Random bases next to a junction can match both sides by chance
const sv2::Pos BOUNDARY_TOLERANCE = 3;

/**
 * Random reference sequence.
 *
 * :param random: Seeded generator.
 * :type random: std::mt19937&
 * :param length: Number of bases.
 * :type length: size_t
 * :returns: A, C, G and T bases.
 * :rtype: std::string
 */
std::string randomSequence(std::mt19937& random, size_t length) {
    const std::string alphabet = "ACGT";
    std::string sequence;
    for (size_t position = 0; position < length; ++position) {
        sequence.push_back(alphabet[random() % alphabet.size()]);
    }
    return sequence;
}

/**
 * True if two positions differ by at most the boundary tolerance.
 *
 * :param found: Position found by the chain.
 * :type found: sv2::Pos
 * :param expected: Position of the simulated event.
 * :type expected: sv2::Pos
 * :returns: True when they are close.
 * :rtype: bool
 */
bool isClose(sv2::Pos found, sv2::Pos expected) {
    sv2::Pos distance = std::llabs(found - expected);
    if (distance > BOUNDARY_TOLERANCE) {
        return false;
    }
    return true;
}

/**
 * Check one piece of a chain.
 *
 * :param piece: Piece found by the chain.
 * :type piece: const sv2::ChainPiece&
 * :param reverse: Expected strand.
 * :type reverse: bool
 * :param genomeStart: Expected genome start.
 * :type genomeStart: sv2::Pos
 * :param genomeEnd: Expected genome end.
 * :type genomeEnd: sv2::Pos
 * :param name: Name of the case, for the error message.
 * :type name: const std::string&
 * :returns: True when the piece is as expected.
 * :rtype: bool
 */
bool checkPiece(
    const sv2::ChainPiece& piece,
    bool reverse,
    sv2::Pos genomeStart,
    sv2::Pos genomeEnd,
    const std::string& name) {

    bool isGood = true;
    if (piece.reverse != reverse) {
        isGood = false;
    }
    if (!isClose(piece.genomeStart, genomeStart)) {
        isGood = false;
    }
    if (!isClose(piece.genomeEnd, genomeEnd)) {
        isGood = false;
    }
    if (!isGood) {
        std::cerr << name << ": piece " << piece.genomeStart << "-" << piece.genomeEnd;
        std::cerr << " reverse=" << piece.reverse << ", expected " << genomeStart << "-";
        std::cerr << genomeEnd << " reverse=" << reverse << '\n';
    }
    return isGood;
}

/**
 * Check the number of pieces of a chain.
 *
 * :param pieces: Pieces found by the chain.
 * :type pieces: const std::vector<sv2::ChainPiece>&
 * :param expected: Expected number.
 * :type expected: size_t
 * :param name: Name of the case, for the error message.
 * :type name: const std::string&
 * :returns: True when the number is as expected.
 * :rtype: bool
 */
bool checkCount(
    const std::vector<sv2::ChainPiece>& pieces, size_t expected, const std::string& name) {
    if (pieces.size() != expected) {
        std::cerr << name << ": " << pieces.size() << " pieces, expected " << expected << '\n';
        return false;
    }
    return true;
}

/**
 * Chains of simulated contigs: an inversion with two junctions, a piece
 * with a mismatch and a small deletion, inserted bases, and no match.
 *
 * :returns: Zero when every chain is as expected.
 * :rtype: int
 */
int main() {
    std::mt19937 random(20261209);
    sv2::ChainRegion region;
    region.chromId = 0;
    region.start = 10000;
    region.sequence = randomSequence(random, 3000);
    std::vector<sv2::ChainRegion> regions;
    regions.push_back(region);
    const std::string& reference = region.sequence;
    sv2::Pos start = region.start;

    // Short inversion: left flank, inverted piece, right flank
    std::string inversion = reference.substr(400, 120);
    inversion += sv2::reverseComplement(reference.substr(700, 60));
    inversion += reference.substr(900, 120);
    std::vector<sv2::ChainPiece> pieces = sv2::chainContig(inversion, regions);
    if (!checkCount(pieces, 3, "inversion")) {
        return 1;
    }
    if (!checkPiece(pieces[0], false, start + 400, start + 520, "inversion")) {
        return 1;
    }
    if (!checkPiece(pieces[1], true, start + 700, start + 760, "inversion")) {
        return 1;
    }
    if (!checkPiece(pieces[2], false, start + 900, start + 1020, "inversion")) {
        return 1;
    }
    sv2::Breakend exit = sv2::pieceExit(pieces[1], regions);
    sv2::Breakend entry = sv2::pieceEntry(pieces[1], regions);
    if (exit.side != '-') {
        std::cerr << "inversion: the contig must leave the inverted piece at its start\n";
        return 1;
    }
    if (entry.side != '+') {
        std::cerr << "inversion: the contig must enter the inverted piece at its end\n";
        return 1;
    }

    // A mismatch and a 4-base deletion stay inside one piece
    std::string colinear = reference.substr(1200, 300);
    if (colinear[150] == 'A') {
        colinear[150] = 'C';
    } else {
        colinear[150] = 'A';
    }
    colinear.erase(220, 4);
    pieces = sv2::chainContig(colinear, regions);
    if (!checkCount(pieces, 1, "colinear")) {
        return 1;
    }
    if (!checkPiece(pieces[0], false, start + 1200, start + 1500, "colinear")) {
        return 1;
    }

    // Inserted bases that are not in the region are a gap between two pieces
    std::string insertion = reference.substr(1600, 100);
    insertion += randomSequence(random, 40);
    insertion += reference.substr(2000, 100);
    pieces = sv2::chainContig(insertion, regions);
    if (!checkCount(pieces, 2, "insertion")) {
        return 1;
    }
    int gap = pieces[1].queryStart - pieces[0].queryEnd;
    if (!isClose(gap, 40)) {
        std::cerr << "insertion: gap of " << gap << " bases, expected 40\n";
        return 1;
    }

    // A contig from elsewhere has no chain
    std::string elsewhere = randomSequence(random, 200);
    pieces = sv2::chainContig(elsewhere, regions);
    if (!checkCount(pieces, 0, "elsewhere")) {
        return 1;
    }
    return 0;
}
