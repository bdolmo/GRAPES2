#pragma once

#include <cstdint>
#include <string>

/** @file Settings of one run of the breakpoint caller. */

namespace sv2 {

/** A genomic position or length. */
using Pos = int64_t;

/** Which method builds contigs from reads. */
enum class Assembler {
    Fermi,    // fermi-lite string graph (default)
    Overlap   // simple exact-overlap extension
};

/** Which method finds the junctions in a contig. */
enum class Remapper {
    Jump,     // JumpAlign on the whole contig and on its parts at split reads (default)
    Chain     // also on its parts at the junctions of a focal interval chain (experimental)
};

/** Input files, evidence thresholds, and limits on the work per candidate. */
struct Config {
    // Input and output
    std::string bam;
    std::string reference;
    std::string bed;
    std::string blacklist;
    std::string mask;        // regions where calls are less reliable, such as GIAB difficult regions
    std::string outputPrefix;
    std::string sample;

    // Evidence thresholds
    int threads = 1;
    int minMapq = 20;
    int minClip = 15;
    int minBaseQuality = 15;
    int minSupport = 3;
    int clusterWindow = 50;
    Pos minSize = 15;         // the same for every type
    Pos maxSize = 1000000;
    Pos maxFragment = 0;      // 0: estimate from the library
    double minEntropy = 1.0;
    double minVaf = 0;        // 0: germline sample

    // Assembly and remapping
    Assembler assembler = Assembler::Fermi;
    Remapper remapper = Remapper::Jump;
    int assemblyWindow = 500;
    int minAnchor = 30;
    int minOverlap = 25;
    int maxReads = 500;
    int maxContigs = 32;
    int maxContigLength = 2000;
    // The overlap assembler accepts substitutions, never gaps, in read overlaps.
    int assemblyMaxMismatches = 3;
    double assemblyMaxMismatchRate = 0.03;
    // Keep sparse bridges; the caller applies its independent SV support threshold later.
    int assemblyMinBaseSupport = 1;
    double assemblyBranchFraction = 0.25;
};

/**
 * The name used for an assembler in options and outputs.
 *
 * :param assembler: Assembler supplied to this operation.
 * :type assembler: Assembler
 *
 * :returns: The name used for an assembler in options and outputs.
 * :rtype: std::string
 */
std::string assemblerName(Assembler assembler);

/**
 * The name used for a remapper in options and outputs.
 *
 * :param remapper: Remapper supplied to this operation.
 * :type remapper: Remapper
 *
 * :returns: ``jump`` or ``chain``.
 * :rtype: std::string
 */
std::string remapperName(Remapper remapper);

}  // namespace sv2
