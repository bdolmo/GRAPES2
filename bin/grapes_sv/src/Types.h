#pragma once

#include "Config.h"

#include <cstddef>
#include <array>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

/** @file Data passed between the stages of the breakpoint caller. */

namespace sv2 {

/** Marks a chromosome or query position that is not known. */
constexpr int UNKNOWN = -1;

/**
 * One side of a junction: a cut in the reference, and the side that is kept.
 *
 * The position is zero-based and lies BETWEEN two bases. Side '+' keeps the
 * sequence to the left of the cut, and side '-' keeps the sequence to its right
 * (as in VCF breakends).
 */
struct Breakend {
    int chromId = UNKNOWN;   // index in Scan::chroms
    Pos position = 0;
    char side = '+';

    /**
     * False for the missing partner of an unlinked soft clip.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isKnown() const;

    /**
     * The values that define the order of breakends.
     *
     * :returns: The values that define the order of breakends.
     * :rtype: std::tuple<int, Pos, char>
     */
    std::tuple<int, Pos, char> sortKey() const;

    /**
     * Order by chromosome, then position, then side.
     *
     * :param other: Other Breakend value compared, combined or updated by this operation.
     * :type other: const Breakend&
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool operator<(const Breakend& other) const;
};

/**
 * True if both breakpoints keep the same side, at most maxDistance bases apart.
 *
 * :param first: First Breakend value compared, combined or updated by this operation.
 * :type first: const Breakend&
 * :param second: Second Breakend value compared, combined or updated by this operation.
 * :type second: const Breakend&
 * :param maxDistance: Largest permitted genomic distance between matched breakpoints.
 * :type maxDistance: Pos
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool areNear(const Breakend& first, const Breakend& second, Pos maxDistance);

/**
 * Distance from the end of a read of a pair to a known breakpoint, or -1 if the read
 * lies on the wrong side of it. A '+' read ends before its breakpoint, and a '-' read
 * starts after it. A few bases past the breakpoint are tolerated: aligners can extend
 * a read through short homology or mismatches.
 *
 * :param readEnd: Read End supplied to this operation.
 * :type readEnd: const Breakend&
 * :param cut: Breakpoint side, including chromosome, interbase coordinate and orientation.
 * :type cut: const Breakend&
 *
 * :returns: Distance from the end of a read of a pair to a known breakpoint, or -1 if the
 *     read lies on the wrong side of it. A '+' read ends before its breakpoint, and a '-'
 *     read starts after it. A few bases past the breakpoint are tolerated: aligners can
 *     extend a read through short homology or mismatches.
 * :rtype: Pos
 */
Pos pairReadDistance(const Breakend& readEnd, const Breakend& cut);

/** The kinds of evidence that a read can give. */
enum class EvidenceKind {
    ClipLeft,
    ClipRight,
    Split,
    Pair,
    Indel
};

/**
 * The name of an evidence kind in the output tables.
 *
 * :param kind: Kind supplied to this operation.
 * :type kind: EvidenceKind
 *
 * :returns: The name of an evidence kind in the output tables.
 * :rtype: std::string
 */
std::string evidenceName(EvidenceKind kind);

/**
 * One observation from one read. A fragment can give several observations.
 * The second breakend of a soft clip is unknown.
 */
struct Evidence {
    Breakend first;
    Breakend second;
    EvidenceKind kind = EvidenceKind::Split;

    std::string fragment;    // read group + read name: one molecule
    std::string readName;
    std::string readGroup;
    std::string sequence;    // in the orientation stored in the BAM

    int mapq = 0;
    int mateMapq = UNKNOWN;
    int flag = 0;
    int clipLength = 0;
    double baseQuality = 0;
    double clipQuality = 0;  // mean quality of the clipped bases (soft clips only)

    // A pair too long to be a normal fragment
    bool isVeryLongPair = false;

    // Where the junction lies in the sequence, or UNKNOWN
    int queryLeft = UNKNOWN;
    int queryRight = UNKNOWN;

    // A read can have more junctions. These are the cuts of the next ones, or
    // unknown:   previous ... first | second ... next
    // "previous" is where the read comes from, and "next" is where it goes to.
    Breakend previous;
    Breakend next;

    /**
     * Put the breakends in order. An unknown breakend stays second.
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: void
     */
    void sortBreakends();

    /**
     * Test whether the current data has Partner.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool hasPartner() const;
    /**
     * S and H.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isClip() const;

    /**
     * True for a pair of a deletion that could be a normal long fragment. In
     * targeted sequencing the depth is high, so there are many of them. They are
     * not evidence: split reads, soft clips, indels and longer pairs are.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isWeakDeletionPair() const;

    /**
     * Bases inserted between the breakpoints, as seen in the read. 0 if unknown.
     *
     * :returns: Bases inserted between the breakpoints, as seen in the read. 0 if unknown.
     * :rtype: int
     */
    int insertedLength() const;

    /**
     * True for an insertion in the CIGAR, without deleted bases.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool isInsertion() const;

    /**
     * True if a pair fits a junction with known breakpoints: each read lies on the side
     * of its breakpoint that its strand implies, and the two reads are at most one
     * fragment away from the breakpoints in total. The breakends must be in the same
     * order as the junction's.
     *
     * :param cutFirst: First oriented breakpoint of the junction.
     * :type cutFirst: const Breakend&
     * :param cutSecond: Second oriented breakpoint of the junction.
     * :type cutSecond: const Breakend&
     * :param maxFragment: Largest accepted fragment span used in pair-support rules.
     * :type maxFragment: Pos
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool pairFitsJunction(const Breakend& cutFirst, const Breakend& cutSecond,
                          Pos maxFragment) const;
};

/** A zero-based, half-open reference interval. */
struct Interval {
    int chromId;
    Pos start;
    Pos end;
};

/** A sequence for assembly. */
struct Read {
    std::string key;         // unique: fragment + sequence
    std::string fragment;
    std::string sequence;
    bool isEvidence = false; // it comes from a fragment that supports the SV
};

/** A full-length, ungapped read placement; offsets are zero-based in the contig. */
struct ReadPlacement {
    std::string readKey;
    std::string fragment;
    size_t start = 0;
    size_t length = 0;
    int mismatches = 0;
    bool reverse = false;
    // Read-relative offsets and oriented bases differing from the contig.
    // Sparse substitutions allow merged layouts to rebuild fragment votes.
    std::vector<std::pair<size_t, char>> substitutions;
};

/** An assembled sequence, its fragment support and optional overlap-assembly layout. */
struct Contig {
    std::string sequence;
    std::set<std::string> fragments;
    std::vector<ReadPlacement> layout;
    // A, C, G, T votes. One fragment contributes at most once at each position.
    std::vector<std::array<size_t, 4>> baseVotes;
    std::string leftStop;
    std::string rightStop;
};

/**
 * Supporting fragments by kind of evidence, each fragment counted once, in its
 * strongest kind: split read, then indel, then soft clip, then pair. The four
 * counts add up to the support (altFragments).
 */
struct SupportCounts {
    size_t split = 0;
    size_t indel = 0;
    size_t clip = 0;
    size_t pair = 0;
};

/** A possible junction. Each stage adds to it. */
struct Candidate {
    // The junction. Remapping can refine it; the seeds keep the original cuts.
    Breakend first;
    Breakend second;
    Breakend seedFirst;
    Breakend seedSecond;
    bool seedIsPair = false;  // the seeds are read ends of a pair, not cuts

    // Indices in Scan::evidence
    std::vector<size_t> evidence;
    std::set<size_t> acceptedEvidence;

    // Fragments that support the variant, from the evidence the aligner left in
    // the BAM (split reads, clips, indels, pairs). The category sets can
    // overlap; the VCF counts each fragment once (exclusiveSupport). The weak
    // pairs of a deletion are in pairFragments, but not in altFragments.
    std::set<std::string> altFragments;
    // Reads that the aligner did not split or clip, but that fit the variant
    // better when aligned again. They are not support (a call cannot pass on
    // them): they only count for the genotype and the allele fraction.
    std::set<std::string> realignedFragments;
    std::set<std::string> refFragments;
    std::set<std::string> splitFragments;
    std::set<std::string> clipFragments;
    std::set<std::string> leftClipFragments;
    std::set<std::string> rightClipFragments;
    std::set<std::string> pairFragments;
    std::set<std::string> indelFragments;

    // Assembly
    std::vector<Contig> contigs;
    std::string assemblyStatus = "NO_CONTIG";
    int assemblyReads = 0;
    int assemblyFragments = 0;
    bool downsampled = false;

    // The remapped junction. Inserted bases lie between junctionLeft and
    // junctionRight in the sequence.
    std::string type;
    std::string sequence;
    std::string inserted;
    std::string homology;
    int junctionLeft = 0;
    int junctionRight = 0;
    std::string templateOrigin;  // where the inserted bases come from, if known
    bool isPrecise = false;  // a contig resolves the junction
    bool isOrphan = false;   // it started from a soft clip without a partner

    // Only pairs with poorly mapped mates: it cannot have support, so it is not
    // assembled and it is left out of every output (only counted in the metrics)
    bool hasOnlyPoorMates = false;
    bool hasUncapturedCut = false;  // a cut is outside the targets, without reads
    bool isMasked = false;  // a cut is in a --mask interval

    // Uncertainty of each cut, as offsets from its position
    Pos firstLow = 0;
    Pos firstHigh = 0;
    Pos secondLow = 0;
    Pos secondHigh = 0;

    // Annotations
    double entropy = 0;
    double gcFraction = 0;
    double meanMapq = 0;
    double meanBaseQuality = 0;
    int homopolymer = 0;

    // Genotype
    std::string genotype = "./.";
    std::string likelihoods = ".";
    int genotypeQuality = 0;
    int quality = 0;

    // Events of several junctions (Events.cpp)
    std::string event;
    std::string complexType;
    std::string phaseMethod;
    std::vector<std::string> complexIntervals;
    int phaseSupport = 0;
    Pos complexLength = 0;

    // Other places that the same reads support as well as this one (SharedReads.cpp)
    int equalAlternatives = 0;

    std::set<std::string> filters;

    /**
     * Passes for the current analysis inputs.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool passes() const;
    /**
     * Test whether the current data has Partner.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool hasPartner() const;

    /**
     * Fraction of the fragments at the junction that support the variant.
     *
     * :returns: Fraction of the fragments at the junction that support the variant.
     * :rtype: double
     */
    double alleleFraction() const;

    /**
     * Fragments with the variant for the genotype: the support plus the
     * realigned reads.
     *
     * :returns: The number of fragments with the variant.
     * :rtype: size_t
     */
    size_t genotypeAltCount() const;

    /**
     * The support split by kind of evidence, each fragment once.
     *
     * :returns: Counts of split, indel, clip and pair fragments.
     * :rtype: SupportCounts
     */
    SupportCounts exclusiveSupport() const;

    /**
     * One breakend for an unlinked clip, two otherwise.
     *
     * :returns: One breakend for an unlinked clip, two otherwise.
     * :rtype: std::vector<Breakend>
     */
    std::vector<Breakend> knownBreakends() const;
};

/** What is read from the BAM. The candidates only read it. */
struct Scan {
    std::vector<std::string> chroms;
    std::vector<Pos> chromLengths;
    std::vector<Interval> regions;
    std::vector<Interval> excluded;
    std::vector<Interval> masked;
    std::vector<Evidence> evidence;

    uint64_t records = 0;
    uint64_t filteredRecords = 0;
    uint64_t malformedSplits = 0;

    Pos fragmentMedian = 0;
    Pos fragmentMad = 0;
    Pos maxFragment = 1000;
};

/**
 * The type of a junction (DEL, DUP, INV, INS or BND) from its sorted breakends.
 * A junction between chromosomes, or without a known partner, is a BND.
 *
 * :param first: First Breakend value compared, combined or updated by this operation.
 * :type first: const Breakend&
 * :param second: Second Breakend value compared, combined or updated by this operation.
 * :type second: const Breakend&
 * :param insertedLength: Length of the novel junction sequence in bases.
 * :type insertedLength: size_t
 *
 * :returns: The type of a junction (DEL, DUP, INV, INS or BND) from its sorted breakends.
 *     A junction between chromosomes, or without a known partner, is a BND.
 * :rtype: std::string
 */
std::string junctionType(const Breakend& first, const Breakend& second, size_t insertedLength);

}  // namespace sv2
