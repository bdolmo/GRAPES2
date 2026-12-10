#include "Remap.h"
#include "Align.h"
#include "Chain.h"
#include "JumpAlign.h"
#include "Sequence.h"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <unordered_set>
#include <utility>

/**
 * @file How a junction is found.
 *
 * A contig of an SV has two parts: the left part aligns near one cut, and the
 * right part aligns near the other one:
 *
 *     contig    [---- left anchor ----][inserted][---- right anchor ----]
 *                        |                                  |
 *     reference     first window                       second window
 *
 * The contig is aligned to both windows at once, with a jump between them (see
 * JumpAlign). The jump must be better than an alignment without it.
 *
 * Some contigs have two jumps, because a short piece of the reference is between
 * the two anchors. The reads show where that piece is, so there is a third window:
 *
 *     contig    [-- left anchor --][- short piece -][-- right anchor --]
 *
 * The candidate is one of the two jumps. The other jump is another candidate, and
 * Templates joins both if the piece is a copy from another place.
 *
 * With --remapper chain (experimental), the windows also come from the focal
 * interval chain of the contig (see Chain.h), even when no read shows where
 * its junctions are. Each piece of the chain gets a window, and the whole
 * contig is aligned through all of them, with one jump per junction:
 *
 *     contig    [-- left anchor --][- inverted piece -][-- right anchor --]
 *     windows     left (+)            piece (-)           right (+)
 *
 * The candidate is the junction of the chain at its breakpoints. Its score is
 * that of the whole contig, so it is compared with the other alignments of
 * the contig on equal terms.
 */

namespace sv2 {
namespace {

const int MIN_ADVANTAGE = 5;        // over an alignment without a jump
const int MIN_MIDDLE_PIECE = 20;    // bases of a piece between two jumps
const int MIN_TEMPLATE = 20;        // inserted bases needed to look for their origin
const Pos TINY_JUMP = 20;           // shorter jumps do not explain a large event
const size_t MAX_NEIGHBOURS = 2;    // other junctions of the reads to try
const int MAX_HOMOLOGY = 50;
const int MIN_QUERY_CONTEXT = 50;   // contig bases around a known junction
const int MAX_LOOSE_END = 5;        // unaligned bases allowed at a contig end
const double MIN_READ_COVERAGE = 0.9;
const int SAME_PLACE_DISTANCE = 3;
const char* const CHAIN_STATUS = "REMAPPED_CHAIN";  // found with the windows of a chain
const size_t MIN_CHAIN_PIECES = 3;  // a chain with two junctions or more
// An anchor that can pass (--min-anchor 30 or more, 75% of its perfect score)
// always has an exact match of this many bases: see AnchorSeeds
const int SEED_LENGTH = 13;
const int MIN_ANCHOR_FOR_SEEDS = 30;
// Reference around a piece of a chain: its ends come from exact k-mers, so
// they can stop short of a mismatch or of microhomology at the junction
const Pos PIECE_PADDING = MAX_HOMOLOGY;
// An anchor that aligns elsewhere with the same score is ambiguous (Manta's
// local uniqueness check: "aligns equally well to multiple locations")
const int SIMILAR_SCORE = 0;

// ---------------------------------------------------------------------------
// Reference windows
// ---------------------------------------------------------------------------

/** The reference around a cut, in the direction in which the contig reads it. */
struct Window {
    int chromId = UNKNOWN;
    Pos start = 0;
    bool reverse = false;
    std::string sequence;

    /**
     * Position in the genome of a position in the window.
     *
     * :param windowPosition: Offset within the oriented focal reference window.
     * :type windowPosition: int
     *
     * :returns: Position in the genome of a position in the window.
     * :rtype: Pos
     */
    Pos toGenome(int windowPosition) const {
        if (reverse) {
            return start + static_cast<Pos>(sequence.size()) - windowPosition;
        }
        return start + windowPosition;
    }

    /**
     * Position in the window of a position in the genome.
     *
     * :param genomePosition: Genomic interbase coordinate to convert to an oriented window
     *     offset.
     * :type genomePosition: Pos
     *
     * :returns: Position in the window of a position in the genome.
     * :rtype: int
     */
    int toWindow(Pos genomePosition) const {
        if (reverse) {
            return static_cast<int>(start + static_cast<Pos>(sequence.size()) - genomePosition);
        }
        return static_cast<int>(genomePosition - start);
    }

    /**
     * The breakpoint where the contig leaves the window.
     *
     * :param alignment: Alignment coordinates and score to inspect or refine.
     * :type alignment: const Alignment&
     *
     * :returns: The breakpoint where the contig leaves the window.
     * :rtype: Breakend
     */
    Breakend exitCut(const Alignment& alignment) const {
        Breakend cut;
        cut.chromId = chromId;
        cut.position = toGenome(alignment.refEnd);
        if (reverse) {
            cut.side = '-';
        } else {
            cut.side = '+';
        }
        return cut;
    }

    /**
     * The breakpoint where the contig enters the window.
     *
     * :param alignment: Alignment coordinates and score to inspect or refine.
     * :type alignment: const Alignment&
     *
     * :returns: The breakpoint where the contig enters the window.
     * :rtype: Breakend
     */
    Breakend entryCut(const Alignment& alignment) const {
        Breakend cut;
        cut.chromId = chromId;
        cut.position = toGenome(alignment.refStart);
        if (reverse) {
            cut.side = '+';
        } else {
            cut.side = '-';
        }
        return cut;
    }

    /**
     * Other Strand for the current analysis inputs.
     *
     * :returns: Other Strand for the current analysis inputs.
     * :rtype: Window
     */
    Window otherStrand() const {
        Window other = *this;
        other.sequence = reverseComplement(sequence);
        other.reverse = !reverse;
        return other;
    }
};

/**
 * Fetch Window for the current analysis inputs.
 *
 * :param cut: Breakpoint side, including chromosome, interbase coordinate and orientation.
 * :type cut: const Breakend&
 * :param reverse: Use the reverse-complement orientation of the reference window.
 * :type reverse: bool
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: Fetch Window for the current analysis inputs.
 * :rtype: Window
 */
Window fetchWindow(
    const Breakend& cut,
    bool reverse,
    const Scan& scan,
    const Config& config,
    const Reference& reference) {

    Pos chromLength = scan.chromLengths[cut.chromId];
    Pos start = std::max<Pos>(0, cut.position - config.assemblyWindow);
    Pos end = std::min<Pos>(chromLength, cut.position + config.assemblyWindow);

    Window window;
    window.chromId = cut.chromId;
    window.start = start;
    window.reverse = reverse;
    window.sequence = reference.fetch(scan.chroms[cut.chromId], start, end);
    if (reverse) {
        window.sequence = reverseComplement(window.sequence);
    }
    return window;
}

/**
 * Window of the first breakpoint: the contig reads it before the junction.
 *
 * :param cut: Breakpoint side, including chromosome, interbase coordinate and orientation.
 * :type cut: const Breakend&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: Window of the first breakpoint: the contig reads it before the junction.
 * :rtype: Window
 */
Window firstWindow(
    const Breakend& cut, const Scan& scan, const Config& config, const Reference& reference) {
    bool reverse = cut.side == '-';
    return fetchWindow(cut, reverse, scan, config, reference);
}

/**
 * Window of the second breakpoint: the contig reads it after the junction.
 *
 * :param cut: Breakpoint side, including chromosome, interbase coordinate and orientation.
 * :type cut: const Breakend&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: Window of the second breakpoint: the contig reads it after the junction.
 * :rtype: Window
 */
Window secondWindow(
    const Breakend& cut, const Scan& scan, const Config& config, const Reference& reference) {
    bool reverse = cut.side == '+';
    return fetchWindow(cut, reverse, scan, config, reference);
}

// ---------------------------------------------------------------------------
// What to test
// ---------------------------------------------------------------------------

/** The cuts of a junction, and the cut of another junction next to it, if any. */
struct Hypothesis {
    Breakend first;
    Breakend second;
    Breakend previous;   // the contig comes from here, or unknown
    Breakend next;       // the contig goes to here, or unknown
};

/**
 * Add a breakpoint, unless it is unknown or it is near one that is already there.
 *
 * :param cut: Breakpoint side, including chromosome, interbase coordinate and orientation.
 * :type cut: const Breakend&
 * :param maxDistance: Largest permitted genomic distance between matched breakpoints.
 * :type maxDistance: Pos
 * :param neighbours: Neighbours supplied to this operation.
 * :type neighbours: std::vector<Breakend>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addNeighbour(const Breakend& cut, Pos maxDistance, std::vector<Breakend>& neighbours) {
    if (!cut.isKnown() || neighbours.size() >= MAX_NEIGHBOURS) {
        return;
    }
    for (const Breakend& known : neighbours) {
        if (areNear(cut, known, maxDistance)) {
            return;
        }
    }
    neighbours.push_back(cut);
}

/**
 * Add the hypotheses with two jumps, from the other junctions of the reads.
 *
 * :param original: Original Hypothesis value compared, combined or updated by this
 *     operation.
 * :type original: const Hypothesis&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param hypotheses: Candidate breakpoint traversals accumulated for remapping.
 * :type hypotheses: std::vector<Hypothesis>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addTwoJumpHypotheses(
    const Hypothesis& original,
    const Candidate& candidate,
    const Scan& scan,
    const Config& config,
    std::vector<Hypothesis>& hypotheses) {

    std::vector<Breakend> previousCuts;
    std::vector<Breakend> nextCuts;
    for (size_t evidenceIndex : candidate.evidence) {
        const Evidence& evidence = scan.evidence[evidenceIndex];
        addNeighbour(evidence.previous, config.clusterWindow, previousCuts);
        addNeighbour(evidence.next, config.clusterWindow, nextCuts);
    }

    for (const Breakend& cut : previousCuts) {
        Hypothesis hypothesis = original;
        hypothesis.previous = cut;
        hypotheses.push_back(hypothesis);
    }
    for (const Breakend& cut : nextCuts) {
        Hypothesis hypothesis = original;
        hypothesis.next = cut;
        hypotheses.push_back(hypothesis);
    }
}

/**
 * Make Hypotheses for the current analysis inputs.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: Make Hypotheses for the current analysis inputs.
 * :rtype: std::vector<Hypothesis>
 */
std::vector<Hypothesis> makeHypotheses(
    const Candidate& candidate, const Scan& scan, const Config& config) {
    Hypothesis original;
    original.first = candidate.first;
    original.second = candidate.second;

    std::vector<Hypothesis> hypotheses;
    if (!candidate.isOrphan) {
        hypotheses.push_back(original);
        addTwoJumpHypotheses(original, candidate, scan, config, hypotheses);
        return hypotheses;
    }

    // The partner of a clip is not known. Look for it around the clip, first
    // as a deletion or a duplication, and then with the other orientations.
    original.second = original.first;
    if (original.first.side == '+') {
        original.second.side = '-';
    } else {
        original.second.side = '+';
    }
    hypotheses.push_back(original);

    const char sides[2] = {'+', '-'};
    for (char firstSide : sides) {
        for (char secondSide : sides) {
            bool isOriginal = firstSide == original.first.side
                           && secondSide == original.second.side;
            if (isOriginal) {
                continue;
            }
            Hypothesis other = original;
            other.first.side = firstSide;
            other.second.side = secondSide;
            hypotheses.push_back(other);
        }
    }
    return hypotheses;
}

/**
 * Add Query for the current analysis inputs.
 *
 * :param query: Read or contig sequence to align against the reference windows.
 * :type query: const std::string&
 * :param queries: Junction-spanning query sequences accumulated for focal remapping.
 * :type queries: std::vector<std::string>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addQuery(const std::string& query, std::vector<std::string>& queries) {
    bool isNew = std::find(queries.begin(), queries.end(), query) == queries.end();
    if (isNew) {
        queries.push_back(query);
    }
}

/**
 * Add the part of the contig around a junction that a read places in it.
 *
 * :param contig: Locally assembled sequence spanning the candidate junction.
 * :type contig: const std::string&
 * :param read: Read sequence or alignment evidence being evaluated.
 * :type read: const std::string&
 * :param junctionStart: First query boundary of the remapped junction.
 * :type junctionStart: int
 * :param junctionEnd: Second query boundary of the remapped junction.
 * :type junctionEnd: int
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param queries: Junction-spanning query sequences accumulated for focal remapping.
 * :type queries: std::vector<std::string>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addJunctionParts(
    const std::string& contig,
    const std::string& read,
    int junctionStart,
    int junctionEnd,
    const Config& config,
    std::vector<std::string>& queries) {

    int context = std::max(MIN_QUERY_CONTEXT, 2 * config.minAnchor);
    int contigLength = static_cast<int>(contig.size());

    size_t found = contig.find(read);
    while (found != std::string::npos) {
        int readStart = static_cast<int>(found);
        int begin = std::max(0, readStart + junctionStart - context);
        int end = std::min(contigLength, readStart + junctionEnd + context);
        if (end - begin >= 2 * config.minAnchor) {
            addQuery(contig.substr(begin, end - begin), queries);
        }
        found = contig.find(read, found + 1);
    }
}

/**
 * The sequences to align: the whole contig, and its parts around the junctions
 * seen in the reads. A long contig can have more than one rearrangement, and
 * only its parts can be explained with one jump.
 *
 * :param contig: Locally assembled sequence spanning the candidate junction.
 * :type contig: const std::string&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: The sequences to align: the whole contig, and its parts around the junctions
 *     seen in the reads. A long contig can have more than one rearrangement, and only its
 *     parts can be explained with one jump.
 * :rtype: std::vector<std::string>
 */
std::vector<std::string> makeQueries(
    const std::string& contig,
    const Candidate& candidate,
    const Scan& scan,
    const Config& config) {

    std::vector<std::string> queries;
    queries.push_back(contig);

    for (size_t evidenceIndex : candidate.evidence) {
        const Evidence& evidence = scan.evidence[evidenceIndex];
        bool hasJunction = evidence.kind == EvidenceKind::Split
                        || evidence.kind == EvidenceKind::Indel;
        if (!hasJunction || evidence.queryLeft < 0 || evidence.queryRight < 0) {
            continue;
        }

        int start = std::min(evidence.queryLeft, evidence.queryRight);
        int end = std::max(evidence.queryLeft, evidence.queryRight);
        addJunctionParts(contig, evidence.sequence, start, end, config, queries);

        int length = static_cast<int>(evidence.sequence.size());
        std::string otherStrand = reverseComplement(evidence.sequence);
        addJunctionParts(contig, otherStrand, length - end, length - start, config, queries);
    }
    return queries;
}

/**
 * How far the breakpoints can move from where the reads place them. An insertion can be
 * a tandem duplication, so its breakpoints can also move by the inserted length.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: How far the breakpoints can move from where the reads place them. An insertion
 *     can be a tandem duplication, so its breakpoints can also move by the inserted
 *     length.
 * :rtype: Pos
 */
Pos maxCutMovement(const Candidate& candidate, const Scan& scan, const Config& config) {
    bool isPrecise = false;
    int longestInsertion = 0;
    for (size_t evidenceIndex : candidate.evidence) {
        const Evidence& evidence = scan.evidence[evidenceIndex];
        if (evidence.hasPartner() && evidence.kind != EvidenceKind::Pair) {
            isPrecise = true;
        }
        if (evidence.isInsertion()) {
            longestInsertion = std::max(longestInsertion, evidence.insertedLength());
        }
    }
    if (isPrecise) {
        return config.clusterWindow + longestInsertion;
    }
    // Pairs are less precise
    return std::min<Pos>(config.assemblyWindow, scan.maxFragment);
}

// ---------------------------------------------------------------------------
// A junction in a contig
// ---------------------------------------------------------------------------

/** A way to explain a contig with a jump between two windows. */
struct Bridge {
    int score = 0;
    Breakend first;
    Breakend second;
    Alignment left;
    Alignment right;
    Window leftWindow;
    Window rightWindow;
    std::string sequence;
    std::string inserted;
};

// ---------------------------------------------------------------------------
// Microhomology
// ---------------------------------------------------------------------------

/** Bases that are the same at both cuts, so the junction can be at any of them. */
struct Homology {
    int backward = 0;
    int forward = 0;
    std::string sequence;
};

/**
 * Find Homology for the current analysis inputs.
 *
 * :param bridge: Proposed multi-piece contig alignment across a structural-variant
 *     junction.
 * :type bridge: const Bridge&
 *
 * :returns: Find Homology for the current analysis inputs.
 * :rtype: Homology
 */
Homology findHomology(const Bridge& bridge) {
    Homology homology;
    if (!bridge.inserted.empty()) {
        return homology;   // inserted bases fix the position of the junction
    }

    const std::string& left = bridge.leftWindow.sequence;
    const std::string& right = bridge.rightWindow.sequence;
    int leftCut = bridge.left.refEnd;
    int rightCut = bridge.right.refStart;
    int leftLength = static_cast<int>(left.size());
    int rightLength = static_cast<int>(right.size());

    while (homology.backward < MAX_HOMOLOGY) {
        int leftPosition = leftCut - homology.backward - 1;
        int rightPosition = rightCut - homology.backward - 1;
        if (leftPosition < 0 || rightPosition < 0) {
            break;
        }
        if (left[leftPosition] == 'N' || left[leftPosition] != right[rightPosition]) {
            break;
        }
        ++homology.backward;
    }

    while (homology.forward < MAX_HOMOLOGY) {
        int leftPosition = leftCut + homology.forward;
        int rightPosition = rightCut + homology.forward;
        if (leftPosition >= leftLength || rightPosition >= rightLength) {
            break;
        }
        if (left[leftPosition] == 'N' || left[leftPosition] != right[rightPosition]) {
            break;
        }
        ++homology.forward;
    }

    int start = rightCut - homology.backward;
    homology.sequence = right.substr(start, homology.backward + homology.forward);
    return homology;
}

// ---------------------------------------------------------------------------
// Search of the best junction
// ---------------------------------------------------------------------------

/** The best bridge so far. */
struct BridgeSearch {
    bool found = false;
    Bridge best;

    /** A bridge was not better than an alignment without a jump. */
    bool looksLikeReference = false;

    /** The best bridge comes from the windows of a chain. */
    bool fromChain = false;
};

/**
 * The k-mers of the first and the last window of a path. A bridge needs an
 * anchor in each of them, and a query without an exact k-mer of one of them
 * cannot have that anchor.
 *
 * Why 13 bases: an anchor has at least 30 aligned bases (with the
 * microhomology, which matches exactly) and 75% of its perfect score. A match
 * gives 2 and needs 1.5, a mismatch costs 8 and needs 1.5 too, so each
 * mismatch needs 19 matches (a gap costs more). With M matches there are at
 * most M / 19 errors, and the longest exact run has at least M / (M / 19 + 1)
 * bases: 15 or more for 29 to 37 matches, 13 for 38 or 39, and more beyond.
 */
struct AnchorSeeds {
    bool enabled = false;
    std::unordered_set<uint32_t> first;
    std::unordered_set<uint32_t> last;
};

/** The windows of a hypothesis, in the order in which the contig reads them. */
struct Path {
    std::vector<Window> windows;

    /** The candidate is the jump between this window and the next one. */
    size_t jumpIndex = 0;
};

/**
 * Make Path for the current analysis inputs.
 *
 * :param hypothesis: Proposed ordered breakpoint traversal to evaluate by focal remapping.
 * :type hypothesis: const Hypothesis&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: Make Path for the current analysis inputs.
 * :rtype: Path
 */
Path makePath(
    const Hypothesis& hypothesis,
    const Scan& scan,
    const Config& config,
    const Reference& reference) {

    Path path;
    if (hypothesis.previous.isKnown()) {
        path.windows.push_back(firstWindow(hypothesis.previous, scan, config, reference));
        path.jumpIndex = 1;
    }
    path.windows.push_back(firstWindow(hypothesis.first, scan, config, reference));
    path.windows.push_back(secondWindow(hypothesis.second, scan, config, reference));
    if (hypothesis.next.isKnown()) {
        path.windows.push_back(secondWindow(hypothesis.next, scan, config, reference));
    }
    return path;
}

/**
 * Prepare the windows for the alignment. A linked candidate must keep its breakpoints,
 * so its jump can only leave and enter near them.
 *
 * :param path: Reference traversal or filesystem path, as indicated by its type.
 * :type path: const Path&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param maxMovement: Largest allowed displacement from the evidence breakpoint estimate.
 * :type maxMovement: Pos
 *
 * :returns: Prepare the windows for the alignment. A linked candidate must keep its
 *     breakpoints, so its jump can only leave and enter near them.
 * :rtype: std::vector<JumpWindow>
 */
std::vector<JumpWindow> makeJumpWindows(
    const Path& path, const Candidate& candidate, Pos maxMovement) {

    std::vector<JumpWindow> jumpWindows;
    for (const Window& window : path.windows) {
        JumpWindow jumpWindow;
        jumpWindow.sequence = window.sequence;
        jumpWindow.allowAllPositions();
        jumpWindows.push_back(jumpWindow);
    }
    if (candidate.isOrphan) {
        return jumpWindows;
    }

    int movement = static_cast<int>(maxMovement);
    size_t left = path.jumpIndex;
    size_t right = path.jumpIndex + 1;

    int exitPosition = path.windows[left].toWindow(candidate.first.position);
    jumpWindows[left].minExit = exitPosition - movement;
    jumpWindows[left].maxExit = exitPosition + movement;

    int entryPosition = path.windows[right].toWindow(candidate.second.position);
    jumpWindows[right].minEntry = entryPosition - movement;
    jumpWindows[right].maxEntry = entryPosition + movement;
    return jumpWindows;
}

/**
 * True if the pieces are long enough and have few errors. The pieces at the ends
 * are anchors, and a piece between two jumps can be shorter. The bases of a
 * microhomology fit both sides of the junction, so they count for both.
 *
 * :param pieces: Pieces supplied to this operation.
 * :type pieces: const std::vector<Alignment>&
 * :param jumpIndex: Jump Index supplied to this operation.
 * :type jumpIndex: size_t
 * :param homology: Homology supplied to this operation.
 * :type homology: const Homology&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool areGoodPieces(
    const std::vector<Alignment>& pieces,
    size_t jumpIndex,
    const Homology& homology,
    const Config& config) {

    for (size_t i = 0; i < pieces.size(); ++i) {
        int length = std::min(pieces[i].queryLength(), pieces[i].refLength());
        if (i == jumpIndex) {
            length += homology.forward;
        }
        if (i == jumpIndex + 1) {
            length += homology.backward;
        }

        bool isAnchor = i == 0 || i + 1 == pieces.size();
        int minLength = MIN_MIDDLE_PIECE;
        if (isAnchor) {
            minLength = config.minAnchor;
        }
        if (length < minLength || !pieces[i].hasGoodScore()) {
            return false;
        }
    }
    return true;
}

/**
 * True if few bases are left out at both ends of the query.
 *
 * :param pieces: Pieces supplied to this operation.
 * :type pieces: const std::vector<Alignment>&
 * :param query: Read or contig sequence to align against the reference windows.
 * :type query: const std::string&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool coversQuery(const std::vector<Alignment>& pieces, const std::string& query) {
    int queryLength = static_cast<int>(query.size());
    int maxLooseEnd = std::max(MAX_LOOSE_END, queryLength / 10);
    int looseStart = pieces.front().queryStart;
    int looseEnd = queryLength - pieces.back().queryEnd;
    return looseStart <= maxLooseEnd && looseEnd <= maxLooseEnd;
}

/**
 * Best score of the query without a jump: one window, in either strand.
 *
 * :param query: Read or contig sequence to align against the reference windows.
 * :type query: const std::string&
 * :param windows: Reference windows allowed in the local alignment search.
 * :type windows: const std::vector<Window>&
 *
 * :returns: Best score of the query without a jump: one window, in either strand.
 * :rtype: int
 */
int bestScoreWithoutJump(const std::string& query, const std::vector<Window>& windows) {
    int best = 0;
    for (const Window& window : windows) {
        int score = localAlignmentScore(query, window.sequence);
        int otherStrandScore = localAlignmentScore(query, window.otherStrand().sequence);
        best = std::max(best, score);
        best = std::max(best, otherStrandScore);
    }
    return best;
}

/**
 * Size of the larger allele of an event inside a chromosome.
 *
 * :param bridge: Proposed multi-piece contig alignment across a structural-variant
 *     junction.
 * :type bridge: const Bridge&
 *
 * :returns: Size of the larger allele of an event inside a chromosome.
 * :rtype: Pos
 */
Pos eventSize(const Bridge& bridge) {
    Pos distance = std::llabs(bridge.first.position - bridge.second.position);
    Pos inserted = static_cast<Pos>(bridge.inserted.size());
    return std::max(inserted, distance);
}

/**
 * Test whether In One Chromosome holds for the supplied data.
 *
 * :param bridge: Proposed multi-piece contig alignment across a structural-variant
 *     junction.
 * :type bridge: const Bridge&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isInOneChromosome(const Bridge& bridge) {
    return bridge.first.chromId == bridge.second.chromId;
}

/**
 * True if the jump goes almost to the same place.
 *
 * :param bridge: Proposed multi-piece contig alignment across a structural-variant
 *     junction.
 * :type bridge: const Bridge&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isTinyJump(const Bridge& bridge) {
    return isInOneChromosome(bridge) && eventSize(bridge) < TINY_JUMP;
}

/**
 * True if the size of the event is inside the limits.
 *
 * :param bridge: Proposed multi-piece contig alignment across a structural-variant
 *     junction.
 * :type bridge: const Bridge&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool hasAllowedSize(const Bridge& bridge, const Config& config) {
    if (!isInOneChromosome(bridge)) {
        return true;
    }
    Pos size = eventSize(bridge);
    return size >= config.minSize && size <= config.maxSize;
}

/**
 * True if the breakpoints are too near for a deletion, so the reads show an insertion.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isInsertionCandidate(const Candidate& candidate, const Config& config) {
    bool hasDeletionSides = candidate.first.chromId == candidate.second.chromId
                         && candidate.first.side == '+'
                         && candidate.second.side == '-';
    Pos distance = candidate.second.position - candidate.first.position;
    return hasDeletionSides && distance < config.minSize;
}

/**
 * True if the sides of the junction are those of the candidate.
 *
 * A small tandem duplication is aligned as an insertion in the reads. Its second
 * copy is the same sequence at a swapped position, so the contig jumps back::
 *
 *     reference       --A--[=== D ===]--B--
 *     duplication     --A--[=== D ===][=== D ===]--B--
 *                                    ^ jump from the end of D to its start
 *
 * :param bridge: Proposed multi-piece contig alignment across a structural-variant
 *     junction.
 * :type bridge: const Bridge&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool hasAllowedSides(const Bridge& bridge, const Candidate& candidate, const Config& config) {
    Breakend lower = bridge.first;
    Breakend upper = bridge.second;
    if (upper < lower) {
        std::swap(lower, upper);
    }
    if (lower.side == candidate.first.side && upper.side == candidate.second.side) {
        return true;
    }
    bool isDuplication = lower.side == '-' && upper.side == '+';
    return isDuplication && isInsertionCandidate(candidate, config);
}

/**
 * Make Bridge for the current analysis inputs.
 *
 * :param query: Read or contig sequence to align against the reference windows.
 * :type query: const std::string&
 * :param path: Reference traversal or filesystem path, as indicated by its type.
 * :type path: const Path&
 * :param alignment: Alignment coordinates and score to inspect or refine.
 * :type alignment: const JumpAlignment&
 *
 * :returns: Make Bridge for the current analysis inputs.
 * :rtype: Bridge
 */
Bridge makeBridge(const std::string& query, const Path& path, const JumpAlignment& alignment) {
    Bridge bridge;
    bridge.score = alignment.score;
    bridge.sequence = query;
    bridge.left = alignment.pieces[path.jumpIndex];
    bridge.right = alignment.pieces[path.jumpIndex + 1];
    bridge.leftWindow = path.windows[path.jumpIndex];
    bridge.rightWindow = path.windows[path.jumpIndex + 1];
    bridge.first = bridge.leftWindow.exitCut(bridge.left);
    bridge.second = bridge.rightWindow.entryCut(bridge.right);

    int insertedLength = bridge.right.queryStart - bridge.left.queryEnd;
    bridge.inserted = query.substr(bridge.left.queryEnd, insertedLength);
    return bridge;
}

/**
 * The k-mers of a window, in the strand in which the contig reads it.
 *
 * :param sequence: Window sequence.
 * :type sequence: const std::string&
 *
 * :returns: The codes of its k-mers of SEED_LENGTH bases.
 * :rtype: std::unordered_set<uint32_t>
 */
std::unordered_set<uint32_t> windowKmers(const std::string& sequence) {
    std::unordered_set<uint32_t> kmers;
    if (sequence.size() < static_cast<size_t>(SEED_LENGTH)) {
        return kmers;
    }
    size_t lastStart = sequence.size() - SEED_LENGTH;
    for (size_t start = 0; start <= lastStart; ++start) {
        uint32_t code = 0;
        if (kmerCode(sequence, start, SEED_LENGTH, code)) {
            kmers.insert(code);
        }
    }
    return kmers;
}

/**
 * The seeds of the anchors of a path: the k-mers of its first and last windows.
 *
 * :param jumpWindows: Windows of the path, in the order the contig reads them.
 * :type jumpWindows: const std::vector<JumpWindow>&
 * :param config: Caller settings; seeds are only valid from --min-anchor 30.
 * :type config: const Config&
 *
 * :returns: The seeds, or disabled seeds (every query passes).
 * :rtype: AnchorSeeds
 */
AnchorSeeds makeAnchorSeeds(const std::vector<JumpWindow>& jumpWindows, const Config& config) {
    AnchorSeeds seeds;
    if (config.minAnchor < MIN_ANCHOR_FOR_SEEDS) {
        return seeds;
    }
    if (jumpWindows.empty()) {
        return seeds;
    }
    seeds.enabled = true;
    seeds.first = windowKmers(jumpWindows.front().sequence);
    seeds.last = windowKmers(jumpWindows.back().sequence);
    return seeds;
}

/**
 * True if the query has a k-mer of the set.
 *
 * :param query: Contig or part of it.
 * :type query: const std::string&
 * :param kmers: K-mer codes of a window.
 * :type kmers: const std::unordered_set<uint32_t>&
 *
 * :returns: True when a k-mer of the query is in the set.
 * :rtype: bool
 */
bool hasSeed(const std::string& query, const std::unordered_set<uint32_t>& kmers) {
    if (query.size() < static_cast<size_t>(SEED_LENGTH)) {
        return false;
    }
    size_t lastStart = query.size() - SEED_LENGTH;
    for (size_t start = 0; start <= lastStart; ++start) {
        uint32_t code = 0;
        if (!kmerCode(query, start, SEED_LENGTH, code)) {
            continue;
        }
        if (kmers.count(code) > 0) {
            return true;
        }
    }
    return false;
}

/**
 * False if the query cannot have an anchor in the first or the last window.
 *
 * :param query: Contig or part of it, in the orientation being tested.
 * :type query: const std::string&
 * :param seeds: Seeds of the path.
 * :type seeds: const AnchorSeeds&
 *
 * :returns: True when both anchors are possible, or the seeds are disabled.
 * :rtype: bool
 */
bool canHaveAnchors(const std::string& query, const AnchorSeeds& seeds) {
    if (!seeds.enabled) {
        return true;
    }
    if (!hasSeed(query, seeds.first)) {
        return false;
    }
    if (!hasSeed(query, seeds.last)) {
        return false;
    }
    return true;
}

/**
 * Try to explain a query with the windows of a path. Keep it if it is the best.
 *
 * :param query: Read or contig sequence to align against the reference windows.
 * :type query: const std::string&
 * :param path: Reference traversal or filesystem path, as indicated by its type.
 * :type path: const Path&
 * :param jumpWindows: Reference windows and admissible jump entry/exit positions.
 * :type jumpWindows: const std::vector<JumpWindow>&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param seeds: Seeds of the anchors of the path.
 * :type seeds: const AnchorSeeds&
 * :param isChainPath: The path has the windows of the chain of the query.
 * :type isChainPath: bool
 * :param search: Mutable best-alignment and uniqueness results for the current search.
 * :type search: BridgeSearch&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void searchBridge(
    const std::string& query,
    const Path& path,
    const std::vector<JumpWindow>& jumpWindows,
    const Candidate& candidate,
    const Config& config,
    const AnchorSeeds& seeds,
    bool isChainPath,
    BridgeSearch& search) {

    // A query without the anchors cannot be the bridge. It is only skipped
    // when a bridge was found or the contig looks like the reference, because
    // an alignment without good anchors can still mark the contig as
    // reference-like (a tiny jump), and that must not change.
    if (search.found || search.looksLikeReference) {
        if (!canHaveAnchors(query, seeds)) {
            return;
        }
    }
    if (search.found) {
        // A tied or lower score cannot replace the accepted bridge. The
        // score-only search retains any orientation that could improve it.
        if (!jumpAlignmentCanBeat(query, jumpWindows, search.best.score)) {
            return;
        }
    }
    JumpAlignment alignment = alignWithJumps(query, jumpWindows);
    if (!alignment.found) {
        return;
    }
    Bridge bridge = makeBridge(query, path, alignment);
    if (isTinyJump(bridge)) {
        // Unless this becomes the event, the contig is like the reference
        search.looksLikeReference = true;
    }
    if (!hasAllowedSize(bridge, config)) {
        return;
    }
    Homology homology = findHomology(bridge);
    if (!areGoodPieces(alignment.pieces, path.jumpIndex, homology, config)) {
        return;
    }
    if (!coversQuery(alignment.pieces, query)) {
        return;
    }
    if (search.found && alignment.score <= search.best.score) {
        return;
    }
    if (!candidate.isOrphan && !hasAllowedSides(bridge, candidate, config)) {
        return;
    }
    if (bridge.score < bestScoreWithoutJump(query, path.windows) + MIN_ADVANTAGE) {
        search.looksLikeReference = true;
        return;
    }
    search.found = true;
    search.best = bridge;
    search.fromChain = isChainPath;
}

// ---------------------------------------------------------------------------
// Paths made of the chain of a contig (--remapper chain)
// ---------------------------------------------------------------------------

/** A contig, in the orientation that reads the windows of its chain, and the windows. */
struct ChainPath {
    std::string query;
    Path path;
    std::vector<JumpWindow> jumpWindows;
};

/** A genome interval, to merge the windows of several breakpoints. */
struct RegionBounds {
    int chromId = UNKNOWN;
    Pos start = 0;
    Pos end = 0;
};

/**
 * Genome order of region bounds.
 *
 * :param first: First interval.
 * :type first: const RegionBounds&
 * :param second: Second interval.
 * :type second: const RegionBounds&
 *
 * :returns: True if ``first`` starts before ``second``.
 * :rtype: bool
 */
bool startsBefore(const RegionBounds& first, const RegionBounds& second) {
    if (first.chromId != second.chromId) {
        return first.chromId < second.chromId;
    }
    if (first.start != second.start) {
        return first.start < second.start;
    }
    return first.end < second.end;
}

/**
 * Add the window of a breakpoint, if it is known.
 *
 * :param cut: Breakpoint of a hypothesis.
 * :type cut: const Breakend&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param bounds: Windows found so far; the new one is added.
 * :type bounds: std::vector<RegionBounds>&
 *
 * :returns: No return value; the window is added to ``bounds``.
 * :rtype: void
 */
void addRegionBounds(
    const Breakend& cut, const Scan& scan, const Config& config,
    std::vector<RegionBounds>& bounds) {

    if (!cut.isKnown()) {
        return;
    }
    Pos chromLength = scan.chromLengths[cut.chromId];
    RegionBounds window;
    window.chromId = cut.chromId;
    window.start = std::max<Pos>(0, cut.position - config.assemblyWindow);
    window.end = std::min<Pos>(chromLength, cut.position + config.assemblyWindow);
    bounds.push_back(window);
}

/**
 * The reference that the chains are made of: the windows of every breakpoint
 * of the hypotheses, the same as the alignment uses, with overlapping windows
 * merged so that a contig base matches each genome position only once.
 *
 * :param hypotheses: Breakpoint traversals tested for the candidate.
 * :type hypotheses: const std::vector<Hypothesis>&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: Forward-strand regions in genome order.
 * :rtype: std::vector<ChainRegion>
 */
std::vector<ChainRegion> makeChainRegions(
    const std::vector<Hypothesis>& hypotheses,
    const Scan& scan,
    const Config& config,
    const Reference& reference) {

    std::vector<RegionBounds> bounds;
    for (const Hypothesis& hypothesis : hypotheses) {
        addRegionBounds(hypothesis.first, scan, config, bounds);
        addRegionBounds(hypothesis.second, scan, config, bounds);
        addRegionBounds(hypothesis.previous, scan, config, bounds);
        addRegionBounds(hypothesis.next, scan, config, bounds);
    }
    std::sort(bounds.begin(), bounds.end(), startsBefore);

    std::vector<RegionBounds> merged;
    for (const RegionBounds& window : bounds) {
        if (merged.empty()) {
            merged.push_back(window);
            continue;
        }
        RegionBounds& last = merged.back();
        if (window.chromId != last.chromId) {
            merged.push_back(window);
            continue;
        }
        if (window.start > last.end) {
            merged.push_back(window);
            continue;
        }
        last.end = std::max(last.end, window.end);
    }

    std::vector<ChainRegion> regions;
    for (const RegionBounds& window : merged) {
        ChainRegion region;
        region.chromId = window.chromId;
        region.start = window.start;
        region.sequence = reference.fetch(scan.chroms[window.chromId], window.start, window.end);
        regions.push_back(region);
    }
    return regions;
}

/**
 * True if a breakpoint of a chain is a breakpoint of the candidate: same
 * chromosome and side, and near it.
 *
 * :param chainCut: Breakpoint where the contig leaves or enters a piece.
 * :type chainCut: const Breakend&
 * :param candidateCut: Breakpoint of the candidate.
 * :type candidateCut: const Breakend&
 * :param maxMovement: Largest allowed distance between both.
 * :type maxMovement: Pos
 *
 * :returns: True when both are the same breakpoint.
 * :rtype: bool
 */
bool isSameCut(const Breakend& chainCut, const Breakend& candidateCut, Pos maxMovement) {
    if (chainCut.chromId != candidateCut.chromId) {
        return false;
    }
    if (chainCut.side != candidateCut.side) {
        return false;
    }
    Pos distance = std::llabs(chainCut.position - candidateCut.position);
    if (distance > maxMovement) {
        return false;
    }
    return true;
}

/**
 * True if a junction of a chain can be the candidate, read from its first
 * breakpoint to its second one, as the windows of the hypotheses are. A clip
 * without a partner only fixes one side, and its position is precise.
 *
 * :param exit: Where the contig leaves the piece before the junction.
 * :type exit: const Breakend&
 * :param entry: Where the contig enters the piece after the junction.
 * :type entry: const Breakend&
 * :param candidate: Candidate junction.
 * :type candidate: const Candidate&
 * :param maxMovement: Largest allowed displacement from the evidence breakpoint estimate.
 * :type maxMovement: Pos
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: True when the junction fits the candidate.
 * :rtype: bool
 */
bool chainJunctionFits(
    const Breakend& exit,
    const Breakend& entry,
    const Candidate& candidate,
    Pos maxMovement,
    const Config& config) {

    if (candidate.isOrphan) {
        Pos clipMovement = config.clusterWindow;
        if (isSameCut(exit, candidate.first, clipMovement)) {
            return true;
        }
        if (isSameCut(entry, candidate.first, clipMovement)) {
            return true;
        }
        return false;
    }
    if (!isSameCut(exit, candidate.first, maxMovement)) {
        return false;
    }
    if (!isSameCut(entry, candidate.second, maxMovement)) {
        return false;
    }
    return true;
}

/**
 * The reference around a piece, in the strand in which the contig reads it.
 *
 * :param piece: Piece of a chain.
 * :type piece: const ChainPiece&
 * :param regions: Reference of the chains.
 * :type regions: const std::vector<ChainRegion>&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: The window of the piece.
 * :rtype: Window
 */
Window pieceWindow(
    const ChainPiece& piece,
    const std::vector<ChainRegion>& regions,
    const Scan& scan,
    const Reference& reference) {

    int chromId = regions[piece.region].chromId;
    Pos chromLength = scan.chromLengths[chromId];
    Pos start = std::max<Pos>(0, piece.genomeStart - PIECE_PADDING);
    Pos end = std::min<Pos>(chromLength, piece.genomeEnd + PIECE_PADDING);

    Window window;
    window.chromId = chromId;
    window.start = start;
    window.reverse = piece.reverse;
    window.sequence = reference.fetch(scan.chroms[chromId], start, end);
    if (piece.reverse) {
        window.sequence = reverseComplement(window.sequence);
    }
    return window;
}

/**
 * Add a path for each junction of the chain of a contig that can be the
 * candidate: one window per piece, in contig order, with the candidate as the
 * jump after that piece.
 *
 * :param query: Contig, in one orientation.
 * :type query: const std::string&
 * :param candidate: Candidate junction.
 * :type candidate: const Candidate&
 * :param regions: Reference of the chains.
 * :type regions: const std::vector<ChainRegion>&
 * :param maxMovement: Largest allowed displacement from the evidence breakpoint estimate.
 * :type maxMovement: Pos
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 * :param paths: Paths found so far; new ones are added.
 * :type paths: std::vector<ChainPath>&
 *
 * :returns: No return value; the paths are added to ``paths``.
 * :rtype: void
 */
void addChainPaths(
    const std::string& query,
    const Candidate& candidate,
    const std::vector<ChainRegion>& regions,
    Pos maxMovement,
    const Scan& scan,
    const Config& config,
    const Reference& reference,
    std::vector<ChainPath>& paths) {

    std::vector<ChainPiece> pieces = chainContig(query, regions);
    // With one junction or none, the windows of the hypotheses already hold the pieces
    if (pieces.size() < MIN_CHAIN_PIECES) {
        return;
    }

    for (size_t i = 0; i + 1 < pieces.size(); ++i) {
        Breakend exit = pieceExit(pieces[i], regions);
        Breakend entry = pieceEntry(pieces[i + 1], regions);
        if (!chainJunctionFits(exit, entry, candidate, maxMovement, config)) {
            continue;
        }

        ChainPath chainPath;
        chainPath.query = query;
        for (const ChainPiece& piece : pieces) {
            Window window = pieceWindow(piece, regions, scan, reference);
            chainPath.path.windows.push_back(window);
        }
        chainPath.path.jumpIndex = i;
        chainPath.jumpWindows = makeJumpWindows(chainPath.path, candidate, maxMovement);
        paths.push_back(chainPath);
    }
}

/**
 * The paths made of the chains of the contigs (--remapper chain), or none.
 *
 * :param candidate: Candidate junction and its contigs.
 * :type candidate: const Candidate&
 * :param hypotheses: Breakpoint traversals tested for the candidate.
 * :type hypotheses: const std::vector<Hypothesis>&
 * :param maxMovement: Largest allowed displacement from the evidence breakpoint estimate.
 * :type maxMovement: Pos
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: The paths, in the order of the contigs.
 * :rtype: std::vector<ChainPath>
 */
std::vector<ChainPath> makeChainPaths(
    const Candidate& candidate,
    const std::vector<Hypothesis>& hypotheses,
    Pos maxMovement,
    const Scan& scan,
    const Config& config,
    const Reference& reference) {

    std::vector<ChainPath> paths;
    if (config.remapper != Remapper::Chain) {
        return paths;
    }

    std::vector<ChainRegion> regions = makeChainRegions(hypotheses, scan, config, reference);
    for (const Contig& contig : candidate.contigs) {
        addChainPaths(contig.sequence, candidate, regions, maxMovement, scan, config, reference,
                      paths);
        // A linked candidate must be read from its first breakpoint to its
        // second one, which can be the other strand of the contig
        if (!candidate.isOrphan) {
            std::string otherStrand = reverseComplement(contig.sequence);
            addChainPaths(otherStrand, candidate, regions, maxMovement, scan, config, reference,
                          paths);
        }
    }
    return paths;
}

/**
 * Find Best Bridge for the current analysis inputs.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: Find Best Bridge for the current analysis inputs.
 * :rtype: BridgeSearch
 */
BridgeSearch findBestBridge(
    const Candidate& candidate,
    const Scan& scan,
    const Config& config,
    const Reference& reference) {

    BridgeSearch search;
    Pos maxMovement = maxCutMovement(candidate, scan, config);
    std::vector<Hypothesis> hypotheses = makeHypotheses(candidate, scan, config);

    for (const Hypothesis& hypothesis : hypotheses) {
        Path path = makePath(hypothesis, scan, config, reference);
        std::vector<JumpWindow> jumpWindows = makeJumpWindows(path, candidate, maxMovement);
        AnchorSeeds seeds = makeAnchorSeeds(jumpWindows, config);

        for (const Contig& contig : candidate.contigs) {
            for (const std::string& query : makeQueries(contig.sequence, candidate, scan, config)) {
                searchBridge(query, path, jumpWindows, candidate, config, seeds, false, search);

                std::string otherStrand = reverseComplement(query);
                searchBridge(otherStrand, path, jumpWindows, candidate, config, seeds, false,
                             search);
            }
        }
    }

    // The whole contig through the windows of its chain. It runs last, so a
    // bridge of the hypotheses with the same score is kept.
    std::vector<ChainPath> chainPaths = makeChainPaths(
        candidate, hypotheses, maxMovement, scan, config, reference);
    for (const ChainPath& chainPath : chainPaths) {
        AnchorSeeds seeds = makeAnchorSeeds(chainPath.jumpWindows, config);
        searchBridge(chainPath.query, chainPath.path, chainPath.jumpWindows, candidate, config,
                     seeds, true, search);
    }
    return search;
}

// ---------------------------------------------------------------------------
// Other places where the anchors fit
// ---------------------------------------------------------------------------

/**
 * True if the anchor does not fit in another place of the windows, in either
 * strand. A place a few bases away counts as the same one.
 *
 * :param anchorSequence: Anchor Sequence supplied to this operation.
 * :type anchorSequence: const std::string&
 * :param anchor: Anchor supplied to this operation.
 * :type anchor: const Alignment&
 * :param anchorWindow: Anchor Window supplied to this operation.
 * :type anchorWindow: const Window&
 * :param windows: Reference windows allowed in the local alignment search.
 * :type windows: const std::vector<Window>&
 * :param homologyLength: Homology Length supplied to this operation.
 * :type homologyLength: int
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isAnchorUnique(
    const std::string& anchorSequence,
    const Alignment& anchor,
    const Window& anchorWindow,
    const std::vector<Window>& windows,
    int homologyLength) {

    Pos expectedStart = anchorWindow.toGenome(anchor.refStart);
    Pos expectedEnd = anchorWindow.toGenome(anchor.refEnd);
    Pos tolerance = std::max(SAME_PLACE_DISTANCE, homologyLength);
    int minLength = static_cast<int>(anchorSequence.size() * MIN_READ_COVERAGE);

    std::vector<Window> bothStrands;
    for (const Window& window : windows) {
        bothStrands.push_back(window);
        bothStrands.push_back(window.otherStrand());
    }

    for (const Window& window : bothStrands) {
        AlignmentProfile profile = alignLocal(anchorSequence, window.sequence);
        for (const Alignment& other : profile.atQueryEnd) {
            if (other.queryLength() < minLength) {
                continue;
            }
            if (other.score < anchor.score - SIMILAR_SCORE) {
                continue;
            }
            bool sameStrand = window.chromId == anchorWindow.chromId
                           && window.reverse == anchorWindow.reverse;
            // Where the first base of the anchor would be, if it is not aligned
            int refStart = other.refStart - other.queryStart;
            Pos startDistance = std::llabs(window.toGenome(refStart) - expectedStart);
            Pos endDistance = std::llabs(window.toGenome(other.refEnd) - expectedEnd);
            bool samePlace = sameStrand
                          && startDistance <= tolerance
                          && endDistance <= tolerance;
            if (!samePlace) {
                return false;
            }
        }
    }
    return true;
}

/**
 * Are Anchors Unique for the current analysis inputs.
 *
 * :param bridge: Proposed multi-piece contig alignment across a structural-variant
 *     junction.
 * :type bridge: const Bridge&
 * :param homology: Homology supplied to this operation.
 * :type homology: const Homology&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool areAnchorsUnique(const Bridge& bridge, const Homology& homology) {
    std::string leftSequence = bridge.sequence.substr(
        bridge.left.queryStart, bridge.left.queryLength());
    std::string rightSequence = bridge.sequence.substr(
        bridge.right.queryStart, bridge.right.queryLength());
    int homologyLength = static_cast<int>(homology.sequence.size());

    std::vector<Window> windows;
    windows.push_back(bridge.leftWindow);
    windows.push_back(bridge.rightWindow);

    if (!isAnchorUnique(leftSequence, bridge.left, bridge.leftWindow, windows, homologyLength)) {
        return false;
    }
    return isAnchorUnique(rightSequence, bridge.right, bridge.rightWindow, windows, homologyLength);
}

// ---------------------------------------------------------------------------
// Origin of the inserted bases
// ---------------------------------------------------------------------------

/**
 * The interval of the window that an alignment covers, as chrom:start-end:strand.
 *
 * :param window: Focal reference window and its genomic orientation.
 * :type window: const Window&
 * :param alignment: Alignment coordinates and score to inspect or refine.
 * :type alignment: const Alignment&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: The interval of the window that an alignment covers, as
 *     chrom:start-end:strand.
 * :rtype: std::string
 */
std::string describeInterval(
    const Window& window, const Alignment& alignment, const Scan& scan) {

    Pos oneEnd = window.toGenome(alignment.refStart);
    Pos otherEnd = window.toGenome(alignment.refEnd);
    std::string strand = "+";
    if (window.reverse) {
        strand = "-";
    }
    return scan.chroms[window.chromId] + ":"
         + std::to_string(std::min(oneEnd, otherEnd)) + "-"
         + std::to_string(std::max(oneEnd, otherEnd)) + ":" + strand;
}

/**
 * Look for the inserted bases in the windows, in either strand. They must be
 * there almost complete, and only in one place. Return an empty text if not.
 *
 * :param bridge: Proposed multi-piece contig alignment across a structural-variant
 *     junction.
 * :type bridge: const Bridge&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: Look for the inserted bases in the windows, in either strand. They must be
 *     there almost complete, and only in one place. Return an empty text if not.
 * :rtype: std::string
 */
std::string findTemplate(const Bridge& bridge, const Scan& scan) {
    int length = static_cast<int>(bridge.inserted.size());
    if (length < MIN_TEMPLATE) {
        return "";
    }

    std::vector<Window> windows;
    windows.push_back(bridge.leftWindow);
    windows.push_back(bridge.leftWindow.otherStrand());
    windows.push_back(bridge.rightWindow);
    windows.push_back(bridge.rightWindow.otherStrand());

    std::set<std::string> origins;   // the windows can overlap
    for (const Window& window : windows) {
        Alignment alignment = alignLocal(bridge.inserted, window.sequence).best;
        bool isComplete = alignment.queryLength() >= length * MIN_READ_COVERAGE;
        if (isComplete && alignment.hasGoodScore()) {
            origins.insert(describeInterval(window, alignment, scan));
        }
    }
    if (origins.size() != 1) {
        return "";
    }
    return *origins.begin();
}

// ---------------------------------------------------------------------------
// Write the result in the candidate
// ---------------------------------------------------------------------------

/**
 * Set Failure for the current analysis inputs.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param search: Mutable best-alignment and uniqueness results for the current search.
 * :type search: const BridgeSearch&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void setFailure(Candidate& candidate, const BridgeSearch& search, const Scan& scan) {
    if (candidate.contigs.empty()) {
        candidate.assemblyStatus = "NO_CONTIG";
    } else {
        candidate.assemblyStatus = "NO_BRIDGE";
    }

    bool onlyPairs = true;
    for (size_t evidenceIndex : candidate.evidence) {
        if (scan.evidence[evidenceIndex].kind != EvidenceKind::Pair) {
            onlyPairs = false;
        }
    }
    if (search.looksLikeReference && !onlyPairs) {
        candidate.filters.insert("LocalReference");
    }
}

/**
 * Copy Bridge for the current analysis inputs.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param bridge: Proposed multi-piece contig alignment across a structural-variant
 *     junction.
 * :type bridge: const Bridge&
 * :param homology: Homology supplied to this operation.
 * :type homology: const Homology&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void copyBridge(Candidate& candidate, const Bridge& bridge, const Homology& homology) {
    candidate.isPrecise = true;
    candidate.assemblyStatus = "REMAPPED";
    candidate.first = bridge.first;
    candidate.second = bridge.second;
    candidate.sequence = bridge.sequence;
    candidate.junctionLeft = bridge.left.queryEnd;
    candidate.junctionRight = bridge.right.queryStart;
    candidate.inserted = bridge.inserted;
    candidate.homology = homology.sequence;

    // A reverse window goes through the genome backwards
    if (bridge.leftWindow.reverse) {
        candidate.firstLow = -homology.forward;
        candidate.firstHigh = homology.backward;
    } else {
        candidate.firstLow = -homology.backward;
        candidate.firstHigh = homology.forward;
    }
    if (bridge.rightWindow.reverse) {
        candidate.secondLow = -homology.forward;
        candidate.secondHigh = homology.backward;
    } else {
        candidate.secondLow = -homology.backward;
        candidate.secondHigh = homology.forward;
    }
}

/**
 * Put the breakpoints in order. The sequences and positions must turn around too.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void sortCuts(Candidate& candidate) {
    bool inOrder = !(candidate.second < candidate.first);
    if (inOrder) {
        return;
    }
    std::swap(candidate.first, candidate.second);
    std::swap(candidate.firstLow, candidate.secondLow);
    std::swap(candidate.firstHigh, candidate.secondHigh);

    candidate.sequence = reverseComplement(candidate.sequence);
    candidate.inserted = reverseComplement(candidate.inserted);
    candidate.homology = reverseComplement(candidate.homology);

    int length = static_cast<int>(candidate.sequence.size());
    int oldLeft = candidate.junctionLeft;
    int oldRight = candidate.junctionRight;
    candidate.junctionLeft = length - oldRight;
    candidate.junctionRight = length - oldLeft;
}

/**
 * With microhomology there are several equivalent breakpoints. Use the leftmost one, so
 * that contigs from both ends of the event give the same result.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void moveToLeftmostCut(Candidate& candidate) {
    if (!candidate.inserted.empty() || candidate.homology.empty()) {
        return;
    }
    Pos shift = candidate.firstLow;
    Pos range = candidate.firstHigh - candidate.firstLow;
    bool sameSide = candidate.first.side == candidate.second.side;

    candidate.first.position += shift;
    candidate.firstLow = 0;
    candidate.firstHigh = range;

    // In an inversion, the second cut moves in the opposite direction
    if (sameSide) {
        candidate.second.position -= shift;
        candidate.secondLow = -range;
        candidate.secondHigh = 0;
    } else {
        candidate.second.position += shift;
        candidate.secondLow = 0;
        candidate.secondHigh = range;
    }

    int queryShift = static_cast<int>(shift);
    if (candidate.first.side == '-') {
        queryShift = -queryShift;
    }
    candidate.junctionLeft += queryShift;
    candidate.junctionRight += queryShift;
}

}  // namespace

/**
 * Align the contigs to the reference around both breakpoints, and look for one that
 * joins them. If there is one, set the exact breakpoints, the inserted bases and the
 * microhomology. If not, the candidate keeps its original breakpoints.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void remapCandidate(
    Candidate& candidate,
    const Scan& scan,
    const Config& config,
    const Reference& reference) {

    BridgeSearch search = findBestBridge(candidate, scan, config, reference);
    if (!search.found) {
        setFailure(candidate, search, scan);
        return;
    }

    Homology homology = findHomology(search.best);
    copyBridge(candidate, search.best, homology);
    if (search.fromChain) {
        candidate.assemblyStatus = CHAIN_STATUS;
    }
    sortCuts(candidate);
    candidate.type = junctionType(candidate.first, candidate.second, candidate.inserted.size());
    moveToLeftmostCut(candidate);

    candidate.templateOrigin = findTemplate(search.best, scan);

    if (!areAnchorsUnique(search.best, homology)) {
        candidate.filters.insert("AmbiguousAlignment");
    }
}

}  // namespace sv2
