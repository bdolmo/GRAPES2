#include "Assembly.h"
#include "Sequence.h"

#include "fml.h"

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <new>
#include <string>

/**
 * @file The default assembler (--assembler fermi), with the fermi-lite library.
 *
 * fermi-lite finds the overlaps between all the reads, makes a graph with them,
 * and returns the paths that do not branch ("unitigs"). These are the contigs.
 * Only those with at least one read of the SV evidence are used.
 */

namespace sv2 {
namespace {

/** The reads, in the format of fermi-lite. It frees their memory at the end. */
class FermiReads {
public:
    /**
     * Initialize Fermi Reads and retain the supplied inputs.
     *
     * :param reads: Recruited reads and their fragment identifiers used for local assembly or
     *     support.
     * :type reads: const std::vector<Read>&
     * :param config: Caller settings, input paths, evidence thresholds and resource limits.
     * :type config: const Config&
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: None
     */
    FermiReads(const std::vector<Read>& reads, const Config& config) {
        for (const Read& read : reads) {
            bool longerThanOverlap = read.sequence.size() > static_cast<size_t>(config.minOverlap);
            if (longerThanOverlap && canAssemble(read, config)) {
                add(read.sequence);
            }
        }
    }

    /**
     * Release the resources owned by this instance.
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: None
     */
    ~FermiReads() {
        for (fseq1_t& read : reads_) {
            std::free(read.seq);
            std::free(read.qual);
        }
    }

    // It owns memory, so it cannot be copied
    /**
     * Initialize Fermi Reads and retain the supplied inputs.
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: None
     */
    FermiReads(const FermiReads&) = delete;
    /**
     * Apply the comparison or ownership operation declared by this operator.
     *
     * :returns: Apply the comparison or ownership operation declared by this operator.
     * :rtype: FermiReads&
     */
    FermiReads& operator=(const FermiReads&) = delete;

    /**
     * Test whether the container has no entries.
     *
     * :returns: True when the condition described above holds; otherwise false.
     * :rtype: bool
     */
    bool empty() const {
        return reads_.empty();
    }

    /**
     * Return the number of stored entries.
     *
     * :returns: The number of stored entries.
     * :rtype: int
     */
    int size() const {
        return static_cast<int>(reads_.size());
    }

    /**
     * Return the borrowed buffer containing the stored entries.
     *
     * :returns: The borrowed buffer containing the stored entries.
     * :rtype: fseq1_t*
     */
    fseq1_t* data() {
        return reads_.data();
    }

private:
    /**
     * Add for the current analysis inputs.
     *
     * :param sequence: Nucleotide sequence in the orientation described by the operation.
     * :type sequence: const std::string&
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: void
     * :raises std::bad_alloc: If input validation, reference access or resource allocation
     *     fails as described above.
     */
    void add(const std::string& sequence) {
        // fermi-lite is written in C: it needs memory from malloc
        char* copy = static_cast<char*>(std::malloc(sequence.size() + 1));
        if (copy == nullptr) {
            throw std::bad_alloc();
        }
        std::memcpy(copy, sequence.c_str(), sequence.size() + 1);

        fseq1_t read;
        read.l_seq = static_cast<int32_t>(sequence.size());
        read.seq = copy;
        read.qual = nullptr;
        reads_.push_back(read);
    }

    std::vector<fseq1_t> reads_;
};

/**
 * Make Options for the current analysis inputs.
 *
 * :param reads: Recruited reads and their fragment identifiers used for local assembly or
 *     support.
 * :type reads: FermiReads&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: Make Options for the current analysis inputs.
 * :rtype: fml_opt_t
 */
fml_opt_t makeOptions(FermiReads& reads, const Config& config) {
    fml_opt_t options;
    fml_opt_init(&options);
    options.n_threads = 1;   // the candidates already run in parallel
    options.min_asm_ovlp = config.minOverlap;
    fml_opt_adjust(&options, reads.size(), reads.data());

    // Keep the branches with few reads. fermi-lite counts identical reads as one,
    // so it would remove a true SV with few reads. The contigs without evidence
    // of the SV are removed later.
    options.mag_opt.min_ensr = 1;
    options.mag_opt.min_insr = 0;
    return options;
}

/**
 * Copy the unitigs that are long enough, and free the memory of fermi-lite.
 *
 * :param unitigs: fermi-lite unitigs whose sequences and support are being collected.
 * :type unitigs: fml_utg_t*
 * :param count: Number of elements or records supplied to the operation.
 * :type count: int
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: Copy the unitigs that are long enough, and free the memory of fermi-lite.
 * :rtype: std::vector<std::string>
 */
std::vector<std::string> takeSequences(fml_utg_t* unitigs, int count, const Config& config) {
    size_t minLength = static_cast<size_t>(2 * config.minAnchor);
    size_t maxLength = static_cast<size_t>(config.maxContigLength);

    std::vector<std::string> sequences;
    for (int i = 0; i < count; ++i) {
        std::string sequence(unitigs[i].seq, static_cast<size_t>(unitigs[i].len));
        if (sequence.size() >= minLength && sequence.size() <= maxLength) {
            sequences.push_back(strandNeutral(sequence));
        }
    }
    fml_utg_destroy(count, unitigs);
    return sequences;
}

/** A contig, with how many of its fragments are evidence of the SV. */
struct RankedContig {
    Contig contig;
    std::set<std::string> evidenceFragments;
};

/**
 * Make Contig for the current analysis inputs.
 *
 * :param sequence: Nucleotide sequence in the orientation described by the operation.
 * :type sequence: const std::string&
 * :param reads: Recruited reads and their fragment identifiers used for local assembly or
 *     support.
 * :type reads: const std::vector<Read>&
 *
 * :returns: Make Contig for the current analysis inputs.
 * :rtype: RankedContig
 */
RankedContig makeContig(const std::string& sequence, const std::vector<Read>& reads) {
    RankedContig ranked;
    ranked.contig.sequence = sequence;
    for (const Read& read : reads) {
        if (!containsEitherStrand(sequence, read.sequence)) {
            continue;
        }
        ranked.contig.fragments.insert(read.fragment);
        if (read.isEvidence) {
            ranked.evidenceFragments.insert(read.fragment);
        }
    }
    return ranked;
}

/**
 * Order: most evidence, then longest, then by sequence.
 *
 * :param left: Left RankedContig value compared, combined or updated by this operation.
 * :type left: const RankedContig&
 * :param right: Right RankedContig value compared, combined or updated by this operation.
 * :type right: const RankedContig&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool comesBefore(const RankedContig& left, const RankedContig& right) {
    if (left.evidenceFragments.size() != right.evidenceFragments.size()) {
        return left.evidenceFragments.size() > right.evidenceFragments.size();
    }
    if (left.contig.sequence.size() != right.contig.sequence.size()) {
        return left.contig.sequence.size() > right.contig.sequence.size();
    }
    return left.contig.sequence < right.contig.sequence;
}

}  // namespace

/**
 * fermi-lite: a string graph of the overlaps between reads.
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
std::vector<Contig> assembleWithFermi(const std::vector<Read>& reads, const Config& config) {
    /**
     * Fermi Reads for the current analysis inputs.
     *
     * :returns: Fermi Reads for the current analysis inputs.
     * :rtype: FermiReads
     */
    FermiReads fermiReads(reads, config);
    if (fermiReads.empty()) {
        return std::vector<Contig>();   // fermi-lite stops the program without reads
    }

    // Each step frees the result of the previous one
    fml_opt_t options = makeOptions(fermiReads, config);
    rld_t* overlapIndex = fml_seq2fmi(&options, fermiReads.size(), fermiReads.data());
    mag_t* graph = fml_fmi2mag(&options, overlapIndex);
    fml_mag_clean(&options, graph);
    int count = 0;
    fml_utg_t* unitigs = fml_mag2utg(graph, &count);

    std::vector<RankedContig> ranked;
    for (const std::string& sequence : takeSequences(unitigs, count, config)) {
        RankedContig entry = makeContig(sequence, reads);
        if (!entry.evidenceFragments.empty()) {
            ranked.push_back(entry);
        }
    }
    std::sort(ranked.begin(), ranked.end(), comesBefore);

    std::vector<Contig> contigs;
    for (const RankedContig& entry : ranked) {
        if (contigs.size() >= static_cast<size_t>(config.maxContigs)) {
            break;
        }
        contigs.push_back(entry.contig);
    }
    return contigs;
}

}  // namespace sv2
