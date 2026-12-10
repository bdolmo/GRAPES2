#include "Tables.h"
#include "Recruit.h"
#include "TextFormat.h"
#include "VcfRecord.h"
#include "Version.h"

#include <algorithm>
#include <iomanip>
#include <limits>
#include <set>

namespace sv2 {
namespace {

/**
 * Write Line for the current analysis inputs.
 *
 * :param file: Destination output stream owned by the caller.
 * :type file: std::ostream&
 * :param columns: Column names to select, in output order.
 * :type columns: const std::vector<std::string>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeLine(std::ostream& file, const std::vector<std::string>& columns) {
    file << joinText(columns, "\t") << "\n";
}

/**
 * Add the chromosome, the position and the side of a breakpoint.
 *
 * :param cut: Breakpoint side, including chromosome, interbase coordinate and orientation.
 * :type cut: const Breakend&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param columns: Column names to select, in output order.
 * :type columns: std::vector<std::string>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addCut(const Breakend& cut, const Scan& scan, std::vector<std::string>& columns) {
    if (!cut.isKnown()) {
        columns.push_back(".");
        columns.push_back("-1");
        columns.push_back(".");
        return;
    }
    columns.push_back(scan.chroms[cut.chromId]);
    columns.push_back(std::to_string(cut.position));
    columns.push_back(std::string(1, cut.side));
}

/**
 * Fraction of the fragments with the variant, or "." without a genotype.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: Fraction of the fragments with the variant, or "." without a genotype.
 * :rtype: std::string
 */
std::string alleleFractionText(const Candidate& candidate) {
    if (candidate.genotype == "./.") {
        return ".";
    }
    return decimalText(candidate.alleleFraction());
}

/** Writes the values of a JSON object, one per line. */
class JsonWriter {
public:
    /**
     * Initialize Json Writer and retain the supplied inputs.
     *
     * :param file: Destination output stream owned by the caller.
     * :type file: std::ostream&
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: None
     */
    explicit JsonWriter(std::ostream& file) : file_(file) {
        file_ << "{";
    }

    /**
     * Add Number for the current analysis inputs.
     *
     * :param name: Identifier used for the sample, field or output.
     * :type name: const std::string&
     * :param value: Value to inspect, convert or format.
     * :type value: int64_t
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: void
     */
    void addNumber(const std::string& name, int64_t value) {
        startValue(name);
        file_ << value;
    }

    /**
     * Write a finite fractional setting without truncating it to an integer.
     *
     * :param name: JSON property name.
     * :type name: const std::string&
     * :param value: Finite value already checked by option validation.
     * :type value: double
     * :returns: No return value.
     * :rtype: void
     */
    void addDecimal(const std::string& name, double value) {
        startValue(name);
        std::streamsize previousPrecision = file_.precision();
        file_ << std::setprecision(std::numeric_limits<double>::max_digits10) << value;
        file_.precision(previousPrecision);
    }

    /**
     * Add Text for the current analysis inputs.
     *
     * :param name: Identifier used for the sample, field or output.
     * :type name: const std::string&
     * :param value: Value to inspect, convert or format.
     * :type value: const std::string&
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: void
     */
    void addText(const std::string& name, const std::string& value) {
        startValue(name);
        file_ << "\"" << value << "\"";
    }

    /**
     * Finish writing the current structured output.
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: void
     */
    void finish() {
        file_ << "\n}\n";
    }

private:
    /**
     * Start Value for the current analysis inputs.
     *
     * :param name: Identifier used for the sample, field or output.
     * :type name: const std::string&
     *
     * :returns: No return value; state changes or output are described above.
     * :rtype: void
     */
    void startValue(const std::string& name) {
        if (!isFirst_) {
            file_ << ",";
        }
        isFirst_ = false;
        file_ << "\n  \"" << name << "\": ";
    }

    std::ostream& file_;
    bool isFirst_ = true;
};

}  // namespace

// ---------------------------------------------------------------------------
// Evidence
// ---------------------------------------------------------------------------

/**
 * The evidence of each candidate, read by read.
 *
 * :param file: Destination output stream owned by the caller.
 * :type file: std::ostream&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeEvidenceHeader(std::ostream& file) {
    writeLine(file, {
        "candidate", "read_name", "read_group", "evidence",
        "chrom1", "cut1", "side1",
        "chrom2", "cut2", "side2",
        "mapq", "mean_baseq", "flag", "clip_length", "accepted",
        "query_left", "query_right"
    });
}

/**
 * Write Evidence for the current analysis inputs.
 *
 * :param file: Destination output stream owned by the caller.
 * :type file: std::ostream&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param id: Identifier assigned to the emitted event or junction.
 * :type id: const std::string&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeEvidence(
    std::ostream& file, const Candidate& candidate, const std::string& id, const Scan& scan) {

    for (size_t evidenceIndex : candidate.evidence) {
        const Evidence& evidence = scan.evidence[evidenceIndex];
        bool isAccepted = candidate.acceptedEvidence.count(evidenceIndex) > 0;

        std::vector<std::string> columns;
        columns.push_back(id);
        columns.push_back(encodeText(evidence.readName));
        columns.push_back(textOrDot(encodeText(evidence.readGroup)));
        columns.push_back(evidenceName(evidence.kind));
        addCut(evidence.first, scan, columns);
        addCut(evidence.second, scan, columns);
        columns.push_back(std::to_string(evidence.mapq));
        columns.push_back(decimalText(evidence.baseQuality));
        columns.push_back(std::to_string(evidence.flag));
        columns.push_back(std::to_string(evidence.clipLength));
        columns.push_back(std::to_string(static_cast<int>(isAccepted)));
        columns.push_back(std::to_string(evidence.queryLeft));
        columns.push_back(std::to_string(evidence.queryRight));
        writeLine(file, columns);
    }
}

// ---------------------------------------------------------------------------
// Candidates
// ---------------------------------------------------------------------------

/**
 * One line for each candidate.
 *
 * :param file: Destination output stream owned by the caller.
 * :type file: std::ostream&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeCandidateHeader(std::ostream& file) {
    writeLine(file, {
        "candidate",
        "chrom1", "cut1", "side1",
        "chrom2", "cut2", "side2",
        "precision", "svtype", "raw_fragments", "support",
        "assembly_status", "filters",
        "seed_chrom1", "seed_cut1", "seed_side1",
        "seed_chrom2", "seed_cut2", "seed_side2",
        "event", "cpx_type", "cpx_intervals", "phase_method", "phase_support",
        "cpx_svlen", "template", "deleted_length",
        "left_clips", "right_clips",
        "assembly_reads", "assembly_fragments", "contigs", "downsampled",
        "entropy", "gc", "homopolymer"
    });
}

/**
 * Write Candidate for the current analysis inputs.
 *
 * :param file: Destination output stream owned by the caller.
 * :type file: std::ostream&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param id: Identifier assigned to the emitted event or junction.
 * :type id: const std::string&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeCandidate(
    std::ostream& file, const Candidate& candidate, const std::string& id, const Scan& scan) {

    std::vector<std::string> columns;
    columns.push_back(id);
    addCut(candidate.first, scan, columns);
    addCut(candidate.second, scan, columns);
    columns.push_back(precisionText(candidate));
    columns.push_back(candidate.type);
    columns.push_back(std::to_string(evidenceFragments(candidate, scan).size()));
    columns.push_back(std::to_string(candidate.altFragments.size()));
    columns.push_back(candidate.assemblyStatus);
    columns.push_back(filterText(candidate));
    addCut(candidate.seedFirst, scan, columns);
    addCut(candidate.seedSecond, scan, columns);
    columns.push_back(eventText(candidate, id));
    columns.push_back(textOrDot(candidate.complexType));
    columns.push_back(textOrDot(joinText(candidate.complexIntervals, ",")));
    columns.push_back(textOrDot(candidate.phaseMethod));
    columns.push_back(std::to_string(candidate.phaseSupport));

    // Details that are not in the VCF
    columns.push_back(std::to_string(candidate.complexLength));
    columns.push_back(textOrDot(candidate.templateOrigin));
    Pos deleted = 0;
    if (isReplacement(candidate)) {
        deleted = candidate.second.position - candidate.first.position;
    }
    columns.push_back(std::to_string(deleted));
    columns.push_back(std::to_string(candidate.leftClipFragments.size()));
    columns.push_back(std::to_string(candidate.rightClipFragments.size()));
    columns.push_back(std::to_string(candidate.assemblyReads));
    columns.push_back(std::to_string(candidate.assemblyFragments));
    columns.push_back(std::to_string(candidate.contigs.size()));
    columns.push_back(candidate.downsampled ? "1" : "0");
    columns.push_back(decimalText(candidate.entropy));
    columns.push_back(decimalText(candidate.gcFraction));
    columns.push_back(std::to_string(candidate.homopolymer));
    writeLine(file, columns);
}

// ---------------------------------------------------------------------------
// Contigs
// ---------------------------------------------------------------------------

/**
 * The contigs, in FASTA format.
 *
 * :param file: Destination output stream owned by the caller.
 * :type file: std::ostream&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param id: Identifier assigned to the emitted event or junction.
 * :type id: const std::string&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeContigs(std::ostream& file, const Candidate& candidate, const std::string& id) {
    for (size_t i = 0; i < candidate.contigs.size(); ++i) {
        const Contig& contig = candidate.contigs[i];
        file << ">" << id << "_contig" << i + 1
             << " fragments=" << contig.fragments.size() << "\n";
        file << contig.sequence << "\n";
    }
}

/**
 * Write full read placements and independent-fragment votes in contig coordinates.
 *
 * :param layoutFile: Read placement output stream.
 * :type layoutFile: std::ostream&
 * :param consensusFile: Base vote output stream.
 * :type consensusFile: std::ostream&
 * :param candidate: Candidate and its assembled contigs.
 * :type candidate: const Candidate&
 * :param id: Stable candidate identifier.
 * :type id: const std::string&
 * :returns: No return value.
 * :rtype: void
 */
void writeAssemblyLayout(std::ostream& layoutFile, std::ostream& consensusFile,
                         const Candidate& candidate, const std::string& id) {
    const std::string bases = "ACGT";
    for (size_t index = 0; index < candidate.contigs.size(); ++index) {
        const Contig& contig = candidate.contigs[index];
        std::string name = id + "_contig" + std::to_string(index + 1);
        for (const ReadPlacement& placement : contig.layout) {
            char strand = '+';
            if (placement.reverse) {
                strand = '-';
            }
            layoutFile << id << '\t' << name << '\t' << placement.fragment << '\t'
                       << placement.readKey << '\t' << placement.start << '\t'
                       << placement.start + placement.length << '\t' << strand << '\t'
                       << placement.mismatches << '\n';
        }
        for (size_t position = 0; position < contig.baseVotes.size(); ++position) {
            const auto& votes = contig.baseVotes[position];
            size_t coverage = 0;
            for (size_t vote : votes) {
                coverage += vote;
            }
            double fraction = 0;
            size_t base = bases.find(contig.sequence[position]);
            if (coverage > 0) {
                if (base < bases.size()) {
                    fraction = static_cast<double>(votes[base]) / coverage;
                }
            }
            consensusFile << id << '\t' << name << '\t' << position << '\t'
                          << contig.sequence[position];
            for (size_t vote : votes) {
                consensusFile << '\t' << vote;
            }
            consensusFile << '\t' << coverage << '\t' << fraction << '\t'
                          << contig.leftStop << '\t' << contig.rightStop << '\n';
        }
    }
}

// ---------------------------------------------------------------------------
// BED
// ---------------------------------------------------------------------------

/**
 * The calls that GRAPES2 joins with the CNVs. It skips the other ones.
 *
 * :param file: Destination output stream owned by the caller.
 * :type file: std::ostream&
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeBed(std::ostream& file, const Candidate& candidate, const Scan& scan) {
    bool isBreakend = candidate.type == "BND" || candidate.type == "INV";
    if (isBreakend || !candidate.passes()) {
        return;
    }
    // With many inserted bases, it is not a simple loss of copies
    if (isReplacement(candidate) && !isMostlyDeletion(candidate)) {
        return;
    }

    Pos start = candidate.first.position;
    Pos end = std::max(start + 1, candidate.second.position);

    std::vector<std::string> info;
    info.push_back(precisionText(candidate));
    info.push_back("SVTYPE=" + candidate.type);
    info.push_back("AF=" + alleleFractionText(candidate));
    info.push_back("MAPQ=" + integerText(candidate.meanMapq));
    info.push_back("KDIV=.");
    info.push_back("BREAKREADS=" + std::to_string(candidate.altFragments.size()));
    info.push_back("ASSEMBLED=" + std::to_string(candidate.assemblyFragments));
    SupportCounts support = candidate.exclusiveSupport();
    info.push_back("PE=" + std::to_string(support.pair));
    info.push_back("MBQ=" + integerText(candidate.meanBaseQuality));

    std::vector<std::string> columns;
    columns.push_back(scan.chroms[candidate.first.chromId]);
    columns.push_back(std::to_string(start));
    columns.push_back(std::to_string(end));
    columns.push_back(joinText(info, ";"));
    writeLine(file, columns);
}

// ---------------------------------------------------------------------------
// Metrics
// ---------------------------------------------------------------------------

/**
 * Counts and settings of the run, in JSON format.
 *
 * :param file: Destination output stream owned by the caller.
 * :type file: std::ostream&
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: const std::vector<Candidate>&
 * :param ids: Stable candidate identifiers aligned with the candidate vector.
 * :type ids: const std::vector<std::string>&
 * :param vcfRecords: Number of VCF records written by the run.
 * :type vcfRecords: size_t
 * :param poorMateCandidates: Number of candidates removed for inadequate mate evidence.
 * :type poorMateCandidates: size_t
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeMetrics(
    std::ostream& file,
    const std::vector<Candidate>& candidates,
    const std::vector<std::string>& ids,
    size_t vcfRecords,
    size_t poorMateCandidates,
    const Scan& scan,
    const Config& config) {

    int precise = 0;
    int passing = 0;
    // Junctions found only with a part of a contig cut at a chain junction
    int chainBridges = 0;
    int chainPassing = 0;
    std::set<std::string> passingEvents;
    std::set<std::string> phasedEvents;
    for (size_t i = 0; i < candidates.size(); ++i) {
        const Candidate& candidate = candidates[i];
        if (candidate.isPrecise) {
            ++precise;
        }
        if (candidate.passes()) {
            ++passing;
            passingEvents.insert(eventText(candidate, ids[i]));
        }
        if (candidate.assemblyStatus == "REMAPPED_CHAIN") {
            ++chainBridges;
            if (candidate.passes()) {
                ++chainPassing;
            }
        }
        if (!candidate.complexType.empty()) {
            phasedEvents.insert(candidate.event);
        }
    }

    /**
     * Json for the current analysis inputs.
     *
     * :returns: Json for the current analysis inputs.
     * :rtype: JsonWriter
     */
    JsonWriter json(file);
    json.addText("version", VERSION);
    json.addText("assembler", assemblerName(config.assembler));
    json.addNumber("records_scanned", scan.records);
    json.addNumber("records_filtered", scan.filteredRecords);
    json.addNumber("malformed_sa_entries", scan.malformedSplits);
    json.addNumber("fragment_median", scan.fragmentMedian);
    json.addNumber("fragment_mad", scan.fragmentMad);
    json.addNumber("max_fragment", scan.maxFragment);
    json.addNumber("evidence_signals", scan.evidence.size());
    json.addNumber("candidates", candidates.size());
    // Dropped before assembly: only pairs with poorly mapped mates
    json.addNumber("poor_mate_candidates", poorMateCandidates);
    json.addNumber("precise_candidates", precise);
    json.addNumber("passing_events", passingEvents.size());
    json.addNumber("passing_junctions", passing);
    json.addNumber("phased_events", phasedEvents.size());
    json.addNumber("vcf_records", vcfRecords);
    json.addNumber("min_support", config.minSupport);
    json.addNumber("min_mapq", config.minMapq);
    json.addNumber("min_clip", config.minClip);
    json.addNumber("min_size", config.minSize);
    json.addNumber("max_size", config.maxSize);
    json.addNumber("assembly_window", config.assemblyWindow);
    json.addNumber("max_reads", config.maxReads);
    json.addNumber("min_anchor", config.minAnchor);
    json.addNumber("min_overlap", config.minOverlap);
    // Only the experimental remapper is written, so default metrics do not change
    if (config.remapper == Remapper::Chain) {
        json.addText("remapper", remapperName(config.remapper));
        json.addNumber("chain_bridges", chainBridges);
        json.addNumber("chain_passing_junctions", chainPassing);
    }
    if (config.assembler == Assembler::Overlap) {
        json.addNumber("assembly_max_mismatches", config.assemblyMaxMismatches);
        json.addDecimal("assembly_max_mismatch_rate", config.assemblyMaxMismatchRate);
        json.addNumber("assembly_min_base_support", config.assemblyMinBaseSupport);
        json.addDecimal("assembly_branch_fraction", config.assemblyBranchFraction);
    }
    json.finish();
}

}  // namespace sv2
