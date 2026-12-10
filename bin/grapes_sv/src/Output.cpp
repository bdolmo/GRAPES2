#include "Output.h"
#include "Events.h"
#include "Reference.h"
#include "Tables.h"
#include "TextFormat.h"
#include "VcfHeader.h"
#include "VcfRecord.h"

#include <map>
#include <set>
#include <string>
#include <vector>

namespace sv2 {
namespace {

/**
 * Make Ids for the current analysis inputs.
 *
 * :param count: Number of elements or records supplied to the operation.
 * :type count: size_t
 *
 * :returns: Make Ids for the current analysis inputs.
 * :rtype: std::vector<std::string>
 */
std::vector<std::string> makeIds(size_t count) {
    std::vector<std::string> ids;
    for (size_t i = 0; i < count; ++i) {
        ids.push_back("GRAPES_SV" + std::to_string(i + 1));
    }
    return ids;
}

/*
 * Filters that tell something useful about a resolved variant: the junction is
 * there, but there is a reason to doubt it.
 *   Blacklist           a breakpoint is in an excluded region
 *   LowComplexity       the sequence around the junction is repetitive
 *   LowQual             the evidence is weak (quality below 10)
 *
 * Every other filter means there is no variant to report: too few alternate
 * fragments (LowSupport, below --min-support), the assembly failed
 * (AssemblyFailed), a clip found no partner (Unresolved), the contig is the
 * reference (LocalReference), the sample does not have it (HomRef), another call
 * explains its reads (SharedReads), it is outside the size range (Size), or an
 * anchor of the contig aligns equally well to another place within the
 * assembly window (AmbiguousAlignment, Manta's local uniqueness check).
 * Those candidates stay in candidates.tsv only.
 */
const std::set<std::string> INFORMATIVE_FILTERS = {
    "Blacklist",
    "LowComplexity",
    "LowQual"
};

/**
 * A candidate goes to the VCF if it passes or all its filters are informative.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool belongsInVcf(const Candidate& candidate) {
    for (const std::string& filter : candidate.filters) {
        if (INFORMATIVE_FILTERS.count(filter) == 0) {
            return false;
        }
    }
    return true;
}

/**
 * The simple inversions whose two junctions pass, as the index of the ++
 * junction and that of the -- junction. They are written as one line.
 *
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: const std::vector<Candidate>&
 *
 * :returns: The simple inversions whose two junctions pass, as the index of the ++
 *     junction and that of the -- junction. They are written as one line.
 * :rtype: std::map<size_t, size_t>
 */
std::map<size_t, size_t> findInversions(const std::vector<Candidate>& candidates) {
    std::map<std::string, std::vector<size_t>> byEvent;
    for (size_t i = 0; i < candidates.size(); ++i) {
        const Candidate& candidate = candidates[i];
        if (candidate.complexType == "INV" && candidate.passes()) {
            byEvent[candidate.event].push_back(i);
        }
    }

    std::map<size_t, size_t> inversions;
    for (const auto& entry : byEvent) {
        const std::vector<size_t>& junctions = entry.second;
        if (junctions.size() != 2) {
            continue;
        }
        size_t plus = junctions[0];
        size_t minus = junctions[1];
        if (candidates[plus].first.side != '+') {
            std::swap(plus, minus);
        }
        bool isReciprocal = candidates[plus].first.side == '+'
                         && candidates[minus].first.side == '-';
        if (isReciprocal) {
            inversions[plus] = minus;
        }
    }
    return inversions;
}

/**
 * Return the number of lines.
 *
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: const std::vector<Candidate>&
 * :param ids: Stable candidate identifiers aligned with the candidate vector.
 * :type ids: const std::vector<std::string>&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: The number of lines.
 * :rtype: size_t
 */
size_t writeVcf(
    const std::vector<Candidate>& candidates,
    const std::vector<std::string>& ids,
    const Scan& scan,
    const Config& config) {

    Reference reference(config.reference);

    // The second cut of a candidate can be far from the first one, so the lines
    // must be sorted after making all of them.
    std::map<size_t, size_t> inversions = findInversions(candidates);
    std::set<size_t> joined;
    for (const auto& entry : inversions) {
        joined.insert(entry.second);
    }

    BamReader reader(config.bam, config.reference);
    std::vector<VcfRecord> records;
    for (size_t i = 0; i < candidates.size(); ++i) {
        if (!belongsInVcf(candidates[i]) || joined.count(i) > 0) {
            continue;
        }
        auto inversion = inversions.find(i);
        if (inversion != inversions.end()) {
            const Candidate& minus = candidates[inversion->second];
            Candidate joinedInversion = joinInversion(reader, candidates[i], minus, scan, config);
            records.push_back(makeInversionRecord(joinedInversion, ids[i], scan, reference));
            continue;
        }
        std::vector<VcfRecord> added = makeVcfRecords(candidates[i], ids[i], scan, reference);
        records.insert(records.end(), added.begin(), added.end());
    }
    sortVcfRecords(records);

    std::ofstream vcf = createFile(config.outputPrefix + ".vcf");
    writeVcfHeader(vcf, scan, config);
    for (const VcfRecord& record : records) {
        vcf << record.line;
    }
    return records.size();
}

/**
 * Write Tables for the current analysis inputs.
 *
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: const std::vector<Candidate>&
 * :param ids: Stable candidate identifiers aligned with the candidate vector.
 * :type ids: const std::vector<std::string>&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeTables(
    const std::vector<Candidate>& candidates,
    const std::vector<std::string>& ids,
    const Scan& scan,
    const Config& config) {

    std::ofstream evidenceFile = createFile(config.outputPrefix + ".evidence.tsv");
    std::ofstream candidateFile = createFile(config.outputPrefix + ".candidates.tsv");
    std::ofstream contigFile = createFile(config.outputPrefix + ".contigs.fa");
    std::ofstream bedFile = createFile(config.outputPrefix + ".bed");
    std::ofstream layoutFile = createFile(config.outputPrefix + ".assembly_layout.tsv");
    std::ofstream consensusFile = createFile(config.outputPrefix + ".assembly_consensus.tsv");

    writeEvidenceHeader(evidenceFile);
    writeCandidateHeader(candidateFile);
    layoutFile << "candidate\tcontig\tfragment\tread_key\tstart\tend\tstrand\tmismatches\n";
    consensusFile << "candidate\tcontig\tposition\tbase\tA\tC\tG\tT\tcoverage\tconsensus_fraction"
                  << "\tleft_stop\tright_stop\n";
    for (size_t i = 0; i < candidates.size(); ++i) {
        writeEvidence(evidenceFile, candidates[i], ids[i], scan);
        writeCandidate(candidateFile, candidates[i], ids[i], scan);
        writeContigs(contigFile, candidates[i], ids[i]);
        writeAssemblyLayout(layoutFile, consensusFile, candidates[i], ids[i]);
        writeBed(bedFile, candidates[i], scan);
    }
}

}  // namespace

/**
 * Write all the output files. Their names start with the output prefix.
 * poorMateCandidates: candidates dropped before assembly, for the metrics.
 *
 * :param candidates: Candidate junctions being discovered, refined, linked or written.
 * :type candidates: const std::vector<Candidate>&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 * :param poorMateCandidates: Number of candidates removed for inadequate mate evidence.
 * :type poorMateCandidates: size_t
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeOutputs(
    const std::vector<Candidate>& candidates,
    const Scan& scan,
    const Config& config,
    size_t poorMateCandidates) {

    std::vector<std::string> ids = makeIds(candidates.size());
    size_t vcfRecords = writeVcf(candidates, ids, scan, config);
    writeTables(candidates, ids, scan, config);

    std::ofstream metricsFile = createFile(config.outputPrefix + ".metrics.json");
    writeMetrics(metricsFile, candidates, ids, vcfRecords, poorMateCandidates, scan, config);
}

}  // namespace sv2
