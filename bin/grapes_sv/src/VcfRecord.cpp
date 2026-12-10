#include "VcfRecord.h"
#include "Sequence.h"
#include "TextFormat.h"

#include <algorithm>

namespace sv2 {
namespace {

/** A deletion can have this part of its length inserted, and still be a loss. */
const double MAX_INSERTED_FRACTION = 0.1;

/**
 * One value of the INFO column.
 *
 * :param name: Identifier used for the sample, field or output.
 * :type name: const std::string&
 * :param value: Value to inspect, convert or format.
 * :type value: const std::string&
 *
 * :returns: One value of the INFO column.
 * :rtype: std::string
 */
std::string item(const std::string& name, const std::string& value) {
    return name + "=" + value;
}

/**
 * Item for the current analysis inputs.
 *
 * :param name: Identifier used for the sample, field or output.
 * :type name: const std::string&
 * :param value: Value to inspect, convert or format.
 * :type value: size_t
 *
 * :returns: Item for the current analysis inputs.
 * :rtype: std::string
 */
std::string item(const std::string& name, size_t value) {
    return name + "=" + std::to_string(value);
}

/**
 * Item for the current analysis inputs.
 *
 * :param name: Identifier used for the sample, field or output.
 * :type name: const std::string&
 * :param value: Value to inspect, convert or format.
 * :type value: int
 *
 * :returns: Item for the current analysis inputs.
 * :rtype: std::string
 */
std::string item(const std::string& name, int value) {
    return name + "=" + std::to_string(value);
}

/**
 * Item for the current analysis inputs.
 *
 * :param name: Identifier used for the sample, field or output.
 * :type name: const std::string&
 * :param value: Value to inspect, convert or format.
 * :type value: Pos
 *
 * :returns: Item for the current analysis inputs.
 * :rtype: std::string
 */
std::string item(const std::string& name, Pos value) {
    return name + "=" + std::to_string(value);
}

/**
 * Range Item for the current analysis inputs.
 *
 * :param name: Identifier used for the sample, field or output.
 * :type name: const std::string&
 * :param low: Lower bound of the breakpoint confidence interval.
 * :type low: Pos
 * :param high: Upper bound of the breakpoint confidence interval.
 * :type high: Pos
 *
 * :returns: Range Item for the current analysis inputs.
 * :rtype: std::string
 */
std::string rangeItem(const std::string& name, Pos low, Pos high) {
    return name + "=" + std::to_string(low) + "," + std::to_string(high);
}

/**
 * One-based position of the base that is kept next to a breakpoint.
 *
 * :param cut: Breakpoint side, including chromosome, interbase coordinate and orientation.
 * :type cut: const Breakend&
 *
 * :returns: One-based position of the base that is kept next to a breakpoint.
 * :rtype: Pos
 */
Pos anchorPosition(const Breakend& cut) {
    Pos position = cut.position;
    if (cut.side == '-') {
        position = cut.position + 1;
    }
    return std::max<Pos>(1, position);
}

/**
 * Fetch Base for the current analysis inputs.
 *
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 * :param chrom: Chromosome name, with or without the chr prefix where supported.
 * :type chrom: const std::string&
 * :param oneBased: One-based reference position whose anchor base is fetched.
 * :type oneBased: Pos
 *
 * :returns: Fetch Base for the current analysis inputs.
 * :rtype: std::string
 */
std::string fetchBase(const Reference& reference, const std::string& chrom, Pos oneBased) {
    return reference.fetch(chrom, oneBased - 1, oneBased);
}

/**
 * The ALT of a breakend, as in the VCF specification. The bracket shows the
 * side of the partner, and the order shows the side of this breakpoint.
 *
 * :param base: Nucleotide base or anchor allele used by the sequence operation.
 * :type base: const std::string&
 * :param local: Local supplied to this operation.
 * :type local: const Breakend&
 * :param partner: Partner supplied to this operation.
 * :type partner: const Breakend&
 * :param inserted: Novel junction sequence in traversal order.
 * :type inserted: const std::string&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: The ALT of a breakend, as in the VCF specification. The bracket shows the side
 *     of the partner, and the order shows the side of this breakpoint.
 * :rtype: std::string
 */
std::string breakendAlt(
    const std::string& base,
    const Breakend& local,
    const Breakend& partner,
    const std::string& inserted,
    const Scan& scan) {

    std::string bracket = "]";
    if (partner.side == '-') {
        bracket = "[";
    }
    std::string position = scan.chroms[partner.chromId] + ":"
                         + std::to_string(anchorPosition(partner));
    std::string partnerText = bracket + position + bracket;

    if (local.side == '+') {
        return base + inserted + partnerText;
    }
    // This side is read backwards
    return partnerText + reverseComplement(inserted) + base;
}

/**
 * Add Complex Items for the current analysis inputs.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param items: Items to render, partition or sample, in their original order.
 * :type items: std::vector<std::string>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addComplexItems(const Candidate& candidate, std::vector<std::string>& items) {
    if (candidate.complexType.empty()) {
        return;
    }
    items.push_back(item("CPX_TYPE", candidate.complexType));
    items.push_back(item("CPX_INTERVALS", joinText(candidate.complexIntervals, ",")));
}

/**
 * What is only known when a contig resolves the junction.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param items: Items to render, partition or sample, in their original order.
 * :type items: std::vector<std::string>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addSequenceItems(const Candidate& candidate, std::vector<std::string>& items) {
    if (!candidate.isPrecise) {
        return;
    }
    items.push_back(item("HOMLEN", candidate.homology.size()));
    if (!candidate.homology.empty()) {
        items.push_back(item("HOMSEQ", candidate.homology));
    }
    if (!candidate.inserted.empty()) {
        std::string inserted = candidate.inserted;
        // Duplications are stored from the left cut to the right one, backwards,
        // but their sequence is written in the direction of the reference
        bool isBackwards = candidate.type == "DUP";
        if (isBackwards) {
            inserted = reverseComplement(inserted);
        }
        items.push_back(item("SVINSSEQ", inserted));
        items.push_back(item("SVINSLEN", candidate.inserted.size()));
    }
}

/**
 * CIPOS for the first breakpoint (POS), CIEND for the second one (END or POS2).
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param items: Items to render, partition or sample, in their original order.
 * :type items: std::vector<std::string>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void addRangeItems(const Candidate& candidate, std::vector<std::string>& items) {
    items.push_back(rangeItem("CIPOS", candidate.firstLow, candidate.firstHigh));
    items.push_back(rangeItem("CIEND", candidate.secondLow, candidate.secondHigh));
}

/**
 * The sides kept by the first and the second breakpoint.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: The sides kept by the first and the second breakpoint.
 * :rtype: std::string
 */
std::string strandsText(const Candidate& candidate) {
    std::string strands;
    strands += candidate.first.side;
    strands += candidate.second.side;
    return strands;
}

/**
 * The INFO column, written from the first breakpoint.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param id: Identifier assigned to the emitted event or junction.
 * :type id: const std::string&
 * :param sizeItems: SVLEN and END of an interval record, written right after
 *     SVTYPE; empty for a breakend.
 * :type sizeItems: const std::vector<std::string>&
 *
 * :returns: The INFO column, written from the first breakpoint.
 * :rtype: std::string
 */
std::string infoText(
    const Candidate& candidate,
    const std::string& id,
    const std::vector<std::string>& sizeItems) {

    std::string type = candidate.type;
    if (type == "INV") {
        type = "BND";   // one junction does not prove a whole inversion
    }

    // SVTYPE, SVLEN and END first, so the size of the event is read at once
    std::vector<std::string> items;
    items.push_back(item("SVTYPE", type));
    for (const std::string& sizeItem : sizeItems) {
        items.push_back(sizeItem);
    }
    items.push_back(item("EVENT", eventText(candidate, id)));
    items.push_back(item("STRANDS", strandsText(candidate)));
    // Each supporting fragment once, in its strongest kind: SR + SC + PE + INDEL = SUPPORT
    SupportCounts support = candidate.exclusiveSupport();
    items.push_back(item("SUPPORT", candidate.altFragments.size()));
    items.push_back(item("SR", support.split));
    items.push_back(item("SC", support.clip));
    items.push_back(item("PE", support.pair));
    items.push_back(item("INDEL", support.indel));
    items.push_back(item("MAPQ", integerText(candidate.meanMapq)));
    items.push_back(item("MBQ", integerText(candidate.meanBaseQuality)));
    addRangeItems(candidate, items);

    if (!candidate.isPrecise) {
        items.push_back("IMPRECISE");
    }
    addComplexItems(candidate, items);
    if (candidate.equalAlternatives > 0) {
        items.push_back(item("AMBIGUOUS", candidate.equalAlternatives));
    }
    if (candidate.isMasked) {
        items.push_back("MASKED");
    }
    addSequenceItems(candidate, items);
    return joinText(items, ";");
}

/**
 * The FORMAT column and the column of the sample.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: The FORMAT column and the column of the sample.
 * :rtype: std::string
 */
std::string genotypeText(const Candidate& candidate) {
    size_t ref = candidate.refFragments.size();
    // AD includes the realigned reads, so it can be higher than SUPPORT
    size_t alt = candidate.genotypeAltCount();

    std::vector<std::string> values;
    values.push_back(candidate.genotype);
    values.push_back(std::to_string(candidate.genotypeQuality));
    values.push_back(std::to_string(ref + alt));
    values.push_back(std::to_string(ref) + "," + std::to_string(alt));
    // Fraction of the fragments that support the variant, as in Mutect2
    if (candidate.genotype == "./.") {
        values.push_back(".");
    } else {
        values.push_back(decimalText(candidate.alleleFraction()));
    }
    values.push_back(candidate.likelihoods);
    return "GT:GQ:DP:AD:AF:PL\t" + joinText(values, ":");
}

/**
 * Quality Text for the current analysis inputs.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: Quality Text for the current analysis inputs.
 * :rtype: std::string
 */
std::string qualityText(const Candidate& candidate) {
    if (candidate.genotype == "./.") {
        return ".";
    }
    return std::to_string(candidate.quality);
}

/**
 * Make Record for the current analysis inputs.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param chromId: Reference-contig index in alignment-header order.
 * :type chromId: int
 * :param position: Reference or window position in the coordinate system of the operation.
 * :type position: Pos
 * :param id: Identifier assigned to the emitted event or junction.
 * :type id: const std::string&
 * :param ref: Reference or alternative allele sequence.
 * :type ref: const std::string&
 * :param alt: Reference or alternative allele sequence.
 * :type alt: const std::string&
 * :param info: VCF INFO fields keyed by annotation name.
 * :type info: const std::string&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 *
 * :returns: Make Record for the current analysis inputs.
 * :rtype: VcfRecord
 */
VcfRecord makeRecord(
    const Candidate& candidate,
    int chromId,
    Pos position,
    const std::string& id,
    const std::string& ref,
    const std::string& alt,
    const std::string& info,
    const Scan& scan) {

    std::vector<std::string> columns;
    columns.push_back(scan.chroms[chromId]);
    columns.push_back(std::to_string(position));
    columns.push_back(id);
    columns.push_back(ref);
    columns.push_back(alt);
    columns.push_back(qualityText(candidate));
    columns.push_back(filterText(candidate));
    columns.push_back(info);
    columns.push_back(genotypeText(candidate));

    VcfRecord record;
    record.chromId = chromId;
    record.position = position;
    record.line = joinText(columns, "\t") + "\n";
    return record;
}

/**
 * One line for a junction between two breakpoints, as Delly writes it: the line is at
 * the first breakpoint, the ALT (breakend notation) points to the second one, and
 * CHR2/POS2 give the second breakpoint too, so the line can be read without parsing
 * the ALT. There is no second line for the partner (no MATEID).
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param id: Identifier assigned to the emitted event or junction.
 * :type id: const std::string&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: One line for a junction between two breakpoints, as Delly writes it: the line
 *     is at the first breakpoint, the ALT (breakend notation) points to the second one,
 *     and CHR2/POS2 give the second breakpoint too, so the line can be read without
 *     parsing the ALT. There is no second line for the partner (no MATEID).
 * :rtype: VcfRecord
 */
VcfRecord makeBreakendRecord(
    const Candidate& candidate,
    const std::string& id,
    const Scan& scan,
    const Reference& reference) {

    const Breakend& first = candidate.first;
    const Breakend& second = candidate.second;

    Pos firstPosition = anchorPosition(first);
    Pos secondPosition = anchorPosition(second);
    std::string base = fetchBase(reference, scan.chroms[first.chromId], firstPosition);
    std::string alt = breakendAlt(base, first, second, candidate.inserted, scan);

    std::vector<std::string> noSizeItems;
    std::string info = infoText(candidate, id, noSizeItems);
    info += ";CHR2=" + scan.chroms[second.chromId];
    info += ";POS2=" + std::to_string(secondPosition);

    return makeRecord(candidate, first.chromId, firstPosition, id, base, alt, info, scan);
}

/**
 * One line for a breakpoint without a known partner.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param id: Identifier assigned to the emitted event or junction.
 * :type id: const std::string&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: One line for a breakpoint without a known partner.
 * :rtype: VcfRecord
 */
VcfRecord makeSingleBreakend(
    const Candidate& candidate,
    const std::string& id,
    const Scan& scan,
    const Reference& reference) {

    const Breakend& cut = candidate.first;
    Pos position = anchorPosition(cut);
    std::string base = fetchBase(reference, scan.chroms[cut.chromId], position);
    std::string alt = "." + base;
    if (cut.side == '+') {
        alt = base + ".";
    }
    std::vector<std::string> noSizeItems;
    std::string info = infoText(candidate, id, noSizeItems);
    return makeRecord(candidate, cut.chromId, position, id, base, alt, info, scan);
}

/**
 * Change of length caused by the variant.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: Change of length caused by the variant.
 * :rtype: Pos
 */
Pos lengthChange(const Candidate& candidate) {
    Pos inserted = static_cast<Pos>(candidate.inserted.size());
    Pos distance = candidate.second.position - candidate.first.position;
    if (candidate.type == "INS") {
        return inserted;
    }
    if (candidate.type == "DEL") {
        return inserted - distance;
    }
    return distance;
}

/**
 * One line for a deletion, a duplication or an insertion.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param id: Identifier assigned to the emitted event or junction.
 * :type id: const std::string&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: One line for a deletion, a duplication or an insertion.
 * :rtype: VcfRecord
 */
VcfRecord makeIntervalRecord(
    const Candidate& candidate,
    const std::string& id,
    const Scan& scan,
    const Reference& reference) {

    const std::string& chrom = scan.chroms[candidate.first.chromId];
    Pos position = std::max<Pos>(1, candidate.first.position);
    Pos end = std::max(position, candidate.second.position);
    std::string base = fetchBase(reference, chrom, position);

    std::string alt = "<" + candidate.type + ">";
    if (isReplacement(candidate)) {
        alt = "<DEL:INS>";
    }
    std::vector<std::string> sizeItems;
    sizeItems.push_back(item("SVLEN", lengthChange(candidate)));
    sizeItems.push_back(item("END", end));
    std::string info = infoText(candidate, id, sizeItems);
    return makeRecord(
        candidate, candidate.first.chromId, position, id, base, alt, info, scan);
}

/**
 * The INFO column of a simple inversion: both junctions in one line.
 *
 * :param inversion: Inversion Candidate value compared, combined or updated by this
 *     operation.
 * :type inversion: const Candidate&
 *
 * :returns: The INFO column of a simple inversion: both junctions in one line.
 * :rtype: std::string
 */
std::string inversionInfoText(const Candidate& inversion) {
    Pos end = inversion.second.position;
    std::vector<std::string> items;
    items.push_back(item("SVTYPE", "INV"));
    items.push_back(item("SVLEN", end - inversion.first.position));
    items.push_back(item("END", end));
    items.push_back(item("EVENT", inversion.event));
    // Each supporting fragment once, in its strongest kind: SR + SC + PE + INDEL = SUPPORT
    SupportCounts support = inversion.exclusiveSupport();
    items.push_back(item("SUPPORT", inversion.altFragments.size()));
    items.push_back(item("SR", support.split));
    items.push_back(item("SC", support.clip));
    items.push_back(item("PE", support.pair));
    items.push_back(item("INDEL", support.indel));
    items.push_back(item("MAPQ", integerText(inversion.meanMapq)));
    items.push_back(item("MBQ", integerText(inversion.meanBaseQuality)));
    items.push_back(rangeItem("CIPOS", inversion.firstLow, inversion.firstHigh));
    items.push_back(rangeItem("CIEND", inversion.secondLow, inversion.secondHigh));
    if (inversion.equalAlternatives > 0) {
        items.push_back(item("AMBIGUOUS", inversion.equalAlternatives));
    }
    if (inversion.isMasked) {
        items.push_back("MASKED");
    }
    return joinText(items, ";");
}

/**
 * Comes Before for the current analysis inputs.
 *
 * :param left: Left VcfRecord value compared, combined or updated by this operation.
 * :type left: const VcfRecord&
 * :param right: Right VcfRecord value compared, combined or updated by this operation.
 * :type right: const VcfRecord&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool comesBefore(const VcfRecord& left, const VcfRecord& right) {
    if (left.chromId != right.chromId) {
        return left.chromId < right.chromId;
    }
    return left.position < right.position;
}

}  // namespace

/**
 * True for a replacement with few inserted bases: less than 10% of the deleted ones.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isMostlyDeletion(const Candidate& candidate) {
    Pos inserted = static_cast<Pos>(candidate.inserted.size());
    Pos deleted = candidate.second.position - candidate.first.position;
    return isReplacement(candidate) && inserted < deleted * MAX_INSERTED_FRACTION;
}

/**
 * True for a deletion whose bases are replaced by others.
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isReplacement(const Candidate& candidate) {
    return candidate.type == "DEL" && candidate.isPrecise && !candidate.inserted.empty();
}

/**
 * One line for a simple inversion, from the candidate made by joinInversion
 * (Events.h): SVTYPE INV, from the first breakpoint to the second one.
 *
 * :param inversion: Inversion Candidate value compared, combined or updated by this
 *     operation.
 * :type inversion: const Candidate&
 * :param id: Identifier assigned to the emitted event or junction.
 * :type id: const std::string&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: One line for a simple inversion, from the candidate made by joinInversion
 *     (Events.h): SVTYPE INV, from the first breakpoint to the second one.
 * :rtype: VcfRecord
 */
VcfRecord makeInversionRecord(
    const Candidate& inversion,
    const std::string& id,
    const Scan& scan,
    const Reference& reference) {

    // The ++ junction keeps the base before its first cut
    const std::string& chrom = scan.chroms[inversion.first.chromId];
    Pos position = std::max<Pos>(1, inversion.first.position);
    std::string base = fetchBase(reference, chrom, position);
    return makeRecord(inversion, inversion.first.chromId, position, id, base, "<INV>",
                      inversionInfoText(inversion), scan);
}

/**
 * The VCF line of a candidate (one line for every type, as in Delly for BND).
 *
 * :param candidate: Candidate junction and its assembly, support, filter and genotype
 *     annotations.
 * :type candidate: const Candidate&
 * :param id: Identifier assigned to the emitted event or junction.
 * :type id: const std::string&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param reference: Reference sequence or indexed FASTA accessor matching the alignment
 *     header.
 * :type reference: const Reference&
 *
 * :returns: The VCF line of a candidate (one line for every type, as in Delly for BND).
 * :rtype: std::vector<VcfRecord>
 */
std::vector<VcfRecord> makeVcfRecords(
    const Candidate& candidate,
    const std::string& id,
    const Scan& scan,
    const Reference& reference) {

    bool isBreakend = candidate.type == "BND" || candidate.type == "INV";
    std::vector<VcfRecord> records;
    if (isBreakend && candidate.hasPartner()) {
        records.push_back(makeBreakendRecord(candidate, id, scan, reference));
    } else if (isBreakend) {
        records.push_back(makeSingleBreakend(candidate, id, scan, reference));
    } else {
        records.push_back(makeIntervalRecord(candidate, id, scan, reference));
    }
    return records;
}

/**
 * Sort the lines by position. Lines at the same position keep their order.
 *
 * :param records: Input records in the order used by the operation.
 * :type records: std::vector<VcfRecord>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void sortVcfRecords(std::vector<VcfRecord>& records) {
    std::stable_sort(records.begin(), records.end(), comesBefore);
}

}  // namespace sv2
