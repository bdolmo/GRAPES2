#include "VcfHeader.h"
#include "TextFormat.h"
#include "Version.h"

#include <string>
#include <vector>

namespace sv2 {
namespace {

struct InfoField {
    std::string id;
    std::string number;
    std::string type;
    std::string description;
};

struct FormatField {
    std::string id;
    std::string number;
    std::string type;
    std::string description;
};

struct FilterField {
    std::string id;
    std::string description;
};

const std::vector<InfoField> INFO_FIELDS = {
    {
        "SVTYPE",
        "1",
        "String",
        "Structural variant type"
    },
    {
        "END",
        "1",
        "Integer",
        "End coordinate"
    },
    {
        "SVLEN",
        "1",
        "Integer",
        "Allele length change; inserted minus deleted length for DELINS"
    },
    {
        "AMBIGUOUS",
        "1",
        "Integer",
        "Other places that the same reads support as well as this one"
    },
    {
        "SVINSLEN",
        "1",
        "Integer",
        "Inserted sequence length"
    },
    {
        "CPX_TYPE",
        "1",
        "String",
        "Molecularly phased event topology: INV or DEL_INV"
    },
    {
        "CPX_INTERVALS",
        ".",
        "String",
        "Event components as TYPE_chrom:start-end; zero-based half-open intervals"
    },
    {
        "EVENT",
        "1",
        "String",
        "Stable event identifier"
    },
    {
        "CHR2",
        "1",
        "String",
        "Chromosome of the second cut of a breakend (BND) junction"
    },
    {
        "POS2",
        "1",
        "Integer",
        "Position of the second cut of a breakend (BND) junction, as in the ALT"
    },
    {
        "STRANDS",
        "1",
        "String",
        "Retained sides of the local and partner breakends"
    },
    {
        "SUPPORT",
        "1",
        "Integer",
        "Unique alternate fragments from split, clipped, indel and discordant reads; SR + SC + PE + INDEL = SUPPORT"
    },
    {
        "SR",
        "1",
        "Integer",
        "Supporting fragments with a split alignment (SA tag)"
    },
    {
        "SC",
        "1",
        "Integer",
        "Supporting fragments with a soft clip at the junction, and no split alignment or indel"
    },
    {
        "PE",
        "1",
        "Integer",
        "Supporting fragments that are discordant pairs only"
    },
    {
        "INDEL",
        "1",
        "Integer",
        "Supporting fragments with the variant as a CIGAR indel, and no split alignment"
    },
    {
        "MASKED",
        "0",
        "Flag",
        "A breakpoint lies in a masked region (--mask), such as a repeat or a segmental duplication"
    },
    {
        "MAPQ",
        "1",
        "Integer",
        "Mean mapping quality of unique alternate fragments"
    },
    {
        "MBQ",
        "1",
        "Integer",
        "Mean base quality of unique alternate fragments"
    },
    {
        "CIPOS",
        "2",
        "Integer",
        "Confidence interval around POS: breakpoint uncertainty offsets"
    },
    {
        "CIEND",
        "2",
        "Integer",
        "Confidence interval around END (POS2 for BND): breakpoint uncertainty offsets"
    },
    {
        "IMPRECISE",
        "0",
        "Flag",
        "Breakpoints have not been refined by a bridging contig"
    },
    {
        "HOMLEN",
        "1",
        "Integer",
        "Junction microhomology length"
    },
    {
        "HOMSEQ",
        "1",
        "String",
        "Junction microhomology sequence"
    },
    {
        "SVINSSEQ",
        "1",
        "String",
        "Inserted junction sequence"
    },
};

// Only the filters a VCF record can have: candidates with any other filter stay
// in candidates.tsv (see belongsInVcf in Output.cpp).
const std::vector<FilterField> FILTER_FIELDS = {
    {
        "Blacklist",
        "Refined breakpoint overlaps excluded interval"
    },
    {
        "LowComplexity",
        "Low-complexity sequence at the junction, or a deletion or duplication inside a tandem repeat (homology at least as long as the event)"
    },
    {
        "LowQual",
        "Evidence of the variant is too weak: quality below 10"
    }
};

const std::vector<FormatField> FORMAT_FIELDS = {
    {
        "GT",
        "1",
        "String",
        "Diploid breakpoint genotype"
    },
    {
        "GQ",
        "1",
        "Integer",
        "Genotype quality"
    },
    {
        "DP",
        "1",
        "Integer",
        "Reference plus alternate fragments"
    },
    {
        "AD",
        "R",
        "Integer",
        "Reference and alternate fragments; the alternate count adds reads that fit the variant when aligned again, so it can be higher than SUPPORT"
    },
    {
        "AF",
        "1",
        "Float",
        "Fraction of the fragments at the junction that support the variant"
    },
    {
        "PL",
        "G",
        "Integer",
        "Relative Phred scaled binomial genotype likelihoods"
    },
};

const std::vector<std::string> SYMBOLIC_TYPES = {"DEL", "DUP", "INV", "INS"};

/**
 * Write Info for the current analysis inputs.
 *
 * :param vcf: Destination stream for VCF header or record text.
 * :type vcf: std::ostream&
 * :param field: VCF metadata-field definition to serialize.
 * :type field: const InfoField&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeInfo(std::ostream& vcf, const InfoField& field) {
    vcf << "##INFO=<ID=" << field.id
        << ",Number=" << field.number
        << ",Type=" << field.type
        << ",Description=\"" << field.description << "\">\n";
}

/**
 * Write Format for the current analysis inputs.
 *
 * :param vcf: Destination stream for VCF header or record text.
 * :type vcf: std::ostream&
 * :param field: VCF metadata-field definition to serialize.
 * :type field: const FormatField&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeFormat(std::ostream& vcf, const FormatField& field) {
    vcf << "##FORMAT=<ID=" << field.id
        << ",Number=" << field.number
        << ",Type=" << field.type
        << ",Description=\"" << field.description << "\">\n";
}

/**
 * Write Filter for the current analysis inputs.
 *
 * :param vcf: Destination stream for VCF header or record text.
 * :type vcf: std::ostream&
 * :param field: VCF metadata-field definition to serialize.
 * :type field: const FilterField&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeFilter(std::ostream& vcf, const FilterField& field) {
    vcf << "##FILTER=<ID=" << field.id
        << ",Description=\"" << field.description << "\">\n";
}

}  // namespace

/**
 * Write Vcf Header for the current analysis inputs.
 *
 * :param vcf: Destination stream for VCF header or record text.
 * :type vcf: std::ostream&
 * :param scan: Discovered evidence, chromosome metadata and indexed analysis intervals.
 * :type scan: const Scan&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void writeVcfHeader(std::ostream& vcf, const Scan& scan, const Config& config) {
    vcf << "##fileformat=VCFv4.3\n";
    vcf << "##source=GRAPES-SV2-" << VERSION << "\n";
    vcf << "##reference=" << encodeText(config.reference) << "\n";
    vcf << "##grapes_sv_genotype_model=diploid_breakpoint_binomial_error_0.01\n";
    vcf << "##grapes_sv_coordinates=interbase_in_TSV_and_BED;VCF_is_1_based\n";
    vcf << "##grapes_sv_max_fragment=" << scan.maxFragment << "\n";
    vcf << "##grapes_sv_assembler=" << assemblerName(config.assembler) << "\n";
    // Only the experimental remapper is written, so default VCFs do not change
    if (config.remapper == Remapper::Chain) {
        vcf << "##grapes_sv_remapper=" << remapperName(config.remapper) << "\n";
    }

    for (size_t i = 0; i < scan.chroms.size(); ++i) {
        vcf << "##contig=<ID=" << scan.chroms[i]
            << ",length=" << scan.chromLengths[i] << ">\n";
    }
    for (const std::string& type : SYMBOLIC_TYPES) {
        vcf << "##ALT=<ID=" << type
            << ",Description=\"Structural variant " << type << "\">\n";
    }
    vcf << "##ALT=<ID=DEL:INS,"
        << "Description=\"Reference interval replaced by inserted sequence\">\n";

    for (const InfoField& field : INFO_FIELDS) {
        writeInfo(vcf, field);
    }
    for (const FilterField& field : FILTER_FIELDS) {
        writeFilter(vcf, field);
    }
    for (const FormatField& field : FORMAT_FIELDS) {
        writeFormat(vcf, field);
    }

    vcf << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" << config.sample << "\n";
}

}  // namespace sv2
