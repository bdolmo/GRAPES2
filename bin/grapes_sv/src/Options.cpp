#include "Options.h"
#include "Version.h"

#include <htslib/hts.h>
#include <omp.h>

#include <iostream>
#include <stdexcept>
#include <string>

namespace sv2 {
namespace {

const int MAX_CONTIG_LENGTH_LIMIT = 10000;
const int MAX_FERMI_OVERLAP = 63;   // limit of the library

/**
 * Require Whole Value for the current analysis inputs.
 *
 * :param name: Identifier used for the sample, field or output.
 * :type name: const std::string&
 * :param value: Value to inspect, convert or format.
 * :type value: const std::string&
 * :param used: Used supplied to this operation.
 * :type used: size_t
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 * :raises std::runtime_error: If input validation, reference access or resource allocation
 *     fails as described above.
 */
void requireWholeValue(const std::string& name, const std::string& value, size_t used) {
    if (used != value.size()) {
        throw std::runtime_error("Invalid value for " + name);
    }
}

/**
 * Parse Int for the current analysis inputs.
 *
 * :param name: Identifier used for the sample, field or output.
 * :type name: const std::string&
 * :param value: Value to inspect, convert or format.
 * :type value: const std::string&
 *
 * :returns: Parse Int for the current analysis inputs.
 * :rtype: int
 */
int parseInt(const std::string& name, const std::string& value) {
    size_t used = 0;
    int number = std::stoi(value, &used);
    requireWholeValue(name, value, used);
    return number;
}

/**
 * Parse Position for the current analysis inputs.
 *
 * :param name: Identifier used for the sample, field or output.
 * :type name: const std::string&
 * :param value: Value to inspect, convert or format.
 * :type value: const std::string&
 *
 * :returns: Parse Position for the current analysis inputs.
 * :rtype: Pos
 */
Pos parsePosition(const std::string& name, const std::string& value) {
    size_t used = 0;
    Pos number = std::stoll(value, &used);
    requireWholeValue(name, value, used);
    return number;
}

/**
 * Parse Decimal for the current analysis inputs.
 *
 * :param name: Identifier used for the sample, field or output.
 * :type name: const std::string&
 * :param value: Value to inspect, convert or format.
 * :type value: const std::string&
 *
 * :returns: Parse Decimal for the current analysis inputs.
 * :rtype: double
 */
double parseDecimal(const std::string& name, const std::string& value) {
    size_t used = 0;
    double number = std::stod(value, &used);
    requireWholeValue(name, value, used);
    return number;
}

/**
 * Parse Assembler for the current analysis inputs.
 *
 * :param value: Value to inspect, convert or format.
 * :type value: const std::string&
 *
 * :returns: Parse Assembler for the current analysis inputs.
 * :rtype: Assembler
 * :raises std::runtime_error: If input validation, reference access or resource allocation
 *     fails as described above.
 */
Assembler parseAssembler(const std::string& value) {
    if (value == "fermi") {
        return Assembler::Fermi;
    }
    if (value == "overlap") {
        return Assembler::Overlap;
    }
    throw std::runtime_error("--assembler must be fermi or overlap");
}

/**
 * The remapper named in ``--remapper``.
 *
 * :param value: Option value.
 * :type value: const std::string&
 *
 * :returns: The remapper of that name.
 * :rtype: Remapper
 * :raises std::runtime_error: If the name is not jump or chain.
 */
Remapper parseRemapper(const std::string& value) {
    if (value == "jump") {
        return Remapper::Jump;
    }
    if (value == "chain") {
        return Remapper::Chain;
    }
    throw std::runtime_error("--remapper must be jump or chain");
}

/**
 * Test whether Option holds for the supplied data.
 *
 * :param name: Identifier used for the sample, field or output.
 * :type name: const std::string&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool isOption(const std::string& name) {
    const char* const names[] = {
        "--bam", "--reference", "--sample", "--output-prefix", "--bed", "--blacklist", "--mask",
        "--threads", "--min-mapq", "--min-clip", "--min-baseq", "--min-support",
        "--min-size", "--max-size", "--cluster-window", "--max-fragment", "--min-entropy", "--min-vaf",
        "--assembler", "--assembly-window", "--min-anchor", "--min-overlap",
        "--max-reads", "--max-contigs", "--max-contig-length",
        "--assembly_max_mismatches", "--assembly_max_mismatch_rate",
        "--assembly_min_base_support", "--assembly_branch_fraction", "--remapper"
    };
    for (const char* known : names) {
        if (name == known) {
            return true;
        }
    }
    return false;
}

/**
 * Set Option for the current analysis inputs.
 *
 * :param name: Identifier used for the sample, field or output.
 * :type name: const std::string&
 * :param value: Value to inspect, convert or format.
 * :type value: const std::string&
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void setOption(const std::string& name, const std::string& value, Config& config) {
    if (name == "--bam") {
        config.bam = value;
    } else if (name == "--reference") {
        config.reference = value;
    } else if (name == "--sample") {
        config.sample = value;
    } else if (name == "--output-prefix") {
        config.outputPrefix = value;
    } else if (name == "--bed") {
        config.bed = value;
    } else if (name == "--blacklist") {
        config.blacklist = value;
    } else if (name == "--mask") {
        config.mask = value;
    } else if (name == "--threads") {
        config.threads = parseInt(name, value);
    } else if (name == "--min-mapq") {
        config.minMapq = parseInt(name, value);
    } else if (name == "--min-clip") {
        config.minClip = parseInt(name, value);
    } else if (name == "--min-baseq") {
        config.minBaseQuality = parseInt(name, value);
    } else if (name == "--min-support") {
        config.minSupport = parseInt(name, value);
    } else if (name == "--min-size") {
        config.minSize = parsePosition(name, value);
    } else if (name == "--max-size") {
        config.maxSize = parsePosition(name, value);
    } else if (name == "--cluster-window") {
        config.clusterWindow = parseInt(name, value);
    } else if (name == "--max-fragment") {
        config.maxFragment = parsePosition(name, value);
    } else if (name == "--min-entropy") {
        config.minEntropy = parseDecimal(name, value);
    } else if (name == "--min-vaf") {
        config.minVaf = parseDecimal(name, value);
    } else if (name == "--assembler") {
        config.assembler = parseAssembler(value);
    } else if (name == "--assembly-window") {
        config.assemblyWindow = parseInt(name, value);
    } else if (name == "--min-anchor") {
        config.minAnchor = parseInt(name, value);
    } else if (name == "--min-overlap") {
        config.minOverlap = parseInt(name, value);
    } else if (name == "--max-reads") {
        config.maxReads = parseInt(name, value);
    } else if (name == "--max-contigs") {
        config.maxContigs = parseInt(name, value);
    } else if (name == "--max-contig-length") {
        config.maxContigLength = parseInt(name, value);
    } else if (name == "--assembly_max_mismatches") {
        config.assemblyMaxMismatches = parseInt(name, value);
    } else if (name == "--assembly_max_mismatch_rate") {
        config.assemblyMaxMismatchRate = parseDecimal(name, value);
    } else if (name == "--assembly_min_base_support") {
        config.assemblyMinBaseSupport = parseInt(name, value);
    } else if (name == "--assembly_branch_fraction") {
        config.assemblyBranchFraction = parseDecimal(name, value);
    } else if (name == "--remapper") {
        config.remapper = parseRemapper(value);
    }
}

/**
 * Require for the current analysis inputs.
 *
 * :param isValid: Condition required for the option or input to be accepted.
 * :type isValid: bool
 * :param message: Diagnostic message used when validation fails.
 * :type message: const std::string&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 * :raises std::runtime_error: If input validation, reference access or resource allocation
 *     fails as described above.
 */
void require(bool isValid, const std::string& message) {
    if (!isValid) {
        throw std::runtime_error(message);
    }
}

/**
 * Check Options for the current analysis inputs.
 *
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: const Config&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void checkOptions(const Config& config) {
    bool hasFiles = !config.bam.empty() && !config.reference.empty();
    bool hasNames = !config.sample.empty() && !config.outputPrefix.empty();
    require(hasFiles && hasNames,
            "--bam, --reference, --sample and --output-prefix are required");

    bool hasSpaces = config.sample.find_first_of("\t\r\n ") != std::string::npos;
    require(!hasSpaces, "The sample name cannot have spaces");

    require(config.threads >= 1, "--threads must be 1 or more");
    require(config.minMapq >= 0 && config.minMapq <= 255, "--min-mapq must be 0 to 255");
    require(config.minBaseQuality >= 0 && config.minBaseQuality <= 93,
            "--min-baseq must be 0 to 93");
    require(config.minClip >= 1, "--min-clip must be 1 or more");
    require(config.minSupport >= 1, "--min-support must be 1 or more");
    require(config.clusterWindow >= 1, "--cluster-window must be 1 or more");
    require(config.minSize >= 1, "--min-size must be 1 or more");
    require(config.maxSize >= config.minSize, "--max-size cannot be lower than --min-size");
    require(config.maxFragment >= 0, "--max-fragment cannot be negative");
    require(config.minEntropy >= 0 && config.minEntropy <= 2, "--min-entropy must be 0 to 2");

    require(config.minVaf >= 0 && config.minVaf <= 1, "--min-vaf must be 0 to 1");

    require(config.minAnchor >= 16, "--min-anchor must be 16 or more");
    require(config.assemblyWindow >= config.minAnchor,
            "--assembly-window cannot be lower than --min-anchor");
    require(config.minOverlap >= 10, "--min-overlap must be 10 or more");
    require(config.maxReads >= 1, "--max-reads must be 1 or more");
    require(config.assemblyMaxMismatches >= 0, "--assembly_max_mismatches cannot be negative");
    require(config.assemblyMaxMismatches <= config.minOverlap,
            "--assembly_max_mismatches cannot exceed --min-overlap");
    require(config.assemblyMaxMismatchRate >= 0, "--assembly_max_mismatch_rate cannot be negative");
    require(config.assemblyMaxMismatchRate <= 0.25, "--assembly_max_mismatch_rate cannot exceed 0.25");
    require(config.assemblyMinBaseSupport >= 1, "--assembly_min_base_support must be 1 or more");
    require(config.assemblyBranchFraction > 0, "--assembly_branch_fraction must exceed zero");
    require(config.assemblyBranchFraction <= 0.5, "--assembly_branch_fraction cannot exceed 0.5");
    require(config.maxContigs >= 1, "--max-contigs must be 1 or more");
    require(config.maxContigLength >= 2 * config.minAnchor,
            "--max-contig-length must be at least twice --min-anchor");
    require(config.maxContigLength <= MAX_CONTIG_LENGTH_LIMIT,
            "--max-contig-length must be 10000 or less");

    if (config.assembler == Assembler::Fermi) {
        require(config.minOverlap <= MAX_FERMI_OVERLAP,
                "--min-overlap must be 63 or less with --assembler fermi");
    }
}

}  // namespace

/**
 * Read and check the options. Throws if any of them is not valid.
 *
 * :param argc: Number of command-line arguments, including the executable name.
 * :type argc: int
 * :param argv: Command-line argument vector, including the executable name.
 * :type argv: char**
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: Config&
 *
 * :returns: Read and check the options. Throws if any of them is not valid.
 * :rtype: Action
 */
Action parseOptions(int argc, char** argv, Config& config) {
    int i = 1;
    while (i < argc) {
        std::string name = argv[i];
        if (name == "--help" || name == "-h") {
            return Action::ShowHelp;
        }
        if (name == "--version") {
            return Action::ShowVersion;
        }
        require(isOption(name), "Unknown option: " + name);
        require(i + 1 < argc, "Missing value for " + name);

        setOption(name, argv[i + 1], config);
        i += 2;
    }
    checkOptions(config);
    return Action::Run;
}

/**
 * Print Help for the current analysis inputs.
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void printHelp() {
    std::cout
        << "GRAPES-SV2 " << VERSION << "\n"
        << "Usage: grapes_sv2 --bam input.bam --reference ref.fa --sample name"
        << " --output-prefix path [options]\n"
        << "  --bed FILE              Restrict discovery to padded target intervals\n"
        << "  --blacklist FILE        Exclude breakpoint positions in BED\n"
        << "  --mask FILE             Flag calls with a cut in these BED regions (MASKED)\n"
        << "  --threads INT           Candidate workers (1)\n"
        << "  --min-mapq INT          Minimum mapping quality (20)\n"
        << "  --min-clip INT          Terminal soft clip length (15)\n"
        << "  --min-baseq INT         Minimum mean clipped base quality (15)\n"
        << "  --min-support INT       Unique alternate fragments (3)\n"
        << "  --min-size INT          Minimum intrachromosomal SV size, any type (15)\n"
        << "  --max-size INT          Maximum intrachromosomal SV size (1000000)\n"
        << "  --cluster-window INT    Precise evidence clustering distance (50)\n"
        << "  --assembler NAME        fermi or overlap (fermi)\n"
        << "  --assembly-window INT   Padding at each breakend (500)\n"
        << "  --min-anchor INT        Contig anchor length on each side (30)\n"
        << "  --min-overlap INT       Minimum read overlap to assemble (25)\n"
        << "  --assembly_max_mismatches INT     Overlap substitution cap (3; overlap only)\n"
        << "  --assembly_max_mismatch_rate FLOAT Maximum overlap mismatch fraction (0.03)\n"
        << "  --assembly_min_base_support INT   Fragments required to extend a base (1)\n"
        << "  --assembly_branch_fraction FLOAT  Competing base fraction that stops extension (0.25)\n"
        << "  --remapper NAME         jump, or chain to also align contigs through the\n"
        << "                          windows of their focal interval chain (experimental) (jump)\n"
        << "  --max-reads INT         Assembly sequences per candidate (500)\n"
        << "  --max-contigs INT       Contigs per candidate (32)\n"
        << "  --max-contig-length INT Maximum assembled sequence length (2000)\n"
        << "  --max-fragment INT      Discordant FR threshold (0: robust estimate)\n"
        << "  --min-entropy FLOAT     Minimum junction-flank entropy in bits (1.0)\n"
        << "  --min-vaf FLOAT         Accept low-fraction variants from this VAF"
        << " (0: germline only)\n"
        << "  --version               Show caller and HTSlib versions\n";
}

/**
 * Print Version for the current analysis inputs.
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void printVersion() {
    std::cout << "GRAPES-SV2 " << VERSION
              << " HTSlib " << hts_version()
              << " OpenMP " << _OPENMP << "\n";
}

}  // namespace sv2
