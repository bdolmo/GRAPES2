// SnvPileup: SNVs inside a list of regions (the CNV calls of one sample).
//
// For every position of every region, the reads are piled up with the same
// HTSlib settings as pysam's AlignmentFile.pileup(stepper="samtools"), which
// GRAPES2 used before:
//   - reads that are unmapped, secondary, QC-failed or duplicates are skipped,
//     and so are reads below the minimum mapping quality and orphan pairs
//     (paired reads that are not properly paired);
//   - overlapping mates are counted once (bam_mplp_init_overlaps);
//   - at most MAX_PILEUP_DEPTH reads per position;
//   - reads whose base quality at the position is below the minimum are
//     left out of the column (deletions included).
// A position is skipped when a read of its column has a deletion, a skip or
// an insertion longer than --max_insertion. Bases with quality above the
// minimum are counted, and each base other than the reference is written
// when the position has more than --min_depth such bases and the base more
// than --min_alt_reads.
//
// Input BED: chromosome, start (0-based), end (exclusive), region name.
// Output TSV, one line per SNV: region name, position (0-based), reference
// base, alternative base, reads with the reference base, reads with the
// alternative base, reads counted at the position. Alternative bases are
// written in the order they first appear in the column.

#include <cctype>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <htslib/faidx.h>
#include <htslib/hts.h>
#include <htslib/sam.h>

// Same as pysam's pileup default (max_depth=8000)
const int MAX_PILEUP_DEPTH = 8000;

// Read flags that the pileup skips (pysam's default flag_filter)
const uint16_t SKIPPED_READ_FLAGS = BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP;


// Thresholds given on the command line
struct PileupSettings {
    int min_mapping_quality;
    int min_base_quality;
    int min_depth;
    int min_alt_reads;
    int max_insertion;
};


// One region of the input BED
struct Region {
    std::string chromosome;
    hts_pos_t start;
    hts_pos_t end;
    std::string name;
};


// What the read function of the pileup needs
struct ReadSource {
    htsFile* file;
    hts_itr_t* iterator;
    int min_mapping_quality;
};


// Count of one base in a column, kept in order of first appearance
struct BaseCount {
    char base;
    int count;
};


// Prints how to run the program.
/**
 * Print command-line usage and accepted pileup thresholds.
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void print_usage() {
    std::cerr << "Usage: SnvPileup -i BAM -g FASTA -b REGIONS.bed -o OUTPUT.tsv\n";
    std::cerr << "       [--min_mapping_quality 50] [--min_base_quality 20]\n";
    std::cerr << "       [--min_depth 30] [--min_alt_reads 10] [--max_insertion 1]\n";
}


// Reads the regions of a BED file; empty lines and header lines are skipped.
/**
 * Read named zero-based, half-open pileup intervals from a BED file.
 *
 * :param bed_path: Destination path for the generated output.
 * :type bed_path: const std::string&
 *
 * :returns: Read named zero-based, half-open pileup intervals from a BED file.
 * :rtype: std::vector<Region>
 * :raises std::runtime_error: If input validation, reference access or resource allocation
 *     fails as described above.
 */
std::vector<Region> read_regions(const std::string& bed_path) {
    std::ifstream bed_file(bed_path.c_str());
    if (!bed_file) {
        throw std::runtime_error("Cannot open regions file: " + bed_path);
    }

    std::vector<Region> regions;
    std::string line;
    while (std::getline(bed_file, line)) {
        if (line.empty()) {
            continue;
        }
        if (line[0] == '#') {
            continue;
        }
        /**
         * Fields for the current analysis inputs.
         *
         * :returns: Fields for the current analysis inputs.
         * :rtype: std::istringstream
         */
        std::istringstream fields(line);
        Region region;
        std::string start_text;
        std::string end_text;
        std::getline(fields, region.chromosome, '\t');
        std::getline(fields, start_text, '\t');
        std::getline(fields, end_text, '\t');
        std::getline(fields, region.name, '\t');
        region.start = std::atoll(start_text.c_str());
        region.end = std::atoll(end_text.c_str());
        regions.push_back(region);
    }
    return regions;
}


// Next read of the region that the pileup may use (same filters as pysam's
// "samtools" stepper). Returns the HTSlib status: < 0 when there are no more reads.
/**
 * Supply the next qualifying alignment to the HTSlib pileup callback.
 *
 * :param data: Opaque callback state providing the next alignment to the pileup engine.
 * :type data: void*
 * :param record: Alignment record to inspect; ownership remains with the caller.
 * :type record: bam1_t*
 *
 * :returns: Supply the next qualifying alignment to the HTSlib pileup callback.
 * :rtype: int
 */
int next_pileup_read(void* data, bam1_t* record) {
    ReadSource* source = static_cast<ReadSource*>(data);
    int status = 0;
    while (true) {
        status = sam_itr_next(source->file, source->iterator, record);
        if (status < 0) {
            break;
        }
        if (record->core.flag & SKIPPED_READ_FLAGS) {
            continue;
        }
        if (record->core.qual < source->min_mapping_quality) {
            continue;
        }
        bool is_paired = (record->core.flag & BAM_FPAIRED) != 0;
        bool is_proper_pair = (record->core.flag & BAM_FPROPER_PAIR) != 0;
        if (is_paired && !is_proper_pair) {
            continue;
        }
        break;
    }
    return status;
}


// Base quality of a pileup entry; 0 when the read has no base there.
/**
 * Return the base quality of a read at its current pileup query position.
 *
 * :param entry: Single read observation in the current pileup column.
 * :type entry: const bam_pileup1_t*
 *
 * :returns: The base quality of a read at its current pileup query position.
 * :rtype: int
 */
int pileup_base_quality(const bam_pileup1_t* entry) {
    if (entry->qpos < entry->b->core.l_qseq) {
        uint8_t* qualities = bam_get_qual(entry->b);
        return qualities[entry->qpos];
    }
    return 0;
}


// True when a read kept in the column has a deletion, a skip or a long insertion.
/**
 * Test whether a pileup column contains an excluded indel or reference skip.
 *
 * :param column: Pileup entries at one reference position.
 * :type column: const bam_pileup1_t*
 * :param n_reads: Number of pileup entries in the current column.
 * :type n_reads: int
 * :param settings: Mapping, base-quality, depth and allele-count thresholds for pileup.
 * :type settings: const PileupSettings&
 *
 * :returns: True when the condition described above holds; otherwise false.
 * :rtype: bool
 */
bool column_has_indel_or_skip(const bam_pileup1_t* column, int n_reads, const PileupSettings& settings) {
    for (int i = 0; i < n_reads; i++) {
        const bam_pileup1_t* entry = &column[i];
        if (pileup_base_quality(entry) < settings.min_base_quality) {
            continue;
        }
        if (entry->is_del) {
            return true;
        }
        if (entry->is_refskip) {
            return true;
        }
        if (entry->indel > settings.max_insertion) {
            return true;
        }
    }
    return false;
}


// Adds one read of a base to the counts (in order of first appearance).
/**
 * Increment the matching alternative-nucleotide count.
 *
 * :param base_counts: Alternative-base counts accumulated for the current pileup column.
 * :type base_counts: std::vector<BaseCount>&
 * :param base: Nucleotide base or anchor allele used by the sequence operation.
 * :type base: char
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void add_base(std::vector<BaseCount>& base_counts, char base) {
    for (size_t i = 0; i < base_counts.size(); i++) {
        if (base_counts[i].base == base) {
            base_counts[i].count++;
            return;
        }
    }
    BaseCount new_count;
    new_count.base = base;
    new_count.count = 1;
    base_counts.push_back(new_count);
}


// Counts the bases above the minimum quality in a column. Returns the depth.
/**
 * Accumulate high-quality nucleotide counts from one pileup column.
 *
 * :param column: Pileup entries at one reference position.
 * :type column: const bam_pileup1_t*
 * :param n_reads: Number of pileup entries in the current column.
 * :type n_reads: int
 * :param settings: Mapping, base-quality, depth and allele-count thresholds for pileup.
 * :type settings: const PileupSettings&
 * :param base_counts: Alternative-base counts accumulated for the current pileup column.
 * :type base_counts: std::vector<BaseCount>&
 *
 * :returns: Accumulate high-quality nucleotide counts from one pileup column.
 * :rtype: int
 */
int count_column_bases(const bam_pileup1_t* column, int n_reads, const PileupSettings& settings,
                       std::vector<BaseCount>& base_counts) {
    int depth = 0;
    for (int i = 0; i < n_reads; i++) {
        const bam_pileup1_t* entry = &column[i];
        // The column keeps bases of quality min_base_quality or more, but
        // only bases above it are counted (as GRAPES2 always did)
        int quality = pileup_base_quality(entry);
        if (quality <= settings.min_base_quality) {
            continue;
        }
        uint8_t* sequence = bam_get_seq(entry->b);
        char base = seq_nt16_str[bam_seqi(sequence, entry->qpos)];
        base = static_cast<char>(std::toupper(static_cast<unsigned char>(base)));
        add_base(base_counts, base);
        depth++;
    }
    return depth;
}


// Reference bases of a region, in upper case.
/**
 * Fetch the reference sequence covering the requested pileup interval.
 *
 * :param fasta: Indexed reference FASTA matching the alignments and selected genome build.
 * :type fasta: faidx_t*
 * :param region: Genomic interval selected for SNV pileup or evidence extraction.
 * :type region: const Region&
 *
 * :returns: Fetch the reference sequence covering the requested pileup interval.
 * :rtype: std::string
 * :raises std::runtime_error: If input validation, reference access or resource allocation
 *     fails as described above.
 */
std::string reference_bases(faidx_t* fasta, const Region& region) {
    hts_pos_t length = 0;
    char* bases = faidx_fetch_seq64(fasta, region.chromosome.c_str(), region.start, region.end - 1, &length);
    if (bases == NULL) {
        throw std::runtime_error("Cannot read the reference of " + region.chromosome);
    }
    /**
     * Decode the read sequence in the orientation stored in the BAM.
     *
     * :returns: Decode the read sequence in the orientation stored in the BAM.
     * :rtype: std::string
     */
    std::string sequence(bases, length);
    free(bases);
    for (size_t i = 0; i < sequence.size(); i++) {
        sequence[i] = static_cast<char>(std::toupper(static_cast<unsigned char>(sequence[i])));
    }
    return sequence;
}


// Writes the SNVs of one column.
/**
 * Write qualifying alternative-base observations from one pileup column.
 *
 * :param output: Destination stream receiving the generated evidence rows.
 * :type output: std::ofstream&
 * :param region: Genomic interval selected for SNV pileup or evidence extraction.
 * :type region: const Region&
 * :param position: Reference or window position in the coordinate system of the operation.
 * :type position: hts_pos_t
 * :param reference_base: Reference nucleotide at the current pileup position.
 * :type reference_base: char
 * :param base_counts: Alternative-base counts accumulated for the current pileup column.
 * :type base_counts: const std::vector<BaseCount>&
 * :param depth: Read depth used by the calculation.
 * :type depth: int
 * :param settings: Mapping, base-quality, depth and allele-count thresholds for pileup.
 * :type settings: const PileupSettings&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void write_column_snvs(std::ofstream& output, const Region& region, hts_pos_t position, char reference_base,
                       const std::vector<BaseCount>& base_counts, int depth, const PileupSettings& settings) {
    if (depth <= settings.min_depth) {
        return;
    }
    int reference_depth = 0;
    for (size_t i = 0; i < base_counts.size(); i++) {
        if (base_counts[i].base == reference_base) {
            reference_depth = base_counts[i].count;
        }
    }
    for (size_t i = 0; i < base_counts.size(); i++) {
        if (base_counts[i].base == reference_base) {
            continue;
        }
        if (base_counts[i].count <= settings.min_alt_reads) {
            continue;
        }
        output << region.name << "\t" << position << "\t" << reference_base << "\t";
        output << base_counts[i].base << "\t" << reference_depth << "\t";
        output << base_counts[i].count << "\t" << depth << "\n";
    }
}


// Piles up the reads of one region and writes its SNVs.
/**
 * Pile up one genomic interval and write supported alternative SNVs.
 *
 * :param bam_file: Open HTSlib alignment stream supplying the pileup reads.
 * :type bam_file: htsFile*
 * :param index: Search index or HTSlib alignment index used to locate matching
 *     observations.
 * :type index: hts_idx_t*
 * :param header: Borrowed HTSlib alignment header used to resolve contig identifiers.
 * :type header: sam_hdr_t*
 * :param fasta: Indexed reference FASTA matching the alignments and selected genome build.
 * :type fasta: faidx_t*
 * :param region: Genomic interval selected for SNV pileup or evidence extraction.
 * :type region: const Region&
 * :param settings: Mapping, base-quality, depth and allele-count thresholds for pileup.
 * :type settings: const PileupSettings&
 * :param output: Destination stream receiving the generated evidence rows.
 * :type output: std::ofstream&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 * :raises std::runtime_error: If input validation, reference access or resource allocation
 *     fails as described above.
 */
void region_snvs(htsFile* bam_file, hts_idx_t* index, sam_hdr_t* header, faidx_t* fasta,
                 const Region& region, const PileupSettings& settings, std::ofstream& output) {
    int tid = sam_hdr_name2tid(header, region.chromosome.c_str());
    if (tid < 0) {
        return;
    }
    if (region.end <= region.start) {
        return;
    }
    std::string reference = reference_bases(fasta, region);

    ReadSource source;
    source.file = bam_file;
    source.iterator = sam_itr_queryi(index, tid, region.start, region.end);
    source.min_mapping_quality = settings.min_mapping_quality;
    if (source.iterator == NULL) {
        throw std::runtime_error("Cannot query region " + region.name);
    }

    void* sources[1];
    sources[0] = &source;
    bam_mplp_t pileup = bam_mplp_init(1, next_pileup_read, sources);
    bam_mplp_init_overlaps(pileup);
    bam_mplp_set_maxcnt(pileup, MAX_PILEUP_DEPTH);

    int column_tid = 0;
    hts_pos_t position = 0;
    int n_reads = 0;
    const bam_pileup1_t* column = NULL;
    while (bam_mplp64_auto(pileup, &column_tid, &position, &n_reads, &column) > 0) {
        if (position < region.start) {
            continue;
        }
        if (position >= region.end) {
            continue;
        }
        if (position - region.start >= static_cast<hts_pos_t>(reference.size())) {
            continue;
        }
        if (column_has_indel_or_skip(column, n_reads, settings)) {
            continue;
        }
        std::vector<BaseCount> base_counts;
        int depth = count_column_bases(column, n_reads, settings, base_counts);
        char reference_base = reference[position - region.start];
        write_column_snvs(output, region, position, reference_base, base_counts, depth, settings);
    }

    bam_mplp_destroy(pileup);
    hts_itr_destroy(source.iterator);
}


// Reads an integer option value; stops the program when it is missing.
/**
 * Parse the integer argument following the current option.
 *
 * :param argc: Number of command-line arguments, including the executable name.
 * :type argc: int
 * :param argv: Command-line argument vector, including the executable name.
 * :type argv: char**
 * :param i: Zero-based argument or iteration index; advanced when an option value is
 *     consumed.
 * :type i: int&
 *
 * :returns: Parse the integer argument following the current option.
 * :rtype: int
 */
int integer_option(int argc, char** argv, int& i) {
    if (i + 1 >= argc) {
        print_usage();
        std::exit(1);
    }
    i++;
    return std::atoi(argv[i]);
}


/**
 * Parse command-line settings and execute this native analysis program.
 *
 * :param argc: Number of command-line arguments, including the executable name.
 * :type argc: int
 * :param argv: Command-line argument vector, including the executable name.
 * :type argv: char**
 *
 * :returns: Parse command-line settings and execute this native analysis program.
 * :rtype: int
 */
int main(int argc, char** argv) {
    std::string bam_path;
    std::string fasta_path;
    std::string bed_path;
    std::string output_path;
    PileupSettings settings;
    settings.min_mapping_quality = 50;
    settings.min_base_quality = 20;
    settings.min_depth = 30;
    settings.min_alt_reads = 10;
    settings.max_insertion = 1;

    for (int i = 1; i < argc; i++) {
        std::string option = argv[i];
        bool has_value = i + 1 < argc;
        if (option == "-i" && has_value) {
            i++;
            bam_path = argv[i];
        } else if (option == "-g" && has_value) {
            i++;
            fasta_path = argv[i];
        } else if (option == "-b" && has_value) {
            i++;
            bed_path = argv[i];
        } else if (option == "-o" && has_value) {
            i++;
            output_path = argv[i];
        } else if (option == "--min_mapping_quality") {
            settings.min_mapping_quality = integer_option(argc, argv, i);
        } else if (option == "--min_base_quality") {
            settings.min_base_quality = integer_option(argc, argv, i);
        } else if (option == "--min_depth") {
            settings.min_depth = integer_option(argc, argv, i);
        } else if (option == "--min_alt_reads") {
            settings.min_alt_reads = integer_option(argc, argv, i);
        } else if (option == "--max_insertion") {
            settings.max_insertion = integer_option(argc, argv, i);
        } else {
            print_usage();
            return 1;
        }
    }
    if (bam_path.empty() || fasta_path.empty() || bed_path.empty() || output_path.empty()) {
        print_usage();
        return 1;
    }

    std::vector<Region> regions = read_regions(bed_path);

    htsFile* bam_file = hts_open(bam_path.c_str(), "r");
    if (bam_file == NULL) {
        std::cerr << "Cannot open " << bam_path << "\n";
        return 1;
    }
    sam_hdr_t* header = sam_hdr_read(bam_file);
    hts_idx_t* index = sam_index_load(bam_file, bam_path.c_str());
    faidx_t* fasta = fai_load(fasta_path.c_str());
    if (header == NULL || index == NULL || fasta == NULL) {
        std::cerr << "Cannot read the header, index or reference of " << bam_path << "\n";
        return 1;
    }

    std::ofstream output(output_path.c_str());
    if (!output) {
        std::cerr << "Cannot write " << output_path << "\n";
        return 1;
    }
    for (size_t i = 0; i < regions.size(); i++) {
        region_snvs(bam_file, index, header, fasta, regions[i], settings, output);
    }
    output.close();

    fai_destroy(fasta);
    hts_idx_destroy(index);
    sam_hdr_destroy(header);
    hts_close(bam_file);
    return 0;
}
