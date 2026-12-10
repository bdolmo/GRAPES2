#include <iostream>
#include <string.h>
#include <fstream>
#include <vector>
#include <map>
#include <algorithm>
#include <cstdint>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <cctype>
#include <cstdlib>

#include <htslib/sam.h>

#include "BamReader.h"
#include "ExtractDepth.h"
#include "bed_t.h"
#include "sample_metrics_region_t.h"

// Decompressed BAM blocks kept in memory: neighbouring targets share blocks,
// and each target is a separate index query
const int BGZF_BLOCK_CACHE_BYTES = 64 * 1024 * 1024;

// Chromosomes 1 to LAST_AUTOSOME are autosomes
const int LAST_AUTOSOME = 22;

 /**
  * Return the total read count recorded by target extraction.
  *
  * :returns: The total read count recorded by target extraction.
  * :rtype: int
  */
 int ExtractDepth::getTotalReads() {
	return totalReads;
 }
 /**
  * Return the chromosome X read count recorded by target extraction.
  *
  * :returns: The chromosome X read count recorded by target extraction.
  * :rtype: int
  */
 int ExtractDepth::getTotalReadsX() {
	return totalReadsX;
 }
 /**
  * Return the mean target base coverage.
  *
  * :returns: The mean target base coverage.
  * :rtype: double
  */
 double ExtractDepth::getMeanCov() {
	return meanCov;
 }
 /**
  * Return the mean chromosome X target base coverage.
  *
  * :returns: The mean chromosome X target base coverage.
  * :rtype: double
  */
 double ExtractDepth::getMeanCovX() {
	return meanCovX;
 }
 /**
  * Return the mean target read count across extracted intervals.
  *
  * :returns: The mean target read count across extracted intervals.
  * :rtype: double
  */
 double ExtractDepth::getMeanCount() {
	return meanCount;
 }
 /**
  * Return the mean chromosome X target read count.
  *
  * :returns: The mean chromosome X target read count.
  * :rtype: double
  */
 double ExtractDepth::getMeanCountX() {
	return meanCountX;
 }
 /**
  * Return the mean paired-read insert size.
  *
  * :returns: The mean paired-read insert size.
  * :rtype: double
  */
 double ExtractDepth::getMeanInsertSize() {
	return meanIsize;
 }
 /**
  * Return the standard deviation of paired-read insert sizes.
  *
  * :returns: The standard deviation of paired-read insert sizes.
  * :rtype: double
  */
 double ExtractDepth::getStdDevInsertSize() {
	return stdDevIsize;
 }

 /**
  * Enable or disable autosomal coverage accumulation during target extraction.
  *
  * :param value: Enable the behaviour described above when true; disable it when false.
  * :type value: bool
  *
  * :returns: No return value; state changes or output are described above.
  * :rtype: void
  */
 void ExtractDepth::setAutosomalCoverage(bool value) {
	extractAutosomalCoverage = value;
 }

 // True for chromosomes 1 to 22, with or without the "chr" prefix
 /**
  * Test whether the chromosome name denotes one of chromosomes 1 through 22.
  *
  * :param chromosome: Chromosome name, with or without the chr prefix where supported.
  * :type chromosome: const std::string&
  *
  * :returns: True when the condition described above holds; otherwise false.
  * :rtype: bool
  */
 bool isAutosome(const std::string& chromosome) {
	std::string name = chromosome;
	if (name.compare(0, 3, "chr") == 0) {
		name = name.substr(3);
	}
	if (name.empty() || name.size() > 2) {
		return false;
	}
	// "01" is not chromosome 1 (GRAPES2 compares the names as text)
	if (name[0] == '0') {
		return false;
	}
	for (size_t i = 0; i < name.size(); i++) {
		if (!isdigit(static_cast<unsigned char>(name[i]))) {
			return false;
		}
	}
	int number = atoi(name.c_str());
	if (number < 1) {
		return false;
	}
	if (number > LAST_AUTOSOME) {
		return false;
	}
	return true;
 }

 /**
  * Count target reads and optionally extract per-base and autosomal coverage.
  *
  * :param mapSummaryCount: Per-target sample read-count summaries populated by extraction.
  * :type mapSummaryCount: std::map<std::string, std::vector<sample_metrics_region_t>>&
  * :param mapSummaryCoverage: Per-target sample base-coverage summaries populated by
  *     extraction.
  * :type mapSummaryCoverage: std::map<std::string, std::vector<sample_metrics_region_t>>&
  *
  * :returns: No return value; state changes or output are described above.
  * :rtype: void
  * :raises std::runtime_error: If input validation, reference access or resource allocation
  *     fails as described above.
  */
 void ExtractDepth::extract ( std::map<std::string, std::vector<sample_metrics_region_t>>& mapSummaryCount, std::map<std::string, std::vector<sample_metrics_region_t>>& mapSummaryCoverage) {

	/**
	 * Br for the current analysis inputs.
	 *
	 * :returns: Br for the current analysis inputs.
	 * :rtype: BamReader
	 */
	BamReader br(sampleNamePath, genome);
	br.EnableBlockCache(BGZF_BLOCK_CACHE_BYTES);
	/**
	 * Record for the current analysis inputs.
	 *
	 * :returns: Record for the current analysis inputs.
	 * :rtype: std::unique_ptr<bam1_t, decltype(&bam_destroy1)>
	 */
	std::unique_ptr<bam1_t, decltype(&bam_destroy1)> record(bam_init1(), bam_destroy1);
	if (!record) {
		throw std::runtime_error("Cannot allocate alignment record");
	}

	std::ofstream coverageStream;
	std::string covFile = outdir + "/" + sampleName + "_coverage.bed";
	if (extractCoverage == true) {
		coverageStream.open (covFile, std::ofstream::out);
	}

	std::ofstream countStream;
	std::string countFile = outdir + "/" + sampleName + "_counts.bed";
	std::ofstream isizeStream;
	std::string isizeFile = outdir + "/" + sampleName + "_isizes.bed";
	if (extractCounts == true) {
		countStream.open (countFile, std::ofstream::out);
		isizeStream.open (isizeFile, std::ofstream::out);
	}

	totalReads  = 0;
	totalReadsX = 0;
	// Per-base depth is computed for -d (written per base) and -a (only summed)
	const bool computeCoverage = extractCoverage || extractAutosomalCoverage;
	uint64_t autosomal_coverage_sum = 0;
	uint64_t autosomal_bases = 0;

	uint64_t covered_bases = 0;
	std::vector<int> count_vec;

	uint64_t covered_basesX = 0;
	std::vector<int> count_vecX;

	std::vector<double> isize_vec;
	int sumIsizes= 0;
	int64_t sumCov = 0;
	int sumCount = 0;

	int64_t sumCovX = 0;
	int sumCountX= 0;

	meanIsize  = 0.00;
	stdDevIsize= 0.00;
	meanCov = 0.00;
	meanCovX = 0.00;
	meanCount = 0.00;
	meanCountX = 0.00;

	for (auto& l : RegionsVector ) {

		const bool is_chrX = l.chr == "23" || l.chr == "chr23" || l.chr == "X" || l.chr == "chrX";
		const std::string coverage_fields = "\t" + l.info + "\t" + std::to_string(l.gc) + "\t" + std::to_string(l.map) + "\t";

		br.SetRegion(l.chr, l.start, l.end);
		int count  = 0;
		int countX = 0;
		int multimaps = 0;
		std::vector<int> insert_sizes;
		double mean_isize;
		int sum = 0;
	    int maxISize = 1000;
		double accum = 0.0;

		std::vector<int> Positions;
		int readSize = 0;
		while (br.GetNextRawRecord(record.get())) {
			const bam1_core_t& core = record->core;
			totalReads++;

			if (is_chrX) {
				totalReadsX++;
			}
			if (computeCoverage == true) {
				readSize = core.l_qseq;
				int pos = core.pos;
				Positions.push_back(pos);
			}
			if (extractCounts == true) {
				if (is_chrX) {
 			       	countX++;
			  }
				else{
			       	count++;
				}

			  // Match SeqLib::FullInsertSize, rather than changing to BAM TLEN.
			  hts_pos_t Isize = 0;
			  if (core.tid == core.mtid && (core.flag & BAM_FPAIRED) &&
			      !(core.flag & (BAM_FUNMAP | BAM_FMUNMAP))) {
			      Isize = std::abs(core.pos - core.mpos) +
			          bam_cigar2qlen(core.n_cigar, bam_get_cigar(record.get()));
			  }

			  if (Isize < maxISize) {
			     insert_sizes.push_back(Isize);
			     sum+=Isize;
			  }
			  if (core.qual == 0) {
			      multimaps++;
			  }
			}
		}
		if (computeCoverage == true) {
			const bool is_autosome = isAutosome(l.chr);
			// Keep the existing inclusive endpoints and final-read length so this
			// optimization produces the same coverage as the original loop.
			const int64_t region_size = static_cast<int64_t>(l.end) - l.start + 1;
			std::vector<int> coverage_changes(region_size + 1, 0);
			for (const auto p : Positions) {
				const int64_t begin = std::max<int64_t>(p, l.start);
				const int64_t end = std::min<int64_t>(static_cast<int64_t>(p) + readSize, l.end);
				if (begin <= end) {
					++coverage_changes[begin - l.start];
					--coverage_changes[end - l.start + 1];
				}
			}
			int depth = 0;
			for (int i = l.start; i<=l.end; i++) {
				depth += coverage_changes[i - l.start];

				if (is_chrX) {
					sumCovX+=depth;
					++covered_basesX;
				}
				else {
					sumCov+=depth;
					++covered_bases;
				}
				if (is_autosome) {
					autosomal_coverage_sum += depth;
					++autosomal_bases;
				}
				if (extractCoverage == true) {
					coverageStream << l.chr << "\t" << i << "\t" << i+1 << coverage_fields << depth << "\n";
				}
			}
		}
		if (extractCounts == true) {

			mean_isize =  sum / (double)insert_sizes.size();
			double percMultimaps = 0.00;

			if (is_chrX) {
				sumCountX+=countX;
				count_vecX.push_back(countX);
				percMultimaps = (multimaps/ (double) countX) * (double) 100;
				countStream << l.chr << "\t" << l.start << "\t" << l.end << "\t" << l.info << "\t" <<  std::to_string(l.gc) <<  "\t" <<  std::to_string(l.map) << "\t" << countX  << "\n";
			}
			else {
				sumCount+=count;
				count_vec.push_back(count);
				percMultimaps = (multimaps/ (double) count) * (double) 100;
				countStream << l.chr << "\t" << l.start << "\t" << l.end << "\t" << l.info << "\t" <<  std::to_string(l.gc) <<  "\t" <<  std::to_string(l.map) << "\t" << count  << "\n";
			}

			for (auto& i : insert_sizes) {
				sumIsizes+=i;
				isize_vec.push_back(i);
		    		accum += (i - mean_isize) * (i - mean_isize);
			}
			double stdev = sqrt(accum / (double)(insert_sizes.size()-1));
			isizeStream << l.chr << "\t" << l.start << "\t" << l.end << "\t" << l.info << "\t" <<  std::to_string(l.gc) <<  "\t" <<  std::to_string(l.map) << "\t" << mean_isize << "\t" << stdev  << "\n";
		}
	}
	if (extractCounts == true) {
		meanIsize  =  (double)sumIsizes / isize_vec.size();
		meanCount  = sumCount / (double)count_vec.size();
		meanCountX = sumCountX / (double)count_vecX.size();

		double accum = 0.0;
		for (auto& i : isize_vec) {
		 	accum += (i - meanIsize) * (i - meanIsize);
		}
		stdDevIsize = sqrt(accum / (double)isize_vec.size()-1);

	}
	if (extractCoverage == true) {
		meanCov  = sumCov/(double)covered_bases;
		meanCovX = sumCovX/(double)covered_basesX;
	}
	if (extractAutosomalCoverage == true) {
		std::string autosomalFile = outdir + "/" + sampleName + "_autosomal_coverage.txt";
		/**
		 * Autosomal Stream for the current analysis inputs.
		 *
		 * :returns: Autosomal Stream for the current analysis inputs.
		 * :rtype: std::ofstream
		 */
		std::ofstream autosomalStream(autosomalFile);
		autosomalStream << autosomal_coverage_sum << "\t" << autosomal_bases << "\n";
	}
 }
