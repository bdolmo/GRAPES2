#include <string>
#include <iostream>
#include <vector>
#include <map>
#include <tuple>

#include "sample_metrics_t.h"
#include "sample_metrics_region_t.h"
#include "bed_t.h"

class ExtractDepth {

	// Methods
	public:
		// Constructor
		/**
		 * Initialize Extract Depth and retain the supplied inputs.
		 *
		 * :param _RegionsVector: Target intervals retained by the depth extractor.
		 * :type _RegionsVector: std::vector<bed_t>&
		 * :param _sampleNamePath: Path to the alignment file associated with the sample.
		 * :type _sampleNamePath: string&
		 * :param _sampleName: Sample identifier used in output table columns.
		 * :type _sampleName: string&
		 * :param _genome: Indexed reference FASTA used for CRAM decoding and reference access.
		 * :type _genome: string&
		 * :param _is_first: Whether this sample writes shared table or interval metadata.
		 * :type _is_first: bool
		 * :param _extractCounts: Enable per-target read-count extraction.
		 * :type _extractCounts: bool
		 * :param _extractCoverage: Enable per-base target coverage extraction.
		 * :type _extractCoverage: bool
		 * :param _mapSummaryCount: Per-target read-count summaries associated with the run.
		 * :type _mapSummaryCount: map<std::string, vector<sample_metrics_region_t>>&
		 * :param _mapSummaryCoverage: Per-target base-coverage summaries associated with the run.
		 * :type _mapSummaryCoverage: map<std::string, vector<sample_metrics_region_t>>&
		 * :param _outdir: Directory receiving the sample extraction outputs.
		 * :type _outdir: std::string
		 *
		 * :returns: No return value; state changes or output are described above.
		 * :rtype: None
		 */
		ExtractDepth( std::vector<bed_t>&, std::string&, std::string&, std::string&,  bool, bool, bool, std::map<std::string, std::vector<sample_metrics_region_t>>&, std::map<std::string,	std::vector<sample_metrics_region_t>>&, std::string  );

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
		 */
		void extract(std::map<std::string, std::vector<sample_metrics_region_t>>&, std::map<std::string, std::vector<sample_metrics_region_t>>& );

		// Also sum the per-base coverage of the autosomal target bases and
		// write it to <sample>_autosomal_coverage.txt (sum and number of bases)
		/**
		 * Enable or disable autosomal coverage accumulation during target extraction.
		 *
		 * :param value: Enable the behaviour described above when true; disable it when false.
		 * :type value: bool
		 *
		 * :returns: No return value; state changes or output are described above.
		 * :rtype: void
		 */
		void setAutosomalCoverage(bool value);

		// Getters
		/**
		 * Return the total read count recorded by target extraction.
		 *
		 * :returns: The total read count recorded by target extraction.
		 * :rtype: int
		 */
		int getTotalReads();
		/**
		 * Return the chromosome X read count recorded by target extraction.
		 *
		 * :returns: The chromosome X read count recorded by target extraction.
		 * :rtype: int
		 */
		int getTotalReadsX();
		/**
		 * Return the mean target read count across extracted intervals.
		 *
		 * :returns: The mean target read count across extracted intervals.
		 * :rtype: double
		 */
		double getMeanCount();
		/**
		 * Return the mean chromosome X target read count.
		 *
		 * :returns: The mean chromosome X target read count.
		 * :rtype: double
		 */
		double getMeanCountX();
		/**
		 * Return the mean target base coverage.
		 *
		 * :returns: The mean target base coverage.
		 * :rtype: double
		 */
		double getMeanCov();
		/**
		 * Return the mean chromosome X target base coverage.
		 *
		 * :returns: The mean chromosome X target base coverage.
		 * :rtype: double
		 */
		double getMeanCovX();
		/**
		 * Return the mean paired-read insert size.
		 *
		 * :returns: The mean paired-read insert size.
		 * :rtype: double
		 */
		double getMeanInsertSize();
		/**
		 * Return the standard deviation of paired-read insert sizes.
		 *
		 * :returns: The standard deviation of paired-read insert sizes.
		 * :rtype: double
		 */
		double getStdDevInsertSize();
		
	private:
		std::vector<bed_t> RegionsVector;
		std::string sampleNamePath;
		std::string sampleName;
		std::string genome;
		bool is_first;
		bool extractCounts;
		bool extractCoverage;
		bool extractAutosomalCoverage;
		std::map<std::string, std::vector<sample_metrics_region_t>> mapSummaryCount;
		std::map<std::string, std::vector<sample_metrics_region_t>> mapSummaryCoverage;
		std::string outdir;

		int totalReads;
		int totalReadsX;
		double meanCount;
		double meanCountX;
		double meanCov;
		double meanCovX;
		double meanIsize;
		double stdDevIsize;
};
