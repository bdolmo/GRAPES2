#include <iostream>
#include <string.h>
#include <fstream>
#include <vector>
#include <map>
#include <sstream>
#include <algorithm>
#include <ctime>
#include <memory>
#include <tuple>

// Boost library
#include <boost/program_options.hpp>
#include <boost/iterator/transform_iterator.hpp>
#include <boost/algorithm/string/replace.hpp>
#include <boost/algorithm/string.hpp>

#include <htslib/faidx.h>
#include <htslib/hts.h>

#if HTS_VERSION < 101700
#error "TargetDepth requires HTSlib 1.17 or newer"
#endif

#include "ExtractDepth.h"
#include "sample_metrics_t.h"
#include "sample_metrics_region_t.h"
#include "bed_t.h"

using namespace std;
namespace po = boost::program_options;


/**
 * Extract the filename component of an alignment path.
 *
 * :param s: S supplied to this operation.
 * :type s: const string&
 *
 * :returns: Extract the filename component of an alignment path.
 * :rtype: string
 */
string getFileName(const string& s);
/**
 * Split text into fields using the requested separator.
 *
 * :param original: Original std::string const value compared, combined or updated by this
 *     operation.
 * :type original: std::string const&
 * :param separator: Text inserted between consecutive output items.
 * :type separator: char
 *
 * :returns: Split text into fields using the requested separator.
 * :rtype: vector<string>
 */
vector<string> split( std::string const& original, char separator );
/**
 * Read target BED records into the caller-provided interval vector.
 *
 * :param bed: Path to the BED intervals used by this operation.
 * :type bed: std::string&
 * :param RegionsVector: Target intervals used for depth extraction.
 * :type RegionsVector: vector<bed_t>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void bed2Vector( std::string& bed, vector<bed_t>& RegionsVector);
/**
 * Format an integer as decimal text.
 *
 * :param a: A supplied to this operation.
 * :type a: int&
 *
 * :returns: Format an integer as decimal text.
 * :rtype: std::string
 */
std::string IntToString ( int& );

/**
 * Print the HTSlib version linked into TargetDepth.
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void printHTSLibVersion() {
	std::cout << "HTSlib: " << hts_version() << "\n"
	          << "libdeflate: " << ((hts_features() & HTS_FEATURE_LIBDEFLATE) ? "yes" : "no") << "\n";
}

// Declaring Constructor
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
ExtractDepth::ExtractDepth(std::vector<bed_t>& _RegionsVector, string& _sampleNamePath, string& _sampleName, string& _genome,  bool _is_first, bool _extractCounts, bool _extractCoverage, map<std::string, vector<sample_metrics_region_t>>&  _mapSummaryCount, map<std::string, vector<sample_metrics_region_t>>& _mapSummaryCoverage, std::string _outdir ) {
	RegionsVector = _RegionsVector;
	sampleNamePath = _sampleNamePath;
	sampleName = _sampleName;
	genome = _genome;
	is_first = _is_first;
 	extractCounts = _extractCounts;
	extractCoverage = _extractCoverage;
	extractAutosomalCoverage = false;
	mapSummaryCount= _mapSummaryCount;
	mapSummaryCoverage= _mapSummaryCoverage;
	outdir = _outdir;
}

/**
 * Parse command-line settings and execute this native analysis program.
 *
 * :param argc: Number of command-line arguments, including the executable name.
 * :type argc: int
 * :param argv: Command-line argument vector, including the executable name.
 * :type argv: char* []
 *
 * :returns: Parse command-line settings and execute this native analysis program.
 * :rtype: int
 */
int main (int argc, char* argv[]) {

	string bam_file;
	string sample_file;
	string reference;
	string bed;
	string outdir;

	bool extractCoverage;
	bool extractCounts;
	bool extractAutosomalCoverage = false;

	po::options_description description("\n Program: TargetDepth: A simple tool for extracting read depth from a list of BAM files \n Contact: bdelolmo@gencardio.com \n Usage");
	description.add_options()
	    ("input,i", po::value<std::string>(&bam_file), "BAM file as a single input")
	    ("list,l", po::value<std::string>(&sample_file), "File specifying multiple BAMs (with paths)")
	    ("genome,g", po::value<std::string>(&reference)->required(), "Genome reference FASTA")
	    ("bed,b", po::value<std::string>(&bed)->required(), "BED region file")
	    ("outdir,o", po::value<std::string>(&outdir)->default_value("."), "Output directory")
	    ("depth,d", "Extract per-base coverage")
	    ("counts,c", "Extract toal read count per region")
	    ("autosomal_coverage,a", "Sum the per-base coverage of the autosomal target bases, without writing per-base lines")
	    ("version,V", "Display HTSlib version and libdeflate support")
	    ("help,h", "Display help message\n");

	po::variables_map vm;
	po::positional_options_description input_options;
	po::store(po::parse_command_line(argc, argv, description), vm);
	po::store(po::command_line_parser(argc, argv).options(description).positional(input_options).run(), vm);
	time_t now = time(0);
	// convert now to string form
	char* dt = ctime(&now);
	try {

		if(vm.count("help")){
			std::cout << description;
			return 0;
		}
		if(vm.count("version")){
			printHTSLibVersion();
			return 0;
		}
		if(vm.count("depth")){
			extractCoverage = true;
		}
		else {
			extractCoverage = false;
		}
		if(vm.count("autosomal_coverage")){
			extractAutosomalCoverage = true;
		}
		if(vm.count("counts")){
			extractCounts = true;
		}
		else {
			extractCounts = false;
		}
	        po::notify(vm);
		if(vm.count("input") && vm.count("list")) {
			cout << endl << " ERROR: choose between -i (for single BAM) or -l (for list of BAMs)" << endl;
			return 0;
		}
		else if(vm.count("input")){

		}
		else if(vm.count("list")){

		}
		else {
			cout << " ERROR: Missing input BAM/s. Please use -i option for single BAM or -l for multiple BAMs" << endl;
		}
		if(vm.count("bed")){

		}
		else {
			cout << " ERROR: Missing a BED regions file" << endl;
		}
		if(vm.count("genome")){

		}
		else {
			cout << " ERROR: Missing Reference Genome file in FASTA format" << endl;
		}

	} catch (po::error& e) {
		std::cout << description;
 		return 1;
	}
	std::unique_ptr<faidx_t, decltype(&fai_destroy)> ref(fai_load(reference.c_str()), fai_destroy);
	if (!ref) {
		cout << " ERROR: please provide a valid Genome file in FASTA format" << endl;
		return 1;
	}

	if (extractCoverage == false && extractCounts == false) {
		cout << "\nERROR: please provide -d (coverage per base) and/or -c (read count) depth extraction" << endl << description << endl;
		return 0;
	}
	std::cout << endl << " Executing TargetDepth on " << dt << endl;
	if(extractCoverage == true) {
		std::cout <<   " INFO: Extract coverage: true "  << endl;
	}
	if (extractCounts == true) {
		std::cout <<  " INFO: Extract counts: true "  << endl;
	}
	std::cout << " INFO: Reference Genome: " << reference << endl;
	std::cout << " INFO: BED region file: " << bed << endl;
	printHTSLibVersion();

	// Getting samples from file
	vector<string> samplePaths;

	if (vm.count("list")) {
		std::cout <<  " INFO: list of BAM Files: " << sample_file << endl;
		ifstream sampFile;
	  	sampFile.open (sample_file);
		if (sampFile.is_open()) {
			string line;
			while ( std::getline (sampFile, line)) {
				samplePaths.push_back(line);
			}
		}
	}
	if (vm.count("input")) {
		std::cout << " INFO: single BAM File: " << bam_file << endl;
		samplePaths.push_back(bam_file);
	}

	// Reading BED file and saving info for further accessing
	vector<bed_t> RegionsVector;
	bed2Vector(bed, RegionsVector);
	map<std::string, std::vector<sample_metrics_region_t>> mapSummaryCount;

	map<std::string, std::vector<sample_metrics_region_t>> mapSummaryCoverage;

	string logfile = outdir + "/" + "summary_metrics.log";

	// Saving general metrics (e.g mean coverage, mean counts, etc)
	vector<sample_metrics_t> GeneralMetrics;

	bool is_first = true;
	vector<string> sampleBasenames;
	string header;

	// Printing general metrics in a log file
	std::ofstream LOG;
	LOG.open (logfile, std::ofstream::out | std::ofstream::app);

	for (auto& f : samplePaths) {

		string sampleName = getFileName(f);

		/**
		 * E1 for the current analysis inputs.
		 *
		 * :returns: E1 for the current analysis inputs.
		 * :rtype: ExtractDepth
		 */
		ExtractDepth e1 (RegionsVector, f, sampleName, reference, is_first, extractCounts, extractCoverage, mapSummaryCount, mapSummaryCoverage, outdir);
		e1.setAutosomalCoverage(extractAutosomalCoverage);
		try {
			e1.extract(mapSummaryCount, mapSummaryCoverage);
		} catch (const std::exception& error) {
			std::cerr << "ERROR: " << error.what() << std::endl;
			return 1;
		}
		is_first = false;
		int total_reads  = e1.getTotalReads();
		int total_readsX = e1.getTotalReadsX();
		double mean_coverage = e1.getMeanCov();
		double mean_coverageX= e1.getMeanCovX();
		double mean_count = e1.getMeanCount();
		double mean_countX= e1.getMeanCountX();
		double mean_isize = e1.getMeanInsertSize();
		double sd_isize = e1.getStdDevInsertSize();
	        time_t now = time(0);
	        // convert now to string form
	        char* dt = ctime(&now);
		dt[strlen(dt) - 1] = '\0';

		cout << " INFO: [" << dt << "] " << sampleName << "\t" << total_reads << "\t" << total_readsX << "\t"  << mean_coverage << "\t" << mean_count << "\t" << mean_isize << "\t" << sd_isize << "\t" << mean_coverageX << "\t" << mean_countX << "\n";
		LOG << sampleName << "\t" << total_reads << "\t" << total_readsX  << "\t" << mean_coverage << "\t" << mean_count << "\t" << mean_isize << "\t" << sd_isize << "\t" << mean_coverageX << "\t" << mean_countX << "\n";

	}
  return 0;
}


/**
 * Read target BED records into the caller-provided interval vector.
 *
 * :param bed: Path to the BED intervals used by this operation.
 * :type bed: std::string&
 * :param RegionsVector: Target intervals used for depth extraction.
 * :type RegionsVector: vector<bed_t>&
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void bed2Vector( std::string& bed, vector<bed_t>& RegionsVector) {
	ifstream bedFile;
  	bedFile.open (bed);
    if (bedFile.is_open()) {
		string line;
		while ( std::getline (bedFile, line)) {
			vector<string> tmp = split(line, '\t');
			string chr = tmp[0];
			int start  = atoi(tmp[1].c_str());
			int end    = atoi(tmp[2].c_str());
			float gc   = atof(tmp[4].c_str());
			float map   = atof(tmp[5].c_str());

			bed_t region;
			region.chr = chr;
			region.start = start;
			region.end = end;
			region.gc = gc;
			region.map = map;
			if (tmp.size() > 3) {
				string info = tmp[3];
				region.info = info;
			}
			RegionsVector.push_back(region);
		}
	}
}


/**
 * Split text into fields using the requested separator.
 *
 * :param original: Original std::string const value compared, combined or updated by this
 *     operation.
 * :type original: std::string const&
 * :param separator: Text inserted between consecutive output items.
 * :type separator: char
 *
 * :returns: Split text into fields using the requested separator.
 * :rtype: vector<string>
 */
vector<string> inline split( std::string const& original, char separator )
{
    std::vector<std::string> results;
    std::string::const_iterator start = original.begin();
    std::string::const_iterator end = original.end();
    string::const_iterator next = std::find( start, end, separator );
    while ( next != end ) {
        results.push_back( string( start, next ) );
        start = next + 1;
        next = std::find( start, end, separator );
    }
    results.push_back( std::string( start, next ) );
    return results;
}

/**
 * Extract the filename component of an alignment path.
 *
 * :param s: S supplied to this operation.
 * :type s: const string&
 *
 * :returns: Extract the filename component of an alignment path.
 * :rtype: string
 */
string getFileName(const string& s) {

   char sep = '/';
   size_t i = s.rfind(sep, s.length());
   if (i != string::npos) {
      return(s.substr(i+1, s.length() - i));
   }

   return(s);
}
/**
 * Format an integer as decimal text.
 *
 * :param a: A supplied to this operation.
 * :type a: int&
 *
 * :returns: Format an integer as decimal text.
 * :rtype: string
 */
string IntToString (int& a){
	ostringstream temp;
	temp<<a;
	return temp.str();
}
